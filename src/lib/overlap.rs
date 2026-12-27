//! Finds where the sequenced molecule ends in each read, from where a pair's mates overlap
//! and from adapter sequence. `chelae trim` and `chelae detect` are built on it, and so can
//! be other tools that need the insert's end in reads they trim themselves.
//!
//! [`InsertSearch::find`] is the entry point. Take a run's first [`OverlapSettings`] from
//! [`InsertSearch::starting_settings`], pass each early pair a [`LearningTally`], then call
//! [`InsertSearch::learn`] to estimate the insert size and leave out kits the library
//! doesn't use.
//!
//! # PE-overlap detection
//!
//! [`detect_pe_overlap`] probes signed shifts (`shift = I − r2.len()`) outward from a
//! per-batch center via `walk_overlap`, using the SIMD probes in `try_shift_neg` and
//! `try_shift_pos` and
//! confirming adapter-side candidates with a post-cut adapter-evidence check whose
//! false-positive rate is `--overlap-evidence-fpr` (see [`OverlapEvidence`]). The check
//! compares tails against the user's adapters and every built-in kit's, leaving out,
//! once a run's first pairs are counted, kits that few of their read-throughs
//! match (see [`KitVotes`]). The center is the shift implied by `--expected-insert-size`
//! or, without it, by the mean insert detected in the run's first
//! pairs, which walk ascending (see [`WalkStart`]); it never depends on thread
//! scheduling. Of the positive
//! shifts (inserts longer than the reverse-complemented read), the walk probes only those
//! at which a read still reads past the insert's end: the longer forward read into
//! adapter, or a read into part of its mate's read-structure prefix (UMI, skips), which
//! the caller trims. It probes the rest only when the overlap it would cut at is
//! untrustworthy, so a tandem repeat longer than the reads isn't cut a repeat period
//! short.
//! `--insert-size-stats` walks the remaining positive shifts for pairs with no overlap
//! and emits a fastp-shape histogram in the JSON report, without changing the trim.

use crate::adapter_db::{ALL_KITS, KitAdapter, expand_kit_name};
use crate::{IUPAC_MASKS, fmt_count};
use anyhow::{Result, anyhow};
use flate2::read::MultiGzDecoder;
use log::info;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use wide::u8x16;

/// Buffer size for reading an adapter FASTA.
const FASTA_BUFFER_SIZE: usize = 64 * 1024;

/// Minimum number of detected overlaps before the mean is trusted as the walk center.
pub const INSERT_ESTIMATE_MIN_DETECTIONS: u64 = 64;
/// Most mismatches a mate's first `ADAPTER_EVIDENCE_PROBE_LEN` bases past an overlap's
/// insert may have against a kit's adapter to count as a read-through of that kit. The
/// built-in kits' adapters for a mate differ in more than twice as many of those bases,
/// so no tail matches two of them.
const KIT_VOTE_MAX_MISMATCHES: usize = 2;
/// Fewest kit votes among the learning batches before any kit is dropped from the
/// evidence library.
pub const KIT_PRUNE_MIN_VOTES: u64 = 100;
/// Smallest share of the votes, in percent, that keeps a kit in the evidence library.
const KIT_KEEP_MIN_PERCENT: u64 = 1;
/// Length of the post-cut probe used for adapter-evidence confirmation. One SIMD vector
/// on NEON/SSE2, half a register on AVX2.
const ADAPTER_EVIDENCE_PROBE_LEN: usize = 16;
/// How far either side of its center the PE overlap walk probes shift by shift before
/// switching to the negative-shift `ShiftScreen`. Pairs that overlap near the expected insert
/// finish here without paying for a screen of every shift.
const NEAR_WALK_SHIFTS: isize = 4;
/// Mismatch rate up to which a PE-overlap probe past `--overlap-max-mismatch-rate` still
/// confirms a read-through, when one mate's bases past the cut are adapter on their own,
/// as when the other mate's 3' end has degraded, or the mates' prefixes confirm it.
/// Unrelated sequence matches a 64-base probe this well with probability around 1e-14.
const RELAXED_PROBE_MISMATCH_RATE: f64 = 0.30;

/// How to find where the insert ends in each read of a pair, or in a single read.
#[derive(Debug, Clone)]
pub struct InsertSearch {
    /// Adapters to search for by sequence, and to check overlaps against besides the
    /// built-in kits'.
    pub adapters: AdapterSet,
    /// Whether to look for the insert's end from the overlap of a pair's mates.
    pub use_pe_overlap: bool,
    /// Fewest overlapping bases that count as an overlap.
    pub overlap_min_length: usize,
    /// Most mismatches, as a fraction of the overlapping bases compared.
    pub overlap_max_mismatch_rate: f64,
    /// Most overlapping bases to compare.
    pub overlap_diagnostic_length: usize,
    /// How surely the bases past an overlap must be adapter.
    pub overlap_evidence: OverlapEvidence,
    /// Whether to also find inserts longer than the reads, for a histogram; it never
    /// changes [`InsertEnds::ends`].
    pub insert_size_stats: bool,
    /// Fewest adapter bases that count as a match by sequence.
    pub adapter_min_length: usize,
    /// Most mismatches in a match by sequence, as a fraction of its bases.
    pub adapter_mismatch_rate: f64,
}

/// Where the insert ends in each read, as [`InsertSearch::find`] found it.
#[derive(Debug, Clone, Copy)]
pub struct InsertEnds {
    /// The end of the insert in each mate, `None` where it wasn't found. It may be past the
    /// end of the read, when the insert is a few bases longer.
    pub ends: [Option<usize>; 2],
    /// The mates' overlap.
    pub overlap: WalkResult,
}

impl InsertSearch {
    /// The settings a run starts with: overlaps are checked against every kit, and are
    /// walked from `expected_insert_size` or, without one, from the shortest insert.
    pub fn starting_settings(&self, expected_insert_size: Option<usize>) -> OverlapSettings {
        let prefixes = EvidencePrefixes::new(&self.adapters);
        let walk_start = match expected_insert_size {
            Some(insert) => WalkStart::Insert(insert),
            None if self.use_pe_overlap => WalkStart::Estimating,
            None => WalkStart::Ascending,
        };
        OverlapSettings {
            walk_start,
            learning: walk_start == WalkStart::Estimating || self.prunes_kits(&prefixes),
            evidence_libraries: Arc::new(prefixes.libraries(&[true; ALL_KITS.len()])),
        }
    }

    /// Updates `settings` with what `tally` holds of a run's first `pairs` pairs, and ends
    /// learning.
    pub fn learn(&self, settings: &mut OverlapSettings, tally: &LearningTally, pairs: u64) {
        settings.learning = false;
        if settings.walk_start == WalkStart::Estimating {
            settings.walk_start = match tally.inserts.mean_insert() {
                Some(insert) => {
                    info!(
                        "Estimated insert size of {insert} bp from the first {} pairs",
                        fmt_count(pairs)
                    );
                    WalkStart::Insert(insert)
                }
                None => {
                    info!(
                        "Too few overlapping pairs among the first {} to estimate the insert \
                         size; searching for overlaps from the shortest insert",
                        fmt_count(pairs)
                    );
                    WalkStart::Ascending
                }
            };
        }
        let prefixes = EvidencePrefixes::new(&self.adapters);
        if self.prunes_kits(&prefixes)
            && let Some(libraries) = prefixes.pruned_libraries(&tally.kit_votes, pairs)
        {
            settings.evidence_libraries = Arc::new(libraries);
        }
    }

    /// Finds the end of the insert in each of `mates`, one read or a pair.
    ///
    /// `q20_of_total` is each mate's count of bases of at least Q20 and of all bases.
    /// `mate_prefix_lens` is how many bases, such as a UMI, each mate has ahead of its
    /// template: when the pair reads through, those bases of a mate are the last ones of
    /// the other mate's insert. A `tally` counts the pair towards [`Self::learn`].
    pub fn find(
        &self,
        mates: &[&[u8]],
        q20_of_total: [(u64, u64); 2],
        mate_prefix_lens: [usize; 2],
        settings: &OverlapSettings,
        tally: Option<&mut LearningTally>,
        scratch: &mut OverlapScratch,
    ) -> InsertEnds {
        let overlap = if self.use_pe_overlap {
            // The probe reads the reverse-complemented mate's bases just before the
            // insert's end, late in that read, where a read whose quality fades is worst;
            // so that's the mate with the larger share of Q20 bases (R2 on a tie).
            let [(q20_r1, len_r1), (q20_r2, len_r2)] = q20_of_total;
            let rc_mate = if q20_r1 * len_r2 > q20_r2 * len_r1 { 0 } else { 1 };
            let fwd_mate = 1 - rc_mate;
            // The shift is defined as `I − len`, `len` the reverse-complemented mate's.
            let center_shift = settings.walk_start.center_shift(mates[rc_mate].len());
            detect_pe_overlap(
                mates[fwd_mate],
                mates[rc_mate],
                self.overlap_min_length,
                self.overlap_max_mismatch_rate,
                self.overlap_diagnostic_length,
                &settings.evidence_libraries[rc_mate],
                center_shift,
                self.insert_size_stats,
                [mate_prefix_lens[fwd_mate], mate_prefix_lens[rc_mate]],
                self.overlap_evidence,
                self.overlap_evidence.trust_max_chance(),
                scratch,
            )
        } else {
            WalkResult { inferred_insert: None, histogram_insert: None }
        };
        if let Some(insert) = overlap.inferred_insert {
            if let Some(tally) = tally {
                tally.inserts.record(insert);
                if settings.learning {
                    tally.kit_votes.record(mates, insert);
                }
            }
            // The overlap's combined R1 and R2 evidence already found the insert's end;
            // a search by sequence could only chance-hit the clean read tail.
            return InsertEnds { ends: [Some(insert); 2], overlap };
        }
        // An insert of at least `overlap_min_length` gives an overlap, unless a mate is too
        // short or unreadable, so past that a match by sequence alone is likely by chance.
        let max_k = self.use_pe_overlap.then_some(self.overlap_min_length);
        let mut ends = [None; 2];
        for (i, (mate, end)) in mates.iter().zip(&mut ends).enumerate() {
            *end = find_best_adapter_match(
                mate,
                self.adapters.for_mate(i),
                self.adapter_min_length,
                self.adapter_mismatch_rate,
                max_k,
            );
        }
        InsertEnds { ends, overlap }
    }

    /// Whether [`Self::learn`] may leave kits out of the evidence check.
    fn prunes_kits(&self, prefixes: &EvidencePrefixes) -> bool {
        self.use_pe_overlap
            && self.overlap_evidence.is_on()
            && ALL_KITS.iter().any(|kit| !prefixes.covers(kit))
    }
}

/// PE-overlap settings the reader stamps on a batch from its position in the input, so a
/// pair's result never depends on which worker handles it or when.
#[derive(Debug, Clone, Default)]
pub struct OverlapSettings {
    /// Where the walk starts for every pair in the batch.
    walk_start: WalkStart,
    /// Whether the reader learns from this batch, so its worker reports a
    /// [`LearningTally`]: one of the first of a run that estimates
    /// the insert size or may leave kits out of the evidence check.
    pub learning: bool,
    /// Adapter prefixes for the evidence check (see `EvidencePrefixes::libraries`),
    /// indexed by the mate the walk reverse-complements.
    evidence_libraries: Arc<[OverlapAdapterLibrary; 2]>,
}

/// What a learning batch shows the reader.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct LearningTally {
    /// Inserts of the batch's accepted overlaps, for the walk center.
    pub inserts: InsertTally,
    /// Kits the batch's read-throughs show, for the evidence library.
    pub kit_votes: KitVotes,
}

impl LearningTally {
    /// Folds another tally into this one.
    pub fn add(&mut self, other: LearningTally) {
        self.inserts.add(other.inserts);
        self.kit_votes.add(other.kit_votes);
    }
}

/// Sum and count of the insert sizes detected in one or more batches.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct InsertTally {
    sum_insert: u64,
    detections: u64,
}

impl InsertTally {
    /// Counts one detected insert.
    pub fn record(&mut self, insert: usize) {
        self.sum_insert += insert as u64;
        self.detections += 1;
    }

    /// Folds another tally into this one.
    fn add(&mut self, other: InsertTally) {
        self.sum_insert += other.sum_insert;
        self.detections += other.detections;
    }

    /// The mean detected insert size, rounded to nearest, or `None` with fewer than
    /// [`INSERT_ESTIMATE_MIN_DETECTIONS`] detections. Integer arithmetic over order-free
    /// sums, so the value is the same however the batches were spread across workers.
    pub fn mean_insert(&self) -> Option<usize> {
        (self.detections >= INSERT_ESTIMATE_MIN_DETECTIONS)
            .then(|| ((self.sum_insert + self.detections / 2) / self.detections) as usize)
    }
}

/// Read-throughs of each built-in kit's adapters (indexed as [`ALL_KITS`]) among a run's
/// first PE overlaps, from which the reader learns which kits the evidence check needs.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct KitVotes([u64; ALL_KITS.len()]);

impl KitVotes {
    /// Counts the votes of a pair whose overlap was accepted at `insert`: one for each kit
    /// whose adapter, R1's for R1 and R2's for R2, a mate's first
    /// `ADAPTER_EVIDENCE_PROBE_LEN` bases past the insert match with at most
    /// `KIT_VOTE_MAX_MISMATCHES` mismatches. Fewer bases can't tell the kits apart, so a
    /// mate with fewer doesn't vote.
    pub fn record(&mut self, mates: &[&[u8]], insert: usize) {
        let mut matched = [false; ALL_KITS.len()];
        for (mate, seq) in mates.iter().enumerate() {
            let Some(tail) = seq.get(insert..insert + ADAPTER_EVIDENCE_PROBE_LEN) else {
                continue;
            };
            for (kit, matched) in ALL_KITS.iter().zip(&mut matched) {
                let adapter = if mate == 0 { Some(kit.seq_r1) } else { kit.seq_r2 };
                if let Some(adapter) = adapter {
                    let prefix = &adapter[..ADAPTER_EVIDENCE_PROBE_LEN];
                    *matched |= count_mismatches_ci_bounded(tail, prefix, KIT_VOTE_MAX_MISMATCHES)
                        <= KIT_VOTE_MAX_MISMATCHES;
                }
            }
        }
        for (votes, matched) in self.0.iter_mut().zip(matched) {
            *votes += u64::from(matched);
        }
    }

    /// Folds another batch's votes into these.
    fn add(&mut self, other: KitVotes) {
        for (votes, other) in self.0.iter_mut().zip(other.0) {
            *votes += other;
        }
    }

    /// Which kits to keep, indexed as [`ALL_KITS`]: those with at least
    /// `KIT_KEEP_MIN_PERCENT` of the votes, a pair that matched two kits counting for
    /// both. `None`, keeping every kit, with fewer than [`KIT_PRUNE_MIN_VOTES`] votes.
    pub fn kept_kits(&self) -> Option<[bool; ALL_KITS.len()]> {
        let total = self.total();
        (total >= KIT_PRUNE_MIN_VOTES)
            .then(|| self.0.map(|votes| votes * 100 >= total * KIT_KEEP_MIN_PERCENT))
    }

    /// Votes for each kit, indexed as [`ALL_KITS`].
    pub fn by_kit(&self) -> [u64; ALL_KITS.len()] {
        self.0
    }

    /// Votes summed over the kits.
    pub fn total(&self) -> u64 {
        self.0.iter().sum()
    }
}

/// Resolved set of adapter sequences for R1 and R2, compiled once up-front from the CLI
/// args (explicit `-a` sequences, FASTA records, and kit presets).
#[derive(Debug, Default, Clone)]
pub struct AdapterSet {
    /// Adapters that R1 reads into.
    pub r1: Vec<Adapter>,
    /// Adapters that R2 reads into.
    pub r2: Vec<Adapter>,
}

impl AdapterSet {
    /// True when neither mate has any adapters configured.
    pub fn is_empty(&self) -> bool {
        self.r1.is_empty() && self.r2.is_empty()
    }

    /// Returns the adapter list for mate index `i` (0 = R1, 1 = R2).
    fn for_mate(&self, i: usize) -> &[Adapter] {
        if i == 0 { &self.r1 } else { &self.r2 }
    }
}

/// A single adapter sequence along with a precomputed flag indicating whether it is
/// pure ACGT (no IUPAC ambiguity codes). Pure-ACGT adapters take the SIMD fast path
/// in [`find_adapter_3prime`]; IUPAC-bearing adapters fall back to the scalar matcher
/// that respects IUPAC semantics. Computed once at [`build_adapter_set`] time so the
/// per-read scan doesn't pay for the classification.
#[derive(Debug, Clone)]
pub struct Adapter {
    pub bytes: Vec<u8>,
    pub pure_acgt: bool,
}

impl Adapter {
    /// Wraps a sequence, classifying it as pure-ACGT iff every byte is `A`, `C`, `G`,
    /// or `T` (case-insensitive). `N` and every other IUPAC code count as *not* pure.
    pub fn new(bytes: Vec<u8>) -> Self {
        let pure_acgt = bytes
            .iter()
            .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'));
        Self { bytes, pure_acgt }
    }
}

/// Where a batch's pairs start the PE-overlap walk (see `walk_overlap`). Chosen by the
/// reader from the batch's position in the input, so a pair's result never depends on
/// which worker handles it or when.
///
/// The walk is over `shift = I − r2.len()` for a pair, `I` its insert size (see
/// [`detect_pe_overlap`] for the geometry and which shifts are walked). Without an insert
/// size the first probe clamps to the most-negative valid shift and the walk degenerates
/// to monotone ascending, so shorter inserts, whose adapter tails can be checked, are
/// tested before longer ones.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum WalkStart {
    /// No insert size yet, and detections are being tallied to estimate one. Ascending
    /// walk. In `trim`, the first batches of a run without
    /// `--expected-insert-size`, whose workers report their detections to the reader
    /// (see [`LearningTally`]).
    Estimating,
    /// Outward from the shift this insert size implies: `--expected-insert-size`, or
    /// the estimate from the `Estimating` batches.
    Insert(usize),
    /// Ascending walk, nothing tallied: too few overlaps were detected to estimate
    /// from, or overlap detection is off.
    #[default]
    Ascending,
}

impl WalkStart {
    /// A pair's starting shift: `insert − r2_len` for [`Self::Insert`], otherwise
    /// `isize::MIN`, which the walk clamps to the most-negative valid shift (the
    /// ascending walk).
    ///
    /// `r2_len` (not R1) because shift is defined as `I − r2.len()` (see the type
    /// docs). Deriving the shift per pair from an insert size means variable read
    /// lengths (per-cycle trims, asymmetric R1/R2) need no special handling.
    pub fn center_shift(self, r2_len: usize) -> isize {
        match self {
            WalkStart::Insert(insert) => (insert as isize) - (r2_len as isize),
            WalkStart::Estimating | WalkStart::Ascending => isize::MIN,
        }
    }
}

/// What `walk_overlap` returns for one pair.
#[derive(Debug, Clone, Copy)]
pub struct WalkResult {
    /// Detected insert size the mates are trimmed to, if any; `--insert-size-stats` never
    /// changes it. `None` means no acceptable overlap.
    pub inferred_insert: Option<usize>,
    /// The insert the `--insert-size-stats` histogram records: `inferred_insert`, or, with
    /// `stats_on` and no `inferred_insert`, an overlap at a positive shift that's left out
    /// of the trim.
    pub histogram_insert: Option<usize>,
}

/// Threshold of the PE-overlap adapter-evidence check (see `try_shift_neg`), from
/// `--overlap-evidence-fpr`.
#[derive(Debug, Clone, Copy)]
pub struct OverlapEvidence {
    /// Chance, for full-length tails, at or below which non-adapter tails would match the
    /// adapter list as well as an overlap's tails do and still confirm it; also the chance
    /// at or below which one mate's tail confirms it alone. `1` disables the check.
    max_chance: f64,
}

impl OverlapEvidence {
    /// Accepts overlaps whose tails non-adapter sequence would match as well with
    /// probability at most `max_chance`, over 0 and at most 1.
    pub fn new(max_chance: f64) -> Self {
        Self { max_chance }
    }

    /// No evidence check: every overlap whose probe passes is accepted.
    pub const OFF: OverlapEvidence = OverlapEvidence { max_chance: 1.0 };

    /// Whether the check is on. A probe past `--overlap-max-mismatch-rate` is only ever
    /// accepted on its evidence.
    fn is_on(&self) -> bool {
        self.max_chance < 1.0
    }

    /// Whether the mates' tails, each scored as `(mismatches, compared)` against its best
    /// adapter prefix in `library` (`(0, 0)` for a mate with nothing to compare), confirm
    /// an overlap together at `Self::pair_max_chance`.
    fn tails_confirm(
        &self,
        library: &OverlapAdapterLibrary,
        (mm1, n1): (usize, usize),
        (mm2, n2): (usize, usize),
    ) -> bool {
        library.chance(n1, n2, mm1 + mm2) <= self.pair_max_chance(n1 + n2)
    }

    /// Chance at or below which both mates' tails, `compared` bases between them, confirm
    /// an overlap. `Self::max_chance` for full-length tails, and for shorter ones the
    /// same evidence per base compared, so a read-through of a base or two on both mates
    /// (whose tails can never be improbable) needs only to match adapter exactly.
    fn pair_max_chance(&self, compared: usize) -> f64 {
        self.max_chance.powf(compared as f64 / (2 * ADAPTER_EVIDENCE_PROBE_LEN) as f64)
    }

    /// Threshold for keeping the first acceptable overlap without weighing the others
    /// (see `AcceptedOverlap::trustworthy`), or `None` when the check is off.
    pub fn trust_max_chance(&self) -> Option<f64> {
        self.is_on().then_some(self.max_chance)
    }
}

/// Adapter 5' prefixes for the PE-overlap evidence check, from which its
/// [`OverlapAdapterLibrary`]s are built: every built-in kit's, so common Illumina /
/// Nextera / MGI / AVITI libraries are recognized out of the box, and the user's
/// (`--adapter-sequence`, `--adapter-fasta`, `--kit`), so custom adapters also produce
/// evidence. A run's learning batches may show that some kits can be left out (see
/// [`Self::pruned_libraries`]); the user's prefixes are always kept.
struct EvidencePrefixes {
    /// The user's prefixes (see [`Self::prefix_of`]) for R1 and R2.
    user: [Vec<Vec<u8>>; 2],
}

impl EvidencePrefixes {
    /// Collects the prefixes of the user's adapters, `user_adapters` holding every
    /// `--adapter-sequence`, `--adapter-fasta` and `--kit` adapter by mate.
    fn new(user_adapters: &AdapterSet) -> Self {
        let user = [&user_adapters.r1, &user_adapters.r2].map(|adapters| {
            let mut prefixes: Vec<Vec<u8>> =
                adapters.iter().filter_map(|adapter| Self::prefix_of(&adapter.bytes)).collect();
            prefixes.sort();
            prefixes.dedup();
            prefixes
        });
        Self { user }
    }

    /// The libraries without the kits `votes` show the input doesn't contain, or `None`
    /// to keep every kit: there are too few votes to tell, or every kit they'd drop is
    /// also the user's. Logs the decision, `pairs` being how many pairs the learning
    /// batches held.
    fn pruned_libraries(&self, votes: &KitVotes, pairs: u64) -> Option<[OverlapAdapterLibrary; 2]> {
        let Some(kept_kits) = votes.kept_kits() else {
            info!(
                "Too few adapter read-throughs ({}) among the first {} pairs to tell which \
                 kits they come from; checking overlap evidence against every kit",
                fmt_count(votes.total()),
                fmt_count(pairs)
            );
            return None;
        };
        let counts: Vec<String> = ALL_KITS
            .iter()
            .zip(votes.0)
            .filter(|&(_, n)| n > 0)
            .map(|(kit, n)| format!("{} {}", kit.name, fmt_count(n)))
            .collect();
        let dropped: Vec<&str> = ALL_KITS
            .iter()
            .zip(kept_kits)
            .filter(|&(kit, kept)| !kept && !self.covers(kit))
            .map(|(kit, _)| kit.name)
            .collect();
        let pairs = fmt_count(pairs);
        let counts = counts.join(", ");
        if dropped.is_empty() {
            info!(
                "Adapter read-throughs among the first {pairs} pairs: {counts}; checking \
                 overlap evidence against every kit"
            );
            return None;
        }
        info!(
            "Adapter read-throughs among the first {pairs} pairs: {counts}; leaving {} out \
             of the overlap evidence check",
            dropped.join(", ")
        );
        Some(self.libraries(&kept_kits))
    }

    /// The libraries for walks that reverse-complement R1 (at 0) and R2 (at 1): the
    /// prefixes of each kit `kept_kits` (indexed as [`ALL_KITS`]) keeps, and the user's.
    fn libraries(&self, kept_kits: &[bool; ALL_KITS.len()]) -> [OverlapAdapterLibrary; 2] {
        let [mut r1, mut r2] = self.user.clone();
        for (kit, _) in ALL_KITS.iter().zip(kept_kits).filter(|&(_, &kept)| kept) {
            r1.extend(Self::prefix_of(kit.seq_r1));
            r2.extend(kit.seq_r2.and_then(Self::prefix_of));
        }
        for prefixes in [&mut r1, &mut r2] {
            prefixes.sort();
            prefixes.dedup();
        }
        let library = OverlapAdapterLibrary::new(r1, r2);
        [library.mates_swapped(), library]
    }

    /// Whether every one of `kit`'s prefixes is also the user's, so the libraries are the
    /// same with or without the kit.
    fn covers(&self, kit: &KitAdapter) -> bool {
        [Some(kit.seq_r1), kit.seq_r2].iter().zip(&self.user).all(|(adapter, user)| {
            adapter.and_then(Self::prefix_of).is_none_or(|prefix| user.contains(&prefix))
        })
    }

    /// An adapter's first `ADAPTER_EVIDENCE_PROBE_LEN` bases, uppercased so compares
    /// are case-insensitive, or `None` for an adapter shorter than 8 bp, too short to be
    /// discriminative.
    fn prefix_of(adapter: &[u8]) -> Option<Vec<u8>> {
        (adapter.len() >= 8)
            .then(|| adapter[..adapter.len().min(ADAPTER_EVIDENCE_PROBE_LEN)].to_ascii_uppercase())
    }
}

/// Library of adapter 5' prefixes used by the PE-overlap evidence check, split by
/// mate. R1 post-cut bases are checked against `r1_prefixes`; R2 post-cut bases against
/// `r2_prefixes`. Splitting matters because the R1 and R2 adapters of a kit are
/// typically *different* (e.g. TruSeq: `AGATCGGAAGAGCACA` vs `AGATCGGAAGAGCGTC`) —
/// cross-side matching would both cost extra iterations and admit false positives on
/// unrelated sequence. For symmetric chemistries (Nextera) the same prefix appears in
/// both lists.
#[derive(Debug, Clone, Default)]
pub struct OverlapAdapterLibrary {
    r1_prefixes: Vec<Vec<u8>>,
    r2_prefixes: Vec<Vec<u8>>,
    /// `chance_table[(n1 * TAIL_LENS + n2) * MISMATCH_COUNTS + x]` = probability that
    /// random (non-adapter) tails of `n1` R1 and `n2` R2 compared bases match their
    /// sides' best prefixes with at most `x` mismatches in total. Empty for an empty
    /// library. See [`Self::chance`].
    chance_table: Vec<f64>,
}

impl OverlapAdapterLibrary {
    /// Number of distinct compared tail lengths per mate (`0..=ADAPTER_EVIDENCE_PROBE_LEN`).
    const TAIL_LENS: usize = ADAPTER_EVIDENCE_PROBE_LEN + 1;
    /// Number of distinct summed mismatch counts (`0..=2 * ADAPTER_EVIDENCE_PROBE_LEN`).
    const MISMATCH_COUNTS: usize = 2 * ADAPTER_EVIDENCE_PROBE_LEN + 1;

    /// Builds a library from mate-split prefixes (each at most
    /// `ADAPTER_EVIDENCE_PROBE_LEN` bp) and precomputes its chance table.
    fn new(r1_prefixes: Vec<Vec<u8>>, r2_prefixes: Vec<Vec<u8>>) -> Self {
        let (k1, k2) = (r1_prefixes.len(), r2_prefixes.len());
        let pmfs1: Vec<Vec<f64>> = (0..Self::TAIL_LENS).map(|n| best_mismatch_pmf(n, k1)).collect();
        let pmfs2: Vec<Vec<f64>> = (0..Self::TAIL_LENS).map(|n| best_mismatch_pmf(n, k2)).collect();
        let mut chance_table = vec![0.0; Self::TAIL_LENS * Self::TAIL_LENS * Self::MISMATCH_COUNTS];
        for (n1, pmf1) in pmfs1.iter().enumerate() {
            for (n2, pmf2) in pmfs2.iter().enumerate() {
                let base = (n1 * Self::TAIL_LENS + n2) * Self::MISMATCH_COUNTS;
                for x in 0..Self::MISMATCH_COUNTS {
                    chance_table[base + x] = pmf1
                        .iter()
                        .enumerate()
                        .flat_map(|(i, p1)| {
                            pmf2.iter().take((x + 1).saturating_sub(i)).map(move |p2| p1 * p2)
                        })
                        .sum::<f64>()
                        .min(1.0);
                }
            }
        }
        Self { r1_prefixes, r2_prefixes, chance_table }
    }

    /// The same library for a walk that reverse-complements R1 rather than R2, which
    /// passes the mates to [`detect_pe_overlap`] the other way round.
    fn mates_swapped(&self) -> Self {
        Self::new(self.r2_prefixes.clone(), self.r1_prefixes.clone())
    }

    fn is_empty(&self) -> bool {
        self.r1_prefixes.is_empty() && self.r2_prefixes.is_empty()
    }

    /// Probability that random (non-adapter) post-cut tails of `n1` R1 and `n2` R2
    /// compared bases would match this library at least as well as observed
    /// (`mismatches` in total, each side scored against its best prefix). Models each
    /// base as matching a prefix base with probability 1/4, independently across
    /// prefixes. Lower means stronger evidence that the tails really are adapter;
    /// `1.0` when nothing was compared.
    fn chance(&self, n1: usize, n2: usize, mismatches: usize) -> f64 {
        if self.chance_table.is_empty() || n1 + n2 == 0 {
            return 1.0;
        }
        let x = mismatches.min(Self::MISMATCH_COUNTS - 1);
        self.chance_table[(n1 * Self::TAIL_LENS + n2) * Self::MISMATCH_COUNTS + x]
    }
}

/// A shift whose probe and adapter-evidence check passed, with the
/// statistics used to judge whether it's trustworthy enough to stop the walk at and to
/// rank it against other acceptable shifts (see [`AcceptedOverlap::better_than`]).
#[derive(Debug, Clone, Copy)]
struct AcceptedOverlap {
    insert: usize,
    probe_mismatches: usize,
    probe_len: usize,
    /// Summed mismatches of the post-cut tails against their best adapter prefixes.
    tail_mismatches: usize,
    /// Tail bases compared across both mates (0 when no mate extends past the cut).
    tail_compared: usize,
    /// [`OverlapAdapterLibrary::chance`] for the tails, times [`PrefixMatch::chance`] when
    /// each tail could be adapter; `1.0` when no tails were compared.
    chance: f64,
}

impl AcceptedOverlap {
    /// Whether this overlap, found first, can be accepted without examining the other
    /// shifts. Tails must be unlikely to match adapter by chance (`chance <= max_chance`);
    /// with no tails to judge (neither mate reads past the insert), the probe must be
    /// perfect.
    fn trustworthy(&self, max_chance: f64) -> bool {
        if self.tail_compared > 0 { self.chance <= max_chance } else { self.probe_mismatches == 0 }
    }

    /// Ranks two acceptable overlaps for the same pair. A [`Self::trustworthy`] overlap
    /// beats one that isn't, so a full search agrees with a walk that stopped at a
    /// trustworthy first hit. Between two trustworthy ones, an overlap with adapter tails
    /// beats one without, so a repeat's perfect alignment at an insert neither mate reads
    /// past, such as one as long as both reads, doesn't outrank a real read-through.
    /// Otherwise the lower mismatch rate over probe and tails
    /// combined wins (the true overlap aligns cleanly and its tails look like adapter; a
    /// repeat-shifted one does neither as well), and ties go to the larger insert, i.e.
    /// the less aggressive trim.
    fn better_than(&self, other: &AcceptedOverlap, max_chance: f64) -> bool {
        let trusted = self.trustworthy(max_chance);
        if trusted != other.trustworthy(max_chance) {
            return trusted;
        }
        if trusted && (self.tail_compared > 0) != (other.tail_compared > 0) {
            return self.tail_compared > 0;
        }
        let (m1, n1) =
            (self.probe_mismatches + self.tail_mismatches, self.probe_len + self.tail_compared);
        let (m2, n2) =
            (other.probe_mismatches + other.tail_mismatches, other.probe_len + other.tail_compared);
        match (m1 * n2).cmp(&(m2 * n1)) {
            std::cmp::Ordering::Less => true,
            std::cmp::Ordering::Greater => false,
            std::cmp::Ordering::Equal => self.insert > other.insert,
        }
    }
}

/// Outcome of a single shift probe (see `try_shift_neg` / `try_shift_pos`). The
/// caller's walk inspects the variant to decide whether to accept or continue.
enum ProbeOutcome {
    /// Probe (and, when applicable, adapter-evidence) check passed.
    Accept(AcceptedOverlap),
    /// Probe matched but the bases the overlap would cut didn't look like what they
    /// should be: adapter past the insert, or the mate's read-structure prefix just
    /// before it (see `PrefixMatch`).
    EvidenceFail,
    /// Probe didn't match within the mismatch budget. Caller continues the walk.
    ProbeFail,
}

/// Per-worker scratch that [`detect_pe_overlap`] reuses across pairs: R2's reverse
/// complement and the shift screens.
#[derive(Debug, Default)]
pub struct OverlapScratch {
    r2_rc: Vec<u8>,
    screens: ShiftScreens,
}

/// A pair's two `ShiftScreen`s. `neg` screens shift `-a` at offset `a`, probing `R1`'s
/// first bases against `r2_rc[a..]`; `pos` screens shift `+s` at offset `s`, probing
/// `r2_rc`'s first bases against `R1[s..]`.
#[derive(Debug, Default)]
struct ShiftScreens {
    neg: ShiftScreen,
    pos: ShiftScreen,
}

impl ShiftScreens {
    /// Marks both screens stale for the next pair.
    fn reset(&mut self) {
        self.neg.reset();
        self.pos.reset();
    }
}

/// Screens one sign of a pair's shifts 16 at a time on their first 16 probe bases, so
/// the walk runs the full probe (`try_shift_neg` or `try_shift_pos`) only on shifts
/// that could pass it. A shift at offset `o` probes `query[..p]` against `text[o..o + p]`.
/// Mismatches in the first 16 bases are a lower bound on the probe's, so a shift that
/// fails the screen is one whose probe would fail on its first 16-base chunk: skipping
/// it can't change which shift is accepted.
///
/// Bit `o` of `survivors` stands for offset `o`. Screened at most once per pair, on
/// first use; [`Self::reset`] invalidates it for the next pair.
#[derive(Debug, Default)]
struct ShiftScreen {
    survivors: Vec<u64>,
    state: ScreenState,
}

impl ShiftScreen {
    /// Marks the screen stale, so the next [`Self::ensure`] recomputes it for a new pair.
    fn reset(&mut self) {
        self.state = ScreenState::Pending;
    }

    /// Screens offsets `0..=max_offset` unless already done for this pair; returns
    /// whether `survivors` can stand in for probing every offset.
    fn ensure(
        &mut self,
        query: &[u8],
        text: &[u8],
        max_offset: usize,
        max_mm_rate: f64,
        diagnostic_len: usize,
    ) -> bool {
        if self.state == ScreenState::Pending {
            self.state = self.screen(query, text, max_offset, max_mm_rate, diagnostic_len);
        }
        self.state == ScreenState::Ready
    }

    /// The offsets in `lo..=hi` that could pass their probe, ascending: the survivors
    /// when `ready` (as [`Self::ensure`] returned), otherwise every offset.
    fn ascending(&self, ready: bool, lo: usize, hi: usize) -> impl Iterator<Item = usize> + '_ {
        let at_or_above = move |from: usize| {
            let next = if ready { self.next_at_or_above(from) } else { Some(from) };
            next.filter(|&o| o <= hi)
        };
        std::iter::successors(at_or_above(lo), move |&o| at_or_above(o + 1))
    }

    /// Fills `survivors` for offsets `0..=max_offset` by running [`screen_16_offsets`]
    /// on each 16-offset window, or returns [`ScreenState::Unavailable`] when the last
    /// offset probes fewer than 16 bases.
    fn screen(
        &mut self,
        query: &[u8],
        text: &[u8],
        max_offset: usize,
        max_mm_rate: f64,
        diagnostic_len: usize,
    ) -> ScreenState {
        let probe_len = |o: usize| (text.len() - o).min(query.len()).min(diagnostic_len);
        // Probe length shrinks as the offset grows, so the last offset has the shortest.
        if probe_len(max_offset) < 16 {
            return ScreenState::Unavailable;
        }
        self.survivors.clear();
        self.survivors.resize(max_offset / 64 + 1, 0);
        let prefix: [u8x16; 16] = std::array::from_fn(|j| u8x16::splat(query[j] | 0x20));
        for base in (0..=max_offset).step_by(16) {
            // A window's first offset has the longest probe and so the largest budget,
            // which is therefore a safe bound for all 16.
            let budget = (probe_len(base) as f64 * max_mm_rate).floor() as usize;
            let mut mask = match text.get(base..base + 31) {
                Some(window) if budget < 16 => {
                    screen_16_offsets(&prefix, window.try_into().expect("31-byte window"), budget)
                }
                // Near the text's end the window would overrun it; probe those instead.
                _ => u16::MAX,
            };
            let lanes = max_offset - base + 1;
            if lanes < 16 {
                mask &= (1 << lanes) - 1;
            }
            self.survivors[base / 64] |= u64::from(mask) << (base % 64);
        }
        ScreenState::Ready
    }

    /// The smallest surviving offset that is `>= from`.
    fn next_at_or_above(&self, from: usize) -> Option<usize> {
        let mut word = from / 64;
        let mut bits = self.survivors.get(word)? & (u64::MAX << (from % 64));
        while bits == 0 {
            word += 1;
            bits = *self.survivors.get(word)?;
        }
        Some(word * 64 + bits.trailing_zeros() as usize)
    }

    /// The largest surviving offset that is `<= from`. `from` must be at most the
    /// `max_offset` last screened.
    fn prev_at_or_below(&self, from: usize) -> Option<usize> {
        let mut word = from / 64;
        let mut bits = self.survivors[word] & (u64::MAX >> (63 - from % 64));
        while bits == 0 {
            word = word.checked_sub(1)?;
            bits = self.survivors[word];
        }
        Some(word * 64 + 63 - bits.leading_zeros() as usize)
    }
}

/// Whether a `ShiftScreen` has been computed for the current pair, and if so
/// whether its survivors can be used.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
enum ScreenState {
    /// Not yet screened for this pair.
    #[default]
    Pending,
    /// `survivors` holds every shift that could pass its probe.
    Ready,
    /// Some shift probes fewer than 16 bases (a short `--overlap-min-length` or
    /// `--overlap-diagnostic-length`), so its first 16 bases aren't all probed.
    Unavailable,
}

/// Case-insensitive bounded mismatch counter: returns the number of positions where
/// `a[i].eq_ignore_ascii_case(&b[i])` is false, short-circuiting the moment the count
/// exceeds `limit`. The returned value is therefore `<= limit` when the slices agree
/// within budget, and `> limit` otherwise; callers use it as a pass/fail predicate.
///
/// Case folding is done via the classic `| 0x20` trick: for ASCII letters, ORing with
/// 0x20 uppercases `[A-Z]` into `[a-z]`, so two letters match iff their `| 0x20`
/// forms are equal. This is equivalent to `eq_ignore_ascii_case` for ASCII letters
/// and for bytes that are identical; byte pairs that differ only in the 0x20 bit are
/// collapsed either way, which matches the existing scalar behavior the callers rely on.
///
/// Caller must pass same-length slices (FASTQ invariant for PE overlap).
pub fn count_mismatches_ci_bounded(a: &[u8], b: &[u8], limit: usize) -> usize {
    debug_assert_eq!(a.len(), b.len());
    let case_mask = u8x16::splat(0x20);
    let mut count = 0usize;
    let chunks = a.len() / 16;
    for i in 0..chunks {
        let start = i * 16;
        let av = u8x16::new(a[start..start + 16].try_into().unwrap()) | case_mask;
        let bv = u8x16::new(b[start..start + 16].try_into().unwrap()) | case_mask;
        // simd_eq: 0xFF on matching lanes, 0x00 on non-matching.
        // to_bitmask: 16 bits, one per lane. count_ones gives # matches.
        let matches = av.simd_eq(bv).to_bitmask().count_ones() as usize;
        count += 16 - matches;
        if count > limit {
            return count;
        }
    }
    for j in (chunks * 16)..a.len() {
        if !a[j].eq_ignore_ascii_case(&b[j]) {
            count += 1;
            if count > limit {
                return count;
            }
        }
    }
    count
}

/// Compares a 16-base query against the 16 consecutive offsets of `window` at once:
/// returns a mask with lane `i`'s bit set when the query has at most `budget` mismatches
/// against `window[i..i + 16]`. `prefix[j]` is query base `j`, case-folded (`| 0x20`) and
/// splatted; `budget < 16`. Compares case-insensitively exactly as
/// [`count_mismatches_ci_bounded`] does, so a lane's count equals that function's count
/// after its first chunk.
fn screen_16_offsets(prefix: &[u8x16; 16], window: &[u8; 31], budget: usize) -> u16 {
    let case_mask = u8x16::splat(0x20);
    let mut matches = u8x16::splat(0);
    for (j, base) in prefix.iter().enumerate() {
        let shifted = u8x16::new(window[j..j + 16].try_into().unwrap()) | case_mask;
        // Equal lanes are 0xFF, i.e. -1, so subtracting counts matches per lane.
        matches -= base.simd_eq(shifted);
    }
    matches.simd_gt(u8x16::splat((15 - budget) as u8)).to_bitmask() as u16
}

/// SIMD reverse-complement kernel specialized for ACGT/N input. Uses a 16-byte
/// nibble-indexed lookup table so each byte's complement is found by its low 4 bits,
/// then reverses the vector lane order via a shuffle with a descending index pattern.
///
/// **Limitation**: IUPAC ambiguity codes (R, Y, S, W, K, M, B, D, H, V) and any
/// non-ACGT/N input byte are mapped to `N` (uppercase or lowercase, following the
/// input's case bit). This is acceptable for callers that feed Illumina-style reads,
/// which contain only ACGT/N; the general-purpose [`reverse_complement_into`] keeps
/// IUPAC codes intact for other callers.
fn reverse_complement_acgt_into(seq: &[u8], out: &mut Vec<u8>) {
    // Low-nibble complement table. Only ACGT and N are mapped; all other low-nibble
    // positions return `N`.
    //   position  hex  ASCII  input base (uppercase)   complement
    //   0         0x0  NUL    (unused)                 N
    //   1         0x1  A      A                        T
    //   2         0x2         (unused; R has nib 2)    N  (IUPAC-lossy)
    //   3         0x3  C      C                        G
    //   4         0x4  T      T                        A
    //   5-6       0x5-6       (unused)                 N
    //   7         0x7  G      G                        C
    //   8-13      0x8-D       (unused)                 N
    //   14        0xE  N      N                        N
    //   15        0xF         (unused)                 N
    const COMP_LUT: [u8; 16] = [
        b'N', b'T', b'N', b'G', b'A', b'N', b'N', b'C', b'N', b'N', b'N', b'N', b'N', b'N', b'N',
        b'N',
    ];
    // Descending shuffle indices — `shuffle(self, indices)` picks lane `self[indices[i]]`
    // for output lane `i`; `[15, 14, ..., 0]` reverses a 16-byte vector.
    const REV_IDX: [u8; 16] = [15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0];

    let n = seq.len();
    out.clear();
    out.resize(n, 0u8);

    let lut = u8x16::new(COMP_LUT);
    let rev_idx = u8x16::new(REV_IDX);
    let nibble_mask = u8x16::splat(0x0F);
    let case_mask = u8x16::splat(0x20);
    // Upper-case ASCII letters by clearing the case bit (bit 5). Works for letters only;
    // for non-letters the result feeds only the nibble index, so stray effects on
    // punctuation bytes are irrelevant — they all land in an `N` LUT slot anyway.
    let upper_mask = u8x16::splat(0xDF);

    let chunks = n / 16;
    for i in 0..chunks {
        let start = i * 16;
        let v = u8x16::new(seq[start..start + 16].try_into().unwrap());
        let case_bits = v & case_mask; // 0 for uppercase/non-letter, 0x20 for lowercase
        let upper = v & upper_mask;
        let nibs = upper & nibble_mask;
        // LUT lookup via shuffle: output[j] = lut[nibs[j]].
        let complemented = lut.shuffle(nibs);
        // Re-apply the case bit: uppercase LUT output -> lowercase when input was lowercase.
        let cased = complemented | case_bits;
        // Reverse lane order within the 16-byte chunk.
        let reversed = cased.shuffle(rev_idx);
        // Write to the mirrored position in output.
        let out_start = n - start - 16;
        out[out_start..out_start + 16].copy_from_slice(reversed.as_array());
    }

    // Scalar tail: the leftover `n % 16` bytes sit at the high end of input but write
    // to the low end of output (positions `0..n - chunks*16`).
    let tail_start = chunks * 16;
    for j in tail_start..n {
        let b = seq[j];
        let case_bit = b & 0x20;
        let upper = b & 0xDF;
        let comp = COMP_LUT[(upper & 0x0F) as usize] | case_bit;
        out[n - 1 - j] = comp;
    }
}

/// Validates that adapter bases are IUPAC-compatible (ACGT + IUPAC codes including N,
/// in either case). Used to catch obvious typos up-front rather than at record-matching
/// time.
pub fn validate_adapter_bases(seq: &[u8]) -> Result<(), String> {
    for (i, &b) in seq.iter().enumerate() {
        if IUPAC_MASKS[b.to_ascii_uppercase() as usize] == 0 {
            return Err(format!("invalid base {:?} at position {}", b as char, i));
        }
    }
    Ok(())
}

/// Returns true if a read base and an adapter base are compatible under IUPAC semantics.
///
/// The adapter may carry IUPAC ambiguity codes (including N); the read is typically plain
/// ACGT + N. Two bases match when their IUPAC masks share at least one bit.
#[inline]
fn base_matches_iupac(read_base: u8, adapter_base: u8) -> bool {
    let r = IUPAC_MASKS[read_base.to_ascii_uppercase() as usize];
    let a = IUPAC_MASKS[adapter_base.to_ascii_uppercase() as usize];
    r != 0 && a != 0 && (r & a) != 0
}

/// Finds the best 3'-anchored match of `adapter` against the 3' end of `read`, returning
/// the trim position (index in the read where the adapter starts) or `None`. A match is
/// valid when the overlap is at least `min_length` bases and its mismatch rate is at most
/// `max_mm_rate`.
///
/// When multiple overlap lengths meet the threshold, the LONGEST overlap is returned
/// (i.e. the smallest trim position) to be maximally conservative about adapter bases.
///
/// Dispatches on `adapter.pure_acgt` to pick the per-position compare kernel:
/// * pure ACGT → [`count_mismatches_ci_bounded`] (u8x16 SIMD, bounded early-exit), on
///   only the starts that pass a 16-at-a-time screen when the adapter is at least 16 bp;
/// * any IUPAC code → the scalar IUPAC-aware counter via `base_matches_iupac`.
pub fn find_adapter_3prime(
    read: &[u8],
    adapter: &Adapter,
    min_length: usize,
    max_mm_rate: f64,
    max_k: Option<usize>,
) -> Option<usize> {
    if read.len() < min_length || adapter.bytes.is_empty() {
        return None;
    }
    let max_start = read.len() - min_length;
    let max_start = max_k.map(|m| m.min(max_start)).unwrap_or(max_start);
    let budget = |alignment_len: usize| (alignment_len as f64 * max_mm_rate).floor() as usize;
    let matches_at = |k: usize| {
        let alignment_len = adapter.bytes.len().min(read.len() - k);
        if alignment_len < min_length {
            return false;
        }
        let max_mm = budget(alignment_len);
        let mismatches = if adapter.pure_acgt {
            count_mismatches_ci_bounded(
                &read[k..k + alignment_len],
                &adapter.bytes[..alignment_len],
                max_mm,
            )
        } else {
            read[k..k + alignment_len]
                .iter()
                .zip(adapter.bytes[..alignment_len].iter())
                .filter(|(r, a)| !base_matches_iupac(**r, **a))
                .count()
        };
        mismatches <= max_mm
    };

    // Where at least 16 adapter bases align, screen 16 starts at a time on the adapter's
    // first 16 bases, which are the full comparison's first SIMD chunk: a start that
    // fails the screen would fail that comparison too, so only survivors are compared.
    let mut first_unscreened = 0;
    if adapter.pure_acgt && adapter.bytes.len() >= 16 && read.len() >= 16 {
        let screen_end = max_start.min(read.len() - 16);
        let prefix: [u8x16; 16] = std::array::from_fn(|j| u8x16::splat(adapter.bytes[j] | 0x20));
        for base in (0..=screen_end).step_by(16) {
            // Alignments only shorten as the start moves right, so the first start's
            // budget is the largest in the window and bounds all 16.
            let window_budget = budget(adapter.bytes.len().min(read.len() - base));
            let mut survivors = if window_budget < 16 {
                // Past the read's end the padding never matches, and only reaches
                // starts beyond `screen_end`, which are masked off below.
                let mut window = [0u8; 31];
                let available = (read.len() - base).min(31);
                window[..available].copy_from_slice(&read[base..base + available]);
                screen_16_offsets(&prefix, &window, window_budget)
            } else {
                u16::MAX
            };
            let lanes = screen_end - base + 1;
            if lanes < 16 {
                survivors &= (1 << lanes) - 1;
            }
            while survivors != 0 {
                let k = base + survivors.trailing_zeros() as usize;
                if matches_at(k) {
                    return Some(k);
                }
                survivors &= survivors - 1;
            }
        }
        first_unscreened = screen_end + 1;
    }
    (first_unscreened..=max_start).find(|&k| matches_at(k))
}

/// Returns the longest adapter-trim position across a set of candidate adapters, or `None`
/// if no adapter matches. "Longest" means the smallest returned index (earliest trim).
///
/// `max_k`, when set, caps the search to adapter starts in `[0, max_k]`. Used by the PE
/// pipeline to constrain the fallback search to inserts shorter than `--overlap-min-length`
/// — anything past that would have been caught by the overlap probe, so a sequence-only
/// hit there is by construction a chance match on random read tail.
fn find_best_adapter_match(
    read: &[u8],
    adapters: &[Adapter],
    min_length: usize,
    max_mm_rate: f64,
    max_k: Option<usize>,
) -> Option<usize> {
    let mut best: Option<usize> = None;
    for adapter in adapters {
        if let Some(k) = find_adapter_3prime(read, adapter, min_length, max_mm_rate, max_k)
            && best.is_none_or(|b| k < b)
        {
            best = Some(k);
        }
    }
    best
}

/// Detects a pair's overlap by walking signed shifts and returns the insert the trim
/// uses ([`WalkResult::inferred_insert`]), and, with `stats_on`, the insert of an overlap
/// longer than both reads for the histogram alone ([`WalkResult::histogram_insert`]).
///
/// `r1` is the mate read forward and `r2` the one reverse-complemented, which needn't be
/// R1 and R2: `Pipeline::run` reverse-complements the better-quality mate, passing
/// `adapter_library` and `mate_prefix_lens` in the same order. Below, R1 and R2 mean
/// `r1` and `r2`.
///
/// Geometry. A pair has true insert size `I`. R1 covers molecule positions
/// `[0, r1.len())`, revcomp(R2) covers `[I − r2.len(), I)`. Define
/// `shift = I − r2.len()` — the molecule position at which revcomp(R2) starts:
///
/// * `shift < 0` — adapter case. R1 reads past the template into adapter on its 3'
///   end; revcomp(R2) has revcomp(adapter_R2) on its 5' end. The probe compares
///   `R1[0..p]` against `r2_rc[|shift|..|shift|+p]`, and on probe-pass the
///   adapter-evidence check inspects each mate's post-template tail.
/// * `shift = 0` — full overlap; both reads cover the same molecule region (when
///   r1.len() == r2.len()), no adapter.
/// * `shift > 0` — insert longer than r2, so R2 reads no adapter, and neither does R1
///   unless it's the longer read (e.g. after poly-G trimming R2) and `I < r1.len()`.
///   Reads overlap on the inner ends with `r1.len() − shift` bases (capped at
///   r2.len()). Probe compares `R1[shift..shift+p]` against `r2_rc[0..p]`. Only when
///   R1 reads past the insert's end do adapter-evidence bases exist, R1's alone; these
///   matches are otherwise accepted on the probe, plus, where the shift would trim part
///   of a mate's read-structure prefix, on those bases matching it (as at `shift = 0`;
///   see `PrefixMatch`).
///
/// Walk. The walk that decides the trim covers the shifts `[-(r2.len() − min_overlap), 0]`,
/// outward from `center` (see [`WalkStart::center_shift`]), alternating `−k` / `+k`,
/// clamped per pair, plus the positive shifts at which a read
/// still reads past the insert's end, in ascending order after every negative one: R1
/// into adapter while it's longer than `I`, and either read into its mate's
/// read-structure prefix (`mate_prefix_lens`, indexed by mate) while `I` is less than its
/// length plus that prefix. With `stats_on`, a pair it finds nothing for is also walked
/// over the remaining positive shifts, up to `+(r1.len() − min_overlap)`, for the
/// histogram alone.
///
/// With no insert size to start from, `center == isize::MIN` clamps to the most-negative
/// valid shift, so the walk is pure ascending — every shift visited represents a smaller
/// I than every shift visited later. Adapter-evidence-validatable cases are tested
/// before any unvalidatable I > R hypothesis.
#[allow(clippy::too_many_arguments)]
pub fn detect_pe_overlap(
    r1: &[u8],
    r2: &[u8],
    min_overlap: usize,
    max_mm_rate: f64,
    diagnostic_len: usize,
    adapter_library: &OverlapAdapterLibrary,
    center: isize,
    stats_on: bool,
    mate_prefix_lens: [usize; 2],
    evidence: OverlapEvidence,
    trust_max_chance: Option<f64>,
    scratch: &mut OverlapScratch,
) -> WalkResult {
    if r1.len() < min_overlap || r2.len() < min_overlap {
        return WalkResult { inferred_insert: None, histogram_insert: None };
    }
    // ACGT-specialized RC is correct for Illumina reads (the only source of R2 in
    // practice). The subsequent comparison is already case-insensitive, so case drift
    // on unknown bytes wouldn't change the match outcome anyway.
    reverse_complement_acgt_into(r2, &mut scratch.r2_rc);
    scratch.screens.reset();
    walk_overlap(
        r1,
        r2,
        &scratch.r2_rc,
        min_overlap,
        max_mm_rate,
        diagnostic_len,
        adapter_library,
        center,
        stats_on,
        mate_prefix_lens,
        evidence,
        trust_max_chance,
        &mut scratch.screens,
    )
}

/// Tests a candidate negative-or-zero shift. Caller invariant: `shift <= 0`.
/// Probe geometry: `R1[0..p]` vs `r2_rc[|shift|..|shift|+p]`. The adapter-evidence
/// check judges the bases each mate reads past the insert's end; at `shift = 0` only R1
/// can have any, when it's the longer read, and the bases the mates' read-structure
/// prefixes would trim are checked too.
///
/// The evidence check accepts when both mates' tails together are improbable for
/// non-adapter sequence (see [`OverlapEvidence::pair_max_chance`]), when either tail
/// alone is, or when the tails and the mates' prefixes (see `PrefixMatch`) together are
/// and each tail could be adapter. A tail on only one mate is accepted on the probe when
/// the other read ends exactly at the insert; when it ends short of it, or its side of the
/// library has no prefix to compare against, the tail is held to the pair rate with nothing
/// from the other side.
///
/// A probe with more mismatches than `max_mm_rate` allows, up to
/// `RELAXED_PROBE_MISMATCH_RATE`, is accepted only on a lone tail or with the prefixes,
/// and only if its first 16 bases meet `max_mm_rate`, which is the `ShiftScreen`'s test.
///
/// Split from the shift > 0 case so the negative walk calls it directly, with no sign
/// branch per shift.
#[inline]
#[allow(clippy::too_many_arguments)]
fn try_shift_neg(
    r1: &[u8],
    r2: &[u8],
    r2_rc: &[u8],
    shift: isize,
    max_mm_rate: f64,
    diagnostic_len: usize,
    adapter_library: &OverlapAdapterLibrary,
    mate_prefix_lens: [usize; 2],
    evidence: OverlapEvidence,
) -> ProbeOutcome {
    let r1_len = r1.len();
    let r2_len = r2_rc.len();
    let abs_shift = shift.unsigned_abs();
    let overlap_len = (r2_len - abs_shift).min(r1_len);
    let probe_len = overlap_len.min(diagnostic_len);
    let relax = evidence.is_on()
        && if shift < 0 { !adapter_library.is_empty() } else { mate_prefix_lens != [0, 0] };
    let r2_probe = &r2_rc[abs_shift..abs_shift + probe_len];
    let Some((mismatches, relaxed)) =
        probe_mismatches(&r1[..probe_len], r2_probe, max_mm_rate, relax)
    else {
        return ProbeOutcome::ProbeFail;
    };
    let insert = r2_len - abs_shift;
    let prefixes = PrefixMatch::new(r1, r2_rc, insert, mate_prefix_lens);
    if shift == 0 && !prefixes.within_budget() {
        return ProbeOutcome::EvidenceFail;
    }
    let mut accepted = AcceptedOverlap {
        insert,
        probe_mismatches: mismatches,
        probe_len,
        tail_mismatches: 0,
        tail_compared: 0,
        chance: 1.0,
    };
    if !adapter_library.is_empty() {
        let r1_post = if insert < r1_len { &r1[insert..] } else { &[] as &[u8] };
        let r2_post = if insert < r2.len() { &r2[insert..] } else { &[] as &[u8] };
        let r1_best = post_cut_best_match(r1_post, &adapter_library.r1_prefixes);
        let r2_best = post_cut_best_match(r2_post, &adapter_library.r2_prefixes);
        // A mate's 3' end is often too degraded to read its adapter, so either mate's
        // tail may confirm the overlap alone, scored as if it were the only tail compared.
        let one_tail = || {
            let chance1 = r1_best.map_or(1.0, |(mm, n)| adapter_library.chance(n, 0, mm));
            let chance2 = r2_best.map_or(1.0, |(mm, n)| adapter_library.chance(0, n, mm));
            if chance1.min(chance2) > evidence.max_chance {
                None
            } else if chance1 <= chance2 {
                Some((r1_best.unwrap_or_default(), (0, 0)))
            } else {
                Some(((0, 0), r2_best.unwrap_or_default()))
            }
        };
        let prefix_chance = if prefixes.compared > 0
            && could_be_adapter(r1_post, r1_best)
            && could_be_adapter(r2_post, r2_best)
        {
            prefixes.chance()
        } else {
            1.0
        };
        let with_prefixes = |(mm1, n1): (usize, usize), (mm2, n2): (usize, usize)| {
            adapter_library.chance(n1, n2, mm1 + mm2) * prefix_chance
        };
        let tails = match (r1_best, r2_best) {
            (b1, b2)
                if prefix_chance < 1.0
                    && with_prefixes(b1.unwrap_or_default(), b2.unwrap_or_default())
                        <= evidence.max_chance =>
            {
                Some((b1.unwrap_or_default(), b2.unwrap_or_default()))
            }
            (Some(b1), Some(b2)) if !relaxed && evidence.tails_confirm(adapter_library, b1, b2) => {
                Some((b1, b2))
            }
            (Some(_), Some(_)) => one_tail(),
            _ if relaxed => one_tail(),
            // A tail on only one mate. When the other ends exactly at the insert, as reads
            // already adapter-trimmed upstream do, that is evidence enough; a read of fixed
            // length rarely ends there by chance.
            (b1, b2) => {
                let (b1, b2) = (b1.unwrap_or_default(), b2.unwrap_or_default());
                let mate_ends_at_insert = r1_len == insert || r2.len() == insert;
                (mate_ends_at_insert || evidence.tails_confirm(adapter_library, b1, b2))
                    .then_some((b1, b2))
            }
        };
        let Some(((mm1, n1), (mm2, n2))) = tails else {
            return ProbeOutcome::EvidenceFail;
        };
        accepted.tail_mismatches = mm1 + mm2;
        accepted.tail_compared = n1 + n2;
        accepted.chance = with_prefixes((mm1, n1), (mm2, n2));
    } else if relaxed && prefixes.chance() > evidence.max_chance {
        return ProbeOutcome::EvidenceFail;
    }
    ProbeOutcome::Accept(accepted)
}

/// Tests a candidate positive shift. Caller invariant: `shift > 0`.
/// Probe geometry: `R1[shift..shift+p]` vs `r2_rc[0..p]`. With `I > r2.len()`, R2 reads
/// no adapter, and R1 does only when it's the longer read and reads past the insert's
/// end; those bases must then confirm the overlap on their own, as a tail on one mate does
/// in `try_shift_neg`. The bases the mates' read-structure prefixes would trim must
/// match those prefixes, and a relaxed probe is accepted only when they, with any tail,
/// are improbable for unrelated sequence.
#[inline]
#[allow(clippy::too_many_arguments)]
fn try_shift_pos(
    r1: &[u8],
    r2_rc: &[u8],
    shift: isize,
    max_mm_rate: f64,
    diagnostic_len: usize,
    adapter_library: &OverlapAdapterLibrary,
    mate_prefix_lens: [usize; 2],
    evidence: OverlapEvidence,
) -> ProbeOutcome {
    let r1_len = r1.len();
    let r2_len = r2_rc.len();
    let abs_shift = shift as usize;
    let overlap_len = (r1_len - abs_shift).min(r2_len);
    let probe_len = overlap_len.min(diagnostic_len);
    let relax = evidence.is_on() && mate_prefix_lens != [0, 0];
    let r1_probe = &r1[abs_shift..abs_shift + probe_len];
    let Some((mismatches, relaxed)) =
        probe_mismatches(r1_probe, &r2_rc[..probe_len], max_mm_rate, relax)
    else {
        return ProbeOutcome::ProbeFail;
    };
    let insert = r2_len + abs_shift;
    let prefixes = PrefixMatch::new(r1, r2_rc, insert, mate_prefix_lens);
    if !prefixes.within_budget() {
        return ProbeOutcome::EvidenceFail;
    }
    let mut accepted = AcceptedOverlap {
        insert,
        probe_mismatches: mismatches,
        probe_len,
        tail_mismatches: 0,
        tail_compared: 0,
        chance: 1.0,
    };
    if insert < r1_len && !adapter_library.is_empty() {
        let best = post_cut_best_match(&r1[insert..], &adapter_library.r1_prefixes);
        let tail = best.unwrap_or_default();
        accepted.chance = adapter_library.chance(tail.1, 0, tail.0);
        if could_be_adapter(&r1[insert..], best) {
            accepted.chance *= prefixes.chance();
        }
        let confirmed = accepted.chance <= evidence.max_chance
            || !relaxed && evidence.tails_confirm(adapter_library, tail, (0, 0));
        if !confirmed {
            return ProbeOutcome::EvidenceFail;
        }
        (accepted.tail_mismatches, accepted.tail_compared) = tail;
    } else if relaxed && prefixes.chance() > evidence.max_chance {
        return ProbeOutcome::EvidenceFail;
    }
    ProbeOutcome::Accept(accepted)
}

/// Walks a pair's signed shifts. The negative shifts go first, through
/// [`walk_overlap_neg`]: outward from `center`, i.e. `center`, `center−1`, `center+1`,
/// `center−2`, … within the pair's valid range, which degenerates to monotone when
/// `center` lies outside it. Positive shifts at which a read
/// still reads past the insert's end, into adapter or its mate's read-structure prefix
/// (see [`detect_pe_overlap`]), change the trim, so they're probed next, in ascending
/// order, whatever `center` is. These decide [`WalkResult::inferred_insert`], and
/// `stats_on` never changes it. With `stats_on`, when they find nothing,
/// [`walk_overlap_pos`] walks the remaining positive shifts from `center`, and the first
/// it accepts is [`WalkResult::histogram_insert`] alone.
///
/// Termination at each shift: `Accept` ends the walk; `EvidenceFail` and `ProbeFail`
/// continue, since with an arbitrary center an evidence failure at one
/// shift says nothing about the shifts not yet tested.
///
/// With `trust_max_chance` set, the first accepted overlap is returned only if it's
/// `AcceptedOverlap::trustworthy`; otherwise [`best_overlap`] evaluates every shift
/// in the same range, and the positive shifts past it as well when the best so far would
/// cut template on untrustworthy tails, and its winner is returned instead. Tandem
/// repeats can pass at several shifts, and the first one reached depends on `center`,
/// so without this a repeat-shifted overlap near the center would beat the true one, and
/// in a repeat longer than the reads, a shift a period short would cut 1-2 template
/// bases from both mates. The result still depends on `center` when two different
/// shifts are both trustworthy, which takes a perfect probe or tails that look like
/// adapter at both, or, for the histogram, when a tandem repeat longer than
/// the reads probes perfectly at several positive shifts, since a tail-less perfect probe
/// counts as trustworthy. `None` keeps the first accept.
#[allow(clippy::too_many_arguments)]
fn walk_overlap(
    r1: &[u8],
    r2: &[u8],
    r2_rc: &[u8],
    min_overlap: usize,
    max_mm_rate: f64,
    diagnostic_len: usize,
    adapter_library: &OverlapAdapterLibrary,
    center: isize,
    stats_on: bool,
    mate_prefix_lens: [usize; 2],
    evidence: OverlapEvidence,
    trust_max_chance: Option<f64>,
    screens: &mut ShiftScreens,
) -> WalkResult {
    let r2_len = r2_rc.len();
    let lo = -((r2_len - min_overlap) as isize);
    let max_hi = (r1.len() - min_overlap) as isize;
    // One past the largest shift at which a read of `read_len` still reads past the
    // insert's end, into adapter or its mate's prefix: that holds while
    // `I = r2_len + shift < read_len + mate_prefix`.
    let reach =
        |read_len: usize, mate_prefix: usize| (read_len + mate_prefix).saturating_sub(r2_len);
    let band_hi = (reach(r1.len(), mate_prefix_lens[1])
        .max(reach(r2_len, mate_prefix_lens[0]))
        .saturating_sub(1) as isize)
        .min(max_hi);
    let settle = |first: Option<AcceptedOverlap>, screens: &mut ShiftScreens| {
        first.map(|first| match trust_max_chance {
            Some(max_chance) if !first.trustworthy(max_chance) => {
                best_overlap(
                    r1,
                    r2,
                    r2_rc,
                    lo,
                    band_hi,
                    max_hi,
                    max_mm_rate,
                    diagnostic_len,
                    adapter_library,
                    mate_prefix_lens,
                    evidence,
                    max_chance,
                    screens,
                )
                .unwrap_or(first)
                .insert
            }
            _ => first.insert,
        })
    };

    let first =
        walk_overlap_neg(
            r1,
            r2,
            r2_rc,
            lo,
            center,
            max_mm_rate,
            diagnostic_len,
            adapter_library,
            mate_prefix_lens,
            evidence,
            &mut screens.neg,
        )
        .or_else(|| {
            if band_hi < 1 {
                return None;
            }
            let ready = screens.pos.ensure(r2_rc, r1, max_hi as usize, max_mm_rate, diagnostic_len);
            screens.pos.ascending(ready, 1, band_hi as usize).find_map(|shift| match try_shift_pos(
                r1,
                r2_rc,
                shift as isize,
                max_mm_rate,
                diagnostic_len,
                adapter_library,
                mate_prefix_lens,
                evidence,
            ) {
                ProbeOutcome::Accept(accepted) => Some(accepted),
                _ => None,
            })
        });
    let inferred_insert = settle(first, screens);
    let histogram_insert = match inferred_insert {
        None if stats_on => walk_overlap_pos(
            r1,
            r2_rc,
            band_hi + 1,
            max_hi,
            center,
            max_mm_rate,
            diagnostic_len,
            adapter_library,
            mate_prefix_lens,
            evidence,
            &mut screens.pos,
        )
        .map(|accepted| accepted.insert),
        found => found,
    };
    WalkResult { inferred_insert, histogram_insert }
}

/// Evaluates every shift in `lo..=band_hi` and returns the best acceptable overlap by
/// [`AcceptedOverlap::better_than`] (with trust judged against `max_chance`), or `None`
/// if none is acceptable; when that best is untrustworthy and has tails to cut, the
/// shifts up to `max_hi` too. Shifts that fail their `ShiftScreen` can't be
/// acceptable, so only its survivors are probed. Used when the first overlap the walk
/// finds isn't trustworthy on its own, so the result doesn't depend on where the walk
/// happened to start.
#[allow(clippy::too_many_arguments)]
fn best_overlap(
    r1: &[u8],
    r2: &[u8],
    r2_rc: &[u8],
    lo: isize,
    band_hi: isize,
    max_hi: isize,
    max_mm_rate: f64,
    diagnostic_len: usize,
    adapter_library: &OverlapAdapterLibrary,
    mate_prefix_lens: [usize; 2],
    evidence: OverlapEvidence,
    max_chance: f64,
    screens: &mut ShiftScreens,
) -> Option<AcceptedOverlap> {
    let mut best: Option<AcceptedOverlap> = None;
    let consider = |best: &mut Option<AcceptedOverlap>, outcome: ProbeOutcome| {
        if let ProbeOutcome::Accept(candidate) = outcome
            && best.is_none_or(|b| candidate.better_than(&b, max_chance))
        {
            *best = Some(candidate);
        }
    };
    let neg = |shift| {
        try_shift_neg(
            r1,
            r2,
            r2_rc,
            shift,
            max_mm_rate,
            diagnostic_len,
            adapter_library,
            mate_prefix_lens,
            evidence,
        )
    };
    let max_abs = lo.unsigned_abs();
    let screen = &mut screens.neg;
    if screen.ensure(r1, r2_rc, max_abs, max_mm_rate, diagnostic_len) {
        // Survivors in ascending shift (descending |shift|) order, like the loop below.
        let mut abs = screen.prev_at_or_below(max_abs);
        while let Some(a) = abs {
            consider(&mut best, neg(-(a as isize)));
            abs = a.checked_sub(1).and_then(|below| screen.prev_at_or_below(below));
        }
    } else {
        for shift in lo..=0 {
            consider(&mut best, neg(shift));
        }
    }
    let pos = |shift: usize| {
        try_shift_pos(
            r1,
            r2_rc,
            shift as isize,
            max_mm_rate,
            diagnostic_len,
            adapter_library,
            mate_prefix_lens,
            evidence,
        )
    };
    let (band_hi, max_hi) = (band_hi as usize, max_hi as usize);
    let screen = &mut screens.pos;
    if band_hi >= 1 {
        let ready = screen.ensure(r2_rc, r1, max_hi, max_mm_rate, diagnostic_len);
        for shift in screen.ascending(ready, 1, band_hi) {
            consider(&mut best, pos(shift));
        }
    }
    // Shifts past the band are weighed only against an untrustworthy overlap
    // that would cut template: in a tandem repeat longer than the reads, shifts a period
    // or more short of the true insert pass on 1-2 bp tails that look like adapter, and
    // the true alignment, past the read length, can outrank them.
    if band_hi < max_hi && best.is_some_and(|b| !b.trustworthy(max_chance) && b.tail_compared > 0) {
        let ready = screen.ensure(r2_rc, r1, max_hi, max_mm_rate, diagnostic_len);
        for shift in screen.ascending(ready, band_hi + 1, max_hi) {
            consider(&mut best, pos(shift));
        }
    }
    best
}

/// Negative-side-only walk over `lo..=0` (see `walk_overlap` for when). All visited
/// shifts satisfy `shift <= 0`, so every probe goes through `try_shift_neg`
/// directly with no sign branch in the inner loop. Beyond [`NEAR_WALK_SHIFTS`] of the
/// center it visits, in the same order, only the shifts that survive its
/// `ShiftScreen`.
#[inline]
#[allow(clippy::too_many_arguments)]
fn walk_overlap_neg(
    r1: &[u8],
    r2: &[u8],
    r2_rc: &[u8],
    lo: isize,
    center: isize,
    max_mm_rate: f64,
    diagnostic_len: usize,
    adapter_library: &OverlapAdapterLibrary,
    mate_prefix_lens: [usize; 2],
    evidence: OverlapEvidence,
    screen: &mut ShiftScreen,
) -> Option<AcceptedOverlap> {
    if lo > 0 {
        return None;
    }
    let c = center.clamp(lo, 0);

    macro_rules! visit_neg {
        ($shift:expr) => {{
            let s: isize = $shift;
            if let ProbeOutcome::Accept(accepted) = try_shift_neg(
                r1,
                r2,
                r2_rc,
                s,
                max_mm_rate,
                diagnostic_len,
                adapter_library,
                mate_prefix_lens,
                evidence,
            ) {
                return Some(accepted);
            }
        }};
    }

    visit_neg!(c);
    let mut k: isize = 1;
    loop {
        if k > NEAR_WALK_SHIFTS
            && screen.ensure(r1, r2_rc, lo.unsigned_abs(), max_mm_rate, diagnostic_len)
        {
            break;
        }
        let mut any = false;
        let down = c - k;
        if down >= lo {
            visit_neg!(down);
            any = true;
        }
        let up = c + k;
        if up <= 0 {
            visit_neg!(up);
            any = true;
        }
        if !any {
            return None;
        }
        k += 1;
    }

    // Continue the walk over the screen's survivors only, in the same order: nearest
    // to `c` first, `c - k` before `c + k`. As |shift| = -shift, `c - k` is the next
    // survivor at or above `|c| + k` and `c + k` the next at or below `|c| - k`.
    let abs_c = c.unsigned_abs();
    let k = k as usize;
    let mut down = screen.next_at_or_above(abs_c + k);
    let mut up = abs_c.checked_sub(k).and_then(|a| screen.prev_at_or_below(a));
    loop {
        let abs = match (down, up) {
            (Some(d), Some(u)) if d - abs_c <= abs_c - u => {
                down = screen.next_at_or_above(d + 1);
                d
            }
            (Some(d), None) => {
                down = screen.next_at_or_above(d + 1);
                d
            }
            (_, Some(u)) => {
                up = u.checked_sub(1).and_then(|a| screen.prev_at_or_below(a));
                u
            }
            (None, None) => return None,
        };
        visit_neg!(-(abs as isize));
    }
}

/// Walk over the positive shifts `lo..=hi` (`lo >= 1`, `hi` the largest positive shift
/// probed for the pair), outward from `center` clamped into that range, `c - k` before
/// `c + k`, returning the first that `try_shift_pos` accepts. Only shifts that survive
/// `screen` are probed. Used only for the `--insert-size-stats` histogram (see
/// `walk_overlap`).
#[allow(clippy::too_many_arguments)]
fn walk_overlap_pos(
    r1: &[u8],
    r2_rc: &[u8],
    lo: isize,
    hi: isize,
    center: isize,
    max_mm_rate: f64,
    diagnostic_len: usize,
    adapter_library: &OverlapAdapterLibrary,
    mate_prefix_lens: [usize; 2],
    evidence: OverlapEvidence,
    screen: &mut ShiftScreen,
) -> Option<AcceptedOverlap> {
    if lo > hi {
        return None;
    }
    let c = center.clamp(lo, hi) as usize;
    let (lo, hi) = (lo as usize, hi as usize);
    let ready = screen.ensure(r2_rc, r1, hi, max_mm_rate, diagnostic_len);
    let at_or_below = |from: usize| {
        let prev = if ready { screen.prev_at_or_below(from) } else { Some(from) };
        prev.filter(|&shift| shift >= lo)
    };
    let at_or_above = |from: usize| {
        let next = if ready { screen.next_at_or_above(from) } else { Some(from) };
        next.filter(|&shift| shift <= hi)
    };
    let mut down = at_or_below(c);
    let mut up = at_or_above(c + 1);
    loop {
        let shift = match (down, up) {
            (Some(d), Some(u)) if c - d <= u - c => {
                down = at_or_below(d - 1);
                d
            }
            (Some(d), None) => {
                down = at_or_below(d - 1);
                d
            }
            (_, Some(u)) => {
                up = at_or_above(u + 1);
                u
            }
            (None, None) => return None,
        };
        if let ProbeOutcome::Accept(accepted) = try_shift_pos(
            r1,
            r2_rc,
            shift as isize,
            max_mm_rate,
            diagnostic_len,
            adapter_library,
            mate_prefix_lens,
            evidence,
        ) {
            return Some(accepted);
        }
    }
}

/// How well the two copies of the mates' read-structure prefixes agree at an overlap: each
/// mate reads its own prefix at its start and its partner's, reverse complemented, just
/// before the insert's end. Prefixes are often random UMIs, so a tandem repeat that passes
/// the probe at a wrong shift almost never lines them up too.
#[derive(Debug, Clone, Copy)]
struct PrefixMatch {
    mismatches: usize,
    compared: usize,
}

impl PrefixMatch {
    /// Compares the prefixes, `mate_prefix_lens` long by mate, over the bases both copies
    /// give at `insert`.
    fn new(r1: &[u8], r2_rc: &[u8], insert: usize, mate_prefix_lens: [usize; 2]) -> Self {
        if mate_prefix_lens == [0, 0] {
            return Self { mismatches: 0, compared: 0 };
        }
        // Base `i` of the insert is `r1[i]` and `r2_rc[i + r2_rc.len() - insert]`.
        let from = insert.saturating_sub(r2_rc.len());
        let to = insert.min(r1.len());
        let r1_prefix_end = mate_prefix_lens[0].clamp(from, to);
        let r2_prefix_start = insert.saturating_sub(mate_prefix_lens[1]).clamp(r1_prefix_end, to);
        let mismatches = |from: usize, to: usize| {
            let r2_from = from + r2_rc.len() - insert;
            let r2_bases = &r2_rc[r2_from..r2_from + (to - from)];
            count_mismatches_ci_bounded(&r1[from..to], r2_bases, to - from)
        };
        Self {
            mismatches: mismatches(from, r1_prefix_end) + mismatches(r2_prefix_start, to),
            compared: (r1_prefix_end - from) + (to - r2_prefix_start),
        }
    }

    /// Whether at most a quarter of the bases mismatch, rounded half up: a lone base must
    /// match, and two or more allow at least one mismatch. The probe has already passed, so
    /// these bases need only rule out random sequence, which mismatches three bases in four,
    /// and they sit at the reads' error-prone 3' ends, often only one or two per read.
    fn within_budget(self) -> bool {
        self.mismatches <= (self.compared + 2) / 4
    }

    /// Probability that random bases would agree at least this well, each matching with
    /// probability 1/4; `1.0` when nothing was compared.
    fn chance(self) -> f64 {
        let n = self.compared;
        let mut exactly = 0.25f64.powi(n as i32);
        let mut at_most = exactly;
        for mismatches in 1..=self.mismatches {
            exactly *= 3.0 * (n + 1 - mismatches) as f64 / mismatches as f64;
            at_most += exactly;
        }
        at_most.min(1.0)
    }
}

/// Mismatches between the probe's two sides, and whether they're past `max_mm_rate`, or
/// `None` when the probe fails. With `relax`, a probe whose first 16 bases meet
/// `max_mm_rate`, which is the `ShiftScreen`'s test, may mismatch at up to
/// `RELAXED_PROBE_MISMATCH_RATE`.
#[inline]
fn probe_mismatches(a: &[u8], b: &[u8], max_mm_rate: f64, relax: bool) -> Option<(usize, bool)> {
    let max_mm = (a.len() as f64 * max_mm_rate).floor() as usize;
    let head = a.len().min(16);
    let mut mismatches = count_mismatches_ci_bounded(&a[..head], &b[..head], max_mm);
    if mismatches > max_mm {
        return None;
    }
    // Only now, as most shifts fail on their first 16 bases.
    let limit = if relax {
        ((a.len() as f64 * RELAXED_PROBE_MISMATCH_RATE).floor() as usize).max(max_mm)
    } else {
        max_mm
    };
    mismatches += count_mismatches_ci_bounded(&a[head..], &b[head..], limit - mismatches);
    (mismatches <= limit).then_some((mismatches, mismatches > max_mm))
}

/// Whether a mate's bases past the cut, scored as `(mismatches, compared)`, could be
/// adapter: at most a quarter of them mismatch, or there are none.
fn could_be_adapter(post_cut: &[u8], best: Option<(usize, usize)>) -> bool {
    post_cut.is_empty() || best.is_some_and(|(mismatches, n)| mismatches * 4 <= n)
}

/// Returns the best `(mismatch_count, n)` pair across all prefixes in `library` for
/// the first `min(ADAPTER_EVIDENCE_PROBE_LEN, len(post_cut), len(prefix))` bytes of
/// `post_cut`. Returns `None` when no prefix is checkable (empty `post_cut`, empty
/// library, or every prefix is empty). The caller scores R1 and R2's best results with
/// [`OverlapAdapterLibrary::chance`].
fn post_cut_best_match(post_cut: &[u8], library: &[Vec<u8>]) -> Option<(usize, usize)> {
    if post_cut.is_empty() {
        return None;
    }
    let mut best: Option<(usize, usize)> = None;
    for prefix in library {
        let n = post_cut.len().min(prefix.len()).min(ADAPTER_EVIDENCE_PROBE_LEN);
        if n == 0 {
            continue;
        }
        // Upper-bound the compare by the current best; if this prefix can't beat it,
        // `count_mismatches_ci_bounded` returns early and we skip the update.
        let limit = best.map(|(m, _)| m).unwrap_or(n);
        let mm = count_mismatches_ci_bounded(&post_cut[..n], &prefix[..n], limit);
        match best {
            Some((m, _)) if mm >= m => {}
            _ => best = Some((mm, n)),
        }
    }
    best
}

/// Distribution of the best (fewest) mismatch count when a random `n`-base sequence is
/// compared against `k` prefixes: element `j` is the probability the best is exactly
/// `j`. Each base matches with probability 1/4, independently across prefixes (real
/// prefixes share a few bases, which this ignores; a measured check on genomic
/// sequence agreed within ~1.5×). Nothing compared (`n == 0` or `k == 0`) is certainly
/// 0 mismatches.
fn best_mismatch_pmf(n: usize, k: usize) -> Vec<f64> {
    if n == 0 || k == 0 {
        return vec![1.0];
    }
    // cdf[j] = P(one prefix has <= j mismatches), mismatches ~ Binomial(n, 3/4).
    let mut cdf = Vec::with_capacity(n + 1);
    let mut acc = 0.0;
    let mut choose = 1.0; // C(n, j), updated incrementally
    for j in 0..=n {
        if j > 0 {
            choose = choose * (n - j + 1) as f64 / j as f64;
        }
        acc += choose * 0.75f64.powi(j as i32) * 0.25f64.powi((n - j) as i32);
        cdf.push(acc.min(1.0));
    }
    // P(best >= j) = P(every prefix has >= j mismatches).
    let at_least = |j: usize| if j == 0 { 1.0 } else { (1.0 - cdf[j - 1]).powi(k as i32) };
    (0..=n).map(|j| at_least(j) - if j < n { at_least(j + 1) } else { 0.0 }).collect()
}

/// Compiles the effective adapter set for R1 (and R2 if paired) from the CLI arguments.
/// The caller is responsible for ensuring validation has already succeeded.
pub fn build_adapter_set(
    adapter_sequence: &[String],
    adapter_fasta: &Option<PathBuf>,
    kits: &[String],
    num_mates: usize,
) -> Result<AdapterSet> {
    let mut r1: Vec<Vec<u8>> = Vec::new();
    let mut r2: Vec<Vec<u8>> = Vec::new();

    // Explicit per-mate sequences.
    if let Some(s) = adapter_sequence.first() {
        r1.push(s.as_bytes().to_ascii_uppercase());
    }
    if let Some(s) = adapter_sequence.get(1) {
        r2.push(s.as_bytes().to_ascii_uppercase());
    }

    // Kit presets contribute to both mates.
    for kit_name in kits {
        let kits = expand_kit_name(kit_name).ok_or_else(|| anyhow!("Unknown kit {kit_name:?}"))?;
        for kit in kits {
            push_kit_adapters(kit, &mut r1, &mut r2);
        }
    }

    // FASTA adapters are applied to both mates.
    if let Some(path) = adapter_fasta {
        let seqs = load_adapter_fasta(path)?;
        for seq in seqs {
            let upper = seq.to_ascii_uppercase();
            r1.push(upper.clone());
            if num_mates >= 2 {
                r2.push(upper);
            }
        }
    }

    dedupe_sort_by_len(&mut r1);
    dedupe_sort_by_len(&mut r2);

    // Classify ACGT-vs-IUPAC once at build time so the per-read scan just reads a bool.
    Ok(AdapterSet {
        r1: r1.into_iter().map(Adapter::new).collect(),
        r2: r2.into_iter().map(Adapter::new).collect(),
    })
}

/// Loads adapter sequences from a FASTA file, discarding record names. Sequences
/// must be IUPAC-compatible. Thin wrapper around [`load_adapter_fasta_with_names`]
/// for callers (like `chelae trim`) that don't care about the names.
fn load_adapter_fasta(path: &Path) -> Result<Vec<Vec<u8>>> {
    Ok(load_adapter_fasta_with_names(path)?.into_iter().map(|(_, s)| s).collect())
}

/// Opens a FASTA file, decompressing it if its name ends in `.gz` or `.bgz`.
fn open_fasta(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let file = BufReader::with_capacity(FASTA_BUFFER_SIZE, File::open(path)?);
    let gzipped = path.extension().is_some_and(|ext| ext == "gz" || ext == "bgz");
    Ok(if gzipped {
        Box::new(BufReader::with_capacity(FASTA_BUFFER_SIZE, MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    })
}

/// Loads adapter sequences from a FASTA file, returning `(name, sequence)` pairs.
/// Sequences must be IUPAC-compatible. Records without a `>` header receive a
/// synthetic name `record_<N>` (1-based) so every entry has *something* a caller
/// can use as a FASTA-id. Used by `chelae detect` so user-curated FASTA names
/// survive into the report and discovered-adapter FASTA output.
///
/// A header line with no body (e.g. `>foo\n>bar\nACGT\n`) is preserved as an
/// empty-sequence record and rejected by the trailing `validate_adapter_bases`
/// pass — silently overwriting the header would drop the user's declared entry.
pub fn load_adapter_fasta_with_names(path: &Path) -> Result<Vec<(String, Vec<u8>)>> {
    let reader =
        open_fasta(path).map_err(|e| anyhow!("Failed to open adapter FASTA {path:?}: {e}"))?;
    let mut out: Vec<(String, Vec<u8>)> = Vec::new();
    let mut current_name: Option<String> = None;
    let mut current_seq: Vec<u8> = Vec::new();
    let mut in_record = false;
    let mut synthetic_counter: usize = 0;

    let mut push = |name: Option<String>, seq: Vec<u8>, counter: &mut usize| {
        let n = name.unwrap_or_else(|| {
            *counter += 1;
            format!("record_{counter}")
        });
        out.push((n, seq));
    };

    for line in reader.lines() {
        let line = line.map_err(|e| anyhow!("Read error in {path:?}: {e}"))?;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some(header) = trimmed.strip_prefix('>') {
            if in_record {
                push(current_name.take(), std::mem::take(&mut current_seq), &mut synthetic_counter);
            }
            // FASTA convention: name is everything up to the first whitespace.
            let name = header.split_whitespace().next().unwrap_or("").to_string();
            current_name = if name.is_empty() { None } else { Some(name) };
            in_record = true;
        } else {
            for &b in trimmed.as_bytes() {
                if !b.is_ascii_whitespace() {
                    current_seq.push(b);
                    // A body line before any `>` header still counts as a
                    // record; it will get a synthetic name at push time.
                    in_record = true;
                }
            }
        }
    }
    if in_record {
        push(current_name, current_seq, &mut synthetic_counter);
    }
    for (i, (name, seq)) in out.iter().enumerate() {
        if seq.is_empty() {
            return Err(anyhow!(
                "Adapter FASTA {path:?} record {} ({name:?}): empty sequence — header without a body",
                i + 1,
            ));
        }
        validate_adapter_bases(seq).map_err(|m| {
            anyhow!(
                "Adapter FASTA {path:?} record {}: {m} (sequence {})",
                i + 1,
                String::from_utf8_lossy(seq)
            )
        })?;
    }
    Ok(out)
}

/// Appends a kit's R1 (and optional R2) adapter sequences to the mate-split adapter
/// accumulators used by [`build_adapter_set`]. See the note about R2 semantics inline.
fn push_kit_adapters(kit: &KitAdapter, r1: &mut Vec<Vec<u8>>, r2: &mut Vec<Vec<u8>>) {
    r1.push(kit.seq_r1.to_vec());
    // Kits that don't specify an R2 adapter (e.g. small-RNA, a single-end preset) leave
    // R2 untouched. Using the R1 adapter on R2 is wrong for small-RNA PE (which carries
    // a different adapter on R2) and it's better to require users to supply that
    // explicitly than to silently guess.
    if let Some(s2) = kit.seq_r2 {
        r2.push(s2.to_vec());
    }
}

/// In-place: deduplicate a list of adapter sequences and reorder longest-first. Used on
/// the per-mate adapter lists before they are installed on [`AdapterSet`] so scans prefer
/// the longest (most specific) match.
fn dedupe_sort_by_len(v: &mut Vec<Vec<u8>>) {
    v.sort();
    v.dedup();
    // Longer adapters first so the 3'-anchored scan prefers specific matches.
    v.sort_by_key(|x| std::cmp::Reverse(x.len()));
}

/// Scalar reverse-complement that preserves IUPAC ambiguity codes and case. The
/// production PE-overlap hot path uses `reverse_complement_acgt_into` instead —
/// this general-purpose variant is kept for future callers (e.g. FASTA adapter
/// preprocessing) and as a behavioral reference in tests.
#[cfg(test)]
fn reverse_complement_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    for &b in seq.iter().rev() {
        out.push(match b {
            b'A' => b'T',
            b'T' | b'U' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'a' => b't',
            b't' | b'u' => b'a',
            b'c' => b'g',
            b'g' => b'c',
            b'R' => b'Y',
            b'Y' => b'R',
            b'r' => b'y',
            b'y' => b'r',
            b'S' => b'S',
            b'W' => b'W',
            b's' => b's',
            b'w' => b'w',
            b'K' => b'M',
            b'M' => b'K',
            b'k' => b'm',
            b'm' => b'k',
            b'B' => b'V',
            b'V' => b'B',
            b'b' => b'v',
            b'v' => b'b',
            b'D' => b'H',
            b'H' => b'D',
            b'd' => b'h',
            b'h' => b'd',
            b'N' | b'n' => b,
            other => other,
        });
    }
}

/// Reverse-complement a byte sequence, returning a fresh Vec. Used only in tests;
/// production callers go through [`reverse_complement_into`] with a reusable buffer.
#[cfg(test)]
fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    reverse_complement_into(seq, &mut out);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;

    #[test]
    fn an_adapter_fasta_may_be_gzipped() {
        let dir = tempfile::tempdir().unwrap();
        let gzip = |text: &str| {
            let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
            encoder.write_all(text.as_bytes()).unwrap();
            encoder.finish().unwrap()
        };
        let members = [gzip(">a one\nACGT\nAC\n"), gzip(">b\nTTNN\n")].concat();
        let expected = [("a".to_string(), b"ACGTAC".to_vec()), ("b".to_string(), b"TTNN".to_vec())];
        for (name, bytes) in [
            ("a.fa", b">a one\nACGT\nAC\n>b\nTTNN\n".to_vec()),
            ("a.fa.gz", members.clone()),
            ("a.fa.bgz", members),
        ] {
            let path = dir.path().join(name);
            std::fs::write(&path, bytes).unwrap();
            assert_eq!(load_adapter_fasta_with_names(&path).unwrap(), expected, "{name}");
        }
        let missing = load_adapter_fasta_with_names(&dir.path().join("none.fa")).unwrap_err();
        assert!(missing.to_string().contains("No such file"), "{missing}");
    }

    /// A search with `chelae trim`'s defaults and the adapters of `kits`.
    fn search(kits: &[&str], use_pe_overlap: bool) -> InsertSearch {
        let kits: Vec<String> = kits.iter().map(|kit| kit.to_string()).collect();
        InsertSearch {
            adapters: build_adapter_set(&[], &None, &kits, 2).unwrap(),
            use_pe_overlap,
            overlap_min_length: 30,
            overlap_max_mismatch_rate: 0.1,
            overlap_diagnostic_length: 64,
            overlap_evidence: DEFAULT_EVIDENCE,
            insert_size_stats: false,
            adapter_min_length: 6,
            adapter_mismatch_rate: 0.125,
        }
    }

    /// The first 100 bases each mate reads from `molecule` and past it into TruSeq adapter.
    fn truseq_pair(molecule: &[u8]) -> [Vec<u8>; 2] {
        let truseq = &crate::adapter_db::TRUSEQ;
        let read = |molecule: &[u8], adapter: &[u8]| {
            let mut read = [molecule, adapter].concat();
            read.resize(100, b'G');
            read
        };
        [read(molecule, truseq.seq_r1), read(&rc_bytes(molecule), truseq.seq_r2.unwrap())]
    }

    /// The insert ends `search` finds in a pair with its starting settings.
    fn ends_of(
        search: &InsertSearch,
        mates: &[Vec<u8>; 2],
        prefixes: [usize; 2],
    ) -> [Option<usize>; 2] {
        let mates = mates.each_ref().map(Vec::as_slice);
        let settings = search.starting_settings(None);
        let mut scratch = OverlapScratch::default();
        search.find(&mates, [(0, 0); 2], prefixes, &settings, None, &mut scratch).ends
    }

    #[test]
    fn search_finds_an_insert_end_from_the_overlap_without_a_kit() {
        let mates = truseq_pair(&make_template(70, 5));
        assert_eq!(ends_of(&search(&[], true), &mates, [0, 0]), [Some(70); 2]);
    }

    #[test]
    fn search_finds_an_insert_too_short_to_overlap_only_with_its_kit() {
        let mates = truseq_pair(&make_template(20, 5));
        assert_eq!(ends_of(&search(&[], true), &mates, [0, 0]), [None; 2]);
        assert_eq!(ends_of(&search(&["truseq"], true), &mates, [0, 0]), [Some(20); 2]);
    }

    #[test]
    fn search_finds_an_insert_end_past_the_reads_within_the_mate_prefixes() {
        let molecule = make_template(105, 5);
        let mates = truseq_pair(&molecule).map(|read| read[..100].to_vec());
        assert_eq!(ends_of(&search(&[], true), &mates, [8, 8]), [Some(105); 2]);
        assert_eq!(ends_of(&search(&[], true), &mates, [0, 0]), [None; 2]);
    }

    #[test]
    #[ignore = "known limit: searching every pair without an overlap for adapter costs too much time"]
    fn search_finds_an_adapter_past_the_minimum_overlap_when_the_mate_is_unreadable() {
        let [r1, r2] = truseq_pair(&make_template(60, 5));
        for mate in [vec![b'N'; 100], r2[..20].to_vec(), make_template(100, 9)] {
            let ends = ends_of(&search(&["truseq"], true), &[r1.clone(), mate], [0, 0]);
            assert_eq!(ends[0], Some(60));
        }
    }

    #[test]
    #[ignore = "known limit: a repeat longer than the reads can lose bases that resemble a mate's UMI"]
    fn search_leaves_a_repeat_longer_than_the_reads_uncut_between_umis() {
        let repeat = b"CA".repeat(60);
        let molecule = [&b"GACTAGCA"[..], &repeat, &reverse_complement(b"GAACAAGG")].concat();
        let mates = truseq_pair(&molecule).map(|read| read[..100].to_vec());
        let ends = ends_of(&search(&["truseq"], true), &mates, [8, 8]);
        assert!(ends.iter().all(|end| end.is_none_or(|end| end >= 108)), "{ends:?}");
    }

    #[test]
    #[ignore = "known trade-off: with unused kits left out, a few repeats are cut whole units short"]
    fn search_finds_the_insert_end_of_a_repeat_after_learning_the_kit() {
        let search = search(&["truseq"], true);
        let repeat: Vec<u8> = b"AACG".iter().copied().cycle().take(86).collect();
        let mates = truseq_pair(&repeat);
        assert_eq!(ends_of(&search, &mates, [0, 0]), [Some(86); 2]);
        let mut settings = search.starting_settings(None);
        let tally = LearningTally {
            inserts: InsertTally::default(),
            kit_votes: kit_votes(&[("truseq", KIT_PRUNE_MIN_VOTES)]),
        };
        search.learn(&mut settings, &tally, KIT_PRUNE_MIN_VOTES);
        let mates = mates.each_ref().map(Vec::as_slice);
        let mut scratch = OverlapScratch::default();
        let found = search.find(&mates, [(0, 0); 2], [0, 0], &settings, None, &mut scratch);
        assert_eq!(found.ends, [Some(86); 2]);
    }

    #[test]
    fn learning_sets_the_walk_start_and_leaves_out_unused_kits() {
        let search = search(&[], true);
        let mut settings = search.starting_settings(None);
        let mut tally = LearningTally::default();
        let mut scratch = OverlapScratch::default();
        for seed in 0..KIT_PRUNE_MIN_VOTES {
            let mates = truseq_pair(&make_template(70, seed + 1));
            let mates = mates.each_ref().map(Vec::as_slice);
            search.find(&mates, [(0, 0); 2], [0, 0], &settings, Some(&mut tally), &mut scratch);
        }
        assert!(settings.learning);
        assert_eq!(settings.evidence_libraries[1].r1_prefixes.len(), ALL_KITS.len());
        search.learn(&mut settings, &tally, KIT_PRUNE_MIN_VOTES);
        assert!(!settings.learning);
        assert_eq!(settings.walk_start, WalkStart::Insert(70));
        assert_eq!(settings.evidence_libraries[1].r1_prefixes, [TRUSEQ_R1[..16].to_vec()]);
    }

    /// Test wrapper that supplies an ephemeral `OverlapScratch`. Uses `usize::MAX` for the
    /// diagnostic-length knob and an empty adapter library so legacy tests continue to
    /// probe the full overlap without invoking the evidence check — matching the
    /// pre-diagnostic-probe semantics these tests were written for.
    fn detect_overlap(r1: &[u8], r2: &[u8], min_overlap: usize, max_mm_rate: f64) -> Option<usize> {
        let mut scratch = OverlapScratch::default();
        let empty_library = OverlapAdapterLibrary::default();
        // isize::MIN clamps to the most-negative valid shift each pair, mirroring
        // the bootstrap walk; stats_off keeps the visit space at I ≤ R, which is
        // what these tests were written for.
        detect_pe_overlap(
            r1,
            r2,
            min_overlap,
            max_mm_rate,
            usize::MAX,
            &empty_library,
            isize::MIN,
            false,
            [0, 0],
            OverlapEvidence::OFF,
            None,
            &mut scratch,
        )
        .inferred_insert
    }

    /// Builds a synthetic R1 + R2 + revcomp(R2) trio from a molecule sequence at a
    /// chosen insert size and read lengths, with separate adapter sequences appended
    /// to whichever side reads past the template. Used by the `try_shift` /
    /// `walk_overlap` unit tests below.
    ///
    /// Layout:
    /// * R1 = molecule[0..min(I, r1_len)] + adapter_r1[0..r1_len - I]  (when I < r1_len)
    /// * R2 = revcomp(molecule)[0..min(I, r2_len)] + adapter_r2[0..r2_len - I]
    ///   (where revcomp(molecule) is the bottom strand read 5'→3')
    /// * revcomp(R2) is computed by the test the same way the production code would.
    fn synth_pair(
        molecule: &[u8],
        adapter_r1: &[u8],
        adapter_r2: &[u8],
        r1_len: usize,
        r2_len: usize,
    ) -> (Vec<u8>, Vec<u8>) {
        let i = molecule.len();
        let mut r1 = Vec::with_capacity(r1_len);
        if i >= r1_len {
            r1.extend_from_slice(&molecule[..r1_len]);
        } else {
            r1.extend_from_slice(molecule);
            r1.extend_from_slice(&adapter_r1[..r1_len - i]);
        }
        // Bottom strand = revcomp of the top strand. R2 reads the bottom strand 5'→3',
        // i.e. reverse-complement of the top strand starting at the bottom 5' end.
        let bottom = rc_bytes(molecule);
        let mut r2 = Vec::with_capacity(r2_len);
        if i >= r2_len {
            r2.extend_from_slice(&bottom[..r2_len]);
        } else {
            r2.extend_from_slice(&bottom);
            r2.extend_from_slice(&adapter_r2[..r2_len - i]);
        }
        (r1, r2)
    }

    /// Generates a deterministic pseudo-random ACGT template of the given length via
    /// a simple LCG. The output is aperiodic for our purposes — `try_shift` tests need
    /// a template where probes at the *wrong* shift won't randomly match (which a
    /// periodic sequence like `ACGTACGT...` would routinely produce).
    fn make_template(len: usize, seed: u64) -> Vec<u8> {
        const BASES: &[u8; 4] = b"ACGT";
        let mut out = Vec::with_capacity(len);
        let mut x = seed.wrapping_add(1);
        for _ in 0..len {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            out.push(BASES[((x >> 33) & 3) as usize]);
        }
        out
    }

    /// Local revcomp used by the test pair builder. The production code's
    /// `reverse_complement_acgt_into` operates on a scratch buffer; this is a
    /// straightforward owned-Vec equivalent for test setup.
    fn rc_bytes(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                b'N' => b'N',
                other => other,
            })
            .collect()
    }

    /// Wrapper around `walk_overlap` that constructs the scratch and runs the walk
    /// with `stats_on` selectable. Returns the inferred insert size.
    fn walk_overlap_test(
        r1: &[u8],
        r2: &[u8],
        center: isize,
        stats_on: bool,
        adapter_library: &OverlapAdapterLibrary,
    ) -> Option<usize> {
        let mut scratch = OverlapScratch::default();
        detect_pe_overlap(
            r1,
            r2,
            11,
            0.05,
            usize::MAX,
            adapter_library,
            center,
            stats_on,
            [0, 0],
            DEFAULT_EVIDENCE,
            None,
            &mut scratch,
        )
        .inferred_insert
    }

    /// The insert `--insert-size-stats` records for a pair, from [`walk_overlap_test`]'s
    /// walk with `stats_on`.
    fn histogram_insert_test(
        r1: &[u8],
        r2: &[u8],
        center: isize,
        adapter_library: &OverlapAdapterLibrary,
    ) -> Option<usize> {
        let mut scratch = OverlapScratch::default();
        detect_pe_overlap(
            r1,
            r2,
            11,
            0.05,
            usize::MAX,
            adapter_library,
            center,
            true,
            [0, 0],
            DEFAULT_EVIDENCE,
            None,
            &mut scratch,
        )
        .histogram_insert
    }

    #[test]
    fn reverse_complement_basic() {
        assert_eq!(reverse_complement(b"ACGT"), b"ACGT");
        assert_eq!(reverse_complement(b"AAAA"), b"TTTT");
        assert_eq!(reverse_complement(b"ACCGTTT"), b"AAACGGT");
    }

    #[test]
    fn reverse_complement_preserves_n() {
        assert_eq!(reverse_complement(b"ACNGT"), b"ACNGT");
    }

    #[test]
    fn reverse_complement_empty() {
        assert_eq!(reverse_complement(b""), b"");
    }

    #[test]
    fn iupac_exact_match() {
        assert!(base_matches_iupac(b'A', b'A'));
        assert!(base_matches_iupac(b'C', b'C'));
        assert!(!base_matches_iupac(b'A', b'C'));
    }

    #[test]
    fn iupac_n_in_adapter_matches_any_read_base() {
        assert!(base_matches_iupac(b'A', b'N'));
        assert!(base_matches_iupac(b'C', b'N'));
        assert!(base_matches_iupac(b'G', b'N'));
        assert!(base_matches_iupac(b'T', b'N'));
    }

    #[test]
    fn iupac_ambiguity_code_matches_compatible_reads() {
        // R = A or G
        assert!(base_matches_iupac(b'A', b'R'));
        assert!(base_matches_iupac(b'G', b'R'));
        assert!(!base_matches_iupac(b'C', b'R'));
        assert!(!base_matches_iupac(b'T', b'R'));
    }

    #[test]
    fn iupac_case_insensitive() {
        assert!(base_matches_iupac(b'a', b'A'));
        assert!(base_matches_iupac(b'a', b'n'));
    }

    fn ad(bytes: &[u8]) -> Adapter {
        Adapter::new(bytes.to_vec())
    }

    #[test]
    fn adapter_3prime_full_adapter_at_end() {
        // read = INSERT + adapter; full adapter fits
        let read = b"TTTTTTTTTTAGATCGGAAGAG";
        let adapter = ad(b"AGATCGGAAGAG");
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, None), Some(10));
    }

    #[test]
    fn adapter_3prime_partial_at_end() {
        let read = b"TTTTTTTTTTAGAT"; // only first 4 bp of adapter
        let adapter = ad(b"AGATCGGAAGAG");
        assert_eq!(find_adapter_3prime(read, &adapter, 4, 0.1, None), Some(10));
    }

    #[test]
    fn adapter_3prime_partial_below_min_overlap_no_match() {
        let read = b"TTTTTTTTTTAGA"; // only 3 bp of adapter
        let adapter = ad(b"AGATCGGAAGAG");
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, None), None);
    }

    #[test]
    fn adapter_3prime_tolerates_one_mismatch() {
        // read has TGAT where adapter has AGAT → 1 mismatch in 4 bases = 25% rate
        let read = b"TTTTTTTTTTTGATCGGAAGAG";
        let adapter = ad(b"AGATCGGAAGAG");
        // 12-base overlap with 1 mismatch → 8.3% rate, within 10% threshold
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, None), Some(10));
    }

    #[test]
    fn adapter_3prime_rejects_too_many_mismatches() {
        // read has CCCCCCCC at the end; adapter is AGATCGGA → all 8 bases mismatch
        let read = b"TTTTTTTTTTCCCCCCCC";
        let adapter = ad(b"AGATCGGA");
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, None), None);
    }

    #[test]
    fn adapter_3prime_iupac_n_in_adapter() {
        // Exercises the scalar IUPAC fallback path: adapter contains `N` so `pure_acgt`
        // is false and we do NOT take the SIMD fast path.
        let read = b"TTTTTTTTTTAGATCGGAAGAG";
        let adapter = ad(b"AGANCGGAAGAG"); // N at pos 3 matches read's T
        assert!(!adapter.pure_acgt);
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.0, None), Some(10));
    }

    #[test]
    fn adapter_3prime_pure_acgt_takes_simd_path() {
        // Sanity: a plain-ACGT adapter classifies as pure_acgt; test indirectly by
        // observing correctness on a match that the SIMD kernel must handle.
        let adapter = ad(b"AGATCGGAAGAG");
        assert!(adapter.pure_acgt);
    }

    #[test]
    fn adapter_3prime_empty_adapter_is_none() {
        let adapter = ad(b"");
        assert_eq!(find_adapter_3prime(b"ACGT", &adapter, 5, 0.1, None), None);
    }

    #[test]
    fn adapter_3prime_read_shorter_than_min_overlap() {
        let adapter = ad(b"AGATCGG");
        assert_eq!(find_adapter_3prime(b"ACGT", &adapter, 5, 0.1, None), None);
    }

    #[test]
    fn adapter_3prime_adapter_longer_than_read() {
        // Read has 5 bases matching the adapter's first 5 bases (partial adapter covers entire read).
        let read = b"AGATC";
        let adapter = ad(b"AGATCGGAAGAG");
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, None), Some(0));
    }

    #[test]
    fn adapter_3prime_read_entirely_adapter() {
        let read = b"AGATCGGAAGAG";
        let adapter = ad(b"AGATCGGAAGAG");
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.0, None), Some(0));
    }

    #[test]
    fn adapter_3prime_max_k_blocks_late_matches() {
        // Adapter sits at position 20, well past max_k=10. With None it's found;
        // with Some(10) it's blocked — emulates the PE-overlap-bounded fallback.
        let read = b"TTTTTTTTTTTTTTTTTTTTAGATCGGAAGAG";
        let adapter = ad(b"AGATCGGAAGAG");
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, None), Some(20));
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, Some(10)), None);
    }

    #[test]
    fn adapter_3prime_max_k_admits_in_range_match() {
        // Adapter at position 5; max_k=10 keeps it visible.
        let read = b"TTTTTAGATCGGAAGAG";
        let adapter = ad(b"AGATCGGAAGAG");
        assert_eq!(find_adapter_3prime(read, &adapter, 5, 0.1, Some(10)), Some(5));
    }

    #[test]
    fn adapter_3prime_finds_adapter_with_mismatches_in_its_first_16_bases() {
        // 33 bp adapter at start 40 of a 150 bp read, with 3 of its first 16 bases wrong
        // (budget floor(33 * 0.125) = 4).
        let mut read: Vec<u8> = b"GATTACA".iter().copied().cycle().take(40).collect();
        read.extend_from_slice(b"TGAACGGAAGAGCTCACGTCTGAACTCCAGTCA");
        read.extend(b"CCCCTTTT".iter().cycle().take(150 - read.len()));
        let adapter = ad(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA");
        assert_eq!(find_adapter_3prime(&read, &adapter, 3, 0.125, None), Some(40));
    }

    /// [`find_adapter_3prime`] without its 16-start screen: compares at every start,
    /// case-insensitively for a pure-ACGT adapter and IUPAC-aware otherwise.
    fn unscreened_adapter_scan(
        read: &[u8],
        adapter: &Adapter,
        min_length: usize,
        max_mm_rate: f64,
        max_k: Option<usize>,
    ) -> Option<usize> {
        if read.len() < min_length || adapter.bytes.is_empty() {
            return None;
        }
        let max_start = read.len() - min_length;
        let max_start = max_k.map(|m| m.min(max_start)).unwrap_or(max_start);
        (0..=max_start).find(|&k| {
            let alignment_len = adapter.bytes.len().min(read.len() - k);
            let max_mm = (alignment_len as f64 * max_mm_rate).floor() as usize;
            let matches = |r: &u8, a: &u8| {
                if adapter.pure_acgt {
                    r.eq_ignore_ascii_case(a)
                } else {
                    base_matches_iupac(*r, *a)
                }
            };
            alignment_len >= min_length
                && read[k..k + alignment_len]
                    .iter()
                    .zip(&adapter.bytes[..alignment_len])
                    .filter(|(r, a)| !matches(r, a))
                    .count()
                    <= max_mm
        })
    }

    #[test]
    fn adapter_3prime_matches_unscreened_scan_on_random_reads() {
        let adapters = [
            ad(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"),
            ad(b"CTGTCTCTTATACACATCT"),
            ad(b"TGGAATTCTCGGGTGCCAAGG"),
            ad(b"AGATCGGAAGAGC"),
            ad(b"AGATCGGAAGAGCRCACG"),
        ];
        let mut rng: u64 = 0xADA9_7E55_C0FF_EE11;
        let mut next = |n: usize| {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            (rng % n as u64) as usize
        };
        for case in 0..20_000 {
            let adapter = &adapters[next(adapters.len())];
            let read_len = 1 + next(260);
            let start = next(read_len + 1);
            let mut read: Vec<u8> = (0..start).map(|_| b"ACGT"[next(4)]).collect();
            read.extend(adapter.bytes.iter().chain(b"ACGTACGTTTTT").cycle().take(read_len - start));
            let error_rate = [0, 2, 8, 20][next(4)];
            for base in read.iter_mut() {
                match next(100) {
                    r if r < error_rate => *base = b"ACGTN"[next(5)],
                    99 => base.make_ascii_lowercase(),
                    _ => {}
                }
            }
            let min_length = 1 + next(20);
            let max_mm_rate = [0.0, 0.1, 0.125, 0.2][next(4)];
            let max_k = [None, Some(next(read_len + 1))][next(2)];
            assert_eq!(
                find_adapter_3prime(&read, adapter, min_length, max_mm_rate, max_k),
                unscreened_adapter_scan(&read, adapter, min_length, max_mm_rate, max_k),
                "case {case}: min_length {min_length}, rate {max_mm_rate}, max_k {max_k:?}\n  \
                 adapter {}\n  read {}",
                String::from_utf8_lossy(&adapter.bytes),
                String::from_utf8_lossy(&read),
            );
        }
    }

    #[test]
    fn best_adapter_match_picks_earliest_trim() {
        let read = b"INSERTAGAT"; // adapter at position 6 ("AGAT")
        let adapters = vec![ad(b"CCCC"), ad(b"AGAT"), ad(b"AGATCGG")];
        // AGAT at pos 6 matches (4bp overlap); AGATCGG at pos 6 matches first 4 bp (4bp overlap).
        // Both yield trim position 6. No other adapter matches.
        assert_eq!(find_best_adapter_match(read, &adapters, 4, 0.1, None), Some(6));
    }

    #[test]
    fn best_adapter_match_none_match() {
        let adapters = vec![ad(b"TTTT")];
        assert_eq!(find_best_adapter_match(b"AAAACCCC", &adapters, 4, 0.1, None), None);
    }

    #[test]
    fn pe_overlap_short_insert() {
        // Insert = TTTT (4bp), R1 adapter = "AA", R2 adapter = "CC"
        // R1 = TTTTAA (6bp), R2 = AAAACC (6bp; reverse of insert + R2 adapter)
        let r1 = b"TTTTAA";
        let r2 = b"AAAACC";
        // R2_rc = reverse_complement("AAAACC") = "GGTTTT"
        // R1[0..4] = "TTTT", R2_rc[2..6] = "TTTT" → match!
        assert_eq!(detect_overlap(r1, r2, 4, 0.0), Some(4));
    }

    #[test]
    fn pe_overlap_no_overlap_when_insert_longer_than_read() {
        // Reads don't overlap at all in the sense of adapter read-through — but the
        // algorithm will still try. Use reads with incompatible sequences to confirm
        // no match is found.
        let r1 = b"AAAAAAAA";
        let r2 = b"CCCCCCCC";
        assert_eq!(detect_overlap(r1, r2, 4, 0.0), None);
    }

    #[test]
    fn pe_overlap_tolerates_mismatches() {
        // Insert = AAAAT (5), R1 = AAAATCC (7), R2 = ATTTTGG (7)
        // R2_rc = CCAAAAT, R1[0..5] = "AAAAT", R2_rc[2..7] = "AAAAT" → exact
        // Now inject a mismatch:
        let r1 = b"AAAATCCC";
        let r2 = b"AGTTTTGG"; // R2_rc = CCAAAACT; compare to R1[0..5]=AAAAT vs R2_rc[3..8]=AAACT
        // 5-bp overlap with 1 mismatch (T vs C at position 3) → 20% rate
        assert_eq!(detect_overlap(r1, r2, 5, 0.25), Some(5));
        assert_eq!(detect_overlap(r1, r2, 5, 0.1), None);
    }

    #[test]
    fn pe_overlap_respects_min_overlap() {
        let r1 = b"TTTTAA";
        let r2 = b"AAAACC";
        // insert = 4bp; min_overlap 5 rejects it
        assert_eq!(detect_overlap(r1, r2, 5, 0.0), None);
    }

    #[test]
    fn walk_overlap_full_overlap_symmetric() {
        // I = R = 32; shift = 0. No adapter on either read; full molecule overlap.
        let molecule = make_template(32, 1);
        let (r1, r2) = synth_pair(&molecule, b"", b"", 32, 32);
        let lib = OverlapAdapterLibrary::default();
        assert_eq!(walk_overlap_test(&r1, &r2, isize::MIN, false, &lib), Some(32));
    }

    #[test]
    fn walk_overlap_short_insert_with_adapter() {
        // I = 20, R = 32; shift = -12. R1 reads past template into adapter_r1; R2
        // similarly. Empty adapter library → permissive accept on probe alone.
        let molecule = make_template(20, 2);
        let adapter_r1 = make_template(16, 100);
        let adapter_r2 = make_template(16, 200);
        let (r1, r2) = synth_pair(&molecule, &adapter_r1, &adapter_r2, 32, 32);
        let lib = OverlapAdapterLibrary::default();
        assert_eq!(walk_overlap_test(&r1, &r2, isize::MIN, false, &lib), Some(20));
    }

    #[test]
    fn walk_overlap_sizes_an_inner_overlap_for_the_histogram_only() {
        // I = 50, R1 = R2 = 32; shift = +18. No adapter — both reads are pure
        // template. The trim's walk only visits shifts ≤ 0, with or without stats, so
        // detects nothing; the histogram's walk reaches shift = +18.
        let molecule = make_template(50, 3);
        let (r1, r2) = synth_pair(&molecule, b"", b"", 32, 32);
        let lib = OverlapAdapterLibrary::default();
        assert_eq!(walk_overlap_test(&r1, &r2, isize::MIN, false, &lib), None);
        assert_eq!(walk_overlap_test(&r1, &r2, isize::MIN, true, &lib), None);
        assert_eq!(histogram_insert_test(&r1, &r2, isize::MIN, &lib), Some(50));
    }

    #[test]
    fn walk_overlap_asymmetric_reads_short_insert() {
        // r1.len = 30, r2.len = 25, I = 18. Both reads extend past template into
        // adapter, with different per-mate trim amounts (12 vs 7).
        let molecule = make_template(18, 4);
        let adapter_r1 = make_template(14, 100);
        let adapter_r2 = make_template(14, 200);
        let (r1, r2) = synth_pair(&molecule, &adapter_r1, &adapter_r2, 30, 25);
        assert_eq!(r1.len(), 30);
        assert_eq!(r2.len(), 25);
        let lib = OverlapAdapterLibrary::default();
        assert_eq!(walk_overlap_test(&r1, &r2, isize::MIN, false, &lib), Some(18));
    }

    #[test]
    fn walk_overlap_asymmetric_reads_inner_overlap() {
        // Asymmetric reads with insert > both read lengths → I > R inner overlap.
        // r1.len = 30, r2.len = 25, I = 40. shift = I − r2.len = +15.
        let molecule = make_template(40, 5);
        let (r1, r2) = synth_pair(&molecule, b"", b"", 30, 25);
        let lib = OverlapAdapterLibrary::default();
        assert_eq!(walk_overlap_test(&r1, &r2, isize::MIN, true, &lib), None);
        assert_eq!(histogram_insert_test(&r1, &r2, isize::MIN, &lib), Some(40));
    }

    #[test]
    fn walk_overlap_exhausts_when_no_overlap_exists() {
        // I = 80, R1 = R2 = 32, so I > 2R = 64 (no actual overlap region exists).
        // r2_rc covers molecule[48..80]; r1 covers molecule[0..32]. No alignment match.
        let molecule = make_template(80, 6);
        let (r1, r2) = synth_pair(&molecule, b"", b"", 32, 32);
        let lib = OverlapAdapterLibrary::default();
        assert_eq!(walk_overlap_test(&r1, &r2, isize::MIN, false, &lib), None);
        assert_eq!(histogram_insert_test(&r1, &r2, isize::MIN, &lib), None);
    }

    /// The evidence library chelae builds when no adapters are given: every built-in
    /// kit's prefixes (5 on the R1 side, 4 on the R2 side).
    fn default_overlap_library() -> OverlapAdapterLibrary {
        let adapters = build_adapter_set(&[], &None, &[], 2).unwrap();
        let [_, library] = EvidencePrefixes::new(&adapters).libraries(&[true; ALL_KITS.len()]);
        library
    }

    /// The CLI's default evidence threshold (`--overlap-evidence-fpr 1e-4`).
    const DEFAULT_EVIDENCE: OverlapEvidence = OverlapEvidence { max_chance: 1e-4 };

    /// Runs the overlap walk with the CLI defaults (30 bp minimum overlap, 10% probe
    /// mismatches, 64 bp probe) and the default evidence library.
    fn walk_with_defaults(
        r1: &[u8],
        r2: &[u8],
        center: isize,
        trust: Option<f64>,
    ) -> Option<usize> {
        walk_with_library(&default_overlap_library(), r1, r2, center, trust, false, [0, 0])
    }

    /// [`walk_with_defaults`] with a prebuilt evidence library, optionally with
    /// `--insert-size-stats`, and with the mates' read-structure prefix lengths.
    fn walk_with_library(
        lib: &OverlapAdapterLibrary,
        r1: &[u8],
        r2: &[u8],
        center: isize,
        trust: Option<f64>,
        stats_on: bool,
        mate_prefix_lens: [usize; 2],
    ) -> Option<usize> {
        walk_result_with_library(lib, r1, r2, center, trust, stats_on, mate_prefix_lens)
            .inferred_insert
    }

    /// [`walk_with_library`]'s whole [`WalkResult`], histogram insert included.
    fn walk_result_with_library(
        lib: &OverlapAdapterLibrary,
        r1: &[u8],
        r2: &[u8],
        center: isize,
        trust: Option<f64>,
        stats_on: bool,
        mate_prefix_lens: [usize; 2],
    ) -> WalkResult {
        walk_result_with_evidence(
            lib,
            DEFAULT_EVIDENCE,
            r1,
            r2,
            center,
            trust,
            stats_on,
            mate_prefix_lens,
        )
    }

    /// [`walk_result_with_library`] with an evidence threshold other than the default.
    #[allow(clippy::too_many_arguments)]
    fn walk_result_with_evidence(
        lib: &OverlapAdapterLibrary,
        evidence: OverlapEvidence,
        r1: &[u8],
        r2: &[u8],
        center: isize,
        trust: Option<f64>,
        stats_on: bool,
        mate_prefix_lens: [usize; 2],
    ) -> WalkResult {
        detect_pe_overlap(
            r1,
            r2,
            30,
            0.10,
            64,
            lib,
            center,
            stats_on,
            mate_prefix_lens,
            evidence,
            trust,
            &mut OverlapScratch::default(),
        )
    }

    #[test]
    fn best_mismatch_pmf_sums_to_one() {
        for (n, k) in [(1, 1), (5, 4), (16, 5)] {
            let total: f64 = best_mismatch_pmf(n, k).iter().sum();
            assert!((total - 1.0).abs() < 1e-12, "n={n} k={k}: {total}");
        }
    }

    #[test]
    fn chance_is_one_when_no_tail_bases_compared() {
        assert_eq!(default_overlap_library().chance(0, 0, 0), 1.0);
    }

    #[test]
    fn chance_matches_binomial_model() {
        // 5+5 tail bases with <= 2 mismatches against the full library: ~5.5e-3 by exact
        // enumeration; 8+8 with <= 2: ~4.6e-6.
        let lib = default_overlap_library();
        let short = lib.chance(5, 5, 2);
        let long = lib.chance(8, 8, 2);
        assert!((3e-3..9e-3).contains(&short), "{short}");
        assert!((2e-6..1e-5).contains(&long), "{long}");
    }

    #[test]
    fn chance_grows_with_allowed_mismatches() {
        let lib = default_overlap_library();
        assert!(lib.chance(6, 6, 0) < lib.chance(6, 6, 1));
        assert!(lib.chance(6, 6, 1) < lib.chance(6, 6, 2));
    }

    /// A real NovaSeq pair from a (GGAAT)n satellite, both mates already trimmed to its
    /// 103 bp insert. Shifting the overlap by one repeat unit (I = 98) also passes the
    /// probe (6/64 mismatches) and the adapter check: R1's 5 bp tail `TGGAA` is the start
    /// of the small-RNA adapter.
    const SATELLITE_R1: &[u8] = b"GAATGGAATGGAATGGAACGGAACGGAACGGAACGGAACGGAAAGAAATGCAATGGAATGGAATGGAATGGAACGGAACGGAAAGGAATGGAATGGAATGGAA";

    const SATELLITE_R2: &[u8] = b"TTCCATTCCATTCCATTCCTTTCCGTTCCGTTCCATTCCATTCCATTCCATTGCATTTCTTTCCGTTCCGTTCCGTTCCGTTCCGTTCCATTCCATTCCATTC";

    #[test]
    fn first_acceptable_overlap_on_satellite_depends_on_walk_start() {
        assert_eq!(walk_with_defaults(SATELLITE_R1, SATELLITE_R2, isize::MIN, None), Some(98));
        assert_eq!(walk_with_defaults(SATELLITE_R1, SATELLITE_R2, 0, None), Some(103));
    }

    #[test]
    fn trusted_overlap_on_satellite_is_the_full_overlap_from_any_walk_start() {
        for center in [isize::MIN, -5, 0] {
            assert_eq!(
                walk_with_defaults(SATELLITE_R1, SATELLITE_R2, center, Some(1e-4)),
                Some(103),
                "center {center}"
            );
        }
    }

    /// A telomeric pair (CCCTAA repeat) whose R1 was already adapter-trimmed to the
    /// 93 bp insert while R2 still carries the Nextera adapter. Shifting the overlap by
    /// one repeat unit (I = 99) still aligns the repeat; at that shift only R2 reads past
    /// the cut, and its bases there, the adapter from its seventh base on, don't look like
    /// the start of an adapter.
    fn telomere_pair() -> (Vec<u8>, Vec<u8>) {
        let template: Vec<u8> = b"CCCTAA".iter().cycle().take(93).copied().collect();
        let mut r2 = rc_bytes(&template);
        r2.extend_from_slice(b"CTGTCTCTTATACACATCTGACGCTGCCGACGAGTTCTGTCATGTGTAGATCTCGGTG");
        (template, r2)
    }

    /// TruSeq adapters followed by the rest of the library construct, long enough to fill
    /// a 150 bp read past a 92 bp insert.
    const LONG_TRUSEQ_R1: &[u8] =
        b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGCTTG";
    const LONG_TRUSEQ_R2: &[u8] = b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT";

    /// A 100 bp molecule whose 2x150 pair also overlaps one 20 bp repeat unit shorter,
    /// at I = 80, with adapter on both post-cut tails: it opens with 64 bp of a repeat
    /// of the reverse complement of the R2 adapter's first 20 bases and ends with the R1
    /// adapter's first 20 bases. Both overlaps are trustworthy, so the walk keeps
    /// whichever it reaches first from its center. A longer repeat would also let a shift
    /// two units short through, on R2's tail alone.
    fn two_trustworthy_overlaps_molecule(seed: u64) -> Vec<u8> {
        let unit = rc_bytes(&LONG_TRUSEQ_R2[..20]);
        let mut molecule: Vec<u8> = unit.iter().cycle().take(64).copied().collect();
        molecule.extend(make_template(16, seed));
        molecule.extend_from_slice(&LONG_TRUSEQ_R1[..20]);
        molecule
    }

    #[test]
    fn two_trustworthy_overlaps_resolve_to_the_one_nearer_the_walk_center() {
        let (r1, r2) = synth_pair(
            &two_trustworthy_overlaps_molecule(7),
            LONG_TRUSEQ_R1,
            LONG_TRUSEQ_R2,
            150,
            150,
        );
        assert_eq!(walk_with_defaults(&r1, &r2, isize::MIN, Some(1e-4)), Some(80));
        assert_eq!(walk_with_defaults(&r1, &r2, 100 - 150, Some(1e-4)), Some(100));
    }

    #[test]
    fn overlap_on_telomere_is_the_true_insert_from_any_walk_start() {
        let (r1, r2) = telomere_pair();
        let one_unit_off = 99 - r2.len() as isize;
        for center in [isize::MIN, one_unit_off, 0] {
            for trust in [None, Some(1e-4)] {
                assert_eq!(
                    walk_with_defaults(&r1, &r2, center, trust),
                    Some(93),
                    "center {center}, trust {trust:?}"
                );
            }
        }
    }

    /// A pair whose 8 bp repeat unit is part of the TruSeq adapter's reverse complement,
    /// so shifting the overlap by one unit (I = 108) aligns perfectly and leaves 2 bp
    /// tails that match adapter by chance. The true overlap (I = 100) has 6 probe
    /// mismatches but 10 bp of real adapter past the cut on both mates: it's trustworthy
    /// and the shifted one isn't, though the shifted one has the lower mismatch rate.
    fn adapter_like_repeat_pair() -> (Vec<u8>, Vec<u8>) {
        let template: Vec<u8> = b"TCCGATCT".iter().cycle().take(100).copied().collect();
        let adapter = b"AGATCGGAAG";
        let r1 = [&template[..], &adapter[..]].concat();
        let mut r2_rc = [&reverse_complement(adapter)[..], &template[..]].concat();
        // Errors in bases that only the true overlap's probe covers.
        for base in &mut r2_rc[66..72] {
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
        (r1, reverse_complement(&r2_rc))
    }

    /// Runs the overlap walk from the most negative shift with the default library and
    /// `evidence`, trusting overlaps at its FPR as `trim` does.
    fn walk_with_evidence(r1: &[u8], r2: &[u8], evidence: OverlapEvidence) -> Option<usize> {
        detect_pe_overlap(
            r1,
            r2,
            30,
            0.10,
            64,
            &default_overlap_library(),
            isize::MIN,
            false,
            [0, 0],
            evidence,
            evidence.trust_max_chance(),
            &mut OverlapScratch::default(),
        )
        .inferred_insert
    }

    /// A pair around a 100 bp insert whose mates read on into `r1_tail` and `r2_tail`.
    fn pair_with_tails(r1_tail: &[u8], r2_tail: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let insert = make_template(100, 41);
        let mut r1 = insert.clone();
        r1.extend_from_slice(r1_tail);
        let mut r2 = rc_bytes(&insert);
        r2.extend_from_slice(r2_tail);
        (r1, r2)
    }

    /// `seq` with the bases at `at` substituted.
    fn with_errors(seq: &[u8], at: &[usize]) -> Vec<u8> {
        let mut out = seq.to_vec();
        for &i in at {
            out[i] = if out[i] == b'A' { b'C' } else { b'A' };
        }
        out
    }

    const TRUSEQ_R1: &[u8] = crate::adapter_db::TRUSEQ.seq_r1;

    /// Differs from every built-in R2 adapter at each of its 16 bases.
    const NOT_R2_ADAPTER: &[u8] = b"GCCAACACGTCCTCAG";

    #[test]
    fn evidence_accepts_a_one_base_read_through_that_matches_adapter() {
        let (r1, r2) = pair_with_tails(b"A", b"A");
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), Some(100));
    }

    #[test]
    fn evidence_rejects_a_one_base_overhang_that_does_not_match_adapter() {
        let (r1, r2) = pair_with_tails(b"G", b"G");
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), None);
    }

    #[test]
    fn evidence_accepts_full_length_adapter_tails_with_four_errors_each() {
        let r2_adapter = crate::adapter_db::TRUSEQ.seq_r2.unwrap();
        let (r1, r2) = pair_with_tails(
            &with_errors(TRUSEQ_R1, &[1, 5, 9, 13]),
            &with_errors(r2_adapter, &[2, 6, 10, 14]),
        );
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), Some(100));
    }

    #[test]
    fn evidence_rejects_full_length_tails_that_are_not_adapter() {
        let (r1, r2) = pair_with_tails(&make_template(30, 7), &make_template(30, 8));
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), None);
    }

    #[test]
    fn one_mates_adapter_alone_confirms_an_overlap_whose_other_tail_is_not_adapter() {
        let (r1, r2) = pair_with_tails(TRUSEQ_R1, NOT_R2_ADAPTER);
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), Some(100));
    }

    #[test]
    fn evidence_rejects_a_lone_adapter_tail_with_too_many_errors_for_the_rate() {
        let (r1, r2) = pair_with_tails(&with_errors(TRUSEQ_R1, &[1, 4, 7, 10, 13]), NOT_R2_ADAPTER);
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), None);
    }

    #[test]
    fn a_stricter_evidence_rate_rejects_a_lone_tail_the_default_rate_accepts() {
        let (r1, r2) = pair_with_tails(&with_errors(TRUSEQ_R1, &[2, 8, 14]), NOT_R2_ADAPTER);
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), Some(100));
        assert_eq!(walk_with_evidence(&r1, &r2, OverlapEvidence { max_chance: 1e-5 }), None);
    }

    /// [`pair_with_tails`] with R2's insert mutated at `at`. R2 base `99 - i` is the
    /// probe's base `i` at the true insert, so 84..100 are its first 16 bases.
    fn pair_with_r2_errors(r1_tail: &[u8], r2_tail: &[u8], at: &[usize]) -> (Vec<u8>, Vec<u8>) {
        let (r1, r2) = pair_with_tails(r1_tail, r2_tail);
        (r1, with_errors(&r2, at))
    }

    /// Twelve of the probe's 64 bases (19%), none among its first 16.
    const TWELVE_PROBE_ERRORS: [usize; 12] = [38, 42, 46, 50, 54, 58, 62, 66, 70, 74, 78, 82];

    #[test]
    fn relaxed_probe_confirms_a_read_through_on_one_mates_adapter() {
        let (r1, r2) = pair_with_r2_errors(TRUSEQ_R1, NOT_R2_ADAPTER, &TWELVE_PROBE_ERRORS);
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), Some(100));
    }

    #[test]
    fn relaxed_probe_needs_a_tail_that_is_adapter_on_its_own() {
        let (r1, r2) =
            pair_with_r2_errors(&make_template(16, 7), NOT_R2_ADAPTER, &TWELVE_PROBE_ERRORS);
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), None);
    }

    #[test]
    fn relaxed_probe_rejects_more_than_thirty_percent_mismatches() {
        let twenty: Vec<usize> = (36..84).step_by(2).take(20).collect();
        let (r1, r2) = pair_with_r2_errors(TRUSEQ_R1, NOT_R2_ADAPTER, &twenty);
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), None);
    }

    #[test]
    fn relaxed_probe_needs_its_first_sixteen_bases_within_the_strict_rate() {
        let seven = [85, 87, 89, 91, 93, 95, 97];
        let (r1, r2) = pair_with_r2_errors(TRUSEQ_R1, NOT_R2_ADAPTER, &seven);
        assert_eq!(walk_with_evidence(&r1, &r2, DEFAULT_EVIDENCE), None);
    }

    #[test]
    fn relaxed_probe_is_off_with_the_evidence_check() {
        let (r1, r2) = pair_with_r2_errors(TRUSEQ_R1, NOT_R2_ADAPTER, &TWELVE_PROBE_ERRORS);
        assert_eq!(walk_with_evidence(&r1, &r2, OverlapEvidence::OFF), None);
    }

    /// Walking up from the shortest insert instead meets shifts whole units shorter first,
    /// where R2's tail, read from the repeat of the adapter's start, confirms them alone.
    #[test]
    fn trustworthy_overlap_outranks_a_better_aligned_untrustworthy_one_from_nearby_walk_starts() {
        let (r1, r2) = adapter_like_repeat_pair();
        assert_eq!(walk_with_defaults(&r1, &r2, -2, None), Some(108));
        for center in [-10, -2, 0] {
            assert_eq!(
                walk_with_defaults(&r1, &r2, center, Some(1e-4)),
                Some(100),
                "center {center}"
            );
        }
    }

    #[test]
    fn a_tandem_repeat_longer_than_the_reads_is_not_cut_from_any_walk_start() {
        // The 21 bp repeat also aligns the mates at 149, a period short of the true 170.
        let fragment: Vec<u8> =
            b"GCTGAGACAGGTAGGATATAT".iter().cycle().take(170).copied().collect();
        let (r1, r2) = (fragment[..150].to_vec(), rc_bytes(&fragment)[..150].to_vec());
        for center in [isize::MIN, -21, -1, 0, 20] {
            let insert = walk_with_defaults(&r1, &r2, center, Some(1e-4));
            assert!(insert.is_none_or(|insert| insert >= 150), "center {center}: {insert:?}");
        }
    }

    #[test]
    fn an_untrustworthy_overlap_that_cuts_nothing_is_not_weighed_against_inserts_past_the_reads() {
        // A 150 bp fragment of a 21 bp repeat with one substitution in R2's probed bases:
        // the true overlap and one a period past the reads probe equally well, neither has
        // tails, and weighing the second would size the insert at 171.
        let fragment: Vec<u8> =
            b"GCTGAGACAGGTAGGATATAT".iter().cycle().take(150).copied().collect();
        let r2 = with_errors(&rc_bytes(&fragment), &[140]);
        assert_eq!(walk_with_defaults(&fragment, &r2, isize::MIN, Some(1e-4)), Some(150));
    }

    #[test]
    fn a_trustworthy_overlap_with_adapter_tails_outranks_a_perfect_one_without() {
        let read_through = AcceptedOverlap {
            insert: 100,
            probe_mismatches: 2,
            probe_len: 64,
            tail_mismatches: 1,
            tail_compared: 32,
            chance: 1e-9,
        };
        let no_tails = AcceptedOverlap {
            insert: 150,
            probe_mismatches: 0,
            probe_len: 64,
            tail_mismatches: 0,
            tail_compared: 0,
            chance: 1.0,
        };
        assert!(read_through.better_than(&no_tails, 1e-4));
        assert!(!no_tails.better_than(&read_through, 1e-4));
    }

    /// [`walk_result_with_library`] without the [`ShiftScreen`]s, as `(inferred_insert,
    /// histogram_insert)`: probes every shift in walk order until one accepts, then, when
    /// that one isn't trustworthy, every shift for the best, the positive shifts past
    /// the band only if the best before them is untrustworthy and has tails. The negative
    /// shifts and then the band, the positive shifts at which a read still reads past the
    /// insert's end into adapter or its mate's prefix, in ascending order, decide the
    /// trim; with `stats_on`, when those find nothing, the first of the remaining positive
    /// shifts to accept is the histogram's.
    #[allow(clippy::too_many_arguments)]
    fn unscreened_walk(
        lib: &OverlapAdapterLibrary,
        evidence: OverlapEvidence,
        r1: &[u8],
        r2: &[u8],
        center: isize,
        trust: Option<f64>,
        stats_on: bool,
        mate_prefix_lens: [usize; 2],
    ) -> (Option<usize>, Option<usize>) {
        if r1.len() < 30 || r2.len() < 30 {
            return (None, None);
        }
        let mut r2_rc = Vec::new();
        reverse_complement_acgt_into(r2, &mut r2_rc);
        let lo = -((r2.len() - 30) as isize);
        let max_hi = (r1.len() - 30) as isize;
        let probe = |shift| {
            let outcome = if shift <= 0 {
                try_shift_neg(r1, r2, &r2_rc, shift, 0.10, 64, lib, mate_prefix_lens, evidence)
            } else {
                try_shift_pos(r1, &r2_rc, shift, 0.10, 64, lib, mate_prefix_lens, evidence)
            };
            match outcome {
                ProbeOutcome::Accept(accepted) => Some(accepted),
                _ => None,
            }
        };
        let outward = |lo: isize, hi: isize| {
            let c = center.clamp(lo, hi);
            let mut order = vec![c];
            for k in 1..=(r1.len() + r2.len()) as isize {
                order.extend([c - k, c + k].into_iter().filter(|s| (lo..=hi).contains(s)));
            }
            order
        };
        let settle = |order: Vec<isize>, range: Vec<isize>, beyond: Vec<isize>| {
            let first = order.into_iter().find_map(&probe)?;
            match trust {
                Some(max_chance) if !first.trustworthy(max_chance) => {
                    let best_of = |shifts: Vec<isize>, best: Option<AcceptedOverlap>| {
                        shifts.into_iter().filter_map(&probe).fold(best, |best, other| match best {
                            Some(b) if !other.better_than(&b, max_chance) => Some(b),
                            _ => Some(other),
                        })
                    };
                    let mut best = best_of(range, None);
                    if best.is_some_and(|b| !b.trustworthy(max_chance) && b.tail_compared > 0) {
                        best = best_of(beyond, best);
                    }
                    Some(best.unwrap_or(first).insert)
                }
                _ => Some(first.insert),
            }
        };
        let [r1_prefix, r2_prefix] = mate_prefix_lens.map(|p| p as isize);
        let reads_past_insert = |shift: isize| {
            let insert = r2.len() as isize + shift;
            insert < r1.len() as isize + r2_prefix || insert < r2.len() as isize + r1_prefix
        };
        let band: Vec<isize> = (1..=max_hi).filter(|&s| reads_past_insert(s)).collect();
        let order = outward(lo, 0).into_iter().chain(band.iter().copied()).collect();
        let rest_lo = band.last().map_or(1, |last| last + 1);
        let trim = settle(
            order,
            (lo..=0).chain(band.iter().copied()).collect(),
            (rest_lo..=max_hi).collect(),
        );
        let histogram = match trim {
            None if stats_on && rest_lo <= max_hi => {
                outward(rest_lo, max_hi).into_iter().find_map(&probe).map(|a| a.insert)
            }
            found => found,
        };
        (trim, histogram)
    }

    #[test]
    fn screened_walk_matches_unscreened_walk_on_random_pairs() {
        const ADAPTER_R1: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
        const ADAPTER_R2: &[u8] = b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT";
        let lib = default_overlap_library();
        let no_lib = OverlapAdapterLibrary::default();
        let mut rng: u64 = 0x5EED_0FF5_E7C0_FFEE;
        let mut next = |n: usize| {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            (rng % n as u64) as usize
        };
        for case in 0..5_000 {
            // Fragments are random, or tandem repeats of a short unit so that several
            // shifts can pass the probe.
            let read_len = 40 + next(220);
            let insert = 5 + next(2 * read_len);
            let unit: Vec<u8> = (0..1 + next(6)).map(|_| b"ACGT"[next(4)]).collect();
            let fragment: Vec<u8> = if next(4) == 0 {
                unit.iter().copied().cycle().take(insert).collect()
            } else {
                (0..insert).map(|_| b"ACGT"[next(4)]).collect()
            };
            let mut read = |template: Vec<u8>, adapter: &[u8]| -> Vec<u8> {
                let mut seq: Vec<u8> =
                    template.into_iter().chain(adapter.iter().copied()).collect();
                seq.resize(read_len.max(seq.len()), b'A');
                seq.truncate(read_len - next(read_len / 4));
                let error_rate = [0, 1, 5, 12][next(4)];
                for base in seq.iter_mut() {
                    match next(100) {
                        r if r < error_rate => *base = b"ACGTN"[next(5)],
                        99 => base.make_ascii_lowercase(),
                        _ => {}
                    }
                }
                seq
            };
            let r1 = read(fragment.clone(), ADAPTER_R1);
            let r2 = read(reverse_complement(&fragment), ADAPTER_R2);
            let center = next(r2.len() + 20) as isize - r2.len() as isize;
            let prefixes = [[0, 0], [8, 8], [5, 0], [0, 12]][next(4)];
            // `chelae detect` walks with no library and the evidence check off.
            for (lib, evidence) in [(&lib, DEFAULT_EVIDENCE), (&no_lib, OverlapEvidence::OFF)] {
                for (trust, stats_on) in
                    [(None, false), (Some(1e-4), false), (None, true), (Some(1e-4), true)]
                {
                    let walk = |stats_on| {
                        walk_result_with_evidence(
                            lib, evidence, &r1, &r2, center, trust, stats_on, prefixes,
                        )
                    };
                    let result = walk(stats_on);
                    assert_eq!(
                        result.inferred_insert,
                        walk(false).inferred_insert,
                        "case {case}: stats changed the trim"
                    );
                    assert_eq!(
                        (result.inferred_insert, result.histogram_insert),
                        unscreened_walk(lib, evidence, &r1, &r2, center, trust, stats_on, prefixes),
                        "case {case}: center {center}, evidence {evidence:?}, trust {trust:?}, \
                         stats {stats_on}, prefixes {prefixes:?}\n  r1 {}\n  r2 {}",
                        String::from_utf8_lossy(&r1),
                        String::from_utf8_lossy(&r2),
                    );
                }
            }
        }
    }

    #[test]
    fn screened_walk_finds_an_overlap_far_from_center() {
        // Insert 40 on 150 bp reads: shift -110, far beyond the near walk around 0.
        let fragment = b"TTGACCGATAGCTTACGGATCCAGTTAGCAATGCCTGAAC";
        let mut r1 = [&fragment[..], b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"].concat();
        let mut r2 =
            [&reverse_complement(fragment)[..], b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"].concat();
        r1.resize(150, b'A');
        r2.resize(150, b'A');
        assert_eq!(walk_with_defaults(&r1, &r2, 0, None), Some(40));
    }

    #[test]
    fn walk_finds_an_insert_a_few_bases_longer_than_the_reads_when_mates_have_prefixes() {
        let molecule = make_template(103, 23);
        let (r1, r2) = synth_pair(&molecule, b"", b"", 100, 100);
        let lib = default_overlap_library();
        assert_eq!(
            walk_with_library(&lib, &r1, &r2, isize::MIN, Some(1e-4), false, [8, 8]),
            Some(103)
        );
    }

    #[test]
    fn a_tail_on_only_one_mate_confirms_an_overlap_at_the_pair_rate() {
        // R1 ends 9 bases short of the 149 bp insert; R2 reads the first 2 bases of its
        // TruSeq adapter.
        let insert = make_template(149, 41);
        let r2 = [&reverse_complement(&insert)[..], b"AG"].concat();
        assert_eq!(walk_with_defaults(&insert[..140], &r2, isize::MIN, Some(1e-4)), Some(149));
    }

    #[test]
    fn a_tail_on_only_one_mate_that_is_not_adapter_rejects_the_overlap() {
        let insert = make_template(149, 41);
        let r2 = [&reverse_complement(&insert)[..], b"CC"].concat();
        assert_eq!(walk_with_defaults(&insert[..140], &r2, isize::MIN, Some(1e-4)), None);
    }

    #[test]
    fn a_mate_ending_exactly_at_the_insert_confirms_an_overlap_whose_other_tail_is_not_adapter() {
        let insert = make_template(149, 41);
        let r2 = [&reverse_complement(&insert)[..], b"CC"].concat();
        assert_eq!(walk_with_defaults(&insert, &r2, isize::MIN, Some(1e-4)), Some(149));
    }

    #[test]
    fn an_insert_as_long_as_the_shorter_read_cuts_the_longer_reads_extra_bases() {
        // R2 ends exactly at the 149 bp insert, so R1's bases past it go, adapter or not.
        let insert = make_template(149, 43);
        let r2 = reverse_complement(&insert);
        for tail in [&b"AGATCGGA"[..], b"GGGGGGGG"] {
            let r1 = [&insert[..], tail].concat();
            assert_eq!(walk_with_defaults(&r1, &r2, isize::MIN, Some(1e-4)), Some(149));
        }
    }

    #[test]
    fn an_insert_longer_than_the_shorter_read_needs_the_longer_reads_extra_bases_to_be_adapter() {
        // R2 reads 147 of the 149 bp insert, so the insert sits at shift +2.
        let insert = make_template(149, 47);
        let r2 = reverse_complement(&insert[2..]);
        let walk = |r1: &[u8]| {
            let lib = default_overlap_library();
            let result =
                walk_result_with_library(&lib, r1, &r2, isize::MIN, Some(1e-4), true, [0, 0]);
            (result.inferred_insert, result.histogram_insert)
        };
        assert_eq!(walk(&[&insert[..], b"AGATCGGA"].concat()), (Some(149), Some(149)));
        assert_eq!(walk(&[&insert[..], b"GGGGGGGG"].concat()), (None, None));
    }

    #[test]
    fn an_insert_between_the_read_lengths_cuts_the_longer_reads_adapter_from_any_walk_start() {
        // R1 150, R2 100 and a 120 bp insert: shift +20, where only R1 reads past the
        // insert, 30 bases into its adapter.
        let molecule = make_template(120, 53);
        let (r1, r2) = synth_pair(&molecule, TRUSEQ_R1, b"", 150, 100);
        for center in [isize::MIN, -50, 0, 20, 45] {
            for trust in [None, Some(1e-4)] {
                assert_eq!(
                    walk_with_defaults(&r1, &r2, center, trust),
                    Some(120),
                    "center {center}, trust {trust:?}"
                );
            }
        }
    }

    #[test]
    fn walk_ignores_an_insert_longer_than_the_reads_without_mate_prefixes() {
        let molecule = make_template(103, 23);
        let (r1, r2) = synth_pair(&molecule, b"", b"", 100, 100);
        let lib = default_overlap_library();
        assert_eq!(walk_with_library(&lib, &r1, &r2, isize::MIN, Some(1e-4), false, [0, 0]), None);
    }

    #[test]
    fn walk_finds_a_partial_read_through_despite_an_error_in_the_mate_umi_copy() {
        let molecule = make_template(103, 23);
        let (mut r1, r2) = synth_pair(&molecule, b"", b"", 100, 100);
        // R1's last 5 bases are R2's UMI reverse complemented.
        r1[98] = if r1[98] == b'A' { b'C' } else { b'A' };
        let lib = default_overlap_library();
        assert_eq!(
            walk_with_library(&lib, &r1, &r2, isize::MIN, Some(1e-4), false, [8, 8]),
            Some(103)
        );
    }

    #[test]
    fn walk_rejects_a_repeat_overlap_whose_trimmed_bases_do_not_match_the_mate_umi() {
        // 8 bp UMIs around a (CA)n insert: the true insert, 126 bp on 100 bp reads, leaves
        // none of either UMI on the reads. The probe still passes at the even shifts just
        // past read length, perfectly at +6 since R1's UMI ends in `CA`, but the bases
        // those shifts would trim aren't the reverse complement of the mate's UMI.
        let insert: Vec<u8> = b"CA".iter().copied().cycle().take(110).collect();
        let molecule = [&b"GTTGTTCA"[..], &insert, &reverse_complement(b"ACGTACGT")].concat();
        let (r1, r2) = synth_pair(&molecule, b"", b"", 100, 100);
        let lib = default_overlap_library();
        assert_eq!(walk_with_library(&lib, &r1, &r2, isize::MIN, Some(1e-4), false, [8, 8]), None);
    }

    #[test]
    fn walk_with_mate_prefixes_finds_the_same_insert_in_a_repeat_from_any_start_with_or_without_stats()
     {
        // A dinucleotide repeat longer than the reads probes perfectly at every even shift.
        // A walk starting from a large positive center would otherwise stop at a far shift
        // that leaves the mate prefixes on the reads.
        let molecule: Vec<u8> = b"CA".iter().copied().cycle().take(104).collect();
        let (r1, r2) = synth_pair(&molecule, b"", b"", 100, 100);
        let lib = default_overlap_library();
        for center in [isize::MIN, -20, 0, 3, 50] {
            for stats_on in [false, true] {
                assert_eq!(
                    walk_with_library(&lib, &r1, &r2, center, Some(1e-4), stats_on, [8, 8]),
                    Some(100),
                    "center {center}, stats {stats_on}"
                );
            }
        }
    }

    /// Raw 151 bp mates of a `template_len` bp template between 5 bp UMI + linker prefixes
    /// (`3M2S+T`), read on into TruSeq adapter, and the insert they overlap at. Each mate is
    /// miscalled at 8 bases of its probe window, one of them in the first 16, as on a
    /// low-quality pair.
    fn noisy_read_through_with_umis(template_len: usize, seed: u64) -> (Vec<u8>, Vec<u8>, usize) {
        let template = make_template(template_len, seed);
        let molecule = [b"AACGT".as_slice(), &template, &rc_bytes(b"TCAGT")].concat();
        let (r1, r2) = synth_pair(&molecule, TRUSEQ_R1, TRUSEQ_R2, 151, 151);
        let errors = [13, 22, 28, 31, 40, 49, 55, 58];
        (with_errors(&r1, &errors), with_errors(&r2, &errors), molecule.len())
    }

    /// The evidence libraries for `--kit truseq` once the first pairs' read-throughs show
    /// TruSeq alone: for walks that reverse-complement R1, then R2.
    fn truseq_evidence_libraries() -> [OverlapAdapterLibrary; 2] {
        let adapters = build_adapter_set(&[], &None, &["truseq".to_string()], 2).unwrap();
        let kept = std::array::from_fn(|i| ALL_KITS[i].name == "truseq");
        EvidencePrefixes::new(&adapters).libraries(&kept)
    }

    #[test]
    fn walk_accepts_a_relaxed_probe_whose_mates_read_their_partners_umis_before_2bp_of_adapter() {
        // Template 139: each mate reads its partner's 5 bp UMI + linker, then 2 adapter bases.
        // 2 + 2 adapter bases can't reach the 1e-4 rate, but the 10 bases where each mate
        // meets its partner's prefix match it, as random UMI bases would 1 time in 1,048,576.
        let (r1, r2, insert) = noisy_read_through_with_umis(139, 63);
        let [rc_r1, rc_r2] = truseq_evidence_libraries();
        assert!(rc_r2.chance(2, 2, 0) > 1e-4);
        assert_eq!(
            walk_with_library(&rc_r2, &r1, &r2, isize::MIN, Some(1e-4), false, [5, 5]),
            Some(insert)
        );
        assert_eq!(
            walk_with_library(&rc_r1, &r2, &r1, isize::MIN, Some(1e-4), false, [5, 5]),
            Some(insert)
        );
    }

    #[test]
    fn walk_accepts_a_relaxed_probe_whose_mates_end_inside_their_partners_umis() {
        // Template 142: each mate reads 4 bases of its partner's UMI + linker and no adapter,
        // an overlap at shift +1 with 8 matching prefix bases as its only evidence.
        let (r1, r2, insert) = noisy_read_through_with_umis(142, 64);
        let [rc_r1, rc_r2] = truseq_evidence_libraries();
        assert_eq!(
            walk_with_library(&rc_r2, &r1, &r2, isize::MIN, Some(1e-4), false, [5, 5]),
            Some(insert)
        );
        assert_eq!(
            walk_with_library(&rc_r1, &r2, &r1, isize::MIN, Some(1e-4), false, [5, 5]),
            Some(insert)
        );
    }

    #[test]
    fn prefix_match_chance_matches_the_binomial_model() {
        let chance = |mismatches, compared| PrefixMatch { mismatches, compared }.chance();
        assert_eq!(chance(0, 0), 1.0);
        assert_eq!(chance(0, 10), 0.25f64.powi(10));
        assert!((chance(1, 4) - 13.0 / 256.0).abs() < 1e-12);
        assert!((chance(12, 12) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn prefix_match_compares_each_base_of_a_short_insert_once() {
        // A 12 bp insert, shorter than the two 8 bp prefixes together.
        let molecule = make_template(12, 67);
        let (r1, r2) = synth_pair(&molecule, TRUSEQ_R1, TRUSEQ_R2, 40, 40);
        let r2_rc = rc_bytes(&r2);
        let at = |insert| PrefixMatch::new(&r1, &r2_rc, insert, [8, 8]);
        assert_eq!((at(12).mismatches, at(12).compared), (0, 12));
        assert!(at(20).mismatches > 4);
    }

    #[test]
    fn walk_does_not_read_through_a_satellite_whose_umis_read_like_it() {
        // A (GGAAT)n molecule longer than the reads, whose UMIs and linkers continue the
        // repeat. Every shift a multiple of 5 bases short passes the probe, and there the
        // bases where the partner prefixes would sit match them; but the 16 bases past the
        // insert are satellite, not adapter, so none is a read-through.
        let molecule = b"GGAAT".repeat(62);
        let (r1, r2) = synth_pair(&molecule, TRUSEQ_R1, TRUSEQ_R2, 151, 151);
        let [rc_r1, rc_r2] = truseq_evidence_libraries();
        for (lib, fwd, rc) in [(&rc_r2, &r1, &r2), (&rc_r1, &r2, &r1)] {
            let found = walk_with_library(lib, fwd, rc, isize::MIN, Some(1e-4), false, [5, 5]);
            assert!(found.is_none_or(|insert| insert >= 151), "{found:?}");
        }
    }

    #[test]
    fn screen_is_unavailable_when_a_probe_is_shorter_than_16_bases() {
        let r1 = vec![b'A'; 100];
        let r2_rc = vec![b'A'; 100];
        let mut screen = ShiftScreen::default();
        // 12 bp minimum overlap: the most negative shift probes only 12 bases.
        assert!(!screen.ensure(&r1, &r2_rc, 88, 0.10, 64));
        screen.reset();
        assert!(screen.ensure(&r1, &r2_rc, 84, 0.10, 64));
    }

    #[test]
    fn build_adapter_set_from_kit() {
        let set = build_adapter_set(&[], &None, &["truseq".to_string()], 2).unwrap();
        assert!(!set.r1.is_empty());
        assert!(!set.r2.is_empty());
        assert!(set.r1.iter().any(|a| a.bytes == b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"));
        assert!(set.r2.iter().any(|a| a.bytes == b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"));
    }

    #[test]
    fn build_adapter_set_explicit_sequences_lowercase_normalized() {
        let set =
            build_adapter_set(&["agat".to_string(), "cgat".to_string()], &None, &[], 2).unwrap();
        let r1_bytes: Vec<Vec<u8>> = set.r1.iter().map(|a| a.bytes.clone()).collect();
        let r2_bytes: Vec<Vec<u8>> = set.r2.iter().map(|a| a.bytes.clone()).collect();
        assert_eq!(r1_bytes, vec![b"AGAT".to_vec()]);
        assert_eq!(r2_bytes, vec![b"CGAT".to_vec()]);
    }

    #[test]
    fn build_adapter_set_dedupes() {
        // truseq + explicit same seq → one entry each
        let set = build_adapter_set(
            &["AGATCGGAAGAGCACACGTCTGAACTCCAGTCA".to_string()],
            &None,
            &["truseq".to_string()],
            1,
        )
        .unwrap();
        let count =
            set.r1.iter().filter(|a| a.bytes == b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA").count();
        assert_eq!(count, 1);
    }

    #[test]
    fn build_adapter_set_classifies_pure_acgt() {
        // Plain ACGT adapters should be flagged as pure_acgt = true (SIMD path-eligible).
        let set = build_adapter_set(&["AGATCGG".to_string()], &None, &[], 1).unwrap();
        assert!(set.r1.iter().all(|a| a.pure_acgt));
        // IUPAC adapters should be flagged as pure_acgt = false (scalar fallback).
        let set = build_adapter_set(&["AGANCGG".to_string()], &None, &[], 1).unwrap();
        assert!(!set.r1[0].pure_acgt);
    }

    #[test]
    fn build_adapter_set_is_empty_without_configuration() {
        let set = build_adapter_set(&[], &None, &[], 2).unwrap();
        assert!(set.is_empty());
    }

    #[test]
    fn build_adapter_set_small_rna_leaves_r2_empty() {
        // small-rna kit has no R2 adapter; leaking R1 into R2 would mis-trim PE small-RNA
        // libraries that use a distinct R2 adapter.
        let set = build_adapter_set(&[], &None, &["small-rna".to_string()], 2).unwrap();
        assert_eq!(set.r1.len(), 1);
        assert!(set.r2.is_empty());
    }

    #[test]
    fn build_adapter_set_all_unions_every_kit() {
        let set = build_adapter_set(&[], &None, &["all".to_string()], 2).unwrap();
        // TruSeq + Nextera + small-rna + AVITI + MGI gives 5 R1 entries (all distinct).
        assert_eq!(set.r1.len(), 5);
        // R2: TruSeq + Nextera + AVITI + MGI (small-rna contributes nothing to R2).
        assert_eq!(set.r2.len(), 4);
    }

    #[test]
    fn reverse_complement_iupac_codes() {
        // R(A/G) ↔ Y(C/T); S/W are self-complementary; M(A/C) ↔ K(G/T)
        assert_eq!(reverse_complement(b"RMKY"), b"RMKY");
        assert_eq!(reverse_complement(b"ARGC"), b"GCYT");
    }

    /// Scalar reference for cross-checking the SIMD kernel.
    fn ci_mismatches_scalar(a: &[u8], b: &[u8], limit: usize) -> usize {
        assert_eq!(a.len(), b.len());
        let mut count = 0;
        for (&x, &y) in a.iter().zip(b.iter()) {
            if !x.eq_ignore_ascii_case(&y) {
                count += 1;
                if count > limit {
                    return count;
                }
            }
        }
        count
    }

    #[test]
    fn ci_bounded_identical_returns_zero() {
        let a = b"ACGTACGTACGTACGT";
        assert_eq!(count_mismatches_ci_bounded(a, a, 0), 0);
        assert_eq!(count_mismatches_ci_bounded(a, a, 10), 0);
    }

    #[test]
    fn ci_bounded_case_insensitive() {
        let a = b"ACGTACGTACGTACGT";
        let b = b"acgtacgtacgtacgt";
        assert_eq!(count_mismatches_ci_bounded(a, b, 0), 0);
    }

    #[test]
    fn ci_bounded_all_mismatch_stops_early() {
        // 16 all-mismatches, limit 3 — kernel should return immediately with >3.
        let a = b"AAAAAAAAAAAAAAAA";
        let b = b"TTTTTTTTTTTTTTTT";
        let mm = count_mismatches_ci_bounded(a, b, 3);
        assert!(mm > 3, "got {mm}");
    }

    #[test]
    fn ci_bounded_empty_is_zero() {
        assert_eq!(count_mismatches_ci_bounded(b"", b"", 0), 0);
    }

    #[test]
    fn ci_bounded_sub_chunk_tail() {
        // Length 5 — only scalar tail runs.
        let a = b"AAGCT";
        let b = b"ATGCT"; // one mismatch at position 1
        assert_eq!(count_mismatches_ci_bounded(a, b, 5), 1);
        let mm = count_mismatches_ci_bounded(a, b, 0);
        assert!(mm > 0);
    }

    #[test]
    fn ci_bounded_boundary_lengths_match_scalar() {
        // Cover 0..=33 so we hit pre-chunk, full-chunk, and chunk+tail configurations.
        let base_a = b"ACGTACGTACGTACGTNNNNAAAAACCCCTGG";
        let base_b = b"ACGTACGTacgTACGTnnnnAAAATCCCCTGG"; // differs at pos 8 (T vs T) hmm let me think
        // Actually just use two similar-but-differing strings:
        for len in 0..=base_a.len() {
            let a = &base_a[..len];
            let b = &base_b[..len];
            for limit in [0, 1, 3, 5, 16, 64] {
                assert_eq!(
                    count_mismatches_ci_bounded(a, b, limit),
                    ci_mismatches_scalar(a, b, limit),
                    "len={len} limit={limit}"
                );
            }
        }
    }

    fn rc_acgt(seq: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        reverse_complement_acgt_into(seq, &mut out);
        out
    }

    #[test]
    fn rc_acgt_empty() {
        assert_eq!(rc_acgt(b""), b"");
    }

    #[test]
    fn rc_acgt_palindrome() {
        assert_eq!(rc_acgt(b"ACGT"), b"ACGT");
    }

    #[test]
    fn rc_acgt_simple_uppercase() {
        assert_eq!(rc_acgt(b"AAAA"), b"TTTT");
        assert_eq!(rc_acgt(b"CCCC"), b"GGGG");
        assert_eq!(rc_acgt(b"ACCGTTT"), b"AAACGGT");
    }

    #[test]
    fn rc_acgt_preserves_n() {
        assert_eq!(rc_acgt(b"ACNGT"), b"ACNGT");
    }

    #[test]
    fn rc_acgt_preserves_lowercase() {
        assert_eq!(rc_acgt(b"aaaa"), b"tttt");
        // aCgT is NOT a palindrome under RC with case preserved:
        //   aCgT reversed = TgCa; complementing each base gives AcGt.
        assert_eq!(rc_acgt(b"aCgT"), b"AcGt");
        assert_eq!(rc_acgt(b"nACG"), b"CGTn");
    }

    #[test]
    fn rc_acgt_exact_chunk_boundary() {
        // 16 bytes, full chunk, no tail.
        let seq = b"AAAACCCCGGGGTTTT";
        assert_eq!(rc_acgt(seq), b"AAAACCCCGGGGTTTT");
    }

    #[test]
    fn rc_acgt_one_past_chunk() {
        // 17 bytes: chunk + 1-byte tail.
        let seq = b"AAAACCCCGGGGTTTTN";
        assert_eq!(rc_acgt(seq), b"NAAAACCCCGGGGTTTT");
    }

    #[test]
    fn rc_acgt_thirty_three_bytes() {
        // Two full chunks + 1-byte tail, ensures chunk ordering in output is correct.
        let seq = b"AAAACCCCGGGGTTTTACGTACGTACGTACGTN";
        // Expected: reverse-complement of the whole string.
        // rc(AAAACCCCGGGGTTTTACGTACGTACGTACGTN)
        // = rc(N) + rc(ACGTACGTACGTACGT) + rc(AAAACCCCGGGGTTTT)
        // = N + ACGTACGTACGTACGT + AAAACCCCGGGGTTTT
        assert_eq!(rc_acgt(seq), b"NACGTACGTACGTACGTAAAACCCCGGGGTTTT");
    }

    #[test]
    fn rc_acgt_iupac_lossy_as_documented() {
        // IUPAC ambiguity codes are intentionally mapped to N in this specialized
        // kernel. Callers that need IUPAC fidelity use reverse_complement_into.
        assert_eq!(rc_acgt(b"R"), b"N");
    }

    #[test]
    fn rc_acgt_matches_scalar_on_acgt_n_inputs() {
        // On the supported alphabet, the SIMD kernel and the full scalar implementation
        // produce identical output (the scalar also keeps ACGT/N stable under RC).
        let inputs: &[&[u8]] = &[
            b"",
            b"A",
            b"AC",
            b"ACG",
            b"ACGT",
            b"ACGTN",
            b"ACGTACGTAC",
            b"ACGTACGTACGTACGT",
            b"ACGTACGTACGTACGTA",
            b"NNNNAAAACCCCGGGGTTTTacgt",
        ];
        for input in inputs {
            assert_eq!(rc_acgt(input), reverse_complement(input), "input = {:?}", input);
        }
    }

    fn tally_of(insert: usize, detections: u64) -> InsertTally {
        let mut tally = InsertTally::default();
        for _ in 0..detections {
            tally.record(insert);
        }
        tally
    }

    #[test]
    fn center_shift_is_insert_minus_r2_length() {
        let start = WalkStart::Insert(250);
        assert_eq!(start.center_shift(150), 100);
        // The same insert gives a different shift for a different R2 length.
        assert_eq!(start.center_shift(125), 125);
        assert_eq!(start.center_shift(300), -50);
    }

    #[test]
    fn center_shift_without_an_insert_is_the_ascending_walk() {
        assert_eq!(WalkStart::Estimating.center_shift(150), isize::MIN);
        assert_eq!(WalkStart::Ascending.center_shift(150), isize::MIN);
    }

    #[test]
    fn mean_insert_is_none_below_min_detections() {
        assert_eq!(tally_of(50, INSERT_ESTIMATE_MIN_DETECTIONS - 1).mean_insert(), None);
        assert_eq!(tally_of(50, INSERT_ESTIMATE_MIN_DETECTIONS).mean_insert(), Some(50));
    }

    #[test]
    fn mean_insert_rounds_to_nearest() {
        let mut tally = tally_of(100, 50);
        tally.add(tally_of(101, 50));
        assert_eq!(tally.mean_insert(), Some(101)); // 100.5 rounds up
        tally.record(100);
        assert_eq!(tally.mean_insert(), Some(100)); // 100.495
    }

    const TRUSEQ_R2: &[u8] = crate::adapter_db::TRUSEQ.seq_r2.unwrap();

    /// A pair whose overlap is accepted at a 40 bp insert, R1 reading `r1_tail` and R2
    /// `r2_tail` past it.
    fn mates_reading_past_40bp_insert(r1_tail: &[u8], r2_tail: &[u8]) -> [Vec<u8>; 2] {
        let molecule = make_template(40, 3);
        [(molecule.clone(), r1_tail), (rc_bytes(&molecule), r2_tail)].map(|(mut seq, tail)| {
            seq.extend_from_slice(tail);
            seq
        })
    }

    /// The votes of one pair (see [`mates_reading_past_40bp_insert`]).
    fn votes_of(r1_tail: &[u8], r2_tail: &[u8]) -> KitVotes {
        let mut votes = KitVotes::default();
        let mates = mates_reading_past_40bp_insert(r1_tail, r2_tail);
        votes.record(&mates.each_ref().map(Vec::as_slice), 40);
        votes
    }

    /// Votes of the given count for each named kit, none for the rest.
    fn kit_votes(counts: &[(&str, u64)]) -> KitVotes {
        let mut votes = KitVotes::default();
        for &(name, count) in counts {
            votes.0[ALL_KITS.iter().position(|kit| kit.name == name).unwrap()] = count;
        }
        votes
    }

    /// Names of the kits `votes` keeps, or `None` to keep every kit.
    fn kept_kit_names(votes: KitVotes) -> Option<Vec<&'static str>> {
        votes.kept_kits().map(|kept| {
            ALL_KITS.iter().zip(kept).filter(|&(_, kept)| kept).map(|(kit, _)| kit.name).collect()
        })
    }

    /// `seq` with the bases at `positions` changed.
    fn with_mismatches(seq: &[u8], positions: &[usize]) -> Vec<u8> {
        let mut seq = seq.to_vec();
        for &i in positions {
            seq[i] = if seq[i] == b'A' { b'C' } else { b'A' };
        }
        seq
    }

    /// Which kits to keep, indexed as [`ALL_KITS`]: the named ones.
    fn kits_named(names: &[&str]) -> [bool; ALL_KITS.len()] {
        let mut kept_kits = [false; ALL_KITS.len()];
        for (keep, kit) in kept_kits.iter_mut().zip(ALL_KITS) {
            *keep = names.contains(&kit.name);
        }
        kept_kits
    }

    /// The R1 and R2 prefixes of the library `prefixes` builds, for a walk that
    /// reverse-complements R2, keeping the named kits.
    fn library_prefixes(
        prefixes: &EvidencePrefixes,
        kept: &[&str],
    ) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
        let [_, library] = prefixes.libraries(&kits_named(kept));
        (library.r1_prefixes, library.r2_prefixes)
    }

    fn user_adapters_of_kits(kits: &[&str]) -> AdapterSet {
        let kits: Vec<String> = kits.iter().map(|kit| kit.to_string()).collect();
        build_adapter_set(&[], &None, &kits, 2).unwrap()
    }

    #[test]
    fn votes_are_reported_by_kit() {
        let votes = kit_votes(&[("truseq", 300), ("mgi", 2)]);
        let counts: Vec<_> = ALL_KITS.iter().map(|kit| kit.name).zip(votes.by_kit()).collect();
        let expected =
            [("truseq", 300), ("nextera", 0), ("small-rna", 0), ("aviti", 0), ("mgi", 2)];
        assert_eq!(counts, expected);
    }

    #[test]
    fn an_invalid_fasta_base_is_reported_with_its_sequence() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("adapters.fa");
        std::fs::write(&path, ">a\nACGTZA\n").unwrap();
        let error = load_adapter_fasta_with_names(&path).unwrap_err().to_string();
        assert!(error.ends_with("invalid base 'Z' at position 4 (sequence ACGTZA)"), "{error}");
    }

    #[test]
    fn a_tail_within_two_mismatches_of_a_kits_adapter_votes_for_that_kit() {
        let votes = votes_of(&with_mismatches(TRUSEQ_R1, &[3, 9]), b"");
        assert_eq!(votes, kit_votes(&[("truseq", 1)]));
    }

    #[test]
    fn a_tail_three_mismatches_from_every_adapter_doesnt_vote() {
        assert_eq!(votes_of(&with_mismatches(TRUSEQ_R1, &[3, 9, 12]), b"").total(), 0);
    }

    #[test]
    fn a_tail_shorter_than_16_bases_doesnt_vote() {
        assert_eq!(votes_of(&TRUSEQ_R1[..15], b"").total(), 0);
    }

    #[test]
    fn an_r2_tail_votes_against_each_kits_r2_adapter() {
        // TruSeq's R1 adapter differs from its R2 adapter in 3 of their first 16 bases.
        assert_eq!(votes_of(b"", &TRUSEQ_R1[..16]).total(), 0);
        assert_eq!(votes_of(b"", &TRUSEQ_R2[..16]), kit_votes(&[("truseq", 1)]));
    }

    #[test]
    fn a_pair_whose_mates_both_read_one_kits_adapters_votes_once() {
        assert_eq!(votes_of(TRUSEQ_R1, TRUSEQ_R2), kit_votes(&[("truseq", 1)]));
    }

    #[test]
    fn built_in_adapters_for_a_mate_differ_in_more_than_twice_the_vote_mismatches() {
        let sides: [Vec<&[u8]>; 2] = [
            ALL_KITS.iter().map(|kit| kit.seq_r1).collect(),
            ALL_KITS.iter().filter_map(|kit| kit.seq_r2).collect(),
        ];
        for adapters in sides {
            for (i, a) in adapters.iter().enumerate() {
                assert!(a.len() >= ADAPTER_EVIDENCE_PROBE_LEN);
                for b in &adapters[i + 1..] {
                    let differing = (0..ADAPTER_EVIDENCE_PROBE_LEN).filter(|&j| a[j] != b[j]);
                    assert!(differing.count() > 2 * KIT_VOTE_MAX_MISMATCHES);
                }
            }
        }
    }

    #[test]
    fn every_kit_is_kept_with_too_few_votes() {
        assert_eq!(kept_kit_names(kit_votes(&[("truseq", KIT_PRUNE_MIN_VOTES - 1)])), None);
    }

    #[test]
    fn kits_with_at_least_one_percent_of_the_votes_are_kept() {
        let votes = kit_votes(&[("truseq", 99), ("nextera", 1)]);
        assert_eq!(kept_kit_names(votes), Some(vec!["truseq", "nextera"]));
    }

    #[test]
    fn kits_with_under_one_percent_of_the_votes_are_left_out() {
        let votes = kit_votes(&[("truseq", 199), ("nextera", 1)]);
        assert_eq!(kept_kit_names(votes), Some(vec!["truseq"]));
    }

    #[test]
    fn a_library_without_a_kit_has_none_of_its_prefixes() {
        let prefixes = EvidencePrefixes::new(&AdapterSet::default());
        let (r1, r2) = library_prefixes(&prefixes, &["truseq"]);
        assert_eq!(r1, [b"AGATCGGAAGAGCACA"]);
        assert_eq!(r2, [b"AGATCGGAAGAGCGTC"]);
    }

    #[test]
    fn a_library_without_a_kit_keeps_the_users_adapters_from_it() {
        let prefixes = EvidencePrefixes::new(&user_adapters_of_kits(&["truseq"]));
        let (r1, r2) = library_prefixes(&prefixes, &["nextera"]);
        assert_eq!(r1, [b"AGATCGGAAGAGCACA", b"CTGTCTCTTATACACA"]);
        assert_eq!(r2, [b"AGATCGGAAGAGCGTC", b"CTGTCTCTTATACACA"]);
    }

    #[test]
    fn the_user_covers_a_kit_only_by_giving_all_its_adapters() {
        let truseq_r1 = String::from_utf8(TRUSEQ_R1.to_vec()).unwrap();
        let r1_only = build_adapter_set(&[truseq_r1], &None, &[], 2).unwrap();
        assert!(!EvidencePrefixes::new(&r1_only).covers(&crate::adapter_db::TRUSEQ));
        let kit = user_adapters_of_kits(&["truseq"]);
        assert!(EvidencePrefixes::new(&kit).covers(&crate::adapter_db::TRUSEQ));
        // Small-RNA has no R2 adapter.
        let small_rna = user_adapters_of_kits(&["small-rna"]);
        assert!(EvidencePrefixes::new(&small_rna).covers(&crate::adapter_db::SMALL_RNA));
    }

    #[test]
    fn libraries_are_unpruned_when_every_kit_to_leave_out_is_the_users() {
        let adapters = user_adapters_of_kits(&["nextera", "small-rna", "aviti", "mgi"]);
        let votes = kit_votes(&[("truseq", KIT_PRUNE_MIN_VOTES)]);
        assert!(EvidencePrefixes::new(&adapters).pruned_libraries(&votes, 1_000).is_none());
    }

    /// A 150 bp R1 and 100 bp R2 from a 149 bp insert, so only R1 reads past the insert,
    /// by the `A` that starts TruSeq's R1 adapter. That one base matches one of every
    /// kit's R1 adapters with chance 0.76 by the evidence model, more than the 0.75
    /// (`1e-4^(1/32)`) it must not exceed; matching TruSeq's alone, 0.25.
    fn lone_1bp_r1_tail_pair() -> (Vec<u8>, Vec<u8>) {
        lone_1bp_r1_tail_pair_into(TRUSEQ_R1)
    }

    /// [`lone_1bp_r1_tail_pair`] with R1 reading the first base of `adapter`.
    fn lone_1bp_r1_tail_pair_into(adapter: &[u8]) -> (Vec<u8>, Vec<u8>) {
        synth_pair(&make_template(149, 7), adapter, b"", 150, 100)
    }

    #[test]
    fn a_lone_1bp_r1_tail_confirms_an_overlap_only_without_other_kits() {
        let (r1, r2) = lone_1bp_r1_tail_pair();
        let [_, truseq_only] =
            EvidencePrefixes::new(&AdapterSet::default()).libraries(&kits_named(&["truseq"]));
        let walk = |lib: &OverlapAdapterLibrary| {
            walk_with_library(lib, &r1, &r2, isize::MIN, Some(1e-4), false, [0, 0])
        };
        assert_eq!(walk(&default_overlap_library()), None);
        assert_eq!(walk(&truseq_only), Some(149));
    }
}
