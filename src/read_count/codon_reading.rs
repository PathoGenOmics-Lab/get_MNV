//! A codon read straight off the molecules, whatever the variant calls said.
//!
//! Every other read count in get_MNV starts from a VCF record: the reads are
//! asked about variants a caller already reported. A minority population below
//! the caller's threshold is then never asked about, however many reads carry
//! it. This reader starts from a codon instead: each molecule that observes all
//! three bases contributes the triplet it carries, and the triplets are counted.
//! A triplet is one molecule's codon, so two changes seen together here are on
//! one molecule, and two changes on different molecules are two triplets.

use crate::error::{AppError, AppResult};
use crate::variants::AlleleComponent;
use noodles::bam;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::Header;
use std::collections::{BTreeMap, HashMap};

use super::observation::{
    build_molecule_key, build_region, observed_allele_for_ref_span, observed_supports_components,
    MoleculeKey,
};

/// An indel the sample carries upstream of a codon in the same coding
/// sequence, whose length shifts the frame: a molecule that carries it reads
/// the codon's bases in another frame.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FrameIndel {
    pub position: usize,
    pub ref_allele: String,
    pub alt_allele: String,
    components: Vec<AlleleComponent>,
    /// How far a read must reach to say whether it carries the indel: its REF
    /// span and the base after it, where a longer deletion shows.
    observation_len: usize,
}

impl FrameIndel {
    /// The record as a frame-shifting indel, or `None` when its length change
    /// is a whole number of codons.
    pub fn new(position: usize, ref_allele: &str, alt_allele: &str) -> Option<Self> {
        let change = ref_allele.len().abs_diff(alt_allele.len());
        if change.is_multiple_of(3) {
            return None;
        }
        let components =
            crate::variants::decompose_allele(position, ref_allele, alt_allele).components;
        Some(Self {
            position,
            ref_allele: ref_allele.to_string(),
            alt_allele: alt_allele.to_string(),
            observation_len: crate::variants::observation_ref_len(ref_allele, &components),
            components,
        })
    }

    /// Bases the indel adds to the molecule; negative for a deletion.
    fn shift(&self) -> i64 {
        self.alt_allele.len() as i64 - self.ref_allele.len() as i64
    }

    /// What `record` says about this indel, read as the main table counts its
    /// support: `Some(true)` when it carries exactly this allele, `Some(false)`
    /// when it reads the whole span and carries something else, `None` when it
    /// does not reach far enough to tell or reads it below the quality floor.
    ///
    /// A read deleting more than the record, or inserting other bases, carries
    /// another indel. Asking only whether the record's own bases were deleted
    /// gave a molecule with a two-base deletion both that record and a one-base
    /// one at the same position, and shifts that summed to a whole codon.
    fn read_by(&self, record: &bam::Record, min_phred_quality: u8) -> Option<bool> {
        let span = self.ref_allele.len();
        let observed = observed_allele_for_ref_span(record, self.position, span)?;
        if observed.min_quality < min_phred_quality {
            return None;
        }
        let extended = (self.observation_len != span)
            .then(|| observed_allele_for_ref_span(record, self.position, self.observation_len))
            .flatten();
        let runs_on = extended
            .as_ref()
            .is_some_and(|seen| seen.deleted_positions.contains(&(self.position + span)));
        if observed.allele.eq_ignore_ascii_case(&self.alt_allele)
            && observed_supports_components(&observed, &self.components)
            && !runs_on
        {
            Some(true)
        } else {
            (self.observation_len == span || extended.is_some()).then_some(false)
        }
    }
}

/// What a molecule's reads say about one frame-shifting indel.
#[derive(Debug, Clone, Copy, Default)]
struct FrameReading {
    carried: bool,
    refuted: bool,
}

impl FrameReading {
    fn add(&mut self, carried: Option<bool>) {
        match carried {
            Some(true) => self.carried = true,
            Some(false) => self.refuted = true,
            None => {}
        }
    }
}

/// Whether a record is one the counting reads at all.
fn is_counted(record: &bam::Record, min_mapq: u8) -> bool {
    let flags = record.flags();
    if flags.is_unmapped()
        || flags.is_duplicate()
        || flags.is_secondary()
        || flags.is_supplementary()
        || flags.is_qc_fail()
    {
        return false;
    }
    record
        .mapping_quality()
        .map(|q: noodles::sam::alignment::record::MappingQuality| q.get())
        .unwrap_or(255)
        >= min_mapq
}

/// What each fragment's reads say about the frame-shifting indels, read over
/// each indel's own span. The mate that carries an indel need not reach the
/// codon downstream, and the fragment is one molecule all the same.
fn read_frame_indels_by_fragment(
    bam_reader: &mut crate::io::AlignmentReader,
    header: &Header,
    chrom: &str,
    frame_indels: &[FrameIndel],
    min_phred_quality: u8,
    min_mapq: u8,
) -> AppResult<HashMap<MoleculeKey, Vec<FrameReading>>> {
    let mut fragments: HashMap<MoleculeKey, Vec<FrameReading>> = HashMap::new();
    for (index, indel) in frame_indels.iter().enumerate() {
        let end = indel.position + indel.observation_len - 1;
        let region = build_region(chrom, indel.position, end)?;
        let mut query = bam_reader.query(header, &region).map_err(|e| {
            AppError::validation(format!(
                "Alignment query failed for {chrom}:{}-{end}: {e}",
                indel.position
            ))
        })?;
        let mut record = bam::Record::default();
        while query
            .read_record(&mut record)
            .map_err(|e| AppError::validation(format!("Alignment read error: {e}")))?
            != 0
        {
            if !is_counted(&record, min_mapq) {
                continue;
            }
            // Only a name joins two mates; a read without one is a molecule of
            // its own, read with the codon if it reaches it.
            let key = build_molecule_key(&record, true, 0);
            if !matches!(key, MoleculeKey::Fragment(_)) {
                continue;
            }
            let reading = indel.read_by(&record, min_phred_quality);
            if reading.is_some() {
                fragments
                    .entry(key)
                    .or_insert_with(|| vec![FrameReading::default(); frame_indels.len()])[index]
                    .add(reading);
            }
        }
    }
    Ok(fragments)
}

pub struct CodonReadRequest<'a> {
    pub chrom: &'a str,
    /// The codon's three genomic positions, in the order the triplet is to be
    /// written (the caller's order; for a minus-strand gene the caller
    /// complements).
    pub positions: [usize; 3],
    pub min_phred_quality: u8,
    pub min_mapq: u8,
    /// Whether the two mates of a fragment are one molecule.
    pub pair_aware: bool,
    /// The frame-shifting indels the sample calls upstream of the codon.
    pub frame_indels: &'a [FrameIndel],
}

/// What to read at a set of positions, molecule by molecule.
pub struct PositionRequest<'a> {
    pub chrom: &'a str,
    pub positions: &'a [usize],
    pub min_phred_quality: u8,
    pub min_mapq: u8,
    pub pair_aware: bool,
    pub frame_indels: &'a [FrameIndel],
}

/// The bases each molecule carries at a set of positions, in the requested
/// order, counted over the molecules that read every one of them.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PositionBases {
    /// Molecules per set of bases, among those in the reference frame.
    pub counts: BTreeMap<Vec<u8>, usize>,
    /// Molecules per set of bases, among those carrying a frame-shifting indel
    /// upstream: their bases here are not the codon the reference frame reads.
    pub shifted: BTreeMap<Vec<u8>, usize>,
    pub spanning: usize,
    pub partial: usize,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CodonTriplets {
    /// Molecules per triplet, in genomic bases in the requested order, among
    /// those in the reference frame.
    pub counts: BTreeMap<[u8; 3], usize>,
    /// The same for molecules carrying a frame-shifting indel upstream.
    pub shifted: BTreeMap<[u8; 3], usize>,
    /// Molecules that observed all three bases and were assigned a triplet.
    pub spanning: usize,
    /// Molecules that reached the codon but left a base unobserved, below the
    /// quality floor, inside an indel, or with mates that disagree on a base or
    /// on an indel upstream. A partial codon is not a triplet, and counting it
    /// as one would assert bases nobody read.
    pub partial: usize,
}

/// The base `record` aligns to reference `position`, if it reads one at or
/// above the quality floor.
///
/// Inserted bases belong to the base before them. Between two requested
/// positions they are inside the codon and leave it unread; after the last one
/// they are between codons, and the base is read as it is. Taking the base with
/// its insertion dropped a molecule carrying an insertion just after the codon,
/// and kept one carrying it just before.
fn base_at(
    record: &bam::Record,
    position: usize,
    min_phred_quality: u8,
    insertion_inside: bool,
) -> Option<u8> {
    let first: usize = record.alignment_start()?.ok()?.into();
    let ops: Vec<_> = record.cigar().iter().collect::<Result<_, _>>().ok()?;
    let mut reference = first;
    let mut query = 0usize;
    for (index, op) in ops.iter().enumerate() {
        let len = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                if (reference..reference + len).contains(&position) {
                    let offset = position - reference;
                    let inserted_after = offset + 1 == len
                        && ops
                            .get(index + 1)
                            .is_some_and(|next| next.kind() == Kind::Insertion);
                    if inserted_after && insertion_inside {
                        return None;
                    }
                    let base = record.sequence().iter().nth(query + offset)?;
                    let quality = record.quality_scores();
                    // SAM `QUAL=*` reads every base at full quality, as the
                    // rest of the counting does.
                    let quality = if quality.iter().next().is_some() {
                        quality.iter().nth(query + offset)?
                    } else {
                        u8::MAX
                    };
                    let base = base.to_ascii_uppercase();
                    return (quality >= min_phred_quality
                        && matches!(base, b'A' | b'C' | b'G' | b'T'))
                    .then_some(base);
                }
                reference += len;
                query += len;
            }
            Kind::Insertion | Kind::SoftClip => query += len,
            Kind::Deletion | Kind::Skip => {
                if (reference..reference + len).contains(&position) {
                    return None;
                }
                reference += len;
            }
            Kind::HardClip | Kind::Pad => {}
        }
    }
    None
}

/// Whether a record reaches any part of `start..=end`.
fn reaches(record: &bam::Record, start: usize, end: usize) -> bool {
    let Some(Ok(first)) = record.alignment_start() else {
        return false;
    };
    let first: usize = first.into();
    let span: usize = record
        .cigar()
        .iter()
        .filter_map(Result::ok)
        .filter(|op| op.kind().consumes_reference())
        .map(|op| op.len())
        .sum();
    first <= end && first + span.max(1) > start
}

pub fn read_codon_triplets(
    bam_reader: &mut crate::io::AlignmentReader,
    header: &Header,
    request: CodonReadRequest<'_>,
) -> AppResult<CodonTriplets> {
    let bases = read_position_bases(
        bam_reader,
        header,
        PositionRequest {
            chrom: request.chrom,
            positions: &request.positions,
            min_phred_quality: request.min_phred_quality,
            min_mapq: request.min_mapq,
            pair_aware: request.pair_aware,
            frame_indels: request.frame_indels,
        },
    )?;
    let triplets = |counts: BTreeMap<Vec<u8>, usize>| -> BTreeMap<[u8; 3], usize> {
        counts
            .into_iter()
            .map(|(key, count)| ([key[0], key[1], key[2]], count))
            .collect()
    };
    Ok(CodonTriplets {
        counts: triplets(bases.counts),
        shifted: triplets(bases.shifted),
        spanning: bases.spanning,
        partial: bases.partial,
    })
}

/// The bases each molecule carries at `positions`, molecule by molecule: the
/// same reading as [`read_codon_triplets`] for any number of positions.
pub fn read_position_bases(
    bam_reader: &mut crate::io::AlignmentReader,
    header: &Header,
    request: PositionRequest<'_>,
) -> AppResult<PositionBases> {
    let PositionRequest {
        chrom,
        positions,
        min_phred_quality,
        min_mapq,
        pair_aware,
        frame_indels,
    } = request;
    let (Some(&start), Some(&end)) = (positions.iter().min(), positions.iter().max()) else {
        return Ok(PositionBases::default());
    };
    if start == 0 {
        return Err(AppError::validation(format!(
            "Invalid codon position on {chrom}: positions are 1-based"
        )));
    }
    let fragments = if pair_aware && !frame_indels.is_empty() {
        read_frame_indels_by_fragment(
            bam_reader,
            header,
            chrom,
            frame_indels,
            min_phred_quality,
            min_mapq,
        )?
    } else {
        HashMap::new()
    };
    let region = build_region(chrom, start, end)?;
    let mut query = bam_reader.query(header, &region).map_err(|e| {
        AppError::validation(format!(
            "Alignment query failed for {chrom}:{start}-{end}: {e}"
        ))
    })?;

    struct MoleculeView {
        bases: Vec<Option<u8>>,
        conflicted: bool,
        /// What the molecule's reads say about each frame-shifting indel.
        frames: Vec<FrameReading>,
    }
    let mut views: HashMap<MoleculeKey, MoleculeView> = HashMap::new();
    let mut record_index = 0usize;
    let mut record = bam::Record::default();
    while query
        .read_record(&mut record)
        .map_err(|e| AppError::validation(format!("Alignment read error: {e}")))?
        != 0
    {
        record_index += 1;
        if !is_counted(&record, min_mapq) || !reaches(&record, start, end) {
            continue;
        }
        let read: Vec<Option<u8>> = positions
            .iter()
            .map(|&position| {
                base_at(
                    &record,
                    position,
                    min_phred_quality,
                    positions.contains(&(position + 1)),
                )
            })
            .collect();
        let view = views
            .entry(build_molecule_key(&record, pair_aware, record_index))
            .or_insert_with(|| MoleculeView {
                bases: vec![None; positions.len()],
                conflicted: false,
                frames: vec![FrameReading::default(); frame_indels.len()],
            });
        for (slot, base) in view.bases.iter_mut().zip(read) {
            if let Some(base) = base {
                if slot.is_some_and(|seen| seen != base) {
                    view.conflicted = true;
                }
                *slot = Some(base);
            }
        }
        for (reading, indel) in view.frames.iter_mut().zip(frame_indels) {
            reading.add(indel.read_by(&record, min_phred_quality));
        }
    }

    let mut observed = PositionBases::default();
    for (key, mut view) in views {
        if let Some(mates) = fragments.get(&key) {
            for (reading, mate) in view.frames.iter_mut().zip(mates) {
                reading.carried |= mate.carried;
                reading.refuted |= mate.refuted;
            }
        }
        // Reads of one molecule that disagree on an indel leave its frame
        // unknown, as mates that disagree on a base leave the base unread.
        let frame_unknown = view
            .frames
            .iter()
            .any(|reading| reading.carried && reading.refuted);
        let complete: Option<Vec<u8>> = view.bases.iter().copied().collect();
        match complete {
            Some(bases) if !view.conflicted && !frame_unknown => {
                let shift: i64 = view
                    .frames
                    .iter()
                    .zip(frame_indels)
                    .filter(|(reading, _)| reading.carried)
                    .map(|(_, indel)| indel.shift())
                    .sum();
                let counts = if shift % 3 == 0 {
                    &mut observed.counts
                } else {
                    &mut observed.shifted
                };
                *counts.entry(bases).or_insert(0) += 1;
                observed.spanning += 1;
            }
            _ => observed.partial += 1,
        }
    }
    Ok(observed)
}
