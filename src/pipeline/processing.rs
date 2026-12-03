//! Per-contig parallel processing: variant annotation, BAM read counting,
//! LRU cache, and output emission.
//!
//! Input parsing and per-gene read support live in submodules; this file owns
//! the worker state types and the per-contig orchestration (`process_contig`)
//! plus output emission.

use super::summary::{summarize_contig_variants, ContigSummary};
use crate::cli::Args;
use crate::error::{AppError, AppResult, ErrorCode};
use crate::io::{self, ReferenceMap, VcfPosition};
use crate::output;
use crate::read_count::{self, RegionObservationCache};
use crate::variants::{self, Gene, VariantInfo, VariantType};
use log::info;
use lru::LruCache;
use noodles::sam::Header;
use rayon::prelude::*;
use std::collections::HashMap;
use std::num::NonZeroUsize;
use std::sync::Arc;

mod inputs;
mod read_support;

pub(crate) use inputs::{parse_inputs, resolve_variant_input_format};
use read_support::{
    annotate_declared_phase, append_supported_phased_indel_haplotypes, apply_read_summary,
    compute_frameshift_phasing, count_gene_variant_reads, count_indel_reads_into,
};

/// Everything one run reads before annotating. What a cohort's samples share
/// is held behind an `Arc`, so each sample's copy is the same one.
#[derive(Debug)]
pub(crate) struct ParsedInputs {
    pub(crate) base_name: String,
    pub(crate) references: Arc<ReferenceMap>,
    pub(crate) snp_by_contig: HashMap<String, Vec<VcfPosition>>,
    pub(crate) contigs: Vec<String>,
    pub(crate) command_line: String,
    pub(crate) preloaded_gff: Option<Arc<HashMap<String, Vec<Gene>>>>,
    pub(crate) original_info_headers: Arc<Vec<String>>,
    pub(crate) catalogue: Option<Arc<crate::variants::catalogue::Catalogue>>,
}

/// How one sample's run goes: with the inputs a cohort shares, if it is part
/// of one, and with its genes spread over the thread pool or one after another
/// on its own thread, which is how a cohort running its samples side by side
/// keeps each sample's log lines on that sample's thread.
#[derive(Clone, Copy)]
pub(crate) struct SampleRun<'a> {
    pub(crate) shared: Option<&'a super::shared::SharedInputs>,
    pub(crate) parallel_genes: bool,
}

impl SampleRun<'_> {
    /// A run on its own, as every run but a cohort's is.
    pub(crate) fn alone() -> Self {
        SampleRun {
            shared: None,
            parallel_genes: true,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct RegionCacheKey {
    contig: String,
    start: usize,
    end: usize,
    positions: Vec<usize>,
    min_mapq: u8,
}

struct WorkerState {
    bam: Option<crate::io::AlignmentReader>,
    bam_header: Option<Header>,
    region_cache: LruCache<RegionCacheKey, RegionObservationCache>,
}

#[derive(Default)]
struct WorkerResult {
    variants: Vec<VariantInfo>,
    region_cache_hits: usize,
    region_cache_misses: usize,
}

struct PhasedIndelInputs<'a, 'r> {
    contig: &'a str,
    gene: &'a Gene,
    reference: &'a io::Reference<'r>,
    snp_list: &'a [VcfPosition],
    genetic_code: crate::genetic_code::GeneticCode,
}

pub(crate) fn sort_variants(variants: &mut [VariantInfo]) {
    variants.sort_by(|a, b| {
        let a_min = a.positions.iter().copied().min().unwrap_or(usize::MAX);
        let b_min = b.positions.iter().copied().min().unwrap_or(usize::MAX);
        a.chrom
            .cmp(&b.chrom)
            .then_with(|| a_min.cmp(&b_min))
            .then_with(|| a.positions.cmp(&b.positions))
            .then_with(|| a.variant_type.cmp(&b.variant_type))
            .then_with(|| a.gene.cmp(&b.gene))
    });
}

pub(crate) fn reclassify_generic_as_validation(error: AppError) -> AppError {
    if error.code == ErrorCode::Generic {
        AppError::validation(error.message)
    } else {
        error
    }
}

fn annotate_variants_for_gene(
    gene: &Gene,
    snp_list: &[VcfPosition],
    reference: &io::Reference,
    contig: &str,
    genetic_code: crate::genetic_code::GeneticCode,
    indel_config: &variants::IndelAnnotationConfig,
    phasing: &variants::FrameshiftPhasing,
) -> Vec<VariantInfo> {
    // A non-coding transcript has no reading frame, so translating it would
    // invent amino-acid changes for something that is never translated. Report
    // its variants against the gene as non_coding_transcript_exon_variant.
    if !gene.biotype.is_coding() {
        return snp_list
            .iter()
            .filter(|snp| io::gene_overlaps_variant(gene, snp))
            .map(|snp| {
                variants::build_non_coding_variant(
                    contig,
                    snp,
                    &gene.name,
                    variants::NonCodingReason::NonCodingTranscript,
                )
            })
            .collect();
    }
    variants::get_mnv_variants_for_gene_with_config(
        gene,
        snp_list,
        reference,
        contig,
        genetic_code,
        indel_config,
        phasing,
    )
}

/// Count BAM read support for intergenic variants. These fall outside every
/// gene, so the per-gene counting loop never reaches them. Intergenic SNPs are
/// counted so they can be filtered by their real support like any other SNP;
/// intergenic indels are left uncounted (as elsewhere).
///
/// Nearby intergenic SNPs are grouped into bounded windows and counted from a
/// single region observation cache per window, so clustered sites share one BAM
/// query instead of one query each. The window span and position count are
/// capped so memory stays bounded when sites are dense; distant sites simply
/// fall into separate windows.
/// First gene whose intron places this variant in a splice region, with the
/// splice consequence. The variant's anchor position is tested; only multi-exon
/// transcript models have internal junctions, so single-feature (prokaryotic)
/// annotations never match.
fn splice_site_for_variant<'a>(
    genes: impl IntoIterator<Item = &'a Gene>,
    positions: &[usize],
) -> Option<(String, crate::variants::SpliceConsequence)> {
    genes.into_iter().find_map(|gene| {
        positions
            .iter()
            .filter_map(|&position| {
                variants::splice::splice_consequence_for_position(gene, position)
            })
            .max_by_key(|consequence| consequence.severity())
            .map(|consequence| (gene.name.clone(), consequence))
    })
}

/// First gene with a real intron containing this variant. Only reached when the
/// variant is not in any CDS and not at a splice site, so it describes a variant
/// sitting deep inside an intron.
fn intron_for_variant<'a>(
    genes: impl IntoIterator<Item = &'a Gene>,
    positions: &[usize],
) -> Option<String> {
    genes
        .into_iter()
        .find(|gene| {
            positions
                .iter()
                .any(|&position| variants::splice::is_intronic_position(gene, position))
        })
        .map(|gene| gene.name.clone())
}

/// How a single base that no gene annotated is accounted for.
#[derive(Debug, Clone, PartialEq, Eq)]
enum FallbackClass {
    Splice(String, crate::variants::SpliceConsequence),
    Intron(String),
    NonCoding(String),
    Intergenic,
}

/// Whether the gene's coding span covers this single base.
fn gene_contains_position(gene: &Gene, position: usize) -> bool {
    if gene.cds_segments.is_empty() {
        return position >= gene.start && position <= gene.end;
    }
    gene.cds_segments
        .iter()
        .any(|segment| position >= segment.start && position <= segment.end)
}

/// Drop the entries of a fallback row whose change some gene already annotated.
///
/// The fallback runs for a record no gene fully covered, and it used to rebuild
/// the whole record. A record straddling a gene's edge, `74 AAC>GGT` on a gene
/// ending at 75, then produced a second row repeating 74 and 75 with a
/// contradictory "Unknown" call and claiming base 76 for a gene that ends before
/// it. Only the parts nobody annotated belong in this row.
fn retain_unannotated_entries(
    variant: &mut VariantInfo,
    annotated: &std::collections::HashSet<&str>,
) -> bool {
    retain_entries(variant, |position, reference, alternate| {
        !annotated.contains(format!("SNV:{position}:{reference}>{alternate}").as_str())
    })
}

/// Keep only the entries of a row the predicate accepts, and say whether any
/// survived.
fn retain_entries(
    variant: &mut VariantInfo,
    keep_entry: impl Fn(usize, &str, &str) -> bool,
) -> bool {
    if variant.positions.len() != variant.ref_bases.len()
        || variant.positions.len() != variant.base_changes.len()
        || variant.positions.len() < 2
    {
        return true;
    }
    let keep: Vec<bool> = (0..variant.positions.len())
        .map(|index| {
            keep_entry(
                variant.positions[index],
                &variant.ref_bases[index],
                &variant.base_changes[index],
            )
        })
        .collect();
    if keep.iter().all(|kept| *kept) {
        return true;
    }
    if keep.iter().all(|kept| !*kept) {
        return false;
    }
    let mut index = 0;
    variant.positions.retain(|_| {
        index += 1;
        keep[index - 1]
    });
    let mut index = 0;
    variant.ref_bases.retain(|_| {
        index += 1;
        keep[index - 1]
    });
    let mut index = 0;
    variant.base_changes.retain(|_| {
        index += 1;
        keep[index - 1]
    });
    if variant.positions.len() == 1 {
        variant.variant_type = VariantType::Snp;
    }
    let kept: std::collections::BTreeSet<usize> = variant.positions.iter().copied().collect();
    variant.event_components.retain(|label| {
        label
            .split(':')
            .nth(1)
            .and_then(|value| value.split('-').next())
            .and_then(|value| value.parse::<usize>().ok())
            .is_none_or(|position| kept.contains(&position))
    });
    variant.snp_aa_changes = vec!["-".to_string(); variant.positions.len()];
    variant.snp_aa_changes_local = vec!["-".to_string(); variant.positions.len()];
    true
}

fn count_intergenic_variant_reads(
    args: &Args,
    contig: &str,
    variants: &mut [VariantInfo],
) -> AppResult<()> {
    const MAX_WINDOW_SPAN: usize = 50_000;
    const MAX_WINDOW_POSITIONS: usize = 256;

    let bam_path = match args.bam_file.as_ref() {
        Some(path) => path,
        None => return Ok(()),
    };

    // Where each substitution row's change actually happens, which is not always
    // where its record starts. A left-padded record such as `350 AA>AG` changes
    // base 351, and counting at 350 with the raw ALT took the padding base as
    // the alternate: that base is the reference, so every read scored as support
    // and the row reported full frequency for a change most reads do not carry.
    // The gene path never had this because its positions come from the
    // decomposed components; these rows now use the same source.
    let substitution_sites: Vec<(usize, Vec<usize>, Vec<String>)> = variants
        .iter()
        .enumerate()
        .filter(|(_, v)| matches!(v.variant_type, VariantType::Snp | VariantType::Mnv))
        .filter_map(|(i, v)| {
            let components: Vec<_> = v
                .event_components
                .iter()
                .filter_map(|label| variants::parse_component_label(label))
                .filter(|c| c.kind == variants::AlleleComponentKind::Snp)
                .collect();
            // A multi-base substitution outside a CDS used to match neither this
            // selector nor the indel one, so it reached no counter at all and a
            // threshold then read its absent counts as zero and deleted the row.
            // Guard on the shape the counts will be attached to rather than on
            // how many bases changed.
            if components.is_empty() || components.len() != v.positions.len() {
                return None;
            }
            Some((
                i,
                components.iter().map(|c| c.position).collect(),
                components.iter().map(|c| c.alt_allele.clone()).collect(),
            ))
        })
        .collect();
    let mut snp_indices: Vec<usize> = substitution_sites.iter().map(|(i, _, _)| *i).collect();
    let site_of: std::collections::HashMap<usize, (Vec<usize>, Vec<String>)> = substitution_sites
        .into_iter()
        .map(|(i, positions, alts)| (i, (positions, alts)))
        .collect();
    // Indels outside every feature reached no counter at all, so the row went
    // out claiming `Event Reads = 0` at `Event Depth = 0` for an allele every
    // read might carry. They are counted here, one at a time, because the
    // window cache only understands single-position substitutions.
    let indel_indices: Vec<usize> = variants
        .iter()
        .enumerate()
        .filter(|(_, v)| v.variant_type == VariantType::Indel && !v.positions.is_empty())
        .map(|(i, _)| i)
        .collect();
    if snp_indices.is_empty() && indel_indices.is_empty() {
        return Ok(());
    }
    snp_indices.sort_by_key(|i| site_of[i].0[0]);

    let (mut reader, header) =
        io::AlignmentReader::open(bam_path, &args.fasta_file).map_err(|e| {
            AppError::validation(format!(
                "Failed to open '{bam_path}' for intergenic read counting: {e}"
            ))
        })?;

    let mut start = 0usize;
    while start < snp_indices.len() {
        let window_start_pos = site_of[&snp_indices[start]].0[0];
        let mut end = start + 1;
        while end < snp_indices.len()
            && end - start < MAX_WINDOW_POSITIONS
            && site_of[&snp_indices[end]].0[0].saturating_sub(window_start_pos) <= MAX_WINDOW_SPAN
        {
            end += 1;
        }

        let window = &snp_indices[start..end];
        // Every position the window's rows will be counted at, not just the one
        // each row starts on: a multi-base substitution needs all of its bases
        // in the cache or the count fails outright.
        let mut positions: Vec<usize> = window
            .iter()
            .flat_map(|i| site_of[i].0.iter().copied())
            .collect();
        positions.sort_unstable();
        positions.dedup();
        let region_end_pos = positions.last().copied().unwrap_or(window_start_pos);

        let cache = read_count::build_region_observation_cache(
            &mut reader,
            &header,
            contig,
            window_start_pos,
            region_end_pos,
            &positions,
            args.min_mapq,
        )
        .map_err(|e| {
            AppError::validation(format!(
                "Failed building read cache for intergenic window {contig}:{window_start_pos}-{region_end_pos}: {e}"
            ))
        })?;

        for &i in window {
            let (site_positions, site_alts) = &site_of[&i];
            let summary = read_count::count_reads_from_cache(
                &cache,
                site_positions,
                site_alts,
                args.min_quality,
                !args.count_mates_separately,
            )
            .map_err(|e| {
                AppError::validation(format!(
                    "Failed counting reads for intergenic position {contig}:{}: {e}",
                    variants[i].positions[0]
                ))
            })?;
            apply_read_summary(&mut variants[i], summary);
        }

        start = end;
    }

    for &i in &indel_indices {
        count_indel_reads_into(
            &mut reader,
            &header,
            args,
            contig,
            "outside any annotated feature",
            &mut variants[i],
        )?;
    }
    Ok(())
}

/// Every gene of a contig, with or without a record near it: what the catalogue
/// is placed against, since an entry can name a gene the variant input never
/// touched.
fn every_gene_of_contig(
    args: &Args,
    contig: &str,
    parsed: &ParsedInputs,
    run: SampleRun<'_>,
) -> AppResult<Vec<Gene>> {
    Ok(match parsed.preloaded_gff.as_deref() {
        Some(by_contig) => by_contig.get(contig).cloned().unwrap_or_default(),
        None => match run.shared {
            Some(shared) => shared.contig_genes(args, None, contig),
            None => io::load_all_tsv_genes(args.genes_file(), contig),
        }
        .map_err(reclassify_generic_as_validation)?,
    })
}

/// The genes the annotation places on `contig` by name: a GFF's, or the TSV
/// rows that name it. For a contig the variant input has no record on, where a
/// TSV row naming no contig cannot be placed.
fn genes_named_on_contig(
    args: &Args,
    contig: &str,
    parsed: &ParsedInputs,
    run: SampleRun<'_>,
) -> AppResult<Vec<Gene>> {
    if let Some(by_contig) = parsed.preloaded_gff.as_deref() {
        return Ok(by_contig.get(contig).cloned().unwrap_or_default());
    }
    let rows = match run.shared {
        Some(shared) => shared.tsv_rows(args),
        None => io::annotation::read_tsv_gene_rows(args.genes_file()).map(Arc::new),
    }
    .map_err(reclassify_generic_as_validation)?;
    Ok(io::annotation::genes_naming(&rows, contig))
}

fn should_count_codon_residues(args: &Args) -> bool {
    args.bam_file.is_some() && !args.dry_run && !args.keep_unphased_codon_matches
}

/// For every row of several substitutions that a catalogue entry matches, the
/// amino acids the molecules carry at its codon, read from all three bases of
/// the codon on each molecule: what withholding one of its readings rests on.
///
/// Only those rows are read. Every other row's matches stand however its
/// molecules look, and reading every row of several substitutions was one BAM
/// query each, five times the run of a typical sample. Returns how many rows
/// were read.
fn count_codon_residues(
    args: &Args,
    contig: &str,
    genes: &[Gene],
    variants: &mut [VariantInfo],
    sequence: &str,
    genetic_code: crate::genetic_code::GeneticCode,
) -> AppResult<usize> {
    use crate::variants::catalogue_codons;
    let Some(bam_path) = args.bam_file.as_ref() else {
        return Ok(0);
    };
    let mut reader: Option<(io::AlignmentReader, Header)> = None;
    let mut read = 0usize;
    for variant in variants.iter_mut() {
        let annotations = &variant.annotations;
        let matched = !annotations.catalogue.is_empty()
            || !annotations.catalogue_withheld.is_empty()
            || annotations
                .catalogue_bases
                .iter()
                .any(|base| !base.is_empty())
            || annotations
                .catalogue_bases_withheld
                .iter()
                .any(|base| !base.is_empty());
        if variant.positions.len() < 2 || !matched {
            continue;
        }
        let Some(&first) = variant.positions.first() else {
            continue;
        };
        // The gene object whose codon holds every base of the row.
        let Some((gene, codon, positions)) = genes
            .iter()
            .filter(|gene| gene.name == variant.gene && gene.biotype.is_coding())
            .find_map(|gene| {
                let (codon, positions) = variants::codon_holding(gene, first)?;
                variant
                    .positions
                    .iter()
                    .all(|position| positions.contains(position))
                    .then_some((gene, codon, positions))
            })
        else {
            continue;
        };
        let reference: Option<Vec<u8>> = positions
            .iter()
            .map(|&p| sequence.as_bytes().get(p - 1).map(u8::to_ascii_uppercase))
            .collect();
        let Some(reference) = reference
            .as_deref()
            .and_then(|bases| catalogue_codons::coding_codon(gene, bases))
        else {
            continue;
        };
        if reader.is_none() {
            reader = Some(
                io::AlignmentReader::open(bam_path, &args.fasta_file).map_err(|e| {
                    AppError::validation(format!("Failed to open '{bam_path}': {e}"))
                })?,
            );
        }
        let (bam, header) = reader.as_mut().expect("opened above");
        let observed = crate::read_count::read_position_bases(
            bam,
            header,
            crate::read_count::PositionRequest {
                chrom: contig,
                positions: &positions,
                min_phred_quality: args.min_quality,
                min_mapq: args.min_mapq,
                pair_aware: !args.count_mates_separately,
                frame_indels: &[],
            },
        )?;
        let mut residues = crate::variants::linkage::CodonResidues {
            spanning: observed.spanning,
            ..Default::default()
        };
        for (bases, &count) in observed.counts.iter().chain(&observed.shifted) {
            if let Some(coding) = catalogue_codons::coding_codon(gene, bases) {
                *residues
                    .molecules
                    .entry(catalogue_codons::codon_residue(
                        gene,
                        codon,
                        coding,
                        reference,
                        genetic_code,
                    ))
                    .or_default() += count;
            }
        }
        variant.annotations.codon_residues = Some(residues);
        read += 1;
    }
    Ok(read)
}

/// The frame-shifting indels among `records` that lie wholly in `gene`'s coding
/// sequence before codon `codon`: a molecule carrying one reads that codon's
/// bases in another frame, and they are not the codon there.
///
/// A record that changes a base beside its indel (`GCA>T`, a substitution and
/// a two-base deletion) shifts the frame by its net length as much as a plain
/// indel does, and is taken when every part of it lies before the codon.
fn frame_indels_before(
    gene: &Gene,
    codon: usize,
    records: &[VcfPosition],
) -> Vec<crate::read_count::FrameIndel> {
    let first = 3 * codon - 2;
    records
        .iter()
        .filter_map(|record| {
            let indel = crate::read_count::FrameIndel::new(
                record.record_start,
                &record.ref_allele,
                &record.alt_allele,
            )?;
            let event = record.event();
            // Whether a part that changes the length is in the coding sequence.
            let mut coding_indel = false;
            let before = event
                .components
                .iter()
                .all(|component| match component.kind {
                    variants::AlleleComponentKind::Deletion => {
                        let last = component.position + component.ref_allele.len() - 1;
                        let coding: Vec<usize> = (component.position..=last)
                            .filter_map(|position| variants::coding_number(gene, position))
                            .collect();
                        coding_indel |= !coding.is_empty();
                        coding.iter().all(|&n| n < first)
                    }
                    // Between two coding bases, and before the codon's first.
                    variants::AlleleComponentKind::Insertion => {
                        let position = component.position;
                        match (
                            variants::coding_number(gene, position),
                            variants::coding_number(gene, position + 1),
                        ) {
                            (Some(a), Some(b)) => {
                                coding_indel = true;
                                a.max(b) <= first
                            }
                            _ => false,
                        }
                    }
                    variants::AlleleComponentKind::Snp => {
                        variants::coding_number(gene, component.position).is_none_or(|n| n < first)
                    }
                    _ => false,
                });
            (before && coding_indel).then_some(indel)
        })
        .collect()
}

/// `--read-catalogue-codons`: every codon a catalogue protein entry names on
/// this contig, read from the molecules, and the codon alleles they carry.
///
/// `called` says whether the variant input has records on the contig. Where it
/// has none, only the genes the annotation names on the contig are read.
pub(crate) fn read_catalogue_codons(
    args: &Args,
    contig: &str,
    parsed: &ParsedInputs,
    genetic_code: crate::genetic_code::GeneticCode,
    run: SampleRun<'_>,
    called: bool,
) -> AppResult<Vec<crate::variants::catalogue_codons::CodonAllele>> {
    use crate::variants::catalogue_codons::{catalogue_codons, codon_alleles, AlleleFloor};
    let (Some(catalogue), Some(bam_path)) = (parsed.catalogue.as_deref(), args.bam_file.as_ref())
    else {
        return Ok(Vec::new());
    };
    let reference = io::reference_for_chrom(&parsed.references, contig)
        .map_err(reclassify_generic_as_validation)?;
    let genes = if called {
        every_gene_of_contig(args, contig, parsed, run)?
    } else {
        genes_named_on_contig(args, contig, parsed, run)?
    };
    let codons = catalogue_codons(catalogue, &genes);
    if codons.is_empty() {
        return Ok(Vec::new());
    }
    let (mut reader, header) = io::AlignmentReader::open(bam_path, &args.fasta_file)
        .map_err(|e| AppError::validation(format!("Failed to open '{bam_path}': {e}")))?;
    // A FASTA can carry contigs the reads were never aligned to, a plasmid
    // left out of the mapping: there is nothing to read there, and asking the
    // BAM for it stopped the run and took every output with it.
    if !header.reference_sequences().contains_key(contig.as_bytes()) {
        log::warn!(
            "Contig '{contig}' -> not in the header of '{bam_path}': its {} catalogue codon(s) \
             were not read",
            codons.len()
        );
        return Ok(Vec::new());
    }
    let floor = AlleleFloor {
        min_frequency: args.catalogue_codon_min_freq,
        min_molecules: args.catalogue_codon_min_reads,
    };
    let records = parsed
        .snp_by_contig
        .get(contig)
        .map(Vec::as_slice)
        .unwrap_or_default();
    // Re-anchored as the main table reads them: an insertion written against
    // the base after it (`31 A>TA`) is the one written `30 C>CT`, and only the
    // second is read forward from the base it follows.
    let (records, _) = io::left_anchor_insertions(records, &reference);
    let mut alleles = Vec::new();
    for codon in &codons {
        let frame_indels = frame_indels_before(&genes[codon.gene], codon.codon, &records);
        let triplets = crate::read_count::read_codon_triplets(
            &mut reader,
            &header,
            crate::read_count::CodonReadRequest {
                chrom: contig,
                positions: codon.positions,
                min_phred_quality: args.min_quality,
                min_mapq: args.min_mapq,
                pair_aware: !args.count_mates_separately,
                frame_indels: &frame_indels,
            },
        )?;
        alleles.extend(codon_alleles(
            contig,
            &genes[codon.gene],
            codon,
            &triplets,
            reference.sequence,
            genetic_code,
            catalogue,
            floor,
        ));
    }
    info!(
        "Contig '{contig}' -> {} catalogue codon(s) read from the molecules, {} codon allele(s) \
         at or above {} of the spanning molecules and {} molecule(s)",
        codons.len(),
        alleles.len(),
        args.catalogue_codon_min_freq,
        args.catalogue_codon_min_reads
    );
    Ok(alleles)
}

pub(crate) fn process_contig(
    args: &Args,
    contig: &str,
    parsed: &ParsedInputs,
    genetic_code: crate::genetic_code::GeneticCode,
    run: SampleRun<'_>,
) -> AppResult<(Vec<VariantInfo>, ContigSummary)> {
    let preloaded_gff = parsed.preloaded_gff.as_deref();
    let catalogue = parsed.catalogue.as_deref();
    let reference = io::reference_for_chrom(&parsed.references, contig)
        .map_err(reclassify_generic_as_validation)?;
    let snp_list = parsed
        .snp_by_contig
        .get(contig)
        .ok_or_else(|| AppError::validation(format!("Missing VCF data for contig '{contig}'")))?;
    io::validate_vcf_reference_alleles(contig, snp_list, &reference)
        .map_err(reclassify_generic_as_validation)?;

    // An insertion written against the base after it anchors before its own POS,
    // which every observer here reads forward from. Re-anchor those records once
    // so the rest of the pipeline sees the spelling it can count.
    let (snp_list, re_anchored) = io::left_anchor_insertions(snp_list, &reference);
    let (snp_list, reference_calls) = io::drop_reference_calls(snp_list);
    let snp_list = &snp_list;
    if reference_calls > 0 {
        info!(
            "Contig '{contig}' -> {reference_calls} record(s) whose ALT repeats REF describe no \
             change and were skipped"
        );
    }
    if re_anchored > 0 {
        info!(
            "Contig '{contig}' -> {re_anchored} insertion(s) re-anchored onto the base they \
             follow, so their read support can be counted"
        );
    }

    // Where each record acts, worked out once: every gene below looks only at
    // the records near it instead of testing the whole contig.
    let variant_index = io::VariantIndex::new(snp_list);
    // The whole contig, for what reaches beyond a gene's own records: an indel
    // moved along its repeat out of the gene.
    let contig_records: &[VcfPosition] = snp_list;
    let genes = if let Some(gff_genes) = preloaded_gff {
        let all_contig_genes = gff_genes.get(contig).cloned().unwrap_or_default();
        let filtered = io::annotation::filter_genes_near(&all_contig_genes, &variant_index);
        log::info!(
            "GFF/GFF3 contig '{}': {} gene entries, {} mapped to SNPs, {} without SNPs",
            contig,
            all_contig_genes.len(),
            filtered.len(),
            all_contig_genes.len() - filtered.len()
        );
        filtered
    } else {
        match run.shared {
            Some(shared) => shared.contig_genes(args, Some(snp_list), contig),
            None => io::load_genes(
                args.genes_file(),
                snp_list,
                Some(contig),
                &args.gff_features(),
            ),
        }
        .map_err(reclassify_generic_as_validation)?
    };
    info!(
        "Contig '{}' -> {} SNP/variant records in VCF, {} mapped genes",
        contig,
        snp_list.len(),
        genes.len()
    );

    let bam_path = args.bam_file.clone();
    let should_count_reads = args.bam_file.is_some() && !args.dry_run;
    let open_worker = || -> AppResult<WorkerState> {
        let (bam, bam_header) = if should_count_reads {
            if let Some(path) = bam_path.as_ref() {
                let (reader, header) =
                    io::AlignmentReader::open(path, &args.fasta_file).map_err(|e| {
                        AppError::validation(format!(
                            "Failed to open '{path}' in worker thread: {e}"
                        ))
                    })?;
                (Some(reader), Some(header))
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };
        Ok(WorkerState {
            bam,
            bam_header,
            region_cache: LruCache::new(NonZeroUsize::new(64).expect("64 > 0")),
        })
    };
    let annotate_gene =
        |state_result: &mut AppResult<WorkerState>, gene: &Gene| -> AppResult<WorkerResult> {
            let state = state_result
                .as_mut()
                .map_err(|err| AppError::validation(err.to_string()))?;
            // The records this gene could claim. Everything below filters
            // what it is given, so a stretch holding every one of them in
            // list order gives what the whole contig gave.
            let snp_list = variant_index.near_gene(gene);
            // BAM-derived cis/trans phasing so an upstream indel does not
            // frameshift a downstream codon it is not on the same molecule
            // as, and the frequency the reads give each upstream indel,
            // which is what the frameshift gate weighs when a BAM was given.
            let evidence = compute_frameshift_phasing(state, args, contig, gene, snp_list)?;
            let indel_config = variants::IndelAnnotationConfig {
                frameshift_min_freq: args.frameshift_min_freq,
                observed_indel_freq: evidence.observed_indel_freq,
                contig_records,
            };
            let phasing = evidence.phasing;
            let mut variants = annotate_variants_for_gene(
                gene,
                snp_list,
                &reference,
                contig,
                genetic_code,
                &indel_config,
                &phasing,
            );
            if variants.is_empty() {
                return Ok(WorkerResult::default());
            }
            let (cache_hits, cache_misses) =
                count_gene_variant_reads(state, args, contig, gene, &mut variants)?;
            append_supported_phased_indel_haplotypes(
                state,
                args,
                PhasedIndelInputs {
                    contig,
                    gene,
                    reference: &reference,
                    snp_list,
                    genetic_code,
                },
                &mut variants,
            )?;
            annotate_declared_phase(&mut variants, &variant_index);
            Ok(WorkerResult {
                variants,
                region_cache_hits: cache_hits,
                region_cache_misses: cache_misses,
            })
        };
    let worker_results: Result<Vec<WorkerResult>, AppError> = if run.parallel_genes {
        genes
            .par_iter()
            .map_init(open_worker, annotate_gene)
            .collect()
    } else {
        let mut state = open_worker();
        genes
            .iter()
            .map(|gene| annotate_gene(&mut state, gene))
            .collect()
    };

    let mut all_variants = Vec::new();
    let mut cache_hits = 0usize;
    let mut cache_misses = 0usize;
    for result in worker_results.map_err(|e| {
        AppError::validation(format!("Error while processing contig '{contig}': {e}"))
    })? {
        cache_hits += result.region_cache_hits;
        cache_misses += result.region_cache_misses;
        all_variants.extend(result.variants);
    }

    // Anything the gene path did not turn into a row.
    //
    // Overlapping a gene is not the same as having been annotated by it: a
    // substitution in a trailing partial codon (a feature whose length is not a
    // multiple of three) is dropped there, and treating "a gene overlaps this"
    // as "this was annotated" removed such a variant from every output with no
    // warning at all. Ask the rows that were actually produced instead.
    {
        // Keyed by the event each row describes, not by the coordinate it sits
        // at. Two records can share a position, and a position-keyed test then
        // reads "some row exists here" as "this record was annotated": a
        // substitution at 1524 made an insertion anchored on 1524 vanish from
        // every output. The component label identifies the change itself.
        let annotated: std::collections::HashSet<&str> = all_variants
            .iter()
            .flat_map(|variant| variant.event_components.iter().map(String::as_str))
            .collect();
        // A record was annotated when every part of the change it describes
        // appears among the rows that were produced. Asking about its POS alone
        // got this wrong twice: a left-padded record such as `28 GC>GA` is
        // annotated at 29, and an insertion re-anchored onto a coordinate a
        // substitution already occupies is not the substitution.
        let produced_a_row = |snp: &crate::io::VcfPosition| {
            let labels = snp.event().component_labels();
            // Nothing to annotate means nothing is missing.
            labels.is_empty()
                || labels
                    .iter()
                    .all(|label| annotated.contains(label.as_str()))
        };
        // Which genes lie near each record, so a record is not tested against
        // every gene of the contig: one too far from it has no coding base,
        // splice site or intron for it to fall in.
        let gene_index = io::variant_index::GeneIndex::new(&genes);
        let mut intergenic: Vec<VariantInfo> = Vec::new();
        for snp in snp_list.iter() {
            if !produced_a_row(snp) {
                let (span_start, span_end) = snp.acting_span();
                let genes = gene_index.near(span_start, span_end);
                // A variant not in any CDS may still sit inside a gene: at a
                // splice site, or deeper in the intron. Both are annotated
                // against their gene rather than called intergenic, which a
                // position inside a transcript is not. Splice sites are checked
                // first because they are the more specific consequence. These
                // stay in this vector so their read support is counted with the
                // intergenic SNPs.
                // The bases of this record nobody annotated. When that is the
                // whole record the tests below see all of it, as before; when a
                // gene covered part of it, they see only the rest, so a record
                // straddling a gene's edge no longer claims that gene for the
                // bases lying outside it.
                let unannotated: Vec<usize> = {
                    let mut positions = Vec::new();
                    for component in snp.event().components {
                        if annotated.contains(component.label().as_str()) {
                            continue;
                        }
                        let end = component.position + component.ref_allele.len().saturating_sub(1);
                        match component.kind {
                            crate::variants::AlleleComponentKind::Snp
                            | crate::variants::AlleleComponentKind::Insertion => {
                                positions.push(component.position)
                            }
                            _ => positions.extend(component.position..=end),
                        }
                    }
                    positions.sort_unstable();
                    positions.dedup();
                    if positions.is_empty() {
                        snp.changed_positions()
                    } else {
                        positions
                    }
                };
                // A record of substitutions can straddle a boundary, and each of
                // its bases then belongs somewhere different: one inside the gene,
                // the next past its end. Rebuilding the whole record under a
                // single answer put a base outside the gene into that gene's row.
                // Each base is accounted for on its own and the row is built per
                // group. An indel is one indivisible change, so it keeps the
                // single-row path below.
                let all_substitutions =
                    snp.event().components.iter().all(|component| {
                        component.kind == crate::variants::AlleleComponentKind::Snp
                    });
                if all_substitutions && !unannotated.is_empty() {
                    let mut groups: Vec<(FallbackClass, std::collections::BTreeSet<usize>)> =
                        Vec::new();
                    for &position in &unannotated {
                        let class = if let Some((gene_name, splice)) =
                            splice_site_for_variant(genes, &[position])
                        {
                            FallbackClass::Splice(gene_name, splice)
                        } else if let Some(gene_name) = intron_for_variant(genes, &[position]) {
                            FallbackClass::Intron(gene_name)
                        } else if let Some(gene) = genes
                            .iter()
                            .find(|gene| gene_contains_position(gene, position))
                        {
                            FallbackClass::NonCoding(gene.name.clone())
                        } else {
                            FallbackClass::Intergenic
                        };
                        match groups.iter_mut().find(|(existing, _)| *existing == class) {
                            Some((_, members)) => {
                                members.insert(position);
                            }
                            None => {
                                groups.push((class, std::collections::BTreeSet::from([position])))
                            }
                        }
                    }
                    for (class, members) in groups {
                        let mut variant = match &class {
                            FallbackClass::Splice(gene_name, splice) => {
                                variants::build_splice_variant(contig, snp, gene_name, *splice)
                            }
                            FallbackClass::Intron(gene_name) => {
                                variants::build_intron_variant(contig, snp, gene_name)
                            }
                            FallbackClass::NonCoding(gene_name) => {
                                variants::build_non_coding_variant(
                                    contig,
                                    snp,
                                    gene_name,
                                    variants::NonCodingReason::IncompleteCodon,
                                )
                            }
                            FallbackClass::Intergenic => {
                                variants::build_intergenic_variant(contig, snp)
                            }
                        };
                        if !retain_entries(&mut variant, |position, _, _| {
                            members.contains(&position)
                        }) {
                            continue;
                        }
                        intergenic.push(variant);
                    }
                    continue;
                }

                let fully_unannotated = unannotated.len() == snp.changed_positions().len();
                // Moved along its repeat, an indel can lie wholly outside the
                // protein of a gene it is written in, and is then none of that
                // gene's business, its splice region and introns included.
                let claiming: Vec<&Gene> = genes
                    .iter()
                    .filter(|gene| {
                        !fully_unannotated
                            || !variants::lies_outside_coding_sequence(
                                gene,
                                &reference,
                                snp,
                                contig_records,
                                genetic_code,
                            )
                    })
                    .collect();
                let variant = match splice_site_for_variant(claiming.iter().copied(), &unannotated)
                {
                    Some((gene_name, splice)) => {
                        variants::build_splice_variant(contig, snp, &gene_name, splice)
                    }
                    None => match intron_for_variant(claiming.iter().copied(), &unannotated) {
                        Some(gene_name) => variants::build_intron_variant(contig, snp, &gene_name),
                        None => match claiming.iter().find(|gene| {
                            if fully_unannotated {
                                io::gene_overlaps_variant(gene, snp)
                            } else {
                                unannotated
                                    .iter()
                                    .any(|&position| gene_contains_position(gene, position))
                            }
                        }) {
                            // Inside a gene, but the gene path could not build a
                            // codon around it. Keep the row, name the gene, and
                            // say the amino-acid effect is unknown.
                            Some(gene) => variants::build_non_coding_variant(
                                contig,
                                snp,
                                &gene.name,
                                variants::NonCodingReason::IncompleteCodon,
                            ),
                            // Genuinely outside every feature: the only kind
                            // `--exclude-intergenic` removes, once the runs of
                            // adjacent substitutions have been read.
                            None => variants::build_intergenic_variant(contig, snp),
                        },
                    },
                };
                let mut variant = variant;
                if !retain_unannotated_entries(&mut variant, &annotated) {
                    continue;
                }
                intergenic.push(variant);
            }
        }
        // A base can be coding in one gene and a splice site of another that
        // overlaps it. The fallback above only runs for a record no gene
        // annotated at all, so once any gene emitted a codon row the splice
        // consequence of every other gene at that base was lost: a HIGH
        // splice_donor_variant disappeared because an unrelated overlapping gene
        // happened to cover the base. Each gene answers for itself.
        {
            // What has already been said, by gene and by base and by the
            // consequence stated. The gene's name alone cannot key this: a GFF
            // gives every transcript of a gene the same Name, so one transcript's
            // coding row suppressed another's intron row for the same base and a
            // run naming both reported fewer rows than a run naming one.
            let named: std::collections::HashSet<(&str, &str, String)> = all_variants
                .iter()
                .chain(intergenic.iter())
                .flat_map(|variant| {
                    // A row can state more than one consequence at once, joined
                    // with `&`: a substitution on an exon's last base is both a
                    // missense and a splice-region change. Each part counts as
                    // said, or the pass would repeat one of them in a row of its
                    // own.
                    let (term, _) = crate::output::so_consequence(variant);
                    let parts: Vec<String> = term.split('&').map(str::to_string).collect();
                    variant.event_components.iter().flat_map(move |label| {
                        parts
                            .clone()
                            .into_iter()
                            .map(move |part| (variant.gene.as_str(), label.as_str(), part))
                    })
                })
                .collect();
            // And the same, by gene and base alone. A gene that has already said
            // something about a base has spoken; only the consequences above can
            // sit alongside another, because a coding row folds a splice site into
            // its own term and an intron never coincides with a codon.
            let spoke: std::collections::HashSet<(&str, &str)> = all_variants
                .iter()
                .chain(intergenic.iter())
                .flat_map(|variant| {
                    variant
                        .event_components
                        .iter()
                        .map(move |label| (variant.gene.as_str(), label.as_str()))
                })
                .collect();
            let mut missed = Vec::new();
            for snp in snp_list.iter() {
                let positions = snp.changed_positions();
                let labels = snp.event().component_labels();
                let (span_start, span_end) = snp.acting_span();
                for gene in gene_index.near(span_start, span_end) {
                    // An indel that can be placed wholly past this gene's stop
                    // codon, or before its start codon, is none of its
                    // business, wherever the record is written.
                    if variants::lies_outside_coding_sequence(
                        gene,
                        &reference,
                        snp,
                        contig_records,
                        genetic_code,
                    ) {
                        continue;
                    }
                    // Whatever this gene has to say about each of these bases, one
                    // row per answer. Bases that get different answers belong in
                    // different rows, exactly as the fallback above builds them, or
                    // a splice-region base and an intronic one arrive merged under
                    // the more severe of the two and the gene's account changes
                    // shape according to who else was annotated alongside it.
                    let mut groups: Vec<(FallbackClass, std::collections::BTreeSet<usize>)> =
                        Vec::new();
                    for &position in &positions {
                        let class = if let Some(consequence) =
                            variants::splice::splice_consequence_for_position(gene, position)
                        {
                            FallbackClass::Splice(gene.name.clone(), consequence)
                        } else if variants::splice::is_intronic_position(gene, position) {
                            FallbackClass::Intron(gene.name.clone())
                        } else if gene_contains_position(gene, position) {
                            FallbackClass::NonCoding(gene.name.clone())
                        } else {
                            continue;
                        };
                        match groups.iter_mut().find(|(existing, _)| *existing == class) {
                            Some((_, members)) => {
                                members.insert(position);
                            }
                            None => {
                                groups.push((class, std::collections::BTreeSet::from([position])))
                            }
                        }
                    }

                    for (class, members) in groups {
                        // A gene that has already said something about a base has
                        // spoken, and only a splice site or an intron can sit
                        // alongside another answer: a coding row folds a splice
                        // site into its own term, and an intron never coincides
                        // with a codon.
                        if matches!(class, FallbackClass::NonCoding(_))
                            && labels
                                .iter()
                                .any(|label| spoke.contains(&(gene.name.as_str(), label.as_str())))
                        {
                            continue;
                        }
                        let mut variant = match &class {
                            FallbackClass::Splice(_, consequence) => {
                                variants::build_splice_variant(
                                    contig,
                                    snp,
                                    &gene.name,
                                    *consequence,
                                )
                            }
                            FallbackClass::Intron(_) => {
                                variants::build_intron_variant(contig, snp, &gene.name)
                            }
                            _ => variants::build_non_coding_variant(
                                contig,
                                snp,
                                &gene.name,
                                variants::NonCodingReason::IncompleteCodon,
                            ),
                        };
                        if !retain_entries(&mut variant, |position, _, _| {
                            members.contains(&position)
                        }) {
                            continue;
                        }
                        let (term, _) = crate::output::so_consequence(&variant);
                        if term.split('&').any(|part| {
                            labels.iter().any(|label| {
                                named.contains(&(
                                    gene.name.as_str(),
                                    label.as_str(),
                                    part.to_string(),
                                ))
                            })
                        }) {
                            continue;
                        }
                        missed.push(variant);
                    }
                }
            }
            intergenic.extend(missed);
        }

        if !intergenic.is_empty() {
            let intergenic_count = intergenic.len();
            // These rows carry a declared phase like any other. The claim was
            // only read inside the per-gene fold, so an MNP with the same
            // `GT`/`PS` reported cis inside a gene and nothing at all one base
            // outside it: the same input claim, kept or lost by which code path
            // happened to build the row.
            annotate_declared_phase(&mut intergenic, &variant_index);
            if should_count_reads {
                count_intergenic_variant_reads(args, contig, &mut intergenic)?;
            }
            all_variants.extend(intergenic);
            info!("Contig '{contig}' -> {intergenic_count} intergenic variant(s) added");
        }
    }

    // Adjacent substitutions are one event even when a codon boundary splits
    // them into two rows, which only a pass over every row can see. Every row
    // the output keeps is part of it, an intergenic one too: a doublet whose
    // second base lies past the end of a gene is still a doublet when
    // `--exclude-intergenic` leaves that base out. A row the output drops for
    // want of read support is not a call, and is no partner.
    let read_filters = should_count_reads.then_some(crate::output::TsvFilterConfig {
        min_snp_reads: args.min_snp_reads,
        min_snp_frequency: args.min_snp_frequency,
        min_mnv_reads: args.min_mnv_reads,
        min_mnv_frequency: args.min_mnv_frequency,
        min_snp_strand_reads: args.min_snp_strand_reads,
        min_mnv_strand_reads: args.min_mnv_strand_reads,
    });
    let joins: Vec<bool> = all_variants
        .iter()
        .map(|variant| {
            read_filters.is_none_or(|filters| crate::output::passes_read_filters(variant, filters))
        })
        .collect();
    let run_lengths =
        crate::variants::runs::annotate_adjacent_substitutions(&mut all_variants, &joins);
    // Every row, whichever path built it, gets the trinucleotide context of its
    // substitutions and its HGVS genomic descriptor here, where the contig's
    // sequence is at hand. A row inside a gene with no codon of its own (an
    // intron, a splice site) gets its coding descriptor too, numbered from the
    // nearer exon.
    // Transcripts of one gene share its name, so a row is numbered against the
    // one whose intron holds the change: the transcript the row came from. Any
    // transcript of that name will do only when none does. The genes are looked
    // up by name, not compared with every row.
    let mut genes_by_name: HashMap<&str, Vec<&Gene>> = HashMap::new();
    for gene in &genes {
        genes_by_name
            .entry(gene.name.as_str())
            .or_default()
            .push(gene);
    }
    let transcript_of = |variant: &VariantInfo| -> Option<&Gene> {
        let changed = match (
            variant.positions.first(),
            variant.ref_bases.first(),
            variant.base_changes.first(),
        ) {
            (Some(&pos), Some(r), Some(a)) => crate::variants::hgvs::indel_core(pos, r, a).0,
            _ => return None,
        };
        let named = genes_by_name.get(variant.gene.as_str())?;
        named
            .iter()
            .copied()
            .find(|g| variants::intron_span(g, changed).is_some())
            .or_else(|| named.first().copied())
    };
    for variant in &mut all_variants {
        variant.annotations.codon_phase = crate::variants::linkage::CodonPhase::classify(
            variant.annotations.arrangement,
            variant.annotations.linkage,
            args.phase_conflict_dprime,
            args.phase_conflict_p,
        );
        // A complex indel's substitution is part of the indel event, as it is
        // for the runs: counting it as a single-base substitution too would
        // count one event in two spectra.
        variant.annotations.sbs96 = if variant.variant_type == crate::variants::VariantType::Indel {
            Vec::new()
        } else {
            crate::variants::sbs::sbs96_for_variant(variant, reference.sequence, &run_lengths)
        };
        variant.annotations.hgvs_g =
            crate::variants::hgvs::genomic_normalized(variant, reference.sequence);
        if variant.variant_type == crate::variants::VariantType::Indel {
            variant.annotations.id83 = match (
                variant.positions.first(),
                variant.ref_bases.first(),
                variant.base_changes.first(),
            ) {
                (Some(&pos), Some(r), Some(a)) => {
                    crate::variants::id83::id83_class(reference.sequence, pos, r, a)
                }
                _ => None,
            };
        }
        let without_codon = variant.annotations.splice.is_some()
            || variant.annotations.non_coding == Some(crate::variants::NonCodingReason::Intron);
        if without_codon && variant.annotations.hgvs_c.is_none() {
            if let Some(gene) = transcript_of(variant) {
                variant.annotations.hgvs_c =
                    variants::noncodon_hgvs_c(gene, variant, reference.sequence);
            }
        }
    }

    // Known variants, against every gene of the contig: an entry upstream of a
    // gene is placed from the gene's start, and that gene holds no variant.
    if let Some(catalogue) = catalogue {
        let every_gene = every_gene_of_contig(args, contig, parsed, run)?;
        let policy = crate::variants::catalogue::PhasePolicy {
            min_magnitude: args.phase_conflict_dprime,
            max_p_value: args.phase_conflict_p,
            keep_unphased: args.keep_unphased_codon_matches,
            min_frequency: args.catalogue_codon_min_freq,
        };
        let annotate = |variants: &mut [VariantInfo]| {
            crate::variants::catalogue::annotate_catalogue(
                catalogue,
                variants,
                &every_gene,
                reference.sequence,
                policy,
            )
        };
        let mut other_reference = annotate(&mut all_variants);
        // Withholding a match asks which amino acids the molecules carry at its
        // codon. Only rows the catalogue matches need asking, so they are read
        // now and the catalogue placed again with what they carry.
        if should_count_codon_residues(args)
            && count_codon_residues(
                args,
                contig,
                &every_gene,
                &mut all_variants,
                reference.sequence,
                genetic_code,
            )? > 0
        {
            other_reference = annotate(&mut all_variants);
        }
        if other_reference > 0 {
            log::warn!(
                "Contig '{contig}' -> {other_reference} catalogue entr(y/ies) name a reference base \
                 this FASTA does not have at that position, so they were written against another \
                 reference and match nothing here"
            );
        }
    }

    if args.exclude_intergenic {
        all_variants.retain(|variant| variant.gene != "intergenic");
    }
    sort_variants(&mut all_variants);
    let summary = summarize_contig_variants(
        contig,
        snp_list.len(),
        genes.len(),
        &all_variants,
        cache_hits,
        cache_misses,
    );
    Ok((all_variants, summary))
}

pub(crate) fn emit_contig_variants(
    tsv_writer: Option<&mut output::TsvWriter>,
    vcf_writer: Option<&mut output::VcfWriter>,
    variants: &[VariantInfo],
    references: &ReferenceMap,
) -> AppResult<()> {
    if let Some(writer) = tsv_writer {
        writer.write_variants(variants)?;
    }
    if let Some(writer) = vcf_writer {
        writer.write_variants(variants, references)?;
    }
    Ok(())
}
