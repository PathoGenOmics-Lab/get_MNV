//! Shared output utilities: INFO string building, Fisher exact strand-bias
//! test, VCF entry formatting, variant shape validation, and header generation.

use crate::error::AppResult;
use crate::variants::{VariantInfo, VariantType};
use std::io::Write;

/// INFO keys emitted by get_mnv itself. Original VCF fields with these names
/// are skipped when `--keep-original-info` is active, so the output VCF never
/// holds a key twice: the readers' list of get_MNV's own keys, and `ANN`, whose
/// input entries are merged into get_MNV's own instead. One list for readers
/// and writer, so a key added to one cannot be missing from the other.
fn is_reserved_info_key(key: &str) -> bool {
    crate::io::vcf::header_written_by_get_mnv(key)
}

/// Severity rank of an impact level, for keeping the more severe of two.
fn impact_rank(impact: &str) -> u8 {
    match impact {
        "HIGH" => 3,
        "MODERATE" => 2,
        "LOW" => 1,
        _ => 0,
    }
}

/// Whether this row states a consequence for the protein, which is what the
/// splice term is set beside rather than replacing.
///
/// An intergenic row does not, nor does a row inside a gene that reaches no
/// codon, nor one whose term is `coding_sequence_variant`: that is the term for
/// a change in coding sequence whose effect could not be named, so a splice
/// call is the more informative of the two and stands alone. Everything else
/// does, indel and substitution alike.
fn states_a_protein_consequence(variant: &VariantInfo, base_term: &str) -> bool {
    variant.gene != "intergenic"
        && variant.annotations.non_coding.is_none()
        && base_term != "coding_sequence_variant"
}

/// Map a variant to a Sequence Ontology consequence term and its impact level
/// (`HIGH` / `MODERATE` / `LOW` / `MODIFIER`), following SnpEff/VEP conventions.
///
/// A splice consequence is folded in: an exonic coding substitution near a
/// junction is combined (`missense_variant&splice_region_variant`, keeping the
/// more severe impact), and an intronic splice site stands on its own.
pub(crate) fn so_consequence(variant: &VariantInfo) -> (String, &'static str) {
    so_consequence_for(variant, variant.change_type, variant.annotations.splice)
}

/// [`so_consequence`] for one part of a row: a change type and a splice
/// consequence of its own, read in the row's gene.
pub(crate) fn so_consequence_for(
    variant: &VariantInfo,
    change_type: crate::variants::ChangeType,
    splice: Option<crate::variants::SpliceConsequence>,
) -> (String, &'static str) {
    let (base_term, base_impact) = base_so_consequence(variant, change_type);
    match splice {
        None => (base_term.to_string(), base_impact),
        Some(splice) => {
            let (splice_term, splice_impact) = (splice.as_str(), splice.impact());
            // A row that says something about the protein keeps saying it, with
            // the splice term beside it at whichever impact is the more severe.
            // Only a row with nothing to say, an intronic splice variant, is
            // described by the splice term alone. Asking whether the change was
            // a substitution instead dropped the coding half of every indel in a
            // splice region: a frameshift came back as `splice_region_variant`
            // at LOW, on a row still naming the residues it shifts, while the
            // substitution at the very same base came back as
            // `missense_variant&splice_region_variant`.
            if states_a_protein_consequence(variant, base_term) {
                let impact = if impact_rank(base_impact) >= impact_rank(splice_impact) {
                    base_impact
                } else {
                    splice_impact
                };
                (format!("{base_term}&{splice_term}"), impact)
            } else {
                (splice_term.to_string(), splice_impact)
            }
        }
    }
}

/// Base SO consequence from the gene context and change type, before any splice
/// refinement.
fn base_so_consequence(
    variant: &VariantInfo,
    change_type: crate::variants::ChangeType,
) -> (&'static str, &'static str) {
    use crate::variants::ChangeType;
    if variant.gene == "intergenic" {
        return ("intergenic_variant", "MODIFIER");
    }
    // Inside a gene but not in a codon: an intron, or a transcript that is never
    // translated. Neither is intergenic, and neither has a codon to classify.
    if let Some(reason) = variant.annotations.non_coding {
        return (reason.as_str(), "MODIFIER");
    }
    match change_type {
        ChangeType::Synonymous => ("synonymous_variant", "LOW"),
        ChangeType::NonSynonymous => ("missense_variant", "MODERATE"),
        ChangeType::StartLost => ("start_lost", "HIGH"),
        ChangeType::StopGained | ChangeType::FrameshiftStopGained => ("stop_gained", "HIGH"),
        ChangeType::StopLost | ChangeType::FrameshiftStopLost => ("stop_lost", "HIGH"),
        // A frameshift that destroys the start codon has lost the protein's
        // start as well as its frame, and says both, as the substitution path
        // says start_lost for the same initiator.
        ChangeType::FrameshiftIndel
        | ChangeType::FrameshiftSynonymous
        | ChangeType::FrameshiftNonSynonymous
        | ChangeType::FrameshiftUnknown
            if variant.annotations.initiator_lost =>
        {
            ("frameshift_variant&start_lost", "HIGH")
        }
        ChangeType::FrameshiftIndel
        | ChangeType::FrameshiftSynonymous
        | ChangeType::FrameshiftNonSynonymous
        | ChangeType::FrameshiftUnknown => ("frameshift_variant", "HIGH"),
        // A frameshift after the stop codon does not alter the protein.
        ChangeType::FrameshiftDownstreamOfStop => ("coding_sequence_variant", "MODIFIER"),
        ChangeType::InFrameIndel => {
            let ref_len = variant.ref_bases.first().map_or(0, |b| b.len());
            let alt_len = variant.base_changes.first().map_or(0, |b| b.len());
            if alt_len > ref_len {
                ("inframe_insertion", "MODERATE")
            } else {
                ("inframe_deletion", "MODERATE")
            }
        }
        ChangeType::IndelOverlap | ChangeType::Unknown => ("coding_sequence_variant", "MODIFIER"),
    }
}

#[derive(Default)]
struct InfoBuilder {
    fields: Vec<(String, String)>,
}

impl InfoBuilder {
    fn push(&mut self, key: &str, value: impl ToString) {
        self.fields.push((key.to_string(), value.to_string()));
    }

    /// Push a free-text value (gene name, AA change, change type, event
    /// components), percent-encoding characters that are structurally reserved
    /// in a VCF INFO column so the value cannot corrupt downstream parsing.
    fn push_text(&mut self, key: &str, value: &str) {
        self.fields
            .push((key.to_string(), encode_info_value(value)));
    }

    /// Push a list: each value encoded on its own, joined by the comma that
    /// separates the values of a `Number=.` key. Nothing is pushed for an empty
    /// list.
    fn push_list<'a>(&mut self, key: &str, values: impl IntoIterator<Item = &'a str>) {
        let encoded: Vec<String> = values.into_iter().map(encode_info_value).collect();
        if !encoded.is_empty() {
            self.fields.push((key.to_string(), encoded.join(",")));
        }
    }

    fn build(self) -> String {
        self.fields
            .into_iter()
            .map(|(key, value)| {
                if value.is_empty() {
                    key
                } else {
                    format!("{key}={value}")
                }
            })
            .collect::<Vec<_>>()
            .join(";")
    }
}

/// Percent-encode the characters that are structurally reserved in a VCF INFO
/// value: the field separator `;`, the key/value separator `=`, the array
/// separator `,`, a literal `%`, and the line-structural tab/newline/CR. Spaces,
/// `:` and `|` are intentionally left intact so controlled labels (e.g.
/// "Stop gained") and `COMP` components (e.g. "SNV:28:G>T") stay readable, while
/// arbitrary GFF-derived gene names can no longer break the INFO column.
fn encode_info_value(value: &str) -> String {
    if !value
        .bytes()
        .any(|b| matches!(b, b'%' | b';' | b'=' | b',' | b'\t' | b'\n' | b'\r'))
    {
        return value.to_string();
    }
    let mut out = String::with_capacity(value.len() + 8);
    for c in value.chars() {
        match c {
            '%' => out.push_str("%25"),
            ';' => out.push_str("%3B"),
            '=' => out.push_str("%3D"),
            ',' => out.push_str("%2C"),
            '\t' => out.push_str("%09"),
            '\n' => out.push_str("%0A"),
            '\r' => out.push_str("%0D"),
            other => out.push(other),
        }
    }
    out
}

pub(crate) fn snp_aa_for_index(variant: &VariantInfo, index: usize) -> String {
    variant
        .snp_aa_changes
        .get(index)
        .cloned()
        .or_else(|| variant.aa_changes.first().cloned())
        .unwrap_or_else(|| "Unknown".to_string())
}

pub(crate) fn format_freq(value: f64) -> String {
    format!("{value:.4}")
}

pub(crate) fn allele_frequency(support_reads: usize, depth: usize) -> f64 {
    if depth > 0 {
        support_reads as f64 / depth as f64
    } else {
        0.0
    }
}

/// MNV phasing (linkage) support from BAM reads: the fraction of the reads
/// carrying the least-supported constituent SNV that also carry the full MNV
/// haplotype. `1.0` means every read with the rarer variant also carries the
/// other (a genuine co-occurring haplotype); low values indicate the SNVs
/// largely fall on different molecules (a same-codon coincidence rather than a
/// real MNV), which matters most for intra-host data. `None` unless this is a
/// multi-SNV MNV / SNP-MNV with per-SNV and MNV read counts available.
///
/// Only reads that observe *every* position of the codon are counted, on either
/// side of the ratio. A read that stops between two positions, or that crosses
/// an intron the wrong way round, saw no evidence about the pair and neither
/// supports nor refutes linkage. When no read spans the whole codon the answer
/// is `None`: unknown, which is not the same as zero linkage.
pub(crate) fn mnv_phasing_support(variant: &VariantInfo) -> Option<f64> {
    if variant.positions.len() < 2 {
        return None;
    }
    if !matches!(variant.variant_type, VariantType::Mnv | VariantType::SnpMnv) {
        return None;
    }
    let informative = mnv_phasing_read_count(variant)?;
    let mnv_reads = variant.mnv_reads?;
    // `informative` already includes the full-haplotype reads, so the ratio is
    // in [0, 1]. Clamp defensively.
    Some((mnv_reads as f64 / informative as f64).min(1.0))
}

/// The denominator behind [`mnv_phasing_support`]: how many reads were entitled
/// to answer the linkage question. Reported alongside the ratio so a reader can
/// tell a confident 1.0 from one resting on a couple of reads. `None` when the
/// question does not apply or nothing could answer it.
pub(crate) fn mnv_phasing_read_count(variant: &VariantInfo) -> Option<usize> {
    if variant.positions.len() < 2 {
        return None;
    }
    if !matches!(variant.variant_type, VariantType::Mnv | VariantType::SnpMnv) {
        return None;
    }
    match variant.mnv_phasing_reads {
        Some(0) | None => None,
        Some(reads) => Some(reads),
    }
}

/// The phase the input VCF declared for this row's alleles, as `cis:12345`
/// (the verdict and the `PS` phase set), with `|contradicted-by-reads`
/// appended when the BAM leaves the claim no room. `-` when the input did not
/// phase these alleles together, which is the usual case for haploid pathogen
/// callers. This is the caller's claim; the read evidence is the neighbouring
/// phasing columns.
pub(crate) fn declared_phase_field(variant: &VariantInfo) -> String {
    variant
        .annotations
        .declared_phase
        .map(|call| call.to_string())
        .unwrap_or_else(|| "-".to_string())
}

/// Read-level linkage disequilibrium for a codon, as `D'` and its p-value.
/// `-` when no molecule observed every position or one of the alleles does not
/// vary across them, which leaves nothing to correlate.
pub(crate) fn codon_linkage_fields(variant: &VariantInfo) -> (String, String) {
    match variant.annotations.linkage {
        Some(linkage) => (
            format!("{:.4}", linkage.d_prime),
            format!("{:.3e}", linkage.p_value),
        ),
        None => ("-".to_string(), "-".to_string()),
    }
}

/// `cis`, `trans` or `unresolved` from the molecules; `-` when no linkage was
/// measured.
pub(crate) fn codon_phase_field(variant: &VariantInfo) -> String {
    variant
        .annotations
        .codon_phase
        .map_or_else(|| "-".to_string(), |phase| phase.to_string())
}

/// What the reads said about each upstream indel sharing molecules with this
/// codon, as `trans:1234:0/18 | cis:1250:17/18`: the verdict, the indel's
/// position, and the reads behind it. `-` when the reads were never consulted,
/// which is not a finding of no linkage.
pub(crate) fn frameshift_linkage_field(variant: &VariantInfo) -> String {
    if variant.annotations.frameshift_linkage.is_empty() {
        return "-".to_string();
    }
    variant
        .annotations
        .frameshift_linkage
        .iter()
        .map(std::string::ToString::to_string)
        .collect::<Vec<_>>()
        .join(" | ")
}

fn original_dp_for_index(variant: &VariantInfo, index: usize) -> Option<usize> {
    variant.original_dp.as_ref()?.get(index).copied().flatten()
}

fn original_freq_for_index(variant: &VariantInfo, index: usize) -> Option<f64> {
    variant
        .original_freq
        .as_ref()?
        .get(index)
        .copied()
        .flatten()
}

/// A per-SNV list where an entry the input did not supply is written as the
/// VCF's own missing marker rather than dropping the whole list.
fn original_dp_list(variant: &VariantInfo) -> Option<String> {
    let values = variant.original_dp.as_ref()?;
    Some(
        values
            .iter()
            .map(|value| value.map_or_else(|| ".".to_string(), |v| v.to_string()))
            .collect::<Vec<_>>()
            .join(","),
    )
}

fn original_freq_list(variant: &VariantInfo) -> Option<String> {
    let values = variant.original_freq.as_ref()?;
    Some(
        values
            .iter()
            .map(|value| value.map_or_else(|| ".".to_string(), format_freq))
            .collect::<Vec<_>>()
            .join(","),
    )
}

fn push_original_metrics(builder: &mut InfoBuilder, variant: &VariantInfo, index: Option<usize>) {
    match index {
        Some(i) => {
            if let Some(dp) = original_dp_for_index(variant, i) {
                builder.push("ODP", dp);
            }
            if let Some(freq) = original_freq_for_index(variant, i) {
                builder.push("OFREQ", format_freq(freq));
            }
        }
        None => {
            if let Some(dp_values) = original_dp_list(variant) {
                builder.push("ODP", dp_values);
            }
            if let Some(freq_values) = original_freq_list(variant) {
                builder.push("OFREQ", freq_values);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn build_info_string(
    variant: &VariantInfo,
    alt: &str,
    aa: Option<&str>,
    variant_type: &str,
    snp_metrics: Option<(usize, usize, usize)>,
    mnv_metrics: Option<(usize, usize, usize)>,
    original_index: Option<usize>,
    depth: Option<usize>,
    support_reads: Option<usize>,
    snp_strand_bias_p: Option<f64>,
    mnv_strand_bias_p: Option<f64>,
    original_info: Option<&str>,
) -> String {
    let mut builder = InfoBuilder::default();
    // The record of one base of a row that has several describes that base: of
    // the row's runs, doublets and catalogue matches, only those of its base.
    let base = original_index.filter(|_| variant.positions.len() > 1);
    let base_position = base.and_then(|i| variant.positions.get(i).copied());
    let holds = |descriptor: &str| {
        base_position.is_none_or(|p| {
            crate::variants::runs::run_span(descriptor).is_some_and(|(s, e)| s <= p && p <= e)
        })
    };
    builder.push_text("GENE", &variant.gene);
    if let Some(aa_change) = aa {
        builder.push_text("AA", aa_change);
    }
    builder.push_text("CT", &variant.change_type.to_string());
    builder.push_text("TYPE", variant_type);
    let (so_term, impact) = so_consequence(variant);
    builder.push_text("SO", &so_term);
    builder.push_text("IMPACT", impact);
    if let Some(gd) = variant.annotations.grantham {
        builder.push("GD", gd);
    }
    if variant.annotations.consequence_shift != crate::variants::ConsequenceShift::NotApplicable {
        builder.push_text("MNVSHIFT", variant.annotations.consequence_shift.as_str());
    }
    if let Some(dbs) = variant.annotations.dbs_class.as_deref() {
        let classes: Vec<&str> = dbs.split(", ").collect();
        let runs = &variant.annotations.adjacent_substitutions;
        // One class per doublet among the runs, in their order; a row the run
        // pass left alone has its codon's own class and no runs.
        let shown: Vec<&str> = if runs.is_empty() {
            classes
        } else {
            runs.iter()
                .filter(|d| crate::variants::runs::run_span(d).is_some_and(|(s, e)| e == s + 1))
                .zip(classes)
                .filter(|(d, _)| holds(d))
                .map(|(_, class)| class)
                .collect()
        };
        if shown.iter().any(|class| *class != "-") {
            builder.push_list(
                "DBS",
                shown
                    .iter()
                    .map(|class| if *class == "-" { "." } else { class }),
            );
        }
    }
    if let Some(phasing) = mnv_phasing_support(variant) {
        builder.push("MNVPS", format_freq(phasing));
    }
    if let Some(reads) = mnv_phasing_read_count(variant) {
        builder.push("MNVPR", reads);
    }
    if let Some(call) = variant.annotations.declared_phase {
        builder.push_text("DPHASE", &call.to_string());
    }
    if let Some(linkage) = variant.annotations.linkage {
        builder.push("LD", format!("{:.4}", linkage.d_prime));
        builder.push("LDP", format!("{:.3e}", linkage.p_value));
    }
    if let Some(phase) = variant.annotations.codon_phase {
        builder.push_text("CPHASE", phase.as_str());
    }
    if !variant.annotations.frameshift_linkage.is_empty() {
        builder.push_text("FSPH", &frameshift_linkage_field(variant));
    }
    if let Some(nmd) = variant.annotations.nmd {
        builder.push_text("NMD", nmd.as_str());
    }
    if let Some(hgvs_g) = variant
        .annotations
        .hgvs_g
        .clone()
        .or_else(|| crate::variants::hgvs::genomic(variant))
    {
        builder.push_text("HGVSG", &hgvs_g);
    }
    if let Some(hgvs_c) = variant.annotations.hgvs_c.as_deref() {
        builder.push_text("HGVSC", hgvs_c);
    }
    builder.push_list(
        "SBS96",
        variant.annotations.sbs96.iter().map(String::as_str),
    );
    builder.push_list(
        "ADJSUB",
        variant
            .annotations
            .adjacent_substitutions
            .iter()
            .map(String::as_str)
            .filter(|d| holds(d)),
    );
    let catalogue = match base {
        Some(i) if !variant.annotations.catalogue_bases.is_empty() => variant
            .annotations
            .catalogue_bases
            .get(i)
            .cloned()
            .unwrap_or_default(),
        _ => variant.annotations.catalogue.clone(),
    };
    if !catalogue.is_empty() {
        builder.push_text("CAT", &catalogue.join("; "));
    }
    let withheld = match base {
        Some(i) if !variant.annotations.catalogue_bases_withheld.is_empty() => variant
            .annotations
            .catalogue_bases_withheld
            .get(i)
            .cloned()
            .unwrap_or_default(),
        _ => variant.annotations.catalogue_withheld.clone(),
    };
    if !withheld.is_empty() {
        builder.push_text("CATW", &withheld.join("; "));
    }
    if let Some(id83) = variant.annotations.id83.as_deref() {
        builder.push_text("ID83", id83);
    }

    if let Some((sr, srf, srr)) = snp_metrics {
        builder.push("SR", sr);
        builder.push("SRF", srf);
        builder.push("SRR", srr);
    }
    if let Some((mr, mrf, mrr)) = mnv_metrics {
        builder.push("MR", mr);
        builder.push("MRF", mrf);
        builder.push("MRR", mrr);
    }
    // Written the way the linkage p-value beside them already is. Six fixed
    // decimals printed everything below 5e-7 as exactly 0.000000, while the
    // FILTER decision compared the full-precision value, so one file could hold
    // two records whose only reported strand-bias evidence was identical and
    // whose FILTER columns disagreed: the verdict could not be reproduced from
    // the numbers the file published. It also flattened the ordering the exact
    // test goes out of its way to preserve, printing 1.9e-07 and 1.7e-17, ten
    // orders of magnitude apart, the same.
    if let Some(sbp) = snp_strand_bias_p {
        builder.push("SBP", format!("{sbp:.3e}"));
    }
    if let Some(msbp) = mnv_strand_bias_p {
        builder.push("MSBP", format!("{msbp:.3e}"));
    }

    if let Some(event_class) = variant.event_class.as_deref() {
        builder.push_text("EC", event_class);
    }
    if !variant.event_components.is_empty() {
        builder.push_text("COMP", &variant.event_components.join("|"));
    }

    push_original_metrics(&mut builder, variant, original_index);

    if let (Some(dp), Some(support)) = (depth, support_reads) {
        let freq = allele_frequency(support, dp);
        builder.push("DP", dp);
        builder.push("FREQ", format_freq(freq));
    }

    if variant.variant_type == VariantType::Indel {
        if let (Some(reads), Some(forward), Some(reverse), Some(depth)) = (
            variant.mnv_reads,
            variant.mnv_forward_reads,
            variant.mnv_reverse_reads,
            variant.mnv_total_reads,
        ) {
            builder.push("ER", reads);
            builder.push("ERF", forward);
            builder.push("ERR", reverse);
            builder.push("EDP", depth);
            builder.push("EFREQ", format_freq(allele_frequency(reads, depth)));
        }
    }

    // The record of one base of a codon passes on that base's own input INFO:
    // the row's is its first base's.
    let original_info = base
        .and_then(|index| variant.annotations.single_bases.get(index))
        .map_or(original_info, |single| single.original_info.as_deref());

    // Already encoded field by field: its `|` and `,` are the format's own.
    builder.push(
        "ANN",
        super::ann::ann_field(variant, alt, original_index, aa, original_info),
    );

    // Append original INFO fields from the input VCF (if --keep-original-info).
    // Skip keys that collide with get_mnv's own INFO fields to avoid duplicate
    // INFO keys (which violate the VCF spec and confuse downstream tools).
    if let Some(orig) = original_info {
        for part in orig.split(';') {
            let key = part.split('=').next().unwrap_or(part);
            if is_reserved_info_key(key) {
                continue;
            }
            if let Some(eq_pos) = part.find('=') {
                builder.push(&part[..eq_pos], &part[eq_pos + 1..]);
            } else {
                // Flag field (no value)
                builder.push(part, "");
            }
        }
    }

    builder.build()
}

pub(crate) fn write_sorted_vcf_entries(
    writer: &mut dyn Write,
    mut entries: Vec<(usize, String)>,
) -> AppResult<()> {
    entries.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    for (_, line) in entries {
        writeln!(writer, "{line}")?;
    }
    Ok(())
}

pub(crate) fn variant_context(variant: &VariantInfo) -> String {
    format!(
        "contig '{}' gene '{}' positions {:?}",
        variant.chrom, variant.gene, variant.positions
    )
}

pub(crate) fn get_mnv_depth_from_variant(variant: &VariantInfo, total_reads: &[usize]) -> usize {
    variant
        .mnv_total_reads
        .unwrap_or_else(|| total_reads.iter().sum::<usize>() / total_reads.len().max(1))
}

fn ensure_non_empty_positions(variant: &VariantInfo) -> AppResult<()> {
    if variant.positions.is_empty() {
        return Err(format!("Variant has no positions ({})", variant_context(variant)).into());
    }
    Ok(())
}

fn ensure_len(field: &str, expected: usize, actual: usize, variant: &VariantInfo) -> AppResult<()> {
    if expected != actual {
        return Err(format!(
            "Length mismatch for {}: expected {}, got {} ({})",
            field,
            expected,
            actual,
            variant_context(variant)
        )
        .into());
    }
    Ok(())
}

pub(crate) fn validate_variant_shape(variant: &VariantInfo) -> AppResult<()> {
    ensure_non_empty_positions(variant)?;
    let positions_len = variant.positions.len();
    ensure_len("ref_bases", positions_len, variant.ref_bases.len(), variant)?;
    ensure_len(
        "base_changes",
        positions_len,
        variant.base_changes.len(),
        variant,
    )?;
    Ok(())
}

pub(crate) fn get_required<'a, T>(
    values: &'a [T],
    index: usize,
    field: &str,
    variant: &VariantInfo,
) -> AppResult<&'a T> {
    values.get(index).ok_or_else(|| {
        format!(
            "Missing '{}' at index {} ({})",
            field,
            index,
            variant_context(variant)
        )
        .into()
    })
}

pub(crate) fn reference_subsequence<'a>(
    reference_sequence: &'a str,
    start_1based: usize,
    end_1based: usize,
    variant: &VariantInfo,
) -> AppResult<&'a str> {
    if start_1based == 0 || end_1based == 0 || start_1based > end_1based {
        return Err(format!(
            "Invalid reference slice bounds {}-{} ({})",
            start_1based,
            end_1based,
            variant_context(variant)
        )
        .into());
    }
    if end_1based > reference_sequence.len() {
        return Err(format!(
            "Reference slice out of bounds {}-{} for sequence length {} ({})",
            start_1based,
            end_1based,
            reference_sequence.len(),
            variant_context(variant)
        )
        .into());
    }
    Ok(&reference_sequence[(start_1based - 1)..end_1based])
}

// Strand-bias statistics moved to output/stats.rs
pub(crate) use super::stats::{mnv_strand_bias_p_value, snp_strand_bias_p_value};

pub(crate) fn filter_value(tags: &[&str]) -> String {
    if tags.is_empty() {
        "PASS".to_string()
    } else {
        tags.join(";")
    }
}

pub(crate) type VcfEntry = (usize, String);

pub(crate) struct SnpBamVectors<'a> {
    pub(crate) reads: &'a [usize],
    pub(crate) forward_reads: &'a [usize],
    pub(crate) reverse_reads: &'a [usize],
    pub(crate) total_reads: &'a [usize],
}

#[derive(Clone, Copy)]
pub(crate) struct SnpCallMetrics {
    pub(crate) support_reads: usize,
    pub(crate) forward_reads: usize,
    pub(crate) reverse_reads: usize,
    pub(crate) depth: usize,
    pub(crate) strand_bias_p: Option<f64>,
}

#[derive(Clone, Copy)]
pub(crate) struct MnvCallMetrics {
    pub(crate) support_reads: usize,
    pub(crate) forward_reads: usize,
    pub(crate) reverse_reads: usize,
    pub(crate) depth: usize,
    pub(crate) strand_bias_p: Option<f64>,
}

pub(crate) fn vcf_entry_line(
    chrom: &str,
    pos: usize,
    ref_allele: &str,
    alt_allele: &str,
    filter: &str,
    info: &str,
) -> String {
    format!("{chrom}\t{pos}\t.\t{ref_allele}\t{alt_allele}\t.\t{filter}\t{info}")
}

pub(crate) fn snp_bam_vectors(variant: &VariantInfo) -> AppResult<SnpBamVectors<'_>> {
    let reads = variant
        .snp_reads
        .as_ref()
        .ok_or_else(|| format!("Missing SNP read counts for {}", variant_context(variant)))?;
    let total_reads = variant
        .total_reads
        .as_ref()
        .ok_or_else(|| format!("Missing total read depth for {}", variant_context(variant)))?;
    let forward_reads = variant.snp_forward_reads.as_ref().ok_or_else(|| {
        format!(
            "Missing SNP forward read counts for {}",
            variant_context(variant)
        )
    })?;
    let reverse_reads = variant.snp_reverse_reads.as_ref().ok_or_else(|| {
        format!(
            "Missing SNP reverse read counts for {}",
            variant_context(variant)
        )
    })?;

    ensure_len("snp_reads", variant.positions.len(), reads.len(), variant)?;
    ensure_len(
        "snp_forward_reads",
        variant.positions.len(),
        forward_reads.len(),
        variant,
    )?;
    ensure_len(
        "snp_reverse_reads",
        variant.positions.len(),
        reverse_reads.len(),
        variant,
    )?;
    ensure_len(
        "total_reads",
        variant.positions.len(),
        total_reads.len(),
        variant,
    )?;

    Ok(SnpBamVectors {
        reads,
        forward_reads,
        reverse_reads,
        total_reads,
    })
}

pub(crate) fn build_alt_region(
    reference_sequence: &str,
    positions: &[usize],
    base_changes: &[String],
) -> AppResult<String> {
    if positions.is_empty() {
        return Err("positions must not be empty when building ALT region".into());
    }
    if positions.len() != base_changes.len() {
        return Err(format!(
            "positions/base_changes length mismatch when building ALT region: {} vs {}",
            positions.len(),
            base_changes.len()
        )
        .into());
    }
    let min_pos = *positions
        .iter()
        .min()
        .ok_or_else(|| "positions must not be empty when building ALT region".to_string())?;
    let max_pos = *positions
        .iter()
        .max()
        .ok_or_else(|| "positions must not be empty when building ALT region".to_string())?;
    let mut alt_region = String::new();
    let mut current_pos = min_pos;

    let mut pos_changes: Vec<(usize, &String)> =
        positions.iter().copied().zip(base_changes.iter()).collect();
    pos_changes.sort_by_key(|&(p, _)| p);

    for (p, alt) in pos_changes {
        if p > current_pos {
            if p - 1 > reference_sequence.len() || current_pos == 0 {
                return Err("Reference bounds exceeded when building ALT region".into());
            }
            alt_region.push_str(&reference_sequence[(current_pos - 1)..(p - 1)]);
        }
        alt_region.push_str(alt);
        current_pos = p + 1;
    }

    if current_pos <= max_pos {
        if max_pos > reference_sequence.len() || current_pos == 0 {
            return Err("Reference bounds exceeded when finishing ALT region".into());
        }
        alt_region.push_str(&reference_sequence[(current_pos - 1)..max_pos]);
    }

    Ok(alt_region)
}

pub(crate) fn write_info_header(
    writer: &mut dyn Write,
    bam_provided: bool,
    include_strand_bias_info: bool,
    original_info_headers: &[String],
) -> AppResult<()> {
    writeln!(
        writer,
        "##INFO=<ID=GENE,Number=1,Type=String,Description=\"Gene name\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=AA,Number=1,Type=String,Description=\"Amino acid change\">"
    )?;
    writeln!(writer, "##INFO=<ID=TYPE,Number=1,Type=String,Description=\"Variant type (SNP, MNV, SNP/MNV, INDEL)\">")?;
    writeln!(
        writer,
        "##INFO=<ID=CT,Number=1,Type=String,Description=\"Change type\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=SO,Number=1,Type=String,Description=\"Sequence Ontology consequence term\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=IMPACT,Number=1,Type=String,Description=\"Predicted impact (HIGH, MODERATE, LOW, MODIFIER)\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=GD,Number=1,Type=Integer,Description=\"Grantham distance of the (combined) missense change\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=MNVSHIFT,Number=1,Type=String,Description=\"Combined MNV consequence vs. individual SNVs (MNV-gained / MNV-masked / Concordant)\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=DBS,Number=.,Type=String,Description=\"COSMIC DBS78 class of each doublet (two adjacent substituted bases, across codon boundaries too) this record's substitutions belong to, in ADJSUB order; '.' for a doublet with no class\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=MNVPS,Number=1,Type=Float,Description=\"MNV phasing support: among reads spanning every position of the codon and carrying the least-supported constituent SNV, the fraction that also carry the full MNV haplotype. Absent when no read spans the codon\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=MNVPR,Number=1,Type=Integer,Description=\"Reads the MNVPS ratio was computed from: reads spanning every position of the codon that carry the least-supported constituent SNV\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=LD,Number=1,Type=Float,Description=\"Read-level linkage disequilibrium D-prime between the codon's substitutions, over the molecules observing every position: +1 they travel together as far as their frequencies allow, 0 they co-occur exactly as often as chance predicts, -1 they exclude each other (competing haplotypes). The weakest pair decides\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=LDP,Number=1,Type=Float,Description=\"Two-tailed Fisher exact p-value for the LD table, so a D-prime from four molecules is not read as one from four hundred\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=CPHASE,Number=1,Type=String,Description=\"Arrangement of the codon's substitutions on the molecules that read them all, confirmed by LD and LDP with the phase-conflict thresholds: cis (no molecule carries one without the others, read the codon as one change), trans (no molecule carries more than one, read each on its own unless CATW says one travels with a change outside the row) or unresolved (both arrangements present, a substitution on no molecule, or too few molecules); absent for a row of one variant or when no molecule read every position\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=DPHASE,Number=1,Type=String,Description=\"Phase the input VCF declared for this row's alleles, as verdict:phase_set, with |contradicted-by-reads when the BAM refutes it. The caller's claim, not an observation\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=FSPH,Number=1,Type=String,Description=\"Read-level phasing between this codon and each upstream indel, as verdict:indel_position:cis_reads/informative_reads. Absent when the reads were not consulted\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=NMD,Number=1,Type=String,Description=\"Nonsense-mediated decay prediction for a premature stop under the 50-nt rule (NMD-triggering / NMD-escaping)\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=HGVSG,Number=1,Type=String,Description=\"HGVS genomic descriptor; MNVs use the allele-bracket form (';' percent-encoded per the VCF spec)\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=HGVSC,Number=1,Type=String,Description=\"HGVS coding descriptor for a coding substitution (SNV/MNV) or indel; ';' percent-encoded per the VCF spec\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=SBS96,Number=.,Type=String,Description=\"COSMIC SBS96 class of each single-base substitution, in COMP order, written from the pyrimidine strand (e.g. A[C>T]G); '-' where the trinucleotide context cannot be read, DBS or MBS for a base of a run of adjacent substitutions\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=ADJSUB,Number=.,Type=String,Description=\"HGVS genomic descriptor of each run of two or more adjacent substituted bases this record's substitutions belong to, shared by every record of the run\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=CAT,Number=1,Type=String,Description=\"--catalogue entries this record matches, as label (gene variant), with a note when a codon matches through one of its readings only; percent-encoded per the VCF spec\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=CATW,Number=1,Type=String,Description=\"--catalogue entries withheld because no molecule carries the readings they match through: the codon's substitutions on different molecules, a substitution always with the rest or with another change at the codon, or the amino acid on no molecule at that codon. Only with --bam; percent-encoded per the VCF spec\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=ID83,Number=1,Type=String,Description=\"COSMIC ID83 class of a pure insertion or deletion, as SigProfiler labels it (size:Type:Subtype:count, e.g. 1:Del:C:2)\">"
    )?;
    writeln!(writer, "{}", super::ann::ANN_HEADER)?;
    writeln!(
        writer,
        "##INFO=<ID=EC,Number=1,Type=String,Description=\"Canonical allele event class derived from REF/ALT\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=COMP,Number=.,Type=String,Description=\"Allele event components derived from REF/ALT\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=ODP,Number=.,Type=Integer,Description=\"Original depth from input VCF\">"
    )?;
    writeln!(
        writer,
        "##INFO=<ID=OFREQ,Number=.,Type=Float,Description=\"Original allele frequency from input VCF\">"
    )?;
    if bam_provided {
        writeln!(
            writer,
            "##INFO=<ID=SR,Number=.,Type=Integer,Description=\"SNP read counts per position\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=SRF,Number=.,Type=Integer,Description=\"SNP forward read counts per position\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=SRR,Number=.,Type=Integer,Description=\"SNP reverse read counts per position\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=MR,Number=1,Type=Integer,Description=\"MNV read count\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=MRF,Number=1,Type=Integer,Description=\"MNV forward read count\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=MRR,Number=1,Type=Integer,Description=\"MNV reverse read count\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Calculated depth from BAM at the site\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=FREQ,Number=1,Type=Float,Description=\"Calculated allele frequency from BAM at the site\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=ER,Number=1,Type=Integer,Description=\"Exact event read count for indel/complex alleles\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=ERF,Number=1,Type=Integer,Description=\"Exact event forward read count for indel/complex alleles\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=ERR,Number=1,Type=Integer,Description=\"Exact event reverse read count for indel/complex alleles\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=EDP,Number=1,Type=Integer,Description=\"Exact event depth for indel/complex alleles\">"
        )?;
        writeln!(
            writer,
            "##INFO=<ID=EFREQ,Number=1,Type=Float,Description=\"Exact event allele frequency for indel/complex alleles\">"
        )?;
        if include_strand_bias_info {
            writeln!(
                writer,
                "##INFO=<ID=SBP,Number=1,Type=Float,Description=\"SNP strand bias Fisher exact two-tailed p-value\">"
            )?;
            writeln!(
                writer,
                "##INFO=<ID=MSBP,Number=1,Type=Float,Description=\"MNV strand bias Fisher exact two-tailed p-value\">"
            )?;
        }
    }
    for header_line in original_info_headers {
        writeln!(writer, "{header_line}")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variants::{ChangeType, VariantInfo, VariantType};

    fn make_snp_variant() -> VariantInfo {
        VariantInfo {
            chrom: "chr1".to_string(),
            gene: "geneA".to_string(),
            positions: vec![100],
            ref_bases: vec!["A".to_string()],
            base_changes: vec!["T".to_string()],
            aa_changes: vec!["Ala10Val".to_string()],
            snp_aa_changes: vec!["Ala10Val".to_string()],
            aa_changes_local: vec!["-".to_string()],
            snp_aa_changes_local: vec!["-".to_string()],
            variant_type: VariantType::Snp,
            change_type: ChangeType::NonSynonymous,
            snp_reads: Some(vec![5]),
            snp_forward_reads: Some(vec![3]),
            snp_reverse_reads: Some(vec![2]),
            mnv_reads: None,
            mnv_forward_reads: None,
            mnv_reverse_reads: None,
            mnv_total_reads: None,
            total_reads: Some(vec![20]),
            total_forward_reads: Some(vec![12]),
            total_reverse_reads: Some(vec![8]),
            mnv_total_forward_reads: None,
            mnv_total_reverse_reads: None,
            mnv_phasing_reads: None,
            ref_codon: Some("ACG".to_string()),
            snp_codon: Some("TCG".to_string()),
            mnv_codon: None,
            original_dp: Some(vec![Some(30)]),
            original_freq: Some(vec![Some(0.25)]),
            original_info: None,
            event_class: Some("snp".to_string()),
            event_components: vec!["SNV:100:A>T".to_string()],
            annotations: crate::variants::VariantAnnotations::default(),
        }
    }

    // ---- format_freq ----

    #[test]
    fn test_format_freq_precision() {
        assert_eq!(format_freq(0.5), "0.5000");
        assert_eq!(format_freq(1.0), "1.0000");
        assert_eq!(format_freq(0.0), "0.0000");
        assert_eq!(format_freq(0.12345), "0.1235");
    }

    // ---- INFO value encoding ----

    #[test]
    fn test_encode_info_value_escapes_structural_chars() {
        assert_eq!(encode_info_value("a;b=c,d%e"), "a%3Bb%3Dc%2Cd%25e");
        assert_eq!(encode_info_value("x\ty\nz\r"), "x%09y%0Az%0D");
        // Spaces, ':' and '|' stay readable.
        assert_eq!(encode_info_value("Stop gained"), "Stop gained");
        assert_eq!(
            encode_info_value("SNV:28:G>T|INS:29:+GCT"),
            "SNV:28:G>T|INS:29:+GCT"
        );
        // No reserved chars → unchanged (fast path).
        assert_eq!(encode_info_value("geneA"), "geneA");
    }

    #[test]
    fn test_build_info_string_special_gene_name_does_not_corrupt_info() {
        let mut v = make_snp_variant();
        v.gene = "weird;gene=x,y".to_string();
        let info = build_info_string(
            &v,
            "T",
            Some("Ala10Val"),
            "SNP",
            None,
            None,
            Some(0),
            None,
            None,
            None,
            None,
            None,
        );
        // The whole gene value stays inside the GENE field instead of spilling
        // into spurious INFO keys via its ';' and '='.
        let gene_field = info.split(';').next().unwrap();
        assert_eq!(gene_field, "GENE=weird%3Bgene%3Dx%2Cy", "got: {info}");
        // Nor through the gene fields of ANN, which also split on `|` and `,`.
        assert!(
            info.contains("|weird%3Bgene%3Dx%2Cy|weird%3Bgene%3Dx%2Cy|transcript|"),
            "got: {info}"
        );
    }

    // ---- mnv_phasing_support ----

    fn two_position_variant() -> VariantInfo {
        let mut v = make_snp_variant();
        v.variant_type = VariantType::SnpMnv;
        v.positions = vec![100, 101];
        v.ref_bases = vec!["A".to_string(), "C".to_string()];
        v.base_changes = vec!["T".to_string(), "G".to_string()];
        v
    }

    #[test]
    fn test_mnv_phasing_support_ratio_and_guards() {
        let mut v = two_position_variant();
        // 8 reads span both positions and carry the rarer SNV; 6 of them carry
        // the whole haplotype.
        v.mnv_phasing_reads = Some(8);
        v.mnv_reads = Some(6);
        assert_eq!(mnv_phasing_support(&v), Some(0.75));

        // Perfect linkage.
        v.mnv_reads = Some(8);
        assert_eq!(mnv_phasing_support(&v), Some(1.0));

        // A single SNP is not an MNV, so phasing is not applicable.
        assert_eq!(mnv_phasing_support(&make_snp_variant()), None);
    }

    #[test]
    fn test_mnv_phasing_support_does_not_saturate_on_an_even_mixture() {
        // Ten molecules carry both variants and ten carry only the first: half
        // the reads with that SNV lack its partner. The answer is 0.5, and an
        // earlier formula that divided by the solo reads alone returned 1.0
        // here, calling a coin-flip mixture a perfectly linked haplotype.
        let mut v = two_position_variant();
        v.mnv_reads = Some(10);
        v.mnv_phasing_reads = Some(20);
        assert_eq!(mnv_phasing_support(&v), Some(0.5));
    }

    #[test]
    fn test_mnv_phasing_support_is_unknown_when_no_read_spans_the_codon() {
        // A codon split by an intron, read with fragments too short to reach
        // across it: both SNVs are seen, never together. That is an absence of
        // evidence, so the metric must be absent too, not 0.0 (which reads as
        // "proven to be on different molecules").
        let mut v = two_position_variant();
        v.snp_reads = Some(vec![20, 20]);
        v.mnv_reads = Some(0);
        v.mnv_phasing_reads = Some(0);
        assert_eq!(mnv_phasing_support(&v), None);

        // Likewise when the field was never populated (no BAM).
        v.mnv_phasing_reads = None;
        assert_eq!(mnv_phasing_support(&v), None);
    }

    // ---- filter_value ----

    #[test]
    fn test_filter_value_pass_when_empty() {
        assert_eq!(filter_value(&[]), "PASS");
    }

    #[test]
    fn test_filter_value_single() {
        assert_eq!(filter_value(&["LowSupport"]), "LowSupport");
    }

    #[test]
    fn test_filter_value_multiple() {
        assert_eq!(
            filter_value(&["LowSupport", "StrandBias"]),
            "LowSupport;StrandBias"
        );
    }

    // ---- build_alt_region ----

    #[test]
    fn test_build_alt_region_single_snp() {
        let ref_seq = "ACGTACGT";
        let result = build_alt_region(ref_seq, &[3], &["T".to_string()]).unwrap();
        assert_eq!(result, "T");
    }

    #[test]
    fn test_build_alt_region_two_snps() {
        let ref_seq = "ACGTACGT";
        // positions 2 and 4 (1-based): C->T, T->A
        let result =
            build_alt_region(ref_seq, &[2, 4], &["T".to_string(), "A".to_string()]).unwrap();
        assert_eq!(result, "TGA");
    }

    #[test]
    fn test_build_alt_region_adjacent_snps() {
        let ref_seq = "ACGTACGT";
        let result =
            build_alt_region(ref_seq, &[1, 2], &["T".to_string(), "G".to_string()]).unwrap();
        assert_eq!(result, "TG");
    }

    #[test]
    fn test_build_alt_region_empty_positions_fails() {
        let result = build_alt_region("ACGT", &[], &[]);
        assert!(result.is_err());
    }

    #[test]
    fn test_build_alt_region_mismatch_lengths_fails() {
        let result = build_alt_region("ACGT", &[1, 2], &["T".to_string()]);
        assert!(result.is_err());
    }

    // ---- build_info_string ----

    #[test]
    fn test_build_info_string_basic() {
        let variant = make_snp_variant();
        let info = build_info_string(
            &variant,
            "T",
            Some("Ala10Val"),
            "SNP",
            Some((5, 3, 2)),
            None,
            Some(0),
            Some(20),
            Some(5),
            None,
            None,
            None,
        );
        assert!(info.contains("GENE=geneA"));
        assert!(info.contains("AA=Ala10Val"));
        assert!(info.contains("TYPE=SNP"));
        assert!(info.contains("SR=5"));
        assert!(info.contains("SRF=3"));
        assert!(info.contains("SRR=2"));
        assert!(info.contains("DP=20"));
        assert!(info.contains("FREQ=0.2500"));
        assert!(info.contains("ODP=30"));
        assert!(info.contains("OFREQ=0.2500"));
    }

    #[test]
    fn test_build_info_string_with_original_info() {
        let variant = make_snp_variant();
        let info = build_info_string(
            &variant,
            "T",
            Some("Ala10Val"),
            "SNP",
            None,
            None,
            Some(0),
            None,
            None,
            None,
            None,
            Some("ANN=missense;CLNSIG=pathogenic"),
        );
        assert!(info.contains("CLNSIG=pathogenic"));
        // One ANN key, get_MNV's: the input's entry names no allele this record
        // has, so it does not follow.
        let anns: Vec<&str> = info.split(';').filter(|f| f.starts_with("ANN=")).collect();
        assert_eq!(anns.len(), 1, "{info}");
        assert!(
            anns[0].starts_with("ANN=T|missense_variant|MODERATE|geneA|"),
            "{info}"
        );
    }

    /// A list key is a list a VCF reader can split, and the record of one base
    /// of a codon carries only the runs, doublets and catalogue matches of its
    /// own base.
    #[test]
    fn lists_are_lists_and_a_base_record_keeps_to_its_base() {
        let mut variant = make_snp_variant();
        variant.positions = vec![37, 39];
        variant.ref_bases = vec!["A".into(), "C".into()];
        variant.base_changes = vec!["C".into(), "T".into()];
        variant.variant_type = VariantType::SnpMnv;
        variant.annotations.adjacent_substitutions =
            vec!["g.36_37delinsGC".into(), "g.39_40delinsTC".into()];
        variant.annotations.dbs_class = Some("TT>GC, CT>TC".into());
        variant.annotations.sbs96 = vec!["DBS".into(), "DBS".into()];
        variant.annotations.catalogue = vec!["codon hit".into()];
        variant.annotations.catalogue_bases = vec![vec!["first base hit".into()], vec![]];
        let field = |info: &str, key: &str| -> Option<String> {
            info.split(';')
                .find_map(|f| f.strip_prefix(&format!("{key}=")).map(str::to_string))
        };
        let whole = build_info_string(
            &variant, "CAT", None, "MNV", None, None, None, None, None, None, None, None,
        );
        assert_eq!(field(&whole, "SBS96").as_deref(), Some("DBS,DBS"));
        assert_eq!(
            field(&whole, "ADJSUB").as_deref(),
            Some("g.36_37delinsGC,g.39_40delinsTC")
        );
        assert_eq!(field(&whole, "DBS").as_deref(), Some("TT>GC,CT>TC"));
        assert_eq!(field(&whole, "CAT").as_deref(), Some("codon hit"));
        let second = build_info_string(
            &variant,
            "T",
            None,
            "SNP",
            None,
            None,
            Some(1),
            None,
            None,
            None,
            None,
            None,
        );
        assert_eq!(field(&second, "ADJSUB").as_deref(), Some("g.39_40delinsTC"));
        assert_eq!(field(&second, "DBS").as_deref(), Some("CT>TC"));
        assert_eq!(field(&second, "CAT"), None);
        let first = build_info_string(
            &variant,
            "C",
            None,
            "SNP",
            None,
            None,
            Some(0),
            None,
            None,
            None,
            None,
            None,
        );
        assert_eq!(field(&first, "DBS").as_deref(), Some("TT>GC"));
        assert_eq!(field(&first, "CAT").as_deref(), Some("first base hit"));
    }

    #[test]
    fn test_build_info_string_skips_reserved_original_keys() {
        let variant = make_snp_variant();
        // DP and FREQ are reserved — should NOT appear from original_info
        let info = build_info_string(
            &variant,
            "T",
            None,
            "SNP",
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            Some("DP=99;CUSTOM=yes"),
        );
        assert!(info.contains("CUSTOM=yes"));
        // DP from original should be skipped (it's reserved)
        assert!(!info.contains("DP=99"));
    }

    // ---- validate_variant_shape ----

    #[test]
    fn test_validate_variant_shape_ok() {
        let variant = make_snp_variant();
        assert!(validate_variant_shape(&variant).is_ok());
    }

    #[test]
    fn test_validate_variant_shape_empty_positions() {
        let mut variant = make_snp_variant();
        variant.positions = vec![];
        assert!(validate_variant_shape(&variant).is_err());
    }

    #[test]
    fn test_validate_variant_shape_mismatched_lengths() {
        let mut variant = make_snp_variant();
        variant.ref_bases = vec!["A".to_string(), "C".to_string()];
        assert!(validate_variant_shape(&variant).is_err());
    }

    // ---- snp_aa_for_index ----

    #[test]
    fn test_snp_aa_for_index_valid() {
        let variant = make_snp_variant();
        assert_eq!(snp_aa_for_index(&variant, 0), "Ala10Val");
    }

    #[test]
    fn test_snp_aa_for_index_out_of_range_falls_back() {
        let variant = make_snp_variant();
        // Index 5 doesn't exist, falls back to aa_changes[0]
        assert_eq!(snp_aa_for_index(&variant, 5), "Ala10Val");
    }

    // ---- reference_subsequence ----

    #[test]
    fn test_reference_subsequence_valid() {
        let variant = make_snp_variant();
        let seq = reference_subsequence("ACGTACGT", 2, 5, &variant).unwrap();
        assert_eq!(seq, "CGTA");
    }

    #[test]
    fn test_reference_subsequence_out_of_bounds() {
        let variant = make_snp_variant();
        let result = reference_subsequence("ACGT", 1, 10, &variant);
        assert!(result.is_err());
    }

    #[test]
    fn test_reference_subsequence_zero_start() {
        let variant = make_snp_variant();
        let result = reference_subsequence("ACGT", 0, 2, &variant);
        assert!(result.is_err());
    }

    /// A record publishes the strand-bias p-value its FILTER was decided on.
    ///
    /// Six fixed decimals printed everything below 5e-7 as exactly `0.000000`
    /// while the FILTER decision compared the full-precision value, so one file
    /// could hold two records whose only reported strand-bias evidence was
    /// identical and whose FILTER columns disagreed, and the verdict could not
    /// be reproduced from the numbers the file published. It also flattened the
    /// ordering the exact test goes out of its way to preserve.
    #[test]
    fn strand_bias_p_values_far_apart_are_printed_apart() {
        let weaker = crate::output::stats::fisher_exact_two_tailed(13, 0, 0, 13);
        let stronger = crate::output::stats::fisher_exact_two_tailed(30, 0, 0, 30);
        assert!(stronger < weaker, "the larger table is the stronger bias");
        assert!(
            weaker < 1e-6,
            "both sit below the six decimals that used to be printed: {weaker}"
        );

        let sbp_of = |p: f64| {
            let info = build_info_string(
                &make_snp_variant(),
                "T",
                Some("Ala10Val"),
                "SNP",
                None,
                None,
                Some(0),
                None,
                None,
                Some(p),
                None,
                None,
            );
            info.split(';')
                .find_map(|field| field.strip_prefix("SBP=").map(str::to_string))
                .expect("SBP is emitted when a p-value is supplied")
        };

        let printed_weaker = sbp_of(weaker);
        let printed_stronger = sbp_of(stronger);
        assert_ne!(
            printed_weaker, printed_stronger,
            "two records ten orders of magnitude apart printed the same p-value"
        );
        // And each printed value names the number the filter compared.
        for (printed, value) in [(&printed_weaker, weaker), (&printed_stronger, stronger)] {
            let parsed: f64 = printed.parse().expect("a number");
            assert!(
                (parsed - value).abs() <= value * 1e-3,
                "{printed} does not name {value}"
            );
        }
    }
}
