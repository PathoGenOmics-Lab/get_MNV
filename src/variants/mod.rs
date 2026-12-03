//! Variant data types (SNP, MNV, Indel), codon processing, and amino acid
//! change classification.

pub mod catalogue;
pub mod catalogue_codons;
mod codon;
pub mod consequence;
pub mod declared_phase;
mod event;
pub mod hgvs;
pub mod id83;
pub mod linkage;
#[cfg(test)]
mod property_tests;
pub mod runs;
pub mod sbs;
pub mod splice;
mod types;

// Re-export all public types and functions
pub use codon::{
    build_intergenic_variant, build_intron_variant, build_non_coding_variant, build_splice_variant,
    coding_number, codon_holding, genomic_for_cds, get_mnv_variants_for_gene,
    get_mnv_variants_for_gene_with_config, intron_span, last_cds_position,
    lies_outside_coding_sequence, local_haplotype_components, noncodon_hgvs_c, pair_key,
    phased_haplotype_variant, process_codon, CodingNumbering, FrameshiftPairKey, FrameshiftPhasing,
    IndelAnnotationConfig, PairLinkage,
};
pub use event::{
    decompose_allele, observation_ref_len, parse_component_label, substitution_components,
    AlleleComponent, AlleleComponentKind, AlleleEvent, AlleleEventClass,
};
pub use types::*;
