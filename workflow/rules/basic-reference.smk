# Basic reference-based assembly, used only to benchmark the modified method in
# reference-assembly.smk. Identical to the modified method except that it skips
# de novo assembly (megahit) and taxonomic filtering of contigs (kraken2): all
# fastp-trimmed reads are mapped directly to the reference. Every downstream step
# (depth masking, variant calling/filtering, consensus) reuses the same rules and
# parameters, so differences between the two consensus genomes are attributable
# to the de novo + taxonomic filtering steps alone.

COMPARISON_OGS = ["FP06", "FP08", "FP17"]
_unknown = [og for og in COMPARISON_OGS if og not in ORIGINAL_SAMPLES]
if _unknown:
    raise ValueError( f"assembly_comparison.samples contains unknown original samples: {_unknown}" )

BASIC_DIR = "intermediates/basic_reference"


use rule alignment_minimap as alignment_basic with:
    message: "Mapping all trimmed reads for {wildcards.sample} to {input.reference} (basic reference-based method)."
    input:
        reads1=rules.fastq.output.cleaned_r1,
        reads2=rules.fastq.output.cleaned_r2,
        reference=REFERENCE,
        reference_index=rules.index_reference.output.reference_index
    output:
        alignment=BASIC_DIR + "/aligned/{sample}.sorted.bam"
    wildcard_constraints:
        sample="[^/]+"
    group: "basic"


use rule generate_low_coverage_mask as generate_low_coverage_mask_basic with:
    input:
        alignment=rules.alignment_basic.output.alignment
    output:
        depth=BASIC_DIR + "/depth/{sample}.depth",
        depth_mask=temp( BASIC_DIR + "/depth/{sample}.depthmask.bed" )
    wildcard_constraints:
        sample="[^/]+"
    group: "basic"


use rule call_variants_from_alignment as call_variants_from_alignment_basic with:
    input:
        alignment=rules.alignment_basic.output.alignment,
        reference=REFERENCE,
        reference_index=rules.index_reference.output.reference_index
    output:
        variants=BASIC_DIR + "/variants/{sample}.bcftools.vcf"
    wildcard_constraints:
        sample="[^/]+"
    group: "basic"


use rule filter_variants as filter_variants_basic with:
    input:
        variants=rules.call_variants_from_alignment_basic.output.variants
    output:
        filtered_variants=BASIC_DIR + "/variants/{sample}.bcftools.filt.vcf"
    wildcard_constraints:
        sample="[^/]+"
    group: "basic"


use rule combine_depth_variants_mask as combine_depth_variants_mask_basic with:
    input:
        variants=rules.call_variants_from_alignment_basic.output.variants,
        depth_mask=rules.generate_low_coverage_mask_basic.output.depth_mask
    output:
        bcftools_filtered_mask=BASIC_DIR + "/variants/{sample}.vcffiltered.bed",
        depth_filtered_mask=BASIC_DIR + "/variants/{sample}.allmask.bed"
    wildcard_constraints:
        sample="[^/]+"
    group: "basic"


use rule align_and_normalize_variants as align_and_normalize_variants_basic with:
    input:
        variants=rules.filter_variants_basic.output.filtered_variants,
        reference=REFERENCE,
        reference_index=rules.index_reference.output.reference_index
    output:
        normalized_variants=BASIC_DIR + "/variants/{sample}.bcftools.filt.norm.vcf.gz",
        variant_index=BASIC_DIR + "/variants/{sample}.bcftools.filt.norm.vcf.gz.csi"
    wildcard_constraints:
        sample="[^/]+"
    group: "basic"


use rule call_consensus as call_consensus_basic with:
    input:
        variants=rules.align_and_normalize_variants_basic.output.normalized_variants,
        variant_index=rules.align_and_normalize_variants_basic.output.variant_index,
        depth_mask=rules.combine_depth_variants_mask_basic.output.depth_filtered_mask,
        reference=REFERENCE,
        reference_index=rules.index_reference.output.reference_index
    output:
        consensus_sequence="results/consensus_basic/{sample}.consensus.fasta"
    wildcard_constraints:
        sample="[^/]+"
    group: "basic"

use rule calculate_consensus_distance as calculate_consensus_distance_basic with:
    input:
        consensus_sequences = lambda wildcards: expand( "results/consensus_basic/{sample}.consensus.fasta", sample=ORIGINAL_SAMPLES[wildcards.og] ),
        mask = "resources/empty.bed"
    output:
        alignment = temp( "intermediates/tmp_basic/{og}.alignment.fasta" ),
        masked_alignment = temp( "intermediates/tmp_basic/{og}.masked-alignment.fasta" ),
        distance = "intermediates/distances_basic/{og}.distance.csv"
    params:
        script = "workflow/scripts/mask_fasta.py"

use rule rule combine_consensus_distances as combine_consensus_distances_basic:
    input:
        distances = expand( "intermediates/distances_basic/{og}.distance.csv", og=ORIGINAL_SAMPLES )
    output:
        distances = "results/reports/consensus_distances_basic.csv"
