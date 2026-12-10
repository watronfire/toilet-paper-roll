use rule fastq as fastq_posthoc with:
    input:
        reads1=lambda wildcards: POSTHOC[wildcards.sample]["read1"],
        reads2=lambda wildcards: POSTHOC[wildcards.sample]["read2"]
    output:
        cleaned_r1 = "intermediates/trimmed_reads_posthoc/{sample}_R1.trim.fastq.gz",
        cleaned_r2 = "intermediates/trimmed_reads_posthoc/{sample}_R2.trim.fastq.gz",
        json_report=temp("results/reports_posthoc/fastqc/{sample}_fastp.json"),
        html_report=temp("results/reports/fastqc_posthoc/{sample}_fastp.html")


use rule megahit as megahit_posthoc with:
    input:
        r1 = rules.fastq_posthoc.output.cleaned_r1,
        r2 = rules.fastq_posthoc.output.cleaned_r2
    params:
        temp_outdir = "intermediates/assembly_posthoc/{sample}/tmp"
    output:
        outdir = directory("intermediates/assembly_posthoc/{sample}"),
        contigs = temp("intermediates/assembly_posthoc/{sample}/{sample}.contigs.fa")


use rule classify_contigs as classify_contigs_posthoc with:
    input:
        contigs = rules.megahit_posthoc.output.contigs
    output:
        kraken_results = "results/kraken_posthoc/{sample}.kraken.txt",
        kraken_report = "results/kraken_posthoc/{sample}.report.txt"


use rule map_to_contigs as map_to_contigs_posthoc with:
    input:
        contigs = rules.megahit_posthoc.output.contigs,
        reads1 = rules.fastq_posthoc.output.cleaned_r1,
        reads2 = rules.fastq_posthoc.output.cleaned_r2,
    output:
        alignment = "intermediates/assembly_posthoc/{sample}/{sample}.bam"


use rule extract_vibrio_reads_from_contigs as extract_vibrio_reads_from_contigs_posthoc with:
    input:
        alignment = rules.map_to_contigs_posthoc.output.alignment,
        contigs = rules.megahit_posthoc.output.contigs,
        kraken_results = rules.classify_contigs_posthoc.output.kraken_results,
        kraken_report = rules.classify_contigs_posthoc.output.kraken_report
    output:
        vibrio_contigs = "intermediates/assembly_posthoc/{sample}/{sample}.vibrio.fasta",
        vibrio_bed = "intermediates/assembly_posthoc/{sample}/{sample}.vibrio.bed",
        filtered_reads1 = "intermediates/filtered_reads_posthoc/{sample}.R1.fastq.gz",
        filtered_reads2 = "intermediates/filtered_reads_posthoc/{sample}.R2.fastq.gz",


use rule alignment_minimap as alignment_minimap_posthoc with:
    input:
        reads1=rules.extract_vibrio_reads_from_contigs_posthoc.output.filtered_reads1,
        reads2=rules.extract_vibrio_reads_from_contigs_posthoc.output.filtered_reads2,
        reference=REFERENCE,
        reference_index=rules.index_reference.output.reference_index
    output:
        alignment="intermediates/merged_aligned_bams_posthoc/{sample}.sorted.bam"


use rule subsample_reads as subsample_reads_posthoc with:
    input:
        read1 = lambda wildcards: POSTHOC[wildcards.sample]["read1"],
        bam = rules.alignment_minimap_posthoc.output.alignment
    output:
        subsampled_names = "intermediates/subsamples_posthoc/{sample}.{reads}.{trial}.txt",
        subsampled_bam = "intermediates/subsamples_posthoc/{sample}.{reads}.{trial}.bam"


use rule calculate_subsampled_depth as calculate_subsampled_depth_posthoc with:
    input:
        alignment = rules.subsample_reads_posthoc.output.subsampled_bam
    output:
        depth = temp( "intermediates/subsampled_depth_posthoc/{sample}.{reads}.{trial}.txt" ),
        coverage = "intermediates/subsampled_coverage_posthoc/{sample}.{reads}.{trial}.txt"


use rule combine_subsampled_coverage as combine_subsampled_coverage_posthoc with:
    input:
        coverages = expand( "intermediates/subsampled_coverage_posthoc/{sample}.{reads}.{trial}.txt", sample=POSTHOC, reads=[1_000_000], trial=range(1) )
    output:
        coverage_report = "results_posthoc/coverage_subsample.csv"
