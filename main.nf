nextflow.enable.dsl=2

params.samples   = "samples.csv"
params.reference = "reference.fa"
params.outdir    = "results"

workflow {

    samples_ch = Channel
        .fromPath(params.samples)
        .splitCsv(header: true)
        .map { row ->

            tuple(
                row.group,
                row.sample,
                file(row.r1),
                file(row.r2)
            )
        }

    grouped_ch = samples_ch.groupTuple(by: 0)

    reads_ch = grouped_ch.flatMap { group, samples, r1s, r2s ->

        def result = []

        for (int i = 0; i < samples.size(); i++) {

            result << tuple(
                group,
                samples[i],
                r1s[i],
                r2s[i]
            )
        }

        return result
    }

    FASTQC_RAW(reads_ch)

    trimmed_reads = TRIM_READS(reads_ch)

    FASTQC_TRIM(trimmed_reads)

    ref_ch = Channel.value(file(params.reference))

    mapped_reads = MAP_READS(trimmed_reads, ref_ch)

    COVERAGE(mapped_reads)

    mpileup_files = BCFTOOLS_MPILEUP(mapped_reads)

    variant_files = BCFTOOLS_CALL(mpileup_files)

    filtered_variants = FILTER_VARIANTS(variant_files)

    filtered_variants.collect().view()
}

process FASTQC_RAW {

    tag "$sample"

    publishDir "${params.outdir}/fastqc_raw", mode: 'copy'

    input:
    tuple val(group), val(sample), path(r1), path(r2)

    output:
    path "*_fastqc.html"

    script:
    """
    fastqc $r1 $r2
    """
}

process TRIM_READS {

    tag "$sample"

    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    tuple val(group), val(sample), path(r1), path(r2)

    output:
    tuple val(group),
          val(sample),
          path("${sample}_R1.trim.fastq.gz"),
          path("${sample}_R2.trim.fastq.gz")

    script:
    """
    fastp \
        -i $r1 \
        -I $r2 \
        -o ${sample}_R1.trim.fastq.gz \
        -O ${sample}_R2.trim.fastq.gz \
        --html ${sample}_fastp.html
    """
}

process FASTQC_TRIM {

    tag "$sample"

    publishDir "${params.outdir}/fastqc_trimmed", mode: 'copy'

    input:
    tuple val(group), val(sample), path(r1), path(r2)

    output:
    path "*_fastqc.html"

    script:
    """
    fastqc $r1 $r2
    """
}

process MAP_READS {

    tag "$sample"

    publishDir "${params.outdir}/mapping", mode: 'copy'

    input:
    tuple val(group), val(sample), path(r1), path(r2)
    path ref

    output:
    tuple val(group),
          val(sample),
          path("${sample}.bam"),
          path(ref)

    script:
    """
    bwa index $ref

    samtools faidx $ref

    bwa mem $ref $r1 $r2 | \
        samtools sort -o ${sample}.bam

    samtools index ${sample}.bam
    """
}

process COVERAGE {

    tag "$sample"

    publishDir "${params.outdir}/coverage", mode: 'copy'

    input:
    tuple val(group), val(sample), path(bam), path(ref)

    output:
    path "${sample}_coverage.txt"

    script:
    """
    samtools depth $bam > ${sample}_coverage.txt
    """
}

process BCFTOOLS_MPILEUP {

    tag "$sample"

    publishDir "${params.outdir}/mpileup", mode: 'copy'

    input:
    tuple val(group), val(sample), path(bam), path(ref)

    output:
    tuple val(group),
          val(sample),
          path("${sample}.bcf"),
          path(ref)

    script:
    """
    bcftools mpileup \
        -Ob \
        -f $ref \
        $bam \
        -o ${sample}.bcf
    """
}

process BCFTOOLS_CALL {

    tag "$sample"

    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    tuple val(group), val(sample), path(bcf), path(ref)

    output:
    tuple val(group),
          val(sample),
          path("${sample}.vcf")

    script:
    """
    bcftools call \
        -mv \
        $bcf > ${sample}.vcf
    """
}

process FILTER_VARIANTS {

    tag "$sample"

    publishDir "${params.outdir}/filtered_variants", mode: 'copy'

    input:
    tuple val(group), val(sample), path(vcf)

    output:
    path "${sample}.filtered.vcf"

    script:
    """
    bcftools filter \
        -i 'QUAL>20 && DP>10' \
        $vcf > ${sample}.filtered.vcf
    """

    stub:
    """
    touch ${sample}.filtered.vcf
    """
}



