nextflow.enable.dsl = 2
 
workflow {
 
    Channel

        .fromFilePairs(params.reads)

        .set { read_pairs }
 
    read_pairs.view()
 
    aligned_bams = STAR_ALIGN(

        read_pairs,

        params.star_index

    )
 
    counts = FEATURECOUNTS(

        aligned_bams.collect(),

        params.gtf

    )
 
    DESEQ2(

        counts,

        file(params.metadata)

    )

}
 
/* ================= STAR ================= */
 
process STAR_ALIGN {
 
    tag { sample_id }
 
    publishDir "${params.outdir}/star", mode: 'copy'
 
    cpus 8

    memory '32 GB'
 
    input:

    tuple val(sample_id), path(reads)

    path star_index
 
    output:

    path "${sample_id}_Aligned.sortedByCoord.out.bam"
 
    script:
    """
    STAR \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${star_index} \\
        --readFilesIn ${reads[0]} ${reads[1]} \\
        --readFilesCommand zcat \\
        --outFileNamePrefix ${sample_id}_ \\
        --outSAMtype BAM SortedByCoordinate \\
	--limitBAMsortRAM 50000000000
    """
}
 
/* ================= COUNTS ================= */
 
process FEATURECOUNTS {
 
    tag "featureCounts"
 
    publishDir "${params.outdir}/counts", mode: 'copy'
 
    cpus 4

    memory '16 GB'
 
    input:

    path bam_files

    path gtf
 
    output:

    path "gene_counts.txt"
 
    script:

    """

    featureCounts \\
        -T ${task.cpus} \\
        -a ${gtf} \\
        -p -B -C \\
	-o gene_counts.txt \\
        ${bam_files}
    """

}
 
/* ================= DESEQ2 ================= */

process DESEQ2 {
 
    tag "DESeq2"
 
    publishDir "${params.outdir}/deseq2", mode: 'copy'
 
    cpus 2
    memory '8 GB'
 
    input:
    path counts
    path metadata
 
    output:
    path "deseq2_results.csv"
    path "normalized_counts.csv"
    path "PCA_plot.png"
    path "Volcano_plot.png"
 
    script:
    """
    Rscript ${projectDir}/scripts/deseq2.R \
        ${counts} \
        ${metadata}
    """
}
