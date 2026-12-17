// Concatenate the chunked FASTQs MinKNOW writes per barcode
// (fastq_pass/barcodeNN/*_0.fastq.gz, *_1.fastq.gz, ...) into one file.
// Concatenated gzip members are themselves valid gzip, so no recompression.
// The output is not named <id>.fastq.gz: SAMTOOLS_FASTQ writes that name, and
// on the minimap2 path without trimming this file is its input.

process CAT_FASTQ {
    tag "${meta.id}"

    input:
    tuple val(meta), path(fastqs, stageAs: 'in/*')

    output:
    tuple val(meta), path("${meta.id}.merged.fastq.gz"), emit: reads

    script:
    """
    cat in/* > ${meta.id}.merged.fastq.gz
    """

    stub:
    """
    touch ${meta.id}.merged.fastq.gz
    """
}
