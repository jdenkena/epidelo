process SUMMARIZE_METHYLATION_CLUSTERS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d4/d48f98b2377103511854c4eaafa26d2889833e277f82705fbccb1d95f4924e1c/data':
        'community.wave.seqera.io/library/bioconductor-methimpute_r-base_r-data.table_r-optparse:7c82a79a98012e6e' }"

    input:
    tuple val(meta), path(regions), path(variants), path(phased), path(reads)
    
    output:
    tuple val(meta), path("MultiClusterRegions.txt")  , emit: multi_regions
    tuple val(meta), path("OneClusterRegions.txt")    , emit: one_regions
    tuple val(meta), path("MultiClusterVariants.txt") , emit: multi_variants
    tuple val(meta), path("OneClusterVariants.txt")   , emit: one_variants

    tuple val("${task.process}"), val('R'), eval("Rscript --version 2>&1 | sed 's/^Rscript (R) version //; s/ .*//'"), emit: versions_r, topic: versions
    tuple val("${task.process}"), val('optparse'), eval("Rscript -e 'cat(as.character(packageVersion(\"optparse\")))'"), emit: versions_optparse, topic: versions
    tuple val("${task.process}"), val('GenomicRanges'), eval("Rscript -e 'cat(as.character(packageVersion(\"GenomicRanges\")))'"), emit: versions_genomicranges, topic: versions
    tuple val("${task.process}"), val('data.table'), eval("Rscript -e 'cat(as.character(packageVersion(\"data.table\")))'"), emit: versions_datatable, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: meta.id
    def args = task.ext.args ?: ''

    """
    Rscript ${moduleDir}/scripts/summarizeMethylationClusters.R \\
        --regions ${regions} \\
        --variants ${variants} \\
        --phased ${phased} \\
        --reads ${reads} \\
        --output-dir . \\
        ${args}
    """

    stub:
    """
    touch MultiClusterRegions.txt
    touch OneClusterRegions.txt
    touch MultiClusterVariants.txt
    touch OneClusterVariants.txt
    """
}
