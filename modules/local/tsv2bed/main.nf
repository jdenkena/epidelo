process TSV2BED {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/14/149427d34a276b2a47fca7186018201b926accd662b2f673a0fc00bf929e6e61/data':
        'community.wave.seqera.io/library/findutils_r-base:c063c8601c9c4761' }"

    input:
    tuple val(meta),
          path(variants),
          path(phased),
          path(reads)

    output:
    tuple val(meta), path("*_variants.bed"), path("*_phasedDataSimple.bed"), emit: bed
    tuple val("${task.process}"), val('r'), eval('Rscript --version 2>&1 | sed "s/R scripting front-end version //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: meta.id
    """
    Rscript ${moduleDir}/scripts/tsv2bed.R "${variants}"
    Rscript ${moduleDir}/scripts/tsv2bed.R "${phased}"

    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    touch ./${prefix}_variants.bed
    touch ./${prefix}_phasedDataSimple.bed
    """
}
