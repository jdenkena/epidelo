process CLUSTER_TAG {
    tag "${meta.id}"
    label 'process_single'

     // TODO nf-core: See section in main README for further information regarding finding and adding container addresses to the section below.
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cc/ccd32585d3cc35513ad4b4389b710b463d9f9e1a93a65f88a4cafb358295d058/data':
        'community.wave.seqera.io/library/python:3.9.0--3955c847ce72ff80' }"

    input:
    tuple val(meta), path(nphase_dir), path(methylation_sam), val(min_ovl), val(max_id)

    output:
    tuple val(meta), path("${meta.id}*.sam"), emit: tagged_sam
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed "s/Python //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: meta.id
    """
    python ${moduleDir}/scripts/clusterTag.py \
        --phasedPath ${nphase_dir} \
        --maxID ${max_id} \
        --minOvl ${min_ovl} \
        --sampleName ${prefix} \
        --pathToSam ${methylation_sam} \
        ${args}

    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    touch ${prefix}.sam
    """
}
