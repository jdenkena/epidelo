process CLUSTER_TAG {
    tag "${meta.id}"
    label 'process_single'

     // TODO nf-core: See section in main README for further information regarding finding and adding container addresses to the section below.
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/1a/1ab3ec9fe74c79683194dac2a752a3b4c2fa87bb758bd38f3758d574062e493d/data':
        'community.wave.seqera.io/library/pandas_python:9187dc69412d7b13' }"

    input:
    tuple val(meta), path(phasedDataSimple), path(clusterReadNames), path(methylation_sam), val(min_ovl), val(min_sim), val(max_id), val(min_len)

    output:
    tuple val(meta), path("${meta.id}*.sam"), emit: tagged_sam
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed "s/Python //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = "${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}"
    """
    python ${moduleDir}/scripts/clusterTag.py \\
        --clusterReadNames ${clusterReadNames} \\
        --phasedDataSimple ${phasedDataSimple} \\
        --pathToSam ${methylation_sam} \\
        --pathToSamTagged ${prefix}.sam \\
        ${args}

    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    touch ${prefix}.sam
    """
}
