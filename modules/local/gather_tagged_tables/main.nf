process GATHER_TAGGED_TABLES {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/aptible/alpine:3.3':
        'quay.io/aptible/alpine:3.3' }"

    input:
    tuple val(meta), path(variant_bed), path(phased_bed)

    output:
    tuple val(meta), path("${meta.id}.all_rvms.variants.bed"), emit: variants
    tuple val(meta), path("${meta.id}.all_rvms.phasedDataSimple.bed"), emit: phased
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed "s/Python //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    cat ${variant_bed} > ${meta.id}.all_rvms.variants.bed
    cat ${phased_bed} > ${meta.id}.all_rvms.phasedDataSimple.bed
    """

    stub:
    """
    cat > ${meta.id}.all_rvms.variants.bed <<END
chr1	1000	1200	rvm1__variant_1	0	*	1001	1201	255,0,0
END

    cat > ${meta.id}.all_rvms.phasedDataSimple.bed <<END
chr1	1000	1200	rvm1__mergedCluster_1	0	*	1001	1201	255,0,0
END
    """
}
