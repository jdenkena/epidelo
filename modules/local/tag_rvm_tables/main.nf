process TAG_RVM_TABLES {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/aptible/alpine:3.3':
        'quay.io/aptible/alpine:3.3' }"

    input:
    tuple val(meta), path(variants), path(phased)

    output:
    tuple val(meta), path('*_variants.rvm_tagged.bed'), emit: variants
    tuple val(meta), path('*_phasedDataSimple.rvm_tagged.bed'), emit: phased
    tuple val("${task.process}"), val('awk'), eval('echo unknown'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: meta.id
    def rvm_id = meta.rvm_id
    """
    awk -v rvm_id="${rvm_id}" 'BEGIN{OFS="\\t"} NF >= 4 {
        \$4 = rvm_id "_" \$4
        print
    }' ${variants} > ${prefix}_variants.rvm_tagged.bed

    awk -v rvm_id="${rvm_id}" 'BEGIN{OFS="\\t"} NF >= 4 {
        \$4 = rvm_id "_" \$4
        print
    }' ${phased} > ${prefix}_phasedDataSimple.rvm_tagged.bed
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    def rvm_id = meta.rvm_id
    """
    cat > ${prefix}_variants.rvm_tagged.bed <<END
chr1	1000	1200	${rvm_id}_variant_1	0	*	1001	1201	255,0,0
END

    cat > ${prefix}_phasedDataSimple.rvm_tagged.bed <<END
chr1	1000	1200	${rvm_id}_mergedCluster_1	0	*	1001	1201	255,0,0
END
    """
}
