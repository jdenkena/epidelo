process MAX_READ_LENGTH_FROM_SAM {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/biocontainers/coreutils:9.11':
        'quay.io/biocontainers/coreutils:9.11' }"

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path('maxDist_*.tsv'), emit: maxdist
    tuple val("${task.process}"), val('awk'), eval('echo unknown'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: meta.id
    """
    awk 'BEGIN{OFS="\t"} \$3 != "*" && \$10 != "*" { len = length(\$10); if (len > max[\$3]) max[\$3] = len } END { for (chr in max) print chr, max[chr] }' \
        ${sam} \
        | sort -V \
        > maxDist_${prefix}.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    cat > maxDist_${prefix}.tsv <<END
chr1	10000
END
    """
}
