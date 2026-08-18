process TAG_RVM_TABLES {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/aptible/alpine:3.3':
        'quay.io/aptible/alpine:3.3' }"

    input:
    tuple val(meta), path(nphase_dir)

    output:
    tuple val(meta), path('*_variants.rvm_tagged.tsv'), emit: variants
    tuple val(meta), path('*_phasedDataSimple.rvm_tagged.tsv'), emit: phased
    tuple val(meta), path('*_clusterReadNames.rvm_tagged.tsv'), emit: reads
    tuple val("${task.process}"), val('awk'), eval('echo unknown'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: meta.id
    def rvm_id = meta.rvm_id
    """
    variants_file=""
    for f in "${nphase_dir}"/Phased/*_variants.tsv; do
        [[ -e "\$f" ]] || continue
        variants_file="\$f"
        break
    done

    phased_file=""
    for f in "${nphase_dir}"/Phased/*_phasedDataSimple.tsv; do
        [[ -e "\$f" ]] || continue
        phased_file="\$f"
        break
    done

    reads_file=""
    for f in "${nphase_dir}"/Phased/*_clusterReadNames.tsv; do
        [[ -e "\$f" ]] || continue
        reads_file="\$f"
        break
    done

    if [[ -z "\$variants_file" ]]; then
        echo "ERROR: Could not find *_variants.tsv in ${nphase_dir}" >&2
        exit 1
    fi

    if [[ -z "\$phased_file" ]]; then
        echo "ERROR: Could not find *_phasedDataSimple.tsv in ${nphase_dir}" >&2
        exit 1
    fi

    if [[ -z "\$reads_file" ]]; then
        echo "ERROR: Could not find *_clusterReadNames.tsv in ${nphase_dir}" >&2
        exit 1
    fi

    awk -v rvm_id="${rvm_id}" 'BEGIN{OFS="\\t"} NF >= 4 {
        \$1 = rvm_id "_" \$1
        print
    }' \${variants_file} > ${prefix}_variants.rvm_tagged.tsv

    awk -v rvm_id="${rvm_id}" 'BEGIN{OFS="\\t"} NF >= 4 {
        \$1 = rvm_id "_" \$1
        print
    }' \${phased_file} > ${prefix}_phasedDataSimple.rvm_tagged.tsv

    awk -v rvm_id="${rvm_id}" 'BEGIN{OFS="\\t"} NF >= 2 {
        \$1 = rvm_id "_" \$1
        print
    }' \${reads_file} > ${prefix}_clusterReadNames.rvm_tagged.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    def rvm_id = meta.rvm_id
    """
    cat > ${prefix}_variants.rvm_tagged.tsv <<END
${rvm_id}_mergedCluster_1\tchr1\t1001\tC	
END

    cat > ${prefix}_phasedDataSimple.rvm_tagged.tsv <<END
${rvm_id}_mergedCluster_1\t1000\t1200\tchr1\t1	
END

cat > ${prefix}_clusterReadNames.rvm_tagged.tsv <<END
${rvm_id}_mergedCluster_1\tread123456	
END
    """
}
