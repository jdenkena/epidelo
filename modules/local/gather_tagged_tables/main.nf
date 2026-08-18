process GATHER_TAGGED_TABLES {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/aptible/alpine:3.3':
        'quay.io/aptible/alpine:3.3' }"

    input:
    tuple val(meta), 
          path(variants), 
          path(phased),
          path(reads),
          val(min_ovl),
          val(min_sim),
          val(max_id),
          val(min_len)

    output:
    tuple val(meta), 
        path("${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_variants.tsv"), 
        path("${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_phasedDataSimple.tsv"), 
        path("${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_clusterReadNames.tsv"), 
        emit: tables
        
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed "s/Python //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def variant_files = variants.sort { it.name }.join(' ')
    def phased_files  = phased.sort { it.name }.join(' ')
    def read_files    = reads.sort { it.name }.join(' ')

    """
    cat ${variant_files} \
        > ${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_variants.tsv

    cat ${phased_files} \
        > ${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_phasedDataSimple.tsv

    cat ${read_files} \
        > ${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_clusterReadNames.tsv
    """

    stub:
    """
    cat > ${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_variants.tsv <<END
RVM1_mergedCluster_1 chr1	1001	C	
END

    cat > ${meta.id}_allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_phasedDataSimple.tsv <<END
RVM1_mergedCluster_1	1000	1200    chr1    1	
END

cat > ${meta.id}.allRVM_${min_ovl}_${min_sim}_${max_id}_${min_len}_clusterReadNames.tsv <<END
RVM1_mergedCluster_1	read123456	
END
    """
}
