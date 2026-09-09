process NPHASE_PARTIAL {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    //container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
    //    'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/01/01423e6fa814109845161edd870f35b3a0ac66caa9525ed1d46e4e3c763c25a4/data':
    //    'community.wave.seqera.io/library/bwa_gatk4_ngmlr_samtools_pruned:08bb91f0c94e59a6' }"
    container '/no_backup/rbeekman/software/container/nPhase/fixed/nphase_fixed.sif'

    input:
    tuple val(meta), 
          path(rvm_bam), 
          path(shortreads_vcf), 
          path(ref), 
          path(ref_fai),
          path(bwa_index),
          val(min_ovl), 
          val(min_sim), 
          val(max_id), 
          val(min_len), 
          val(drop_empty_rvm_vcf)

    output:
    tuple val(meta), path("${meta.id}"), optional: true, emit: nphase_dir
    tuple val("${task.process}"), val('nphase'), eval('nphase --version 2>&1 | head -n 1 || true'), emit: versions_nphase, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    set -euo pipefail
    
    # make sure nphase can find the bwa index, which is inside a directory
    for index_file in ${bwa_index}/*; do
        ln -sf "\$index_file" .
    done

    records=\$(grep -vc '^#' ${shortreads_vcf} || true)
    drop_empty=\$(printf '%s' '${drop_empty_rvm_vcf}' | tr '[:upper:]' '[:lower:]')

    if [[ "\${drop_empty}" == "true" && "\${records}" -eq 0 ]]; then
        echo "No variant records overlap ${meta.id}; skipping nPhase."
        exit 0
    fi

    mkdir -p ${meta.id}/Mapped/longReads \
             ${meta.id}/VariantCalls/shortReads \
             ${meta.id}/Phased
             
    cp ${shortreads_vcf} ${meta.id}/VariantCalls/shortReads/${meta.id}.SNPs.vcf

    samtools view ${rvm_bam} > ${meta.id}/Mapped/longReads/${meta.id}_adjusted.sam
    samtools bam2fq -@ ${task.cpus} ${rvm_bam} > ${meta.id}.fastq

    nphase partial \
        --minOvl ${min_ovl} \
        --maxID ${max_id} \
        --minSim ${min_sim} \
        --minLen ${min_len} \
        --sampleName ${meta.id} \
        --reference ${ref} \
        --output . \
        --longReads ${meta.id}.fastq \
        --mappedLongReads ${meta.id}/Mapped/longReads/${meta.id}_adjusted.sam \
        --vcf ${meta.id}/VariantCalls/shortReads/${meta.id}.SNPs.vcf \
        ${args}
    """

    stub:
    """
    set -euo pipefail
    mkdir -p ${meta.id}/Mapped/longReads ${meta.id}/VariantCalls/shortReads ${meta.id}/Phased
    touch ${meta.id}/Mapped/longReads/${meta.id}_adjusted.sam
    cp ${shortreads_vcf} ${meta.id}/VariantCalls/shortReads/${meta.id}.SNPs.vcf
    cat > ${meta.id}/Phased/${meta.id}_${min_ovl}_0.01_${max_id}_0_variants.tsv <<'TSV'
variant_id	value
stub_variant	1
TSV
    cat > ${meta.id}/Phased/${meta.id}_${min_ovl}_0.01_${max_id}_0_phasedDataSimple.tsv <<'TSV'
read_id	phase
stub_read	1
TSV
    """
}
