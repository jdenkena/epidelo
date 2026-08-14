process NPHASE_PARTIAL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    //container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
    //    'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/01/01423e6fa814109845161edd870f35b3a0ac66caa9525ed1d46e4e3c763c25a4/data':
    //    'community.wave.seqera.io/library/bwa_gatk4_ngmlr_samtools_pruned:08bb91f0c94e59a6' }"
    container = '/no_backup/rbeekman/software/container/nPhase/fixed/nphase_fixed.sif'

    input:
    tuple val(meta), path(adjusted_sam), path(snps_vcf), path(hetsnps_vcf), path(fastq), path(ref), val(min_ovl), val(max_id)

    output:
    tuple val(meta), path("${meta.id}"), emit: nphase_dir
    tuple val("${task.process}"), val('nphase'), eval('nphase --version 2>&1 | head -n 1 || true'), emit: versions_nphase, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    set -euo pipefail

    mkdir -p ${meta.id}/Mapped/longReads ${meta.id}/VariantCalls/shortReads ${meta.id}/Phased
    cp ${adjusted_sam} ${meta.id}/Mapped/longReads/${meta.id}_adjusted.sam
    cp ${snps_vcf} ${meta.id}/VariantCalls/shortReads/${meta.id}.SNPs.vcf
    cp ${hetsnps_vcf} ${meta.id}/VariantCalls/shortReads/${meta.id}.hetSNPs.vcf

    nphase partial \
        --maxID ${max_id} \
        --minOvl ${min_ovl} \
        --sampleName ${meta.id} \
        --reference ${ref} \
        --output . \
        --longReads ${fastq} \
        --mappedLongReads ${meta.id}/Mapped/longReads/${meta.id}_adjusted.sam \
        --vcf ${meta.id}/VariantCalls/shortReads/${meta.id}.SNPs.vcf \
        ${args}
    """

    stub:
    """
    set -euo pipefail
    mkdir -p ${meta.id}/Mapped/longReads ${meta.id}/VariantCalls/shortReads ${meta.id}/Phased
    cp ${adjusted_sam} ${meta.id}/Mapped/longReads/${meta.id}_adjusted.sam
    cp ${snps_vcf} ${meta.id}/VariantCalls/shortReads/${meta.id}.SNPs.vcf
    cp ${hetsnps_vcf} ${meta.id}/VariantCalls/shortReads/${meta.id}.hetSNPs.vcf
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
