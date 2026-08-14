process PREPARE_SHORTREAD_VARIANTS {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/aptible/alpine:3.3':
        'quay.io/aptible/alpine:3.3' }"

    input:
    tuple val(meta), path(shortreads_vcf), val(drop_empty_rvm_vcf)

    output:
    tuple val(meta), path('*/VariantCalls/shortReads/*.SNPs.vcf'), path('*/VariantCalls/shortReads/*.hetSNPs.vcf'), optional: true, emit: variantcalls
    tuple val(meta), path('*/VariantCalls/shortReads'), optional: true, emit: variantcalls_dir
    tuple val("${task.process}"), val('bash'), eval('echo unknown'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: meta.id
    """
    records=\$(grep -vc '^#' ${shortreads_vcf} || true)
    drop_empty=\$(printf '%s' '${drop_empty_rvm_vcf}' | tr '[:upper:]' '[:lower:]')

    if [[ "\${drop_empty}" == "true" && "\${records}" -eq 0 ]]; then
        echo "No variant records overlap ${prefix}; no VariantCalls output emitted."
        exit 0
    fi

    mkdir -p ${prefix}/VariantCalls/shortReads
    cp ${shortreads_vcf} ${prefix}/VariantCalls/shortReads/${prefix}.SNPs.vcf
    cp ${shortreads_vcf} ${prefix}/VariantCalls/shortReads/${prefix}.hetSNPs.vcf
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    mkdir -p ${prefix}/VariantCalls/shortReads
    cat > ${prefix}/VariantCalls/shortReads/${prefix}.SNPs.vcf <<END
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	1500	.	A	G	.	PASS	.
END
    cp ${prefix}/VariantCalls/shortReads/${prefix}.SNPs.vcf ${prefix}/VariantCalls/shortReads/${prefix}.hetSNPs.vcf
    """
}
