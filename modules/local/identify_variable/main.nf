process IDENTIFY_VARIABLE {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bed), path(maxdist), path(ref), val(lower_quantile), val(upper_quantile), val(min_reads)

    output:
    tuple val(meta), path('regions_variable*.bed'), path('shortreads_variable*.vcf'), emit: rvm_files
    tuple val("${task.process}"), val('r'), eval('Rscript --version 2>&1 | sed "s/R scripting front-end version //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "variable${meta.id}"
    """
    Rscript --vanilla ${moduleDir}/scripts/identifyVariable.R \
        -i ${bed} \
        -o . \
        --max-dist-file=${maxdist} \
        --min-meth=${lower_quantile} \
        --max-meth=${upper_quantile} \
        --min-cov=${min_reads} \
        -r ${ref} \
        -n ${prefix} \
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "variable${meta.id}"
    """
    cat > regions_${prefix}.bed <<END
chr1	1000	2000	RVM_stub_1
END
    cat > shortreads_${prefix}.vcf <<END
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	1500	.	A	G	.	PASS	.
END
    """
}
