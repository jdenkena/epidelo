process IDENTIFY_VARIABLE {
    tag "${meta.id}"
    label 'process_medium'
    
    conda "${moduleDir}/environment.yml"
    //container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
    //    'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d4/d48f98b2377103511854c4eaafa26d2889833e277f82705fbccb1d95f4924e1c/data':
    //    'community.wave.seqera.io/library/bioconductor-methimpute_r-base_r-data.table_r-optparse:7c82a79a98012e6e' }"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/eb/eb94e9d0513706861d5a728f853e87d2aa2fb7193db90b6530dedf5b788e45f7/data':
        'community.wave.seqera.io/library/bioconductor-methimpute_bioconductor-genomeinfodb_r-base_r-data.table_r-optparse:f262288416de7bad' }"
    
    input:
    tuple val(meta), 
          path(bed), 
          path(maxdist), 
          path(ref), 
          path(exclude_regions),
          val(lower_quantile), 
          val(upper_quantile), 
          val(min_reads)

    output:
    tuple val(meta), path('regions_variable*.bed'), path('shortreads_variable*.vcf'), emit: rvm_files
    tuple val("${task.process}"), val('r'), eval('Rscript --version 2>&1 | sed "s/R scripting front-end version //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "variable${meta.id}"
    def exclude_arg = exclude_regions ?
    "--exclude ${exclude_regions.join(',')}" :
    ''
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
        ${exclude_arg} \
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
