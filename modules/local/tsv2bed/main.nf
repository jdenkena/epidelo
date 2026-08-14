process TSV2BED {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/14/149427d34a276b2a47fca7186018201b926accd662b2f673a0fc00bf929e6e61/data':
        'community.wave.seqera.io/library/findutils_r-base:c063c8601c9c4761' }"

    input:
    tuple val(meta), path(nphase_dir)

    output:
    tuple val(meta), path("${meta.id}/Phased/*_variants.bed"), path("${meta.id}/Phased/*_phasedDataSimple.bed"), emit: tables
    tuple val("${task.process}"), val('r'), eval('Rscript --version 2>&1 | sed "s/R scripting front-end version //"'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: meta.id
    """
    variants=\$(find ${nphase_dir}/Phased -maxdepth 1 -type f -name '*_variants.tsv' | sort | head -n 1)
    phased=\$(find ${nphase_dir}/Phased -maxdepth 1 -type f -name '*_phasedDataSimple.tsv' | sort | head -n 1)

    if [[ -z "\${variants}" || -z "\${phased}" ]]; then
        echo "Could not find expected nPhase TSV outputs in ${nphase_dir}/Phased" >&2
        exit 1
    fi

    Rscript --vanilla ${moduleDir}/scripts/tsv2bed.R "\${variants}" ${args}
    Rscript --vanilla ${moduleDir}/scripts/tsv2bed.R "\${phased}" ${args}

    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    if ! ls ${nphase_dir}/Phased/*_variants.tsv >/dev/null 2>&1; then
        cat > ${nphase_dir}/Phased/${prefix}_0.1_0.01_0.1_0_variants.tsv <<END
cluster chr1    1500    A
END
    fi
    if ! ls ${nphase_dir}/Phased/*_phasedDataSimple.tsv >/dev/null 2>&1; then
        cat > ${nphase_dir}/Phased/${prefix}_0.1_0.01_0.1_0_phasedDataSimple.tsv <<END
cluster 1490    1510    chr1    1
END
    fi
    touch ${nphase_dir}/Phased/${prefix}.variants.bed
    touch ${nphase_dir}/Phased/${prefix}.phasedDataSimple.bed
    """
}
