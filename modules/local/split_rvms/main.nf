process SPLIT_RVMS {
    tag "${meta.id}"
    label 'process_single'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'quay.io/aptible/alpine:3.3':
        'quay.io/aptible/alpine:3.3' }"
        
    input:
    tuple val(meta), path(rvm_bed)

    output:
    tuple val(meta), path('rvms/*.bed'), emit: rvm_beds
    tuple val(meta), path('rvm_manifest.tsv'), emit: manifest
    tuple val("${task.process}"), val('awk'), eval('echo unknown'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir -p rvms

    if [[ "${rvm_bed}" == *.gz ]]; then
        gzip -dc ${rvm_bed} > rvm_input.bed
    else
        cp ${rvm_bed} rvm_input.bed
    fi

    printf 'rvm_id\\trvm_chrom\\trvm_start\\trvm_end\\trvm_name\\trvm_bed\\n' > rvm_manifest.tsv

    cat > split_rvms.awk <<'AWK'
    BEGIN {
        FS = OFS = "\t"
        n = 0
    }

    function trim(value) {
        gsub(/^[[:space:]]+|[[:space:]]+\$/, "", value)
        return value
    }

    function make_safe_id(value) {
        value = trim(value)
        gsub(/[^A-Za-z0-9_.-]/, "_", value)
        gsub(/_+/, "_", value)
        gsub(/^_+|_+\$/, "", value)
        return value
    }

    /^#/ || NF < 3 {
        next
    }

    {
        n++

        chrom = trim(\$1)
        start = trim(\$2)
        end   = trim(\$3)

        original_name = ""
        if (NF >= 4) {
            original_name = trim(\$4)
        }

        if (original_name == "" || original_name == ".") {
            rvm_name = sprintf("rvm%d", n)
        } else {
            rvm_name = original_name
        }

        safe_rvm_name = make_safe_id(rvm_name)
        safe_chrom    = make_safe_id(chrom)

        if (safe_rvm_name == "") {
            safe_rvm_name = sprintf("rvm%d", n)
        }
        if (safe_chrom == "") {
            safe_chrom = "unknown_chrom"
        }

        rvm_id = sprintf("%s__%s__%s__%s", safe_rvm_name, safe_chrom, start, end)

        if (rvm_id in seen) {
            printf("Duplicate RVM ID generated: %s. Check column 4 names and coordinates in the RVM BED file.\\n", rvm_id) > "/dev/stderr"
            exit 1
        }
        seen[rvm_id] = 1

        out = "rvms/" rvm_id ".bed"

        print chrom, start, end, rvm_name > out
        close(out)

        print rvm_id, chrom, start, end, rvm_name, out >> "rvm_manifest.tsv"
    }

    END {
        if (n == 0) {
            print "No valid RVM rows found in BED file" > "/dev/stderr"
            exit 1
        }
    }
    AWK

    awk -f split_rvms.awk rvm_input.bed
    """

    stub:
    """
    mkdir -p rvms

    cat > rvms/rvm1__chr1__1000__2000.bed <<END
chr1	1000	2000	rvm1
END

    cat > rvm_manifest.tsv <<END
rvm_id	rvm_chrom	rvm_start	rvm_end	rvm_name	rvm_bed
rvm1__chr1__1000__2000	chr1	1000	2000	rvm1	rvms/rvm1__chr1__1000__2000.bed
END
    """
}