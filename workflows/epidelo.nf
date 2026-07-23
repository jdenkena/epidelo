/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_MAXDIST      } from '../modules/nf-core/samtools/view/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_BAM_TO_SAM     } from '../modules/nf-core/samtools/view/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_SAM_TO_BAM     } from '../modules/nf-core/samtools/view/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_REMOVE_HEADER  } from '../modules/nf-core/samtools/view/main'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT_BAM_RVM } from '../modules/nf-core/bedtools/intersect/main'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT_VCF_RVM } from '../modules/nf-core/bedtools/intersect/main'

include { MAX_READ_LENGTH_FROM_SAM } from '../modules/local/max_read_length_from_sam/main'
include { IDENTIFY_VARIABLE        } from '../modules/local/identify_variable/main'
include { SPLIT_RVMS               } from '../modules/local/split_rvms/main'
include { PREPARE_SHORTREAD_VARIANTS } from '../modules/local/prepare_shortread_variants/main'
include { MATCHMETHYLATION         } from '../modules/local/matchmethylation'
include { NPHASE_PARTIAL           } from '../modules/local/nphase/partial/main'
include { CLUSTER_TAG              } from '../modules/local/cluster_tag/main'
include { TSV2BED                  } from '../modules/local/tsv2bed/main'
include { TAG_RVM_TABLES           } from '../modules/local/tag_rvm_tables/main'
include { GATHER_TAGGED_TABLES     } from '../modules/local/gather_tagged_tables/main'

include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_epidelo_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow EPIDELO {

    take:
    ch_samplesheet // channel: [ meta, bam, bam_index, fastq, ref_identify, reference, rvm_bed, variable_vcf, modified_bases_bed ]

    main:

    ch_versions = channel.empty()

    // Shared optional-input channels required by current nf-core samtools/view and bedtools/intersect modules.
    ch_empty_reference  = channel.value(tuple([ id: 'no_reference'  ], [], []))
    ch_empty_qname      = channel.value(tuple([ id: 'no_qname'      ], []))
    ch_empty_bed_filter = channel.value(tuple([ id: 'no_bed_filter' ], []))
    ch_empty_chromsizes = channel.value(tuple([ id: 'no_chromsizes' ], []))
    ch_no_index_format  = channel.value('')

    // Keep a sample-level context keyed by sample ID for later joins.
    ch_sample_context = ch_samplesheet.map {
        meta,
        bam,
        bam_index,
        fastq,
        ref_identify,
        reference,
        rvm_bed,
        variable_vcf,
        modified_bases_bed ->
            tuple(
                meta.id,
                meta,
                bam,
                bam_index,
                fastq,
                ref_identify,
                reference,
                rvm_bed,
                variable_vcf,
                modified_bases_bed,
            )
    }

    // Branch samples depending on whether RVMs/variable positions are supplied or calculated here.
    ch_calculate_rvms = ch_samplesheet.filter {
        meta,
        bam,
        bam_index,
        fastq,
        ref_identify,
        reference,
        rvm_bed,
        variable_vcf,
        modified_bases_bed ->
            meta.calculate_rvms
    }

    ch_precomputed_rvms = ch_samplesheet.filter {
        meta,
        bam,
        bam_index,
        fastq,
        ref_identify,
        reference,
        rvm_bed,
        variable_vcf,
        modified_bases_bed ->
            meta.precomputed_rvms
    }

    //
    // Optional branch: calculate max read length and then run identifyVariable.R.
    //
    SAMTOOLS_VIEW_MAXDIST(
        ch_calculate_rvms.map {
            meta,
            bam,
            bam_index,
            fastq,
            ref_identify,
            ref_nphase,
            rvm_bed,
            variable_vcf,
            modified_bases_bed ->
                tuple(meta, bam, bam_index)
        },
        ch_empty_reference,
        ch_empty_qname,
        ch_empty_bed_filter,
        ch_no_index_format,
    )

    MAX_READ_LENGTH_FROM_SAM(
        SAMTOOLS_VIEW_MAXDIST.out.sam,
    )

    ch_calculate_context = ch_calculate_rvms.map {
        meta,
        bam,
        bam_index,
        fastq,
        ref_identify,
        ref_nphase,
        rvm_bed,
        variable_vcf,
        modified_bases_bed ->
            tuple(meta.id, bam, ref_identify)
    }

    ch_identify_variable_input = MAX_READ_LENGTH_FROM_SAM.out.maxdist
        .map { meta, maxdist -> tuple(meta.id, meta, maxdist) }
        .join(ch_calculate_context)
        .map { sample_id, meta, maxdist, bam, ref_identify ->
            tuple(
                meta,
                bam,
                maxdist,
                ref_identify,
                file(params.identify_variable_script, checkIfExists: true),
                params.lower_quantile,
                params.upper_quantile,
                params.min_reads,
            )
        }

    IDENTIFY_VARIABLE(
        ch_identify_variable_input,
    )

    ch_rvm_source_calculated = IDENTIFY_VARIABLE.out.rvm_files.map {
        meta,
        rvm_bed,
        variable_vcf ->
            tuple(meta.id, meta, rvm_bed, variable_vcf)
    }

    //
    // Optional branch: use precomputed all-chromosome RVM BED and variable-position VCF.
    //
    ch_rvm_source_precomputed = ch_precomputed_rvms.map {
        meta,
        bam,
        bam_index,
        fastq,
        ref_identify,
        ref_nphase,
        rvm_bed,
        variable_vcf,
        modified_bases_bed ->
            tuple(meta.id, meta, rvm_bed, variable_vcf)
    }

    ch_rvm_source = ch_rvm_source_calculated.mix(ch_rvm_source_precomputed)

    
    //
    // Split the RVM BED into one one-line BED files per RVM
    //
    SPLIT_RVMS(
        ch_rvm_source.map { sample_id, meta, rvm_bed, variable_vcf ->
            tuple(meta, rvm_bed)
        }
    )

    ch_variable_vcf_by_sample = ch_rvm_source.map {
        sample_id,
        meta,
        rvm_bed,
        variable_vcf ->
            tuple(sample_id, variable_vcf)
    }

    ch_rvm_beds = SPLIT_RVMS.out.rvm_beds.flatMap { meta, bed_files ->
        def bed_list = bed_files instanceof List ? bed_files : [bed_files]

        bed_list.collect { bed_file ->
            def fname  = bed_file.getFileName().toString()
            def rvm_id = fname.replaceFirst(/\.bed$/, '')

            def fields = rvm_id.split(/__/).toList()

            if (fields.size() < 4) {
                error "Could not parse RVM ID '${rvm_id}'. Expected: <rvm_name>__<chromosome>__<start>__<end>"
            }

            def chrom = fields[-3]
            def start = fields[-2]
            def end   = fields[-1]

            def sample_id   = meta.id
            def sample_name = "${sample_id}_${rvm_id}".toString()

            def rvm_meta = meta + [
                id          : sample_name,
                sample_name : sample_name,
                sample_id   : sample_id,
                rvm_id      : rvm_id,
                rvm_name    : fields[0..-4].join('__'),
                rvm_chrom   : chrom,
                rvm_start   : start,
                rvm_end     : end
            ]

            tuple(sample_id, rvm_meta, bed_file)
        }
    }

    //
    // Keep only the sample-level fields needed for per-RVM extraction
    //
    ch_sample_rvm_inputs = ch_sample_context.map {
        sample_id,
        sample_meta,
        bam,
        bam_index,
        fastq,
        ref_identify,
        reference,
        source_rvm_bed,
        variable_vcf,
        modified_bases_bed ->

            tuple(sample_id, bam, fastq, reference, variable_vcf)
    }

    //
    // Combine each RVM with its matching sample BAM and all-RVM VCF once
    //
    ch_rvm_with_sample_inputs = ch_rvm_beds
        .combine(ch_sample_rvm_inputs, by: 0)
        .map {
            sample_id,
            rvm_meta,
            rvm_bed,
            bam,
            fastq,
            reference,
            variable_vcf ->

                tuple(rvm_meta, rvm_bed, bam, fastq, reference, variable_vcf)
    }

    //
    // Extract long reads from the Nanopore BAM for each RVM
    //
    ch_bam_rvm_intersect_input = ch_rvm_with_sample_inputs.map {
        rvm_meta,
        rvm_bed,
        bam,
        fastq, 
        reference,
        variable_vcf ->

            tuple(rvm_meta, bam, rvm_bed)
    }

    BEDTOOLS_INTERSECT_BAM_RVM(
        ch_bam_rvm_intersect_input,
        ch_empty_chromsizes,
    )

    //
    // Extract variable short-read positions from the all-chromosome VCF for each RVM
    //
    ch_vcf_rvm_intersect_input = ch_rvm_with_sample_inputs.map {
        rvm_meta,
        rvm_bed,
        bam,
        fastq, 
        reference,
        variable_vcf ->

            tuple(rvm_meta, variable_vcf, rvm_bed)
    }

    BEDTOOLS_INTERSECT_VCF_RVM(
        ch_vcf_rvm_intersect_input,
        ch_empty_chromsizes,
    )

    PREPARE_SHORTREAD_VARIANTS(
        BEDTOOLS_INTERSECT_VCF_RVM.out.intersect.map {
            meta,
            vcf ->

                tuple(meta, vcf, params.drop_empty_rvm_vcf)
        },
    )

    //
    // Convert per-RVM BAM to SAM, inject / match methylation calls, then remove the SAM header.
    //
    SAMTOOLS_VIEW_BAM_TO_SAM(
        BEDTOOLS_INTERSECT_BAM_RVM.out.intersect.map { meta, rvm_bam -> tuple(meta, rvm_bam, []) },
        ch_empty_reference,
        ch_empty_qname,
        ch_empty_bed_filter,
        ch_no_index_format,
    )

    MATCHMETHYLATION(
        SAMTOOLS_VIEW_BAM_TO_SAM.out.sam.map { meta, sam -> tuple(meta, sam) },
    )

    SAMTOOLS_VIEW_REMOVE_HEADER(
        MATCHMETHYLATION.out.meth_sam.map { meta, meth_sam -> tuple(meta, meth_sam, []) },
        ch_empty_reference,
        ch_empty_qname,
        ch_empty_bed_filter,
        ch_no_index_format,
    )

    //
    // Run nPhase per RVM.
    //
    ch_rvm_fastq_ref = ch_rvm_with_sample_inputs.map {
        rvm_meta,
        rvm_bed,
        bam,
        fastq,
        reference,
        variable_vcf ->

            tuple(rvm_meta, fastq, reference)
    }

    ch_nphase_inputs = SAMTOOLS_VIEW_REMOVE_HEADER.out.sam
        .join(PREPARE_SHORTREAD_VARIANTS.out.variantcalls)
        .join(ch_rvm_fastq_ref)
        .map { meta, adjusted_sam, snps_vcf, hetsnps_vcf, fastq, reference ->
            tuple(meta, adjusted_sam, snps_vcf, hetsnps_vcf, fastq, reference, params.min_ovl, params.max_id)
        }

    NPHASE_PARTIAL(
        ch_nphase_inputs,
    )

    //
    // Run custom post-processing scripts, each as a local module.
    //
    CLUSTER_TAG(
        NPHASE_PARTIAL.out.nphase_dir
            .join(MATCHMETHYLATION.out.meth_sam)
            .map { meta, nphase_dir, meth_sam ->
                tuple(meta, nphase_dir, meth_sam, params.min_ovl, params.max_id)
            },
    )

    SAMTOOLS_VIEW_SAM_TO_BAM(CLUSTER_TAG.out.tagged_sam.map { meta, tagged_sam -> tuple(meta, tagged_sam, []) }, 
        ch_empty_reference,
        ch_empty_qname,
        ch_empty_bed_filter,
        ch_no_index_format,
        )

    TSV2BED(
        NPHASE_PARTIAL.out.nphase_dir,
    )

    TAG_RVM_TABLES(
       TSV2BED.out.tables,
    )

    ch_variants_by_sample = TAG_RVM_TABLES.out.variants
        .map { meta, variants -> tuple(meta.sample_id, variants) }
        .groupTuple()

    ch_phased_by_sample = TAG_RVM_TABLES.out.phased
        .map { meta, phased -> tuple(meta.sample_id, phased) }
        .groupTuple()

    GATHER_TAGGED_TABLES(
        ch_variants_by_sample
            .join(ch_phased_by_sample)
            .map { sample_id, variants, phased ->
            def meta = [ id: sample_id ]
            tuple(meta, variants, phased)
        },
    )

    //
    // Collate and save software versions
    //
    def topic_versions = Channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_'  +  'epidelo_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    
    emit:
    variants = GATHER_TAGGED_TABLES.out.variants
    phased   = GATHER_TAGGED_TABLES.out.phased
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
