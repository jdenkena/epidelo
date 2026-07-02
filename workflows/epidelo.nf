/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_BAM_TO_SAM     } from './modules/nf-core/samtools/view/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_REMOVE_HEADER  } from './modules/nf-core/samtools/view/main'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT_BAM_RVM } from './modules/nf-core/bedtools/intersect/main'
include { BEDTOOLS_INTERSECT as BEDTOOLS_INTERSECT_VCF_RVM } from './modules/nf-core/bedtools/intersect/main'

include { MAX_READ_LENGTH_FROM_SAM } from '../modules/local/max_read_length_from_sam/main'
include { IDENTIFY_VARIABLE        } from '../modules/local/identify_variable/main'
include { SPLIT_RVMS               } from '../modules/local/split_rvms/main'
include { PREPARE_SHORTREAD_VARIANTS } from '../modules/local/prepare_shortread_variants/main'
include { MATCHMETHYLATION      } from './modules/local/matchmethylation'
include { NPHASE_PARTIAL } from './modules/local/nphase/partial/main'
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
    outdir         // path/string: output directory

    main:

    ch_versions = channel.empty()
    
    //
    // Generate of use supplied Regions of Variable Methylation (RVM)
    //

    
    //
    // Split the RVM BED into one one-line BED files per RVM
    //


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


    
    emit:multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
