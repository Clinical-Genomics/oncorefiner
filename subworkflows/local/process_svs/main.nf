/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//

include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_RESEARCH   } from '../../../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_CLINICAL   } from '../../../modules/nf-core/bcftools/view/main'
include { ENSEMBLVEP_VEP                           } from '../../../modules/nf-core/ensemblvep/vep/main'
include { SVDB_QUERY                               } from '../../../modules/nf-core/svdb/query/main'

//
// SUBWORKFLOW: Installed directly from genomic-medicine-sweden/subworkflows
//

include { VCF_ANNOTATE_SCORE_GENMOD } from '../../../subworkflows/genomic-medicine-sweden/vcf_annotate_score_genmod/main'


//
// LOCAL SUBWORKFLOWS
//

include { GENERATE_CYTOSURE_FILES   } from '../../../subworkflows/local/generate_cytosure_files/main'
include { STANDARDISE_ESVEE_VCF     } from '../../../subworkflows/local/standardise_esvee_vcf/main'
include { VCF_ANNOTATE_LINX_FUSIONS } from '../../../subworkflows/local/vcf_annotate_linx_fusions/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN PROCESS_SVS WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PROCESS_SVS {

    take:
    ch_bam_bai_normal         // channel: [optional]  [val(meta), path(bam), path(bai)]
    ch_bam_bai_tumor          // channel: [required]  [val(meta), path(bam), path(bai)]
    ch_genmod_score_config_sv // channel: [required]  [val(meta), path(ini)]
    ch_linx_breakends_tsv     // channel: [required]  [val(meta), path(tsv)]
    ch_linx_fusion_tsv        // channel: [required]  [val(meta), path(tsv)]
    ch_linx_sv_tsv            // channel: [required]  [val(meta), path(tsv)]
    ch_sv_header              // channel: [required]  [val(meta), path(txt)]
    ch_sv_vcf                 // channel: [required]  [val(meta), path(vcf)]
    ch_sv_vcf_tbi             // channel: [required]  [val(meta), path(vcf.tbi)]
    ch_sv_dbs                 // channel: [required]  path(svdb_dbs_csv)
    val_genome                // value:   [required]  genome assembly (e.g. "GRCh38")
    val_run_genmod_score_sv   // boolean: [required]  whether to skip VCF_ANNOTATE_SCORE_GENMOD process
    val_species               // value:   [required]  species (e.g. "homo_sapiens")
    val_vep_cache_version     // value:   [required]  VEP cache version
    ch_vep_cache              // channel: [required]  [val(meta), path(vep_cache)]
    ch_genome_fasta           // channel: [required]  [val(meta), path(fasta)]
    ch_vep_extra_files        // channel: [optional]  [val(meta), path(vep_extra_files)]
    val_skip_research_filtering   // boolean: [required]  whether to skip research filtering for SVs

    main:

    // Standardise Esvee VCF
    STANDARDISE_ESVEE_VCF(
        ch_sv_vcf
    )

    // Annotate VCF with LINX TSVs
    VCF_ANNOTATE_LINX_FUSIONS(
        ch_linx_breakends_tsv,
        ch_linx_fusion_tsv,
        ch_linx_sv_tsv,
        ch_sv_header,
        STANDARDISE_ESVEE_VCF.out.vcf,
        STANDARDISE_ESVEE_VCF.out.tbi
    )

    // SVDB QUERY
    ch_sv_dbs
        .multiMap { filename, in_freq_info_key, in_allele_count_info_key, out_freq_info_key, out_allele_count_info_key ->
            vcf_dbs: filename
            in_frqs: in_freq_info_key
            in_occs: in_allele_count_info_key
            out_frqs: out_freq_info_key
            out_occs: out_allele_count_info_key
        }
        .set { ch_svdb_dbs }

    SVDB_QUERY (
        VCF_ANNOTATE_LINX_FUSIONS.out.vcf,
        ch_svdb_dbs.in_occs.toList(),
        ch_svdb_dbs.in_frqs.toList(),
        ch_svdb_dbs.out_occs.toList(),
        ch_svdb_dbs.out_frqs.toList(),
        ch_svdb_dbs.vcf_dbs.toList(),
        []
    )

    // Quality Filtering
    SVDB_QUERY.out.vcf
        .map { meta, vcf ->
            tuple(meta, vcf, []) }
        .set { ch_research_filtering_sv_in }

    // Optional research filtering for SVs
    if (val_skip_research_filtering) { // Skip research filtering is true
        ch_vep_sv_in = ch_research_filtering_sv_in
        }
    else {
        BCFTOOLS_VIEW_RESEARCH(ch_research_filtering_sv_in, [], [], [])
        ch_vep_sv_in = BCFTOOLS_VIEW_RESEARCH.out.vcf
            .map { meta, vcf ->
                tuple(meta, vcf, [])
            }
    }

    // ANNOTATE WITH ENSEMBL VEP
    ENSEMBLVEP_VEP(
        ch_vep_sv_in,
        val_genome,
        val_species,
        val_vep_cache_version,
        ch_vep_cache,
        ch_genome_fasta,
        ch_vep_extra_files
    )

    // Rank score
    if (val_run_genmod_score_sv) {
        // Rank and add score annotation with genmod score
        ch_annotate_score_genmod_in = ENSEMBLVEP_VEP.out.vcf
            .combine(ch_genmod_score_config_sv)
            .multiMap { meta_vcf, vcf, _meta_genmod_score_config, genmod_score_config ->
                vcf: tuple(meta_vcf, vcf)
                score_config: tuple(meta_vcf, genmod_score_config)
            }

        VCF_ANNOTATE_SCORE_GENMOD (
            ch_annotate_score_genmod_in.vcf,
            channel.empty(),
            channel.empty(),
            ch_annotate_score_genmod_in.score_config,
            true,
        )

        // Output research vcf channel after scoring
        ch_research_filtered_vcf = VCF_ANNOTATE_SCORE_GENMOD.out.vcf
        ch_research_filtered_tbi = VCF_ANNOTATE_SCORE_GENMOD.out.index

        ch_clinical_filtering_sv_in = ch_research_filtered_vcf
            .join(ch_research_filtered_tbi)

    } else {
        // Output research vcf channel after annotation
        ch_research_filtered_vcf = ENSEMBLVEP_VEP.out.vcf
        ch_research_filtered_tbi = ENSEMBLVEP_VEP.out.tbi

        ch_clinical_filtering_sv_in = ch_research_filtered_vcf
            .join(ch_research_filtered_tbi)
    }

    BCFTOOLS_VIEW_CLINICAL(ch_clinical_filtering_sv_in, [], [], [])

    // VCF2CYTOSURE
    ch_bam_bai = channel.empty().mix(ch_bam_bai_tumor, ch_bam_bai_normal)
    ch_vcf2cytosure_in = ch_bam_bai.combine(
        STANDARDISE_ESVEE_VCF.out.vcf.join(STANDARDISE_ESVEE_VCF.out.tbi, failOnMismatch: true),
        )
        .multiMap { meta_bam_bai, bam, bai, meta_vcf, vcf, tbi ->
            bam_bai: tuple(meta_bam_bai, bam, bai)
            vcf: tuple(meta_vcf, vcf)
            tbi: tuple(meta_vcf, tbi)
        }

    GENERATE_CYTOSURE_FILES (
        ch_vcf2cytosure_in.bam_bai,
        ch_vcf2cytosure_in.tbi,
        ch_vcf2cytosure_in.vcf
    )

    emit:
    clinical_filtered_vcf = BCFTOOLS_VIEW_CLINICAL.out.vcf  // channel: [val(meta), path(vcf)]
    clinical_filtered_tbi = BCFTOOLS_VIEW_CLINICAL.out.tbi  // channel: [val(meta), path(tbi)]
    research_filtered_vcf = ch_research_filtered_vcf        // channel: [val(meta), path(vcf)]
    research_filtered_tbi = ch_research_filtered_tbi        // channel: [val(meta), path(tbi)]
    vcf2cytosure_cgh      = GENERATE_CYTOSURE_FILES.out.cgh // channel: [val(meta), path(cgh)]
    vep_annotated_vcf     = ENSEMBLVEP_VEP.out.vcf          // channel: [val(meta), path(vcf)]
    vep_annotated_tbi     = ENSEMBLVEP_VEP.out.tbi          // channel: [val(meta), path(tbi)]
    vep_report            = ENSEMBLVEP_VEP.out.report       // channel: [val(meta), val(process), val(tool), path(html)]
}
