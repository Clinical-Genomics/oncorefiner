/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//

include { ENSEMBLVEP_VEP                          } from '../../../modules/nf-core/ensemblvep/vep/main'
include { VCFANNO                                 } from '../../../modules/nf-core/vcfanno/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_RESEARCH } from '../../../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_CLINICAL } from '../../../modules/nf-core/bcftools/view/main'
include { ANNOTATE_CADD                           } from '../../../subworkflows/local/annotate_cadd'

//
// SUBWORKFLOW: Installed directly from genomic-medicine-sweden/subworkflows
//

include { VCF_ANNOTATE_SCORE_GENMOD } from '../../../subworkflows/genomic-medicine-sweden/vcf_annotate_score_genmod/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN PROCESS_SNVS WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PROCESS_SNVS {

    take:
    ch_genome_fasta            // channel: [required]  [val(meta), path(fasta)]
    ch_genome_fai              // channel: [required]  [val(meta), path(fai)]
    ch_cadd_header             // channel: [required]  [path(txt)]
    ch_cadd_prescored_indels   // channel: [optional]  [val(meta), path(dir)]
    ch_cadd_resources          // channel: [optional]  [val(meta), path(dir)]
    ch_genmod_score_config_snv // channel: [required]  [val(meta), path(ini)]
    ch_snv_vcf                 // channel: [required]  [val(meta), path(vcf)]
    ch_snv_vcf_tbi             // channel: [required]  [val(meta), path(vcf.tbi)]
    ch_vcfanno_extra           // channel: [optional]  [path(extra_file1), path(extra_file2), ...]
    ch_vcfanno_lua             // channel: [required]  [path(lua_file)]
    ch_vcfanno_resources       // channel: [required]  [path(resource_file1), path(resource_file2), ...]
    ch_vcfanno_toml            // channel: [required]  [path(toml_file)]
    ch_vep_cache               // channel: [required]  [path(vep_cache)]
    ch_vep_extra_files         // channel: [optional]  [path(plugin_file1), path(plugin_file2), ...]
    val_cadd_resources         // string:  [optional]  path to CADD resources directory
    val_genome                 // string:  [required]  genome assembly (e.g. "GRCh38")
    val_run_genmod_score_snv   // boolean: [required]  whether to skip VCF_ANNOTATE_SCORE_GENMOD process for SNVs
    val_skip_research_filtering // boolean: [optional]  whether to skip research filtering for SNVs
    val_species                // string:  [required]  species (e.g. "homo_sapiens")
    val_vep_cache_version      // string:  [required]  version of vep cache to use (e.g. "107")

    main:
    // Annotate with custom databases
    ch_snv_vcf
        .join(ch_snv_vcf_tbi)
        .map { meta, vcf, tbi ->
            def resources = ch_vcfanno_extra
            tuple(meta, vcf, tbi, resources)
            }
        .set { ch_vcfanno_in }

    VCFANNO (ch_vcfanno_in, ch_vcfanno_toml, ch_vcfanno_lua, ch_vcfanno_resources)

    VCFANNO.out.vcf
        .join(VCFANNO.out.tbi)
        .map { meta, vcf, tbi ->
            tuple(meta, vcf, tbi)
            }
        .set { ch_research_filtering_in }

    // Optional research filtering for SNVs
    if (val_skip_research_filtering) { // Skip research filtering is true
        ch_annotation_in = ch_research_filtering_in.map { meta, vcf, _tbi ->
            tuple(meta, vcf)
        }
    }
    else {
        BCFTOOLS_VIEW_RESEARCH(ch_research_filtering_in, [], [], [])
        ch_annotation_in = BCFTOOLS_VIEW_RESEARCH.out.vcf
    }

    // ANNOTATE WITH CADD - currently depends on val_cadd_resources - could be improved?
    if (val_cadd_resources) {

        ANNOTATE_CADD (
            ch_annotation_in,
            val_genome,
            ch_genome_fai,
            ch_cadd_header,
            ch_cadd_resources,
            ch_cadd_prescored_indels
        )

        ch_ensembl_vep_in = ANNOTATE_CADD.out.vcf
            .map { meta, vcf ->
                tuple(meta, vcf, [])
         }

        ch_cadd_vcf = ANNOTATE_CADD.out.vcf
        ch_cadd_tbi = ANNOTATE_CADD.out.tbi
    }
    else {
        ch_cadd_vcf = channel.empty()
        ch_cadd_tbi = channel.empty()

        ch_ensembl_vep_in = ch_annotation_in
            .map { meta, vcf ->
                tuple(meta, vcf, [])
            }
    }
    // ANNOTATE WITH ENSEMBL VEP
    ENSEMBLVEP_VEP (
        ch_ensembl_vep_in,
        val_genome,
        val_species,
        val_vep_cache_version,
        ch_vep_cache,
        ch_genome_fasta,
        ch_vep_extra_files
    )

    if (val_run_genmod_score_snv) {
        // Rank and add score annotation with genmod score
        ch_annotate_score_genmod_in = ENSEMBLVEP_VEP.out.vcf
            .combine(ch_genmod_score_config_snv)
            .multiMap { meta_vcf, vcf, _meta_genmod_score_config_snv, genmod_score_config_snv ->
                vcf: tuple(meta_vcf, vcf)
                score_config: tuple(meta_vcf, genmod_score_config_snv)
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

        ch_clinical_filtering_in = ch_research_filtered_vcf
            .join(ch_research_filtered_tbi)

    } else {
        // Output research vcf channel after annotation
        ch_research_filtered_vcf = ENSEMBLVEP_VEP.out.vcf
        ch_research_filtered_tbi = ENSEMBLVEP_VEP.out.tbi

        ch_clinical_filtering_in = ch_research_filtered_vcf
            .join(ch_research_filtered_tbi)
    }

    // Clinical Filtering
    BCFTOOLS_VIEW_CLINICAL(ch_clinical_filtering_in, [], [], [])

    emit:
    cadd_annotated_vcf    = ch_cadd_vcf                    // channel: [val(meta), path(vcf)]
    cadd_annotated_tbi    = ch_cadd_tbi                    // channel: [val(meta), path(tbi)]
    clinical_filtered_vcf = BCFTOOLS_VIEW_CLINICAL.out.vcf // channel: [val(meta), path(vcf)]
    clinical_filtered_tbi = BCFTOOLS_VIEW_CLINICAL.out.tbi // channel: [val(meta), path(tbi)]
    vcfanno_vcf           = VCFANNO.out.vcf                // channel: [val(meta), path(vcf)]
    vcfanno_tbi           = VCFANNO.out.tbi                // channel: [val(meta), path(tbi)]
    vep_annotated_vcf     = ENSEMBLVEP_VEP.out.vcf         // channel: [val(meta), path(vcf)]
    vep_annotated_tbi     = ENSEMBLVEP_VEP.out.tbi         // channel: [val(meta), path(tbi)]
    vep_report            = ENSEMBLVEP_VEP.out.report      // channel: [val(meta), val(process), val(tool), path(html)]
    research_filtered_vcf = ch_research_filtered_vcf       // channel: [val(meta), path(vcf)]
    research_filtered_tbi = ch_research_filtered_tbi       // channel: [val(meta), path(tbi)]
}
