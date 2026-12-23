# Clinical-Genomics/oncorefiner pipeline parameters

Customizable post-processing and extension layer for Oncoanalyser that adapts its outputs according to clinical and operational needs, adds missing analyses, and ensures flexibility for evolving standards while retaining Oncoanalyser's robust core.

## Workflow skip options

Allows skipping certain parts of the pipeline

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `skip_research_filtering` | Skip bcftools view research filtering | `boolean` | False |  |  |

## Input/output options

Define where the pipeline should find input data and save output data.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `outdir` | The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure. | `string` |  | True |  |
| `email` | Email address for completion summary. <details><summary>Help</summary><small>Set this parameter to your e-mail address to get a summary e-mail with details of the run sent to you when the workflow exits. If set in your user config file (`~/.nextflow/config`) then you don't need to specify this on the command line for every run.</small></details>| `string` |  |  |  |
| `multiqc_title` | MultiQC report title. Printed as page header, used for filename if not otherwise specified. | `string` |  |  |  |

## Metadata



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `case_id` | Case ID. | `string` |  | True |  |
| `sex` | Sex of the patient. (accepted: `female`\|`male`\|`unknown`) | `string` |  | True |  |
| `sample_id_tumor` | Sample id of the tumor sample. | `string` |  | True |  |
| `sample_id_normal` | Sample id of the normal sample. | `string` |  |  |  |

## Input files



| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `snv_vcf` | Path to a VCF file containing somatic SNV/INDEL variants to be processed by the pipeline. The VCF may include one or multiple samples. Typically, this is a single tumor sample for tumor-only analyses, or both tumor and matched normal samples for tumor-normal analyses. | `string` |  | True |  |
| `snv_vcf_tbi` | Path to a TBI index file for the SNV VCF | `string` |  | True |  |
| `sv_vcf` | Path to a VCF file containing somatic structural variants (SVs) to be processed by the pipeline. The VCF may include one or multiple samples. Typically, this is a single tumor sample for tumor-only analyses, or both tumor and matched normal samples for tumor-normal analyses. | `string` |  | True |  |
| `sv_vcf_tbi` | Path to a TBI index file for the SV VCF | `string` |  | True |  |
| `bam_tumor` | Path to alignment BAM file for the tumor sample. | `string` |  | True |  |
| `bai_tumor` | Path to BAM index file for the tumor sample. | `string` |  | True |  |
| `bam_normal` | Path to alignment BAM file for the normal sample. | `string` |  |  |  |
| `bai_normal` | Path to BAM index file for the normal sample. | `string` |  |  |  |
| `amber_baf_tsv_gz` | Path to a gzipped TSV file containing amber BAF values for the sample. | `string` |  | True |  |
| `cobalt_ratio_pcf_tumor` | Path to a pcf file containing cobalt segment coverage ratios for the tumor sample. | `string` |  | True |  |
| `cobalt_ratio_pcf_normal` | Path to a pcf file containing cobalt segment coverage ratios for the normal sample. | `string` |  |  |  |
| `cnv_gene_tsv` | Path to a file containing gene-level information of CNV calls. <details><summary>Help</summary><small>This file should be a tab-separated file with a header row. Typically *.purple.cnv.gene.tsv file from Oncoanalyser.</small></details>| `string` |  | True |  |
| `cnv_segment_tsv` | Path to a file containing segment-level information of CNV calls. <details><summary>Help</summary><small>This file should be a tab-separated file with a header row. Typically *.purple.cnv.somatic.tsv file from Oncoanalyser.</small></details>| `string` |  | True |  |
| `linx_fusion_tsv` | Path to fusion linx tsv file for the sample. | `string` |  | True |  |
| `linx_breakends_tsv` | Path to breakend linx tsv file for the sample. | `string` |  | True |  |
| `linx_sv_tsv` | Path to sv linx tsv file for the sample. | `string` |  | True |  |

## Reference genome options

Reference genome related files and options required for the workflow.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `genome` | Name of the genome reference. (accepted: `GRCh38`\|`GRCh37`) <details><summary>Help</summary><small>Use this parameter to specify the ID for the reference genome used. This is then used to annotate the SV and SNV files e.g. `--genome GRCh38`.</small></details>| `string` | GRCh38 | True |  |
| `genome_version_number` | Genome version number. By default parsed from `params.genome` by removing "GRCh" from genome name to obtain only the version number (e.g. "GRCh38" -> "38"). (accepted: `37`\|`38`) | `integer` | 38 |  | True |
| `fasta` | Path to FASTA genome file. <details><summary>Help</summary><small>If you don't have a BWA index available this will be generated for you automatically. Combine with `--save_reference` to save BWA index for future runs.</small></details>| `string` |  | True |  |
| `fai` | Path to FASTA genome index file. <details><summary>Help</summary><small>If none provided, will be generated automatically from the FASTA reference</small></details>| `string` |  | True |  |
| `cadd_prescored_indels` | Path to a directory containing prescored indels for CADD. <details><summary>Help</summary><small>This folder contains the compressed files and indexes that would otherwise be in data/prescored folder as described in https://github.com/kircherlab/CADD-scripts/#manual-installation.</small></details>| `string` |  |  |  |
| `cadd_resources` | Path to the directory containing cadd annotations. <details><summary>Help</summary><small>This folder contains the uncompressed files that would otherwise be in data/annotation folder as described in https://github.com/kircherlab/CADD-scripts/#manual-installation.</small></details>| `string` |  |  |  |
| `species` | Species of the reference genome. E.g. `--species homo_sapiens`. (accepted: `homo_sapiens`) | `string` | homo_sapiens | True |  |

## Annotation options

Annotation related files and options required for the workflow.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `vep_cache_version` | Specify the version of the VEP cache provided to the `--vep_cache` option. | `integer` | 115 | True |  |
| `vep_cache` | Path to vep's cache directory. <details><summary>Help</summary><small>If no directory path is passed, vcf files will not be annotated by vep.</small></details>| `string` |  | True |  |
| `vep_plugin_files` | Databases used by both named and custom plugins to annotate variants. <details><summary>Help</summary><small>Path to a CSV/TSV/JSON/YAML file with vep_files as header, and then the absolute paths to databases and their indices used by VEP's custom and named plugins resources defined within the vcfanno toml file.</small></details>| `string` |  |  |  |
| `vcfanno_extra` | Path to a VCF file containing annotations. <details><summary>Help</summary><small>Can be used to supply case-specific annotations in addition to those provided using --vcfanno_resources</small></details>| `string` |  |  |  |
| `vcfanno_resources` | Path to a file containing the absolute paths to resources defined within the vcfanno toml file. One line per resource. <details><summary>Help</summary><small>If no file is passed, default configurations will be used according to genome build within the context of the pipeline.</small></details>| `string` |  | True |  |
| `vcfanno_toml` | Path to the vcfanno toml file. <details><summary>Help</summary><small>If no toml is passed, default configurations will be used according to genome build within the context of the pipeline.</small></details>| `string` |  | True |  |
| `vcfanno_lua` | Path to the vcfanno lua file. <details><summary>Help</summary><small>Custom operations file (lua). For use when the built-in ops don't supply the needed reduction.</small></details>| `string` |  |  |  |
| `svdb_query_dbs` | Databases used for structural variant annotation in vcf format. <details><summary>Help</summary><small>Path to CSV, TSV, JSON or YAML file containing information about the databases used for structural variant annotation.</small></details>| `string` |  | True |  |
| `extra_args_cadd_annotate` | Extra arguments for `ANNOTATE_CADD:BCFTOOLS_ANNOTATE_INDELS`. | `string` |  |  |  |
| `extra_args_snv_clinical_filter` | Extra arguments for `PROCESS_SNVS:BCFTOOLS_VIEW_CLINICAL`. | `string` |  |  |  |
| `extra_args_snv_research_filter` | Extra arguments for `PROCESS_SNVS:BCFTOOLS_VIEW_RESEARCH`. | `string` |  |  |  |
| `extra_args_snv_vep` | Extra arguments for `PROCESS_SNVS:ENSEMBLVEP_VEP`. | `string` |  |  |  |
| `extra_args_sv_vep` | Extra arguments for `PROCESS_SVS:ENSEMBLVEP_VEP`. | `string` |  |  |  |
| `genmod_score_config_snv` | Path to genmod score configuration file for SNVs (rank model). | `string` |  | True |  |
| `genmod_score_config_sv` | Path to genmod score configuration file for SVs (rank model). | `string` |  | True |  |

## Institutional config options

Parameters used to describe centralised config profiles. These should not be edited.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `custom_config_version` | Git commit id for Institutional configs. | `string` | master |  | True |
| `custom_config_base` | Base directory for Institutional configs. <details><summary>Help</summary><small>If you're running offline, Nextflow will not be able to fetch the institutional config files from the internet. If you don't need them, then this is not a problem. If you do need them, you should download the files from the repo and tell Nextflow where to find them with this parameter.</small></details>| `string` | https://raw.githubusercontent.com/nf-core/configs/master |  | True |
| `config_profile_name` | Institutional config name. | `string` |  |  | True |
| `config_profile_description` | Institutional config description. | `string` |  |  | True |
| `config_profile_contact` | Institutional config contact information. | `string` |  |  | True |
| `config_profile_url` | Institutional config URL link. | `string` |  |  | True |

## Generic options

Less common options for the pipeline, typically set in a config file.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `version` | Display version and exit. | `boolean` |  |  | True |
| `publish_dir_mode` | Method used to save pipeline results to output directory. (accepted: `symlink`\|`rellink`\|`link`\|`copy`\|`copyNoFollow`\|`move`) <details><summary>Help</summary><small>The Nextflow `publishDir` option specifies which intermediate files should be saved to the output directory. This option tells the pipeline what method should be used to move these files. See [Nextflow docs](https://www.nextflow.io/docs/latest/process.html#publishdir) for details.</small></details>| `string` | copy |  | True |
| `email_on_fail` | Email address for completion summary, only when pipeline fails. <details><summary>Help</summary><small>An email address to send a summary email to when the pipeline is completed - ONLY sent if the pipeline does not exit successfully.</small></details>| `string` |  |  | True |
| `plaintext_email` | Send plain-text email instead of HTML. | `boolean` |  |  | True |
| `max_multiqc_email_size` | File size limit when attaching MultiQC reports to summary emails. | `string` | 25.MB |  | True |
| `monochrome_logs` | Do not use coloured log outputs. | `boolean` |  |  | True |
| `multiqc_config` | Custom config file to supply to MultiQC. | `string` |  |  | True |
| `multiqc_logo` | Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file | `string` |  |  | True |
| `multiqc_methods_description` | Custom MultiQC yaml file containing HTML including a methods description. | `string` |  |  |  |
| `validate_params` | Boolean whether to validate parameters against the schema at runtime | `boolean` | True |  | True |
| `pipelines_testdata_base_path` | Base URL or local path to location of pipeline test dataset files | `string` | https://raw.githubusercontent.com/Clinical-Genomics/test-datasets/77798d5310101923d41a184e22fd2e3f3391857d/ |  | True |
| `trace_report_suffix` | Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss. | `string` |  |  | True |
| `help` | Display the help message. | `['boolean', 'string']` |  |  |  |
| `help_full` | Display the full detailed help message. | `boolean` |  |  |  |
| `show_hidden` | Display hidden parameters in the help message (only works when --help or --help_full are provided). | `boolean` |  |  |  |
