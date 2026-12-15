# Clinical-Genomics/oncorefiner: Output

## Introduction

This page describes the files produced by the pipeline. All paths are relative to the output directory given with `--outdir`. In file names, `<case_id>` and `<sample_id>` are the values of the `case_id`, `sample_id_tumor` and `sample_id_normal` parameters, and `<sample_type>` is `tumor` or `normal`. Normal-sample files are only produced in tumor-normal mode.

```
<outdir>/
├── alignments/     CRAM files
├── cnv/            CNV report and Gens tracks
├── snv/            Annotated, ranked and filtered SNVs/indels
├── sv/             Annotated, ranked and filtered SVs, CytoSure files
├── multiqc/        MultiQC report
└── pipeline_info/  Run reports and software versions
```

## Which VCF to use

Both SNVs and SVs produce output VCFs at three stages. The VCF from each stage contains all the annotations of the previous one.

| Stage             | SNV file                                          | SV file                                          | Content                                                       |
| ----------------- | ------------------------------------------------- | ------------------------------------------------ | ------------------------------------------------------------- |
| Annotated         | `<case_id>_SNV_annotated_vep.vcf.gz`              | `<case_id>_SV_annotated_vep.vcf.gz`              | All variants passing the research filter, with VEP annotation |
| Ranked (research) | `<case_id>_SNV_score_genmod.vcf.gz`               | `<case_id>_SV_score_genmod.vcf.gz`               | As above, plus genmod rank scores                             |
| Clinical          | `<case_id>_SNV_clinical_filtered_bcftools.vcf.gz` | `<case_id>_SV_clinical_filtered_bcftools.vcf.gz` | Ranked variants that pass the clinical filter                 |

The clinical VCFs are the files intended for interpretation, e.g. upload to [Scout](https://github.com/Clinical-Genomics/scout). The ranked VCFs keep all variants for research use.

## Alignments

<details markdown="1">
<summary>Output files</summary>

- `alignments/`
  - `<sample_id>_<sample_type>.cram`: input BAM converted to CRAM.
  - `<sample_id>_<sample_type>.cram.crai`: CRAM index.

</details>

[samtools view](https://www.htslib.org/doc/samtools-view.html) converts the Oncoanalyser BAMs to CRAM, using the reference given with `--fasta`, for long-term storage. The same reference is needed to read the CRAMs.

## CNVs

<details markdown="1">
<summary>Output files</summary>

- `cnv/`
  - `<case_id>_CNV_report.html`: interactive CNV report.
  - `<case_id>_CNV_BAF_AMBER_FOR_GENS.<tumor|normal>.bed.gz` and `.tbi`: B-allele frequency track for Gens.
  - `<case_id>_<sample_id>_<sample_type>_CNV_COV_COBALT_FOR_GENS.bed.gz` and `.tbi`: coverage (log2 ratio) track for Gens.

</details>

- **CNV report**: an HTML report generated with R Markdown ([`assets/cnv_report.Rmd`](../assets/cnv_report.Rmd)) from the PURPLE gene-level (`*.purple.cnv.gene.tsv`) and segment-level (`*.purple.cnv.somatic.tsv`) copy-number files.
- **Gens tracks**: files for the [Gens](https://github.com/Clinical-Genomics-Lund/gens) CNV browser.
  - BAF track: built from the AMBER `*.amber.baf.tsv.gz` file. The tumor track uses `tumorBAF`; in tumor/normal mode a normal track is also made from `normalBAF`.
  - Coverage track: built from the COBALT segment file (`*.cobalt.ratio.pcf`) of each sample. `MeanRatio` values are converted to log2; segments with a mean ratio of 0 are removed.
  - Chromosome names are converted to the Gens zoom-level format (e.g. `chr1` → `o_1`).

## SNVs

<details markdown="1">
<summary>Output files</summary>

- `snv/`
  - `<case_id>_SNV_annotated_vcfanno.vcf.gz` and `.tbi`: input VCF with vcfanno annotations.
  - `<case_id>_SNV_annotated_CADD.vcf.gz` and `.tbi`: VCF with CADD scores for indels. Only produced if `cadd_resources` is set.
  - `<case_id>_SNV_annotated_vep.vcf.gz` and `.tbi`: VCF with VEP annotations.
  - `<case_id>_SNV_annotated_vep_summary.html`: VEP summary report.
  - `<case_id>_SNV_score_genmod.vcf.gz` and `.tbi`: VCF with genmod rank scores.
  - `<case_id>_SNV_clinical_filtered_bcftools.vcf.gz` and `.tbi`: ranked variants that pass the clinical filter.

</details>

Processing steps, in order:

1. [vcfanno](https://github.com/brentp/vcfanno) adds INFO fields from the resources in `vcfanno_toml` (e.g. gnomAD and SweGen frequencies).
2. [bcftools view](https://samtools.github.io/bcftools/bcftools.html#view) applies the research filter (`extra_args_snv_research_filter`; no filter by default).
3. [CADD](https://github.com/kircherlab/CADD-scripts/) scores indels and adds the scores to the VCF (only if `cadd_resources` is set).
4. [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/index.html)
5. [genmod score](https://github.com/Clinical-Genomics/genmod) scores each variant with the rank model in `genmod_score_config_snv` and adds the INFO fields `RankScore`, `RankScoreNormalized`, `RankScoreMinMax` and `RankResult`.
6. bcftools view applies the clinical filter, which can be specified with the parameter `extra_args_snv_clinical_filter` or through `ext.args`.

## SVs

<details markdown="1">
<summary>Output files</summary>

- `sv/`
  - `<case_id>_SV_annotated_vep.vcf.gz` and `.tbi`: VCF with LINX, SVDB and VEP annotations.
  - `<case_id>_SV_annotated_vep_summary.html`: VEP summary report.
  - `<case_id>_SV_score_genmod.vcf.gz` and `.tbi`: VCF with genmod rank scores.
  - `<case_id>_SV_clinical_filtered_bcftools.vcf.gz` and `.tbi`: ranked SVs that pass the clinical filter.
  - `<case_id>_<sample_id>_<sample_type>_SV_vcf2cytosure.cgh`: CytoSure file, one per sample.

</details>

Processing steps, in order:

1. ESVEE records from the PURPLE SV VCF are converted to symbolic alleles (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`) with an `END` INFO field. Single breakends (`SGL`) become `BND`; existing `BND` records are unchanged. Both breakends of an SV remain separate records and can be linked with the `MATEID` field.
2. LINX fusion annotations are added from the LINX fusion, breakend and SV tables: `FUSION_NAME` and the `REPORTED` flag for reported fusions.
3. [SVDB](https://github.com/J35P312/SVDB) adds population frequencies from the databases in `svdb_query_dbs`.
4. bcftools view applies the research filter (no filter by default).
5. Ensembl VEP adds annotations.
6. genmod score ranks SVs with `genmod_score_config_sv` (same INFO fields as for SNVs).
7. bcftools view applies the clinical filter.

Separately, [vcf2cytosure](https://github.com/NBISweden/vcf2cytosure) creates a `.cgh` file per sample for viewing in CytoSure, from all SVs after step 1 and from read coverage computed on the sample's BAM with [TIDDIT cov](https://github.com/SciLifeLab/TIDDIT).

## MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: standalone HTML report.
  - `multiqc_data/`: parsed data from the report.
  - `multiqc_plots/`: static images from the report.

</details>

The [MultiQC](http://multiqc.info) report lists the software versions and parameters used in the run. Sequencing and alignment QC is part of the Oncoanalyser output, not of this report.

## Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`, `execution_trace_<timestamp>.txt` and `pipeline_dag_<timestamp>.html`.
  - `oncorefiner_software_mqc_versions.yml`: versions of all tools used.
  - `pipeline_report.html` / `pipeline_report.txt`: only produced if `--email` or `--email_on_fail` is set.
  - `params_<timestamp>.json`: parameters used in the run.

</details>

The [Nextflow reports](https://docs.seqera.io/nextflow/reports) show run times and resource use, and help troubleshoot failed runs.
