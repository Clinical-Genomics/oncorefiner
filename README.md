# Clinical-Genomics/oncorefiner

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/Clinical-Genomics/oncorefiner)
[![GitHub Actions CI Status](https://github.com/Clinical-Genomics/oncorefiner/actions/workflows/nf-test.yml/badge.svg)](https://github.com/Clinical-Genomics/oncorefiner/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/Clinical-Genomics/oncorefiner/actions/workflows/linting.yml/badge.svg)](https://github.com/Clinical-Genomics/oncorefiner/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.1.0-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.1.0)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/Clinical-Genomics/oncorefiner)

## Introduction

**Clinical-Genomics/oncorefiner** is a Nextflow pipeline performing post-processing of the results from [nf-core/oncoanalyser](https://github.com/nf-core/oncoanalyser), for clinical interpretation of cancer whole-genome sequencing. It does not call variants. It takes the variant calls, copy-number results and alignments produced by Oncoanalyser for one case (tumor-only or tumor-normal) and annotates, ranks and filters them, and produces files for visualisation and storage.

### Supported Oncoanalyser version

| oncorefiner | nf-core/oncoanalyser |
| ----------- | -------------------- |
| `dev`       | `3.0.0`              |

Oncorefiner reads Oncoanalyser output files directly, so it depends on their file names and formats. Use the Oncoanalyser version listed above. Other versions have not been validated; if you use one, check the results carefully.

> [!NOTE]
> The small test dataset used by `-profile test` was generated with an earlier hmftools release (PURPLE 4.2, ESVEE 1.1.2). It is meant to check that the pipeline runs, not to validate results.

## Pipeline summary

<img alt="oncorefiner metro map" src="docs/images/metro_map_light.svg">

All analyses run on every case:

- **SNVs/indels** (input: PURPLE somatic VCF)
  1. Annotate with population frequencies and other custom resources using [vcfanno](https://github.com/brentp/vcfanno).
  2. Research filter with [bcftools](https://github.com/samtools/bcftools) (no filter by default). This step aims to apply quality, population-level filtering and/or other general criteria as defined in the configuration settings.
  3. Score indels with [CADD](https://github.com/kircherlab/CADD-scripts/) (only if CADD resources are provided).
  4. Annotate consequences with [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/index.html).
  5. Rank variants with [genmod score](https://github.com/Clinical-Genomics/genmod). A score is assigned to each variant based on the genmod score config file provided.
  6. Clinical filter with [bcftools](https://github.com/samtools/bcftools). This step applies clinically relevant filters as defined in the configuration settings. For example, it may involve subsetting variants based on a a list of clinically relevant genes.
- **Structural variants** (input: PURPLE SV VCF; LINX fusion, breakends and svs files)
  1. Convert ESVEE breakend notation to symbolic alleles (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`) with `END`; single breakends become `BND`.
  2. Add LINX fusion annotations (`FUSION_NAME`, `REPORTED`) to SV VCF.
  3. Annotate population frequencies with [SVDB](https://github.com/J35P312/SVDB).
  4. Research filter with [bcftools](https://github.com/samtools/bcftools) (no filter by default). This step aims to apply quality, population-level filtering and/or other general criteria as defined in the configuration settings.
  5. Annotate consequences with [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/index.html).
  6. RRank variants with [genmod score](https://github.com/Clinical-Genomics/genmod). A score is assigned to each variant based on the genmod score config file provided.
  7. Clinical filter with [bcftools](https://github.com/samtools/bcftools). This step applies clinically relevant filters as defined in the configuration settings. For example, it may involve subsetting variants based on a a list of clinically relevant genes.
  8. In parallel, create one CytoSure `.cgh` file per sample with [vcf2cytosure](https://github.com/NBISweden/vcf2cytosure), from the unfiltered SVs of step 1 and read coverage computed from each BAM with [TIDDIT cov](https://github.com/SciLifeLab/TIDDIT).
- **Copy-number variants** (input: PURPLE CNV, AMBER and COBALT files)
  1. Generate interactive HTML CNV report built with R Markdown (`assets/cnv_report.Rmd`).
  2. Create B-allele frequency and coverage tracks for visualization using [Gens](https://github.com/Clinical-Genomics-Lund/gens).
- **Alignments**: convert BAM to CRAM with [samtools](https://www.htslib.org/doc/samtools-view.html).
- **Reporting**: [MultiQC](http://multiqc.info/) report with software versions and run parameters.

See the [output documentation](docs/output.md) for the files each step produces.

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ 25.10.4
- Docker, Singularity/Apptainer or another container engine supported by nf-core (Conda has not being tested)
- A completed nf-core/oncoanalyser run (see [supported version](#supported-oncoanalyser-version))
- Reference and annotation resources for GRCh38: genome FASTA and index, a VEP cache, vcfanno and SVDB annotation databases, and genmod rank-model files. These are described in the [usage documentation](docs/usage.md#reference-and-annotation-resources).

## Quick start

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First check that the pipeline runs on your system with the bundled test data:

```bash
nextflow run Clinical-Genomics/oncorefiner -r dev -profile test,docker --outdir results_test
```

Use `-profile test_tumor_only,docker` for the tumor-only test case. Replace `docker` with `singularity`, `apptainer` or your institutional profile as needed.

Then run on your own data with a parameter file:

```bash
nextflow run Clinical-Genomics/oncorefiner \
   -r dev \
   -profile <docker/singularity/.../institute> \
   -params-file params.yaml \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

For more details and further functionality, please refer to the [usage documentation](./docs/usage.md) and the [parameter documentation](./docs/parameters.md).

## Documentation

- [Usage](docs/usage.md): inputs, reference resources, how to run and customise the pipeline
- [Parameters](docs/parameters.md): all parameters, generated from the pipeline schema
- [Output](docs/output.md): output files and how to interpret them

## Credits

Clinical-Genomics/oncorefiner was originally written by Clinical Genomics Stockholm.

We thank the following people for their extensive assistance in the development of this pipeline:

- [Beatriz Sá Vinhas](https://github.com/beatrizsavinhas)
- [Kristine Bilgrav Sæther](https://github.com/kristinebilgrav)
- [Felix Lenner](https://github.com/fellen31)
- [Mathias Johansson](https://github.com/mathiasbio)
- [Eva Caceres](https://github.com/fevac)
- [Emma Dizdarevic](https://github.com/emmadizdarevic)
- [Lidi Xu](https://github.com/LDX-115)

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md). Report bugs and request features through [GitHub issues](https://github.com/Clinical-Genomics/oncorefiner/issues).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use Clinical-Genomics/oncorefiner for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

If you use oncorefiner, please also cite [nf-core/oncoanalyser](https://github.com/nf-core/oncoanalyser) and the hmftools it runs.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
