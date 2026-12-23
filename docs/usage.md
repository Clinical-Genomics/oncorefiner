# Clinical-Genomics/oncorefiner: Usage

## Introduction

Oncorefiner runs on one case at a time: a tumor sample, with or without a matched normal sample, that has already been analysed with [nf-core/oncoanalyser](https://github.com/nf-core/oncoanalyser). It is built for **nf-core/oncoanalyser 3.0.0**; see the [README](../README.md#supported-oncoanalyser-version) for details.

You need three things:

1. Files from the Oncoanalyser run (variant calls, copy-number results, BAMs).
2. Case metadata (case ID, sample IDs, sex).
3. Reference and annotation resources (genome, VEP cache, annotation databases, ranking models).

All of these are given as parameters, usually in a YAML parameter file. There is no samplesheet.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run Clinical-Genomics/oncorefiner -profile docker -params-file params.yaml
```

This will launch the pipeline with:

- the pipeline settings provided in the params file which can be given in a `yaml` or `json` format.
- `docker` configuration profile (see below for more information about profiles).

Parameters can be specified in a params file or given as a flag in the command above, i.e. `--outdir ./results/`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

### Tumor-normal and tumor-only mode

The mode is set by the inputs you give:

- **Tumor/normal**: set `sample_id_normal`, `bam_normal`, `bai_normal` and `cobalt_ratio_pcf_normal`.
- **Tumor-only**: leave all four out.

In tumor/normal mode, normal-sample BAF and coverage tracks, a normal CRAM and a normal CytoSure file are also produced.

## Parameter file template

The template below lists every required parameter and the optional ones most users need. `<oa>` stands for `<oncoanalyser_outdir>/<group_id>`, the per-case folder of an Oncoanalyser run; `<tumor_id>` and `<normal_id>` are the Oncoanalyser sample IDs. Paths can be local or remote (e.g. `s3://`, `https://`).

```yaml title="params.yaml"
outdir: "results"

# Case metadata
case_id: "case_01" # Used as prefix for output files
sex: "female" # female | male | unknown
sample_id_tumor: "tumor_01"
sample_id_normal: "normal_01" # Tumor/normal only

# Oncoanalyser output
snv_vcf: "<oa>/purple/<tumor_id>.purple.somatic.vcf.gz"
snv_vcf_tbi: "<oa>/purple/<tumor_id>.purple.somatic.vcf.gz.tbi"
sv_vcf: "<oa>/purple/<tumor_id>.purple.sv.vcf.gz"
sv_vcf_tbi: "<oa>/purple/<tumor_id>.purple.sv.vcf.gz.tbi"
cnv_gene_tsv: "<oa>/purple/<tumor_id>.purple.cnv.gene.tsv"
cnv_segment_tsv: "<oa>/purple/<tumor_id>.purple.cnv.somatic.tsv"
amber_baf_tsv_gz: "<oa>/amber/<tumor_id>.amber.baf.tsv.gz"
cobalt_ratio_pcf_tumor: "<oa>/cobalt/<tumor_id>.cobalt.ratio.pcf"
cobalt_ratio_pcf_normal: "<oa>/cobalt/<normal_id>.cobalt.ratio.pcf" # Tumor/normal only
linx_fusion_tsv: "<oa>/linx/somatic_annotations/<tumor_id>.linx.fusion.tsv"
linx_breakends_tsv: "<oa>/linx/somatic_annotations/<tumor_id>.linx.breakend.tsv"
linx_sv_tsv: "<oa>/linx/somatic_annotations/<tumor_id>.linx.svs.tsv"
bam_tumor: "<oa>/alignments/<tumor_id>/<tumor_id>.redux.bam"
bai_tumor: "<oa>/alignments/<tumor_id>/<tumor_id>.redux.bam.bai"
bam_normal: "<oa>/alignments/<normal_id>/<normal_id>.redux.bam" # Tumor/normal only
bai_normal: "<oa>/alignments/<normal_id>/<normal_id>.redux.bam.bai" # Tumor/normal only

# Reference genome (must be the same build and FASTA used by Oncoanalyser)
genome: "GRCh38" # GRCh38 | GRCh37
fasta: "/refs/GRCh38.fasta"
fai: "/refs/GRCh38.fasta.fai"

# SNV annotation
vcfanno_toml: "/refs/vcfanno_config.toml"
vcfanno_resources: "/refs/vcfanno_resources.txt"
vcfanno_lua: "/refs/vcfanno_functions.lua"

# SV annotation
svdb_query_dbs: "/refs/svdb_query_dbs.csv"

# VEP
vep_cache: "/refs/vep_cache.tar.gz" # Directory or .tar.gz
vep_cache_version: 115
vep_plugin_files: "/refs/vep_files.csv" # Optional

# Ranking
genmod_score_config_snv: "/refs/genmod_score_config_snv.ini"
genmod_score_config_sv: "/refs/genmod_score_config_sv.ini"

# CADD indel scoring (optional; skipped if cadd_resources is not set)
cadd_resources: "/refs/cadd/annotation"
cadd_prescored_indels: "/refs/cadd/prescored"
```

The [parameter documentation](parameters.md) lists all parameters, and `nextflow run Clinical-Genomics/oncorefiner --help` prints them. The test configs [`conf/test_base.config`](../conf/test_base.config) and [`conf/test_tumor_normal.config`](../conf/test_tumor_normal.config) are complete working examples, and the files they point to in [Clinical-Genomics/test-datasets](https://github.com/Clinical-Genomics/test-datasets/tree/oncorefiner) show the expected format of each resource.

## Reference and annotation resources

All resources must match the genome build given with `--genome`. The pipeline does not download or build any of them.

| Parameter                                           | Format                                                   | Used for                                         |
| --------------------------------------------------- | -------------------------------------------------------- | ------------------------------------------------ |
| `fasta`, `fai`                                      | FASTA and `.fai` index                                   | BAM to CRAM conversion, VEP                      |
| `vcfanno_toml`                                      | [vcfanno](https://github.com/brentp/vcfanno) TOML config | SNV annotation                                   |
| `vcfanno_resources`                                 | Text file, one path per line                             | Files referenced in the TOML, with their indexes |
| `vcfanno_lua`                                       | vcfanno lua file                                                 | Custom vcfanno operations                        |
| `svdb_query_dbs`                                    | CSV/TSV/JSON/YAML table                                  | SV population frequencies with SVDB              |
| `vep_cache`, `vep_cache_version`                    | VEP **merged** cache, directory or `.tar.gz`             | SNV and SV consequence annotation                |
| `vep_plugin_files`                                  | CSV/TSV/JSON/YAML table with header `vep_files`          | Data files for VEP plugins (optional)            |
| `genmod_score_config_snv`, `genmod_score_config_sv` | genmod rank-model `.ini`                                 | Variant ranking                                  |
| `cadd_resources`, `cadd_prescored_indels`           | CADD `data/annotation` and `data/prescored` directories  | Indel CADD scores (optional)                     |

### vcfanno

`vcfanno_resources` lists the absolute paths of every file named in the TOML and its index (`.vcf.gz`, `.bed.gz`, `.tbi` or `.csi`), one per line. In the TOML, refer to the files by file name only.

```text title="vcfanno_resources.txt"
/refs/gnomad.v4.1.vcf.gz
/refs/gnomad.v4.1.vcf.gz.tbi
/refs/swegen.vcf.gz
/refs/swegen.vcf.gz.tbi
```

```toml title="vcfanno_config.toml"
[[annotation]]
file="gnomad.v4.1.vcf.gz"
fields = ["AF", "AF_grpmax"]
ops=["self", "self"]
names=["GNOMADAF", "GNOMADAF_grpmax"]

[[annotation]]
file="swegen.vcf.gz"
fields = ["AF"]
ops=["self"]
names=["SWEGENAF"]
```

`vcfanno_extra` can add case-specific annotation files on top of `vcfanno_resources`.

### SVDB

`svdb_query_dbs` describes the SV frequency databases (VCF format), one per row:

| Column                      | Required | Description                                           |
| --------------------------- | -------- | ----------------------------------------------------- |
| `filename`                  | yes      | Path to the database VCF                              |
| `in_freq_info_key`          | no       | INFO key holding the allele frequency in the database |
| `in_allele_count_info_key`  | no       | INFO key holding the allele count in the database     |
| `out_freq_info_key`         | yes      | INFO key to write the frequency to in the output      |
| `out_allele_count_info_key` | yes      | INFO key to write the allele count to in the output   |

```csv title="svdb_query_dbs.csv"
filename,in_freq_info_key,in_allele_count_info_key,out_freq_info_key,out_allele_count_info_key
/refs/gnomad_sv_v4.1.vcf.gz,AF,AC,gnomad_svAF,gnomad_svAC
/refs/swegen_sv.vcf.gz,FRQ,OCC,swegenAF,swegenOCC
```

### VEP

- The cache must match the VEP release in the pipeline container and `vep_cache_version` must match the cache.
- VEP plugin modules (`.pm` files) are read from a `Plugins/` directory at the top of the cache, as in the test-dataset cache.
- `vep_plugin_files` lists the data files those plugins need, under the header `vep_files`. Enable the plugins themselves with `extra_args_snv_vep` / `extra_args_sv_vep`, e.g. `--plugin LoFtool,LoFtool_scores.txt`.

```csv title="vep_files.csv"
vep_files
/refs/vep/LoFtool_scores.txt
/refs/vep/pLI_values.txt
```

### genmod rank models

The rank models are [genmod score](https://github.com/Clinical-Genomics/genmod) `.ini` files that assign points to INFO fields (for example `REPORTED`, population frequency, VEP consequence). The total is written to `RankScore` in the output VCF. The test-dataset files [`genmod_score_config_snv.ini`](https://github.com/Clinical-Genomics/test-datasets/blob/oncorefiner/reference/genmod_score_config_snv.ini) and [`genmod_score_config_sv.ini`](https://github.com/Clinical-Genomics/test-datasets/blob/oncorefiner/reference/genmod_score_config_sv.ini) are starting points; every INFO field they reference must exist in your annotated VCFs.

### CADD

CADD scoring of indels runs only when `cadd_resources` is set. Provide the CADD annotation directory (`data/annotation`, uncompressed) and, optionally, prescored indels (`data/prescored`), as described in the [CADD-scripts installation guide](https://github.com/kircherlab/CADD-scripts/#manual-installation). Pass the columns to add with `extra_args_cadd_annotate`, e.g. `--columns Chrom,Pos,Ref,Alt,-,CADD`.

## Changing the filters

Each variant type is filtered twice with `bcftools view`:

- **Research filter**, before VEP. No filter is applied by default. Add one for SNVs with `extra_args_snv_research_filter`, or use `ext.args`, e.g. `--include 'FILTER="PASS"'`.
- **Clinical filter**, after ranking. By default it keeps variants flagged `REPORTED` (PURPLE driver catalogue for SNVs, LINX reported fusions for SVs)

VEP options can be extended with `extra_args_snv_vep` and `extra_args_sv_vep`. To change any other tool argument, see [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments).

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double hyphen).

### `-profile`

Selects a configuration profile. Profiles can be combined, e.g. `-profile test,docker`; later profiles override earlier ones. If no profile is given, all software must be installed locally, which is not recommended.

- `test`: tumor/normal test case with remote test data; needs no other parameters except `--outdir`.
- `test_tumor_only`: tumor-only test case.
- `docker`, `singularity`, `apptainer`, `podman`, `shifter`, `charliecloud`: container engines. Docker or Singularity/Apptainer is recommended.
- `wave`: use [Wave](https://seqera.io/wave/) containers together with one of the above.
- `conda`: use only when containers are not available.

Institutional profiles from [nf-core/configs](https://github.com/nf-core/configs) are loaded automatically and can also be used with `-profile <institute>`.

### `-r`

Runs a specific release, branch or commit, e.g. `-r dev`. Always set it so that runs are reproducible; the version is recorded in the MultiQC report and in `pipeline_info/`. Run `nextflow pull Clinical-Genomics/oncorefiner` to update a cached copy of the pipeline.

### `-resume`

Restarts a run and reuses cached results for steps whose inputs have not changed. Use `-resume <run-name>` to resume a specific run; `nextflow log` lists previous runs.

### `-c`

Loads an additional config file, e.g. for resources or tool arguments. See the [nf-core configuration documentation](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines).

## Custom configuration

- **Resources**: each step has default CPU, memory and time requests and is retried with more resources on common failure codes. To change them, see [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources).
- **Containers**: to use a different tool version, see [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions).
- **Running in the background**: use `nextflow run ... -bg`, or run inside `screen`/`tmux`. If the Nextflow Java process uses too much memory, set `NXF_OPTS='-Xms1g -Xmx4g'`.
