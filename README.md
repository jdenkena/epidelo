<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-epidelo_logo_dark.png">
    <img alt="nf-core/epidelo" src="docs/images/nf-core-epidelo_logo_light.png" width="68%">
  </picture>
  <img alt="tidy" src="docs/images/Tidy.PNG" width="30%" align="right">
</h1>

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/nf-core/epidelo)
[![GitHub Actions CI Status](https://github.com/nf-core/epidelo/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/epidelo/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/epidelo/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/epidelo/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/epidelo/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.5.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.5.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/epidelo)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23epidelo-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/epidelo)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

**nf-core/epidelo** is a bioinformatics pipeline that ...

epiDELO is a Nextflow pipeline for processing long-read DNA methylation data across regions of variable methylation (RVMs), including RVM identification or use of precomputed regions, extraction of overlapping reads and variants, methylation-aware read processing, nPhase clustering, and downstream aggregation of per-RVM results.

## Requirements

The pipeline is designed to run with Nextflow on the CRG cluster using the `newcrg` profile and SLURM.

Before running, make sure that:

- Nextflow is available.
- The required containers and software dependencies are accessible.
- `params.yaml` has been configured for the samples and analysis parameters.
- The requested work directory exists or can be created.
- The command is launched from inside the cloned Git repository.
  
## Running the pipeline

From inside the Git repository, submit the pipeline through SLURM with:

```bash
sbatch launch_nf.sh nextflow run main.nf -resume -profile newcrg -w WORKDIRECTORY -params-file params.yaml -ansi-log false
```

Replace `WORKDIRECTORY` with the directory that Nextflow should use for intermediate work files.

For example:

```bash
sbatch launch_nf.sh nextflow run main.nf -resume -profile newcrg -w /nfs/scratch01/rbeekman/USER/work/epiDELO -params-file params.yaml -ansi-log false
```

or: 

```bash
nextflow run nf-core/epidelo \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --outdir <OUTDIR>
```

### Important options

- `-resume` reuses successfully completed tasks from the selected Nextflow session when their cache is still available.
- `-profile newcrg` activates the CRG-specific execution configuration.
- `-w WORKDIRECTORY` specifies the Nextflow work directory. This directory can become large, particularly for long-read analyses.
- `-params-file params.yaml` loads analysis parameters from `params.yaml`.
- `-ansi-log false` disables the interactive ANSI terminal display, which is preferable when running through SLURM.



## Configuration

Analysis parameters should be defined in:

```text
params.yaml
```

Pipeline- and cluster-level configuration is defined through the Nextflow configuration files included in the repository, including the `newcrg` profile and process-specific resource settings.

Resource requirements for individual modules can be overridden in `conf/modules.config`.

## RVM input

epiDELO supports either:

1. calculation of RVMs from the supplied methylation data, or
2. use of precomputed RVM BED and variable-position VCF files.

The selected mode is controlled through the sample metadata and pipeline parameters.

## Reference genome preparation

The reference genome is normalized to an uncompressed FASTA before downstream use. The pipeline then creates the required `samtools faidx` and BWA indexes once and reuses them across RVM-level nPhase jobs.

This avoids rebuilding large reference indexes independently for every RVM.

## Long-read processing

For each sample, the pipeline:

1. obtains the RVM definitions;
2. extracts reads overlapping the complete set of RVMs;
3. optionally runs `MATCHMETHYLATION`;
4. sorts and indexes the resulting methylation-aware BAM;
5. extracts reads for individual RVMs;
6. extracts the corresponding variable positions from the VCF;
7. runs nPhase independently for each RVM;
8. tags and gathers the per-RVM nPhase tables;
9. creates sample-level summary outputs and cluster-tagged alignment files for visualization.

For enzymatically converted data where the read sequence already represents the methylation state, `MATCHMETHYLATION` can be skipped using the corresponding pipeline parameter.

## Output naming

Sample-level outputs generated from the combined RVM analysis use the nPhase parameters in their filenames, for example:

```text
MCL_allRVM_0.1_0.01_0.1_0.*
```

where the values correspond to the configured nPhase parameters.

## Resuming a run

If a run stops or a process fails, fix the underlying issue and rerun the same command with:

```bash
-resume
```

Nextflow will reuse cached tasks when their inputs, process definition, execution context, and cached work files are compatible.

Do not delete the Nextflow work directory if you intend to resume the run.

## Logs and troubleshooting

Useful files include:

```text
.nextflow.log
execution_trace.txt
```

When a process fails, inspect its Nextflow work directory and in particular:

```text
.command.sh
.command.out
.command.err
.command.log
```

For SLURM resource failures, `sacct` can be used to inspect requested memory, peak memory usage, runtime, and exit status.


## Credits

nf-core/epidelo was originally written by Johanna Denkena.

We thank the following people for their extensive assistance in the development of this pipeline:

Leone Albinati and Maria Colomé-Tatché

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#epidelo` channel](https://nfcore.slack.com/channels/epidelo) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use nf-core/epidelo for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
