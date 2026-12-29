# TEAnnotate

TEAnnotate is a Nextflow workflow for annotating transposable elements (TEs) in animal, plant and fungal genome assemblies. It builds a consensus library, records the evidence and provenance for each consensus, and uses the library to produce a soft-masked assembly and repeat annotations.

[Cite TEAnnotate](#citation)

## Workflow

[![TEAnnotate workflow from input validation through lineage-specific discovery, library construction, classification, and masking](docs/figures/fig1_pipeline.png)](docs/figures/fig1_pipeline.pdf)

| Input lineage | Discovery tools |
| --- | --- |
| Animal | Earl Grey and HiTE |
| Plant | EDTA, HELIANO and HiTE |
| Fungus | Earl Grey and HiTE |

TEAnnotate combines the discovery libraries and refines clusters that mix TE classes. Libraries with at least 20,000 consensi use a both-strand MMseqs2 search with greedy assignment by default. Other libraries use CD-HIT-EST. The evidence gate uses protein domains, support from another tool, and genomic copy counts. The default run sends the gated library directly to classification. Add `--enable_tetrimmer` to curate the library first. The curated branch checks consensus labels against their protein domains. In both branches, a two-step classifier vote assigns labels to some of the remaining unknown consensi. By default the vote can assign DNA transposon and Helitron classes. RepeatMasker reports interspersed and simple repeats together. Fungal runs can also report Starfish captains and repeat-induced point mutation (RIP) signatures.

## Requirements

- Linux with Nextflow 24.04.0 or later and a Java version supported by that Nextflow release.
- Conda or Mamba for tools packaged as environments.
- Apptainer or Singularity for the recommended container profile. Docker and Podman profiles are also available. A Conda-only run must use `--skip_hite`.
- Network access for initial downloads, or pre-populated container, Conda and asset caches. Allow space for the Nextflow work directory and genome masking outputs.

## Run an assembly

Save a CSV such as `samplesheet.csv` and replace the paths with your genome assemblies. Each sample ID must be unique. The organism types are `animal`, `plant`, and `fungus`. An empty type uses the animal route.

```csv
sample,genome,organism_type
plant1,/data/plant1.fna,plant
fungus1,/data/fungus1.fna,fungus
```

Launch from the TEAnnotate directory. If the copy was transferred from Windows, restore executable permissions on Linux with `chmod +x bin/*`.

```bash
nextflow run . -profile singularity --input samplesheet.csv --outdir results
```

On Slurm, use `-profile singularity,slurm`. Configure queue, resources and shared cache paths in your site configuration. Use Nextflow's `-resume` option to reuse successful tasks when their inputs and settings are unchanged.

| Option | Purpose |
| --- | --- |
| `--enable_tetrimmer` | Run TEtrimmer consensus curation before classification (off by default) |
| `--skip_reclassification` | Skip the classifier ensemble |
| `--user_te_library <fasta>` | Include a curated consensus library with tracked provenance |
| `--skip_masking` | Produce the library without genome masking |
| `--skip_starfish`, `--skip_rip` | Skip either fungal report |
| `--dedup_mmseqs_min_seqs <n>` | Change the large-library threshold. Set it to zero to use CD-HIT-EST throughout |

Earlier releases ran TEtrimmer by default. To reproduce a curated run with this release, add `--enable_tetrimmer`. Existing commands and site configurations that explicitly set `skip_tetrimmer` retain their meaning: `true` skips curation and `false` enables it. This legacy setting takes precedence if both options are supplied.

Parameters and defaults are defined in `nextflow.config` and `nextflow_schema.json`. Use `run_reclassify.nf` to start from an existing raw library. The entry point accepts the raw FASTA via `--input`, the assembly via `--genome`, the sample ID via `--id`, and the lineage via `--organism_type`. Supply `--dedup` to cluster a raw multi-tool library and `--provenance` to pass its tool provenance table.

## Read the outputs

- `01_genome_stats/` and `02_denovo_te/` contain assembly statistics, discovery libraries and their provenance.
- `03_library/` contains refined and gated libraries and evidence tables. Runs with `--enable_tetrimmer` also write curation outputs under `04_curation/`.
- `05_classification/<sample>.te_library.fa` is the final consensus library used for masking. This stage also records classifier decisions.
- `06_masking/` and `07_visualization/` contain the masked assembly, repeat coordinates and summary plots when enabled.
- `pipeline_info/` contains software versions and run metadata.

For each fungal sample, `pipeline_info/starfish_summary.tsv` lists the sample ID, status, captain count and reason. Only `ok` has a numeric count, including zero for a completed search with no hits. Other rows show `NA` for the count. A report can be `skipped` (environment or database unavailable), `missing` (no valid task result), `disabled` (`--skip_starfish`) or `stub` (test data). The completion log lists skipped and missing samples. The per-sample `status.txt` remains under `02_denovo_te/starfish/<sample>_starfish/` when a report is produced.

After repairing the Starfish environment, rerun the same command with `-resume`. TEAnnotate checks the environment again and can reuse successful searches. The Starfish entry in `pipeline_info/software_versions.yml` reports the version used, a sorted list if several versions ran, or `not run` if no fungal sample completed the search. Stub runs report `stub`.

## Test the installation

The test profile uses a small bundled fungal assembly. A stub run checks workflow wiring and may still pull environments or images. It produces placeholders for annotation outputs.

```bash
nextflow run . -profile test,singularity -stub --outdir results_stub
python3 tests/check_versions.py results_stub/pipeline_info/software_versions.yml --expect-tetrimmer off
nextflow run . -profile test,singularity --enable_tetrimmer --outdir results_test
python3 tests/check_versions.py results_test/pipeline_info/software_versions.yml --expect-tetrimmer on
python -m pytest tests/unit
python -m pytest tests/integration
```

The integration tests require Nextflow and the pipeline's nf-schema plugin. They use local stand-ins for external tools to check Starfish reporting and `-resume`, and run both entry points in stub mode to check shared inputs. The full run above includes TEtrimmer and exercises the fungal route on a small input. The smoke checks
require Python 3 with PyYAML. To validate the all-route stub, run the workflow
with the bundled samplesheet and user library, then run the output checker.

~~~bash
nextflow run . -profile test,singularity -stub \
    --input tests/stub/samplesheet_all_routes.csv \
    --user_te_library tests/stub/user_library.fa --outdir results_all_routes
bash tests/stub/check_outputs.sh results_all_routes \
    tests/stub/samplesheet_all_routes.csv . tests/stub/user_library.fa
~~~

Set TEANNOTATE_TEST_PYTHON to the Python executable with PyYAML if it differs
from python3.

For expected test outputs, see [the test dataset notes](tests/test_data/README.md).

### Tested setup

The `test,singularity` smoke test was run on Linux with Nextflow 24.10.6,
Java 11, and Apptainer 1.2.5. See [Troubleshooting](#troubleshooting) for the
Zhores setup used to complete the test with fresh caches.

## Troubleshooting

### Zhores fresh-cache test

Apptainer 1.2.5 returned HTTP 403 while pulling the Terrier image from GitHub
Container Registry. The test passed after the public Terrier, CREATE, and
NeuralTE images were downloaded from the registry and verified against their
published SHA-256 checksums. Place the verified images in the cache selected
by `--singularity_cache_dir` using the filenames shown in
[the container prefetch script](bin/prepull_containers.sh).

Use node-local scratch for `APPTAINER_TMPDIR` and set `PYTHONNOUSERSITE=1`
before launching Nextflow. The test used micromamba 2.3.3 with
`conda.useMicromamba = true` in its Nextflow site configuration.

## Citation

If you use TEAnnotate in your research, please cite our preprint.

**Please also cite the original publications for the tools you used in your analysis.** Check `pipeline_info/software_versions.yml` in your results directory to identify the tools and versions used in your run.

> Sidorov, L. A. and Khrameeva, E. E. (2026). [TEAnnotate: a standardized workflow for automated discovery, curation, and classification of eukaryotic transposable elements](https://www.biorxiv.org/content/10.64898/2026.12.22.772838v1). *bioRxiv*, version 1. [https://doi.org/10.64898/2026.12.22.772838](https://doi.org/10.64898/2026.12.22.772838)

~~~bibtex
@article{sidorov2026teannotate,
  author  = {Sidorov, Leonid A. and Khrameeva, Ekaterina E.},
  title   = {{TEAnnotate}: a standardized workflow for automated discovery, curation, and classification of eukaryotic transposable elements},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.12.22.772838},
  url     = {https://www.biorxiv.org/content/10.64898/2026.12.22.772838v1},
  note    = {Preprint, version 1}
}
~~~

## License and benchmark reproducibility

TEAnnotate source is distributed under the [MIT License](LICENSE). Third-party tools, databases, model weights, containers and test data retain their own terms. The [benchmark repository](https://github.com/lesidon/TEAnnotate_benchmark) contains the workflow snapshots and maize-specific scripts used to produce the manuscript results. Use those snapshots when reproducing the reported benchmark.
