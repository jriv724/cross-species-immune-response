# Cross-species single-cell cohort

Run from the workspace root in the existing `transcriptformer` conda environment. `cohort/config.py` defines the paths, study and species membership, assigned conditions, and input locations. The notebooks in `notebooks/` call the same functions as the CLI.

```sh
conda activate transcriptformer
python -m cohort stage
python -m cohort assemble
python -m cohort report
conda run --no-capture-output -n singlecell python -m cohort scanpy
```

- **Stage** reads the staged libraries and manifests and refreshes the library audit and ordered gene maps. It also checks the masked GSE202186 counts and separately stored label IDs. Use `stage --restage` to invoke the raw study adapters before auditing. The adapters use local GEO SOFT and matrix files, reference caches, and Rscript for author objects. They preserve the established condition rules, including the 0.90 singlet probability threshold for GSE242117.
- **Assemble** validates the existing master and compares the stored feature mask against the staged feature plans. To build a fresh master, use `python -m cohort assemble --master /path/to/new-master.h5ad`. The build streams all eight studies into a temporary file and publishes it at the new path after validation. Rerunning at that path validates it without appending rows. The pooled GSE202186 count object contributes one staged library, and author cell-type labels remain at `baseline/validation/MouseImmuneDict_author_labels.tsv.gz` under the results directory. Join them by `cell_id` after inference.
- **Report** reads the master metadata, checks per-library totals and feature-mask alignment, and generates the study, condition, GSM, and mapping QC TSVs plus `development_cohort_report.pdf` under the existing `baseline/metadata_qc/` directory. `--read-only` prints the summaries without writing files. Mapping QC covers the full master. The report's cell population includes only control and stimulated cells. The GSM inventory checks the selected library accessions against local GEO SOFT, includes all 16 series accessions for the GSE327907 author object, and marks GSE202186 as pooled with unverified GSM coverage.
- **Scanpy** uses all master cells with nonzero counts in the shared ortholog space. It retains Ensembl release 115 one-to-one orthologs measured in every relevant species library, normalization to 10,000 followed by log1p, IncrementalPCA with 50 PCs and 512-row batches, 15 neighbors, UMAP, Leiden resolution 1.0, seed 42, and four threads. `--inspect` reports coverage and saved status without fitting. `--pca-only` stops after saving PCA. The default run continues through neighbors, UMAP and Leiden. The `singlecell` environment supplies the graph dependencies, including `python-igraph`. Each current source gets a separate checkpoint filename. A matching saved PCA checkpoint resumes at the graph stage. The old fixed-name checkpoint remains available for its original source signature.

Pass the same `--master` path to assembly, reporting, and Scanpy when using a fresh master. To keep an older report, pass `--output-dir` to the report command. For a read-only verification run:

```sh
python -m cohort assemble
python -m cohort report --read-only
conda run -n singlecell python -m cohort scanpy --inspect
python -m unittest discover -s tests -v
```

The workspace sandbox reserves `.git`, so this project's Git metadata lives in `.project-git` with the workspace root as its work tree. Run Git from this directory using `git --git-dir=.project-git --work-tree=.`. The upstream TranscriptFormer checkout has its own repository. See [local verification and provenance](provenance/current-master.md).
