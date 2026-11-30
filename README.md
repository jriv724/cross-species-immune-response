# Cross-species single-cell workflow

The harmonized master contains **2,340,827 cells** across eight GEO studies and 199 libraries, with 120,939 species-native Ensembl features.

| Species | Cells | GEO series |
| --- | ---: | --- |
| Human (*Homo sapiens*) | 1,776,669 | GSE218199, GSE306664, GSE327907 |
| Rhesus macaque (*Macaca mulatta*) | 390,133 | GSE218199, GSE292114, GSE329692 |
| Mouse (*Mus musculus*) | 174,025 | GSE132642, GSE202186, GSE242117 |

The [study summary](provenance/current-study-summary.tsv), [GSM inventory](provenance/current-gsm-inventory.tsv), and [master provenance](provenance/current-master.md) document the source cohort. GSE202186 is a pooled author object with unverified GSM coverage. The master retains unassigned cells and stores the feature availability mask by library.

## Setup

Run commands from the repository root. The workflow package is `cohort/`, GEO download scripts are in `scripts/` and TranscriptFormer entry points are at the repository root, notebooks are in `notebooks/`, and reference staging manifests are in `manifests/`. Use the [current Scanpy notebook](notebooks/ScanpyBaseline.ipynb) or the CLI below for a new run.

Create environments for the cohort and TranscriptFormer commands and for the Scanpy graph:

```sh
conda create -n transcriptformer python=3.11 pip
conda run -n transcriptformer python -m pip install \
  'transcriptformer @ git+https://github.com/czi-ai/transcriptformer.git@c943a89a4de9511a8ab1010715bf1cfa8827cc99' \
  matplotlib==3.11.2 scikit-learn==1.9.1 threadpoolctl==3.8.0 openpyxl==3.1.5 ipykernel==7.4.0

conda create -n singlecell python=3.12 pip
conda run -n singlecell python -m pip install \
  anndata==0.13.3.post0 scanpy==1.12.4 scipy==1.18.0 numpy==2.5.2 \
  pandas==3.0.5 h5py==3.16.0 matplotlib==3.11.1 scikit-learn==1.9.0 \
  threadpoolctl==3.6.0 pynndescent==0.6.0 igraph==1.0.0 leidenalg==0.12.0 ipykernel==7.3.0
```

The upstream checkout and installed package identify TranscriptFormer **v0.6.1**. The scale run recorded Python 3.11.18, PyTorch 2.5.1, AnnData 0.11.4, h5py 3.14.0, NumPy 2.2.6, pandas 2.2.2, Matplotlib 3.11.2, and OmegaConf 2.3.1. The Scanpy environment was inspected under Python 3.12.14. These are observed versions. Full restaging also needs `Rscript` on PATH for the author objects. Run the notebooks with the corresponding environment as their kernel.

## GEO acquisition

Raw files default to `data/<GSE>/`, and cohort outputs default to `transcriptformer_results/`. Set `COHORT_DATA_DIR` and `COHORT_RESULTS_DIR` before starting Python to use different roots.

```sh
conda activate transcriptformer
data_dir="${COHORT_DATA_DIR:-$PWD/data}"
bash scripts/download_GSE132642.sh "$data_dir/GSE132642"
bash scripts/download_geo.sh "$data_dir"

for gse in GSE218199 GSE242117 GSE292114 GSE306664; do
  tar -xf "$data_dir/$gse/${gse}_RAW.tar" -C "$data_dir/$gse"
done
```

Download the combined `lig_seurat.Rda` author object from the Immune Dictionary and place it at `$data_dir/GSE202186/processed/lig_seurat.Rda`. The GSE327907 and GSE329692 adapters use GEO Seurat objects and accompanying GEO files. Keep the family SOFT, matrices, barcodes, and annotations under their series directories with their source filenames. [Immune Dictionary downloads](https://immune-dictionary.org/download/)

## Stage, harmonize, and assemble

```sh
python -m cohort stage --restage
python -m cohort assemble
```

Use `stage --restage` on raw sources. Once libraries exist, `python -m cohort stage` rebuilds the library audit and feature maps from the generated manifests and staged H5AD files under `baseline/`. The [manifest snapshots](manifests/) record the staged library inputs. GSE242117 keeps the 0.90 singlet probability threshold. GSE202186 author labels stay in `baseline/validation/MouseImmuneDict_author_labels.tsv.gz`, keyed by `cell_id`.

Assembly streams to a temporary file, validates it, and publishes `baseline/transcriptformer_inputs/development_harmonized.h5ad` under the results root. Rerunning validates the master and its feature mask. To build at another path, create its parent directory and pass `--master /path/to/new-master.h5ad`. Pass that path to Scanpy too. Source mappings use Ensembl human and mouse release 115, rhesus release 112, and RefSeq GeneID rescue where available. See [reference provenance](provenance/current-master.md).

## Scanpy baseline

```sh
conda run -n singlecell python -m cohort scanpy --inspect
conda run -n singlecell python -m cohort scanpy --pca-only
conda run --no-capture-output -n singlecell python -m cohort scanpy
```

The baseline keeps Ensembl release 115 one-to-one orthologs measured across the relevant libraries and fits on cells with counts in that gene space. It uses normalization to 10,000, log1p, 50-PC IncrementalPCA with 512-row batches, 15 neighbors, UMAP, and Leiden resolution 1.0 with seed 42. `--inspect` reports coverage and checkpoint status. It may populate the ortholog cache. The Scanpy notebook can also display a sampled UMAP from the source-matched completed checkpoint. The PCA checkpoint lives beside its source master. The full command resumes a matching PCA checkpoint through the graph steps and reuses a completed checkpoint.

## TranscriptFormer smoke and scale

Use an Apple Silicon Mac with PyTorch MPS and the `transcriptformer` environment. Both inference entry points expect the same project layout rooted at `$project`, with the master at `transcriptformer_results/baseline/transcriptformer_inputs/development_harmonized.h5ad`. Pass `--project "$project"` to either Python script. Set `TF_PROJECT` for the smoke notebook. The scripts default to the current directory. The notebook recognizes the repository root and its `notebooks/` subdirectory.

```sh
conda activate transcriptformer
project="$PWD"
transcriptformer download tf-exemplar --checkpoint-dir "$project/transcriptformer/checkpoints"
transcriptformer download all-embeddings --checkpoint-dir "$project/transcriptformer/checkpoints"
```

The runner expects `tf_exemplar/model_weights.pt`, `tf_exemplar/config.json`, and `all_embeddings/macaca_mulatta_gene.h5` in the checkpoint directory. The [smoke notebook](notebooks/TranscriptFormer_test_112426.ipynb) takes up to eight cells per species, study, and condition using seed 42 and writes to `transcriptformer_results/transcriptformer/tf_exemplar_smoke/`. It checks output for all three species. Review the smoke results before starting a scale run.

```sh
python run_transcriptformer_scale.py --project "$project" \
  --interleave --batch-size 4 --log-likelihood --max-shards 1
python run_transcriptformer_scale.py --project "$project" \
  --interleave --batch-size 4 --log-likelihood
```

The second invocation resumes the first. Use `--max-hours` to stop at a shard boundary. The run directory is `$project/transcriptformer_results/transcriptformer/tf_exemplar_scale_112426/`. Keep the master, checkpoint files, and rhesus embeddings at their original resolved paths and preserve their size and modification time. The runner checks these signatures against `run_config.json` and locks the run directory during an invocation.

Completed `*_embeddings.h5ad` shards are published atomically and reused on resume. The existing format includes 2,048-dimensional `obsm/embeddings`, master cell IDs, `uns/tf_exemplar_qc`, and native `uns/llh` when returned by the model. `--interleave` changes pending shard order. `--log-likelihood` requests native count scoring for new shards. Start a fresh scale run in a separate project layout to use a different source or checkpoint. The runner's `--qc-only` mode takes the run lock and updates reports in that directory.

## Read-only QC snapshot

```sh
python render_transcriptformer_qc.py --project "$project"
```

The standalone renderer reads the master metadata, `run_config.json`, and completed `*_embeddings.h5ad` files from the scale workflow. It snapshots the files in `$project/transcriptformer_results/transcriptformer/tf_exemplar_scale_112426/` and orders them by modification time, using the shard name to break ties. It writes the card to `$project/transcriptformer_results/transcriptformer/qc_snapshot/qc_progress.png`. Use `--output-dir /path/to/snapshots` to write the PNG elsewhere outside the live run directory. The renderer needs the Python plotting and H5AD dependencies and can run while inference is active.

To run the renderer through Conda and open the PNG in VS Code when available, use `TF_PROJECT="$project" ./print_qc.sh`. Set `TF_QC_OUTPUT_DIR` for a different destination, `TF_CONDA_ENV` for a different environment name, or `QC_OPEN=0` to render without opening an editor.

## Review figures and report

The [asset manifest](outputs/manifest.tsv) records source paths, dates, and coverage. The project card shows the seven-study staging cohort and lists GSE202186 as a holdout. The cohort overview and mapping QC predate the addition of both GSE132642 and GSE202186. The [cohort report](outputs/reports/development_cohort_report.pdf) reflects the eight-study master and tabulates the assigned-condition population.

The two Scanpy figures show the eight-study UMAP by [species and condition](outputs/figures/ScanpyCondition.png) and by [GEO study](outputs/figures/ScanpyStudy.png). The [inference card](outputs/figures/transcriptformer_inference_qc.png) records 112,000 processed cells on November 27, 2026.

## Verification

```sh
conda run -n transcriptformer python -m unittest discover -s tests -v
```

See the [handoff checks](provenance/handoff-verification.md) for the fixture coverage and full-data steps.

## Quick start for GEO downloads (Linux or WSL)
Use Python 3.11, Bash, curl, and gzip. On Windows, run these commands
in WSL Ubuntu from the repository root.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install "scanpy==1.11.2" "anndata==0.11.4" "h5py==3.14.0"   "numpy==2.2.6" "pandas==2.2.2" openpyxl jupyterlab
bash scripts/download_GSE132642.sh "$PWD/data/GSE132642"
```

The example downloads GSE132642 into `data/GSE132642/`. For all eight
studies, follow the GEO acquisition commands in this README.
