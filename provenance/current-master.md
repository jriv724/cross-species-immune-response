# Local verification on 2026-11-20

The local project work tree is `/Users/joshua/Desktop/dev`. The upstream checkout at `transcriptformer/` was at commit `c943a89a4de9511a8ab1010715bf1cfa8827cc99`. Raw GEO folders live under `data/`. Staged libraries, local reference tables, the master, and checkpoints live under `transcriptformer_results/`.

## Master and reporting

The master at `baseline/transcriptformer_inputs/development_harmonized.h5ad` in the results directory was 25,627,430,124 bytes, last modified at 15:49:46 EST. Read-only inspection of H5AD metadata verified 2,340,827 cells × 120,939 species-native Ensembl features, eight GEO studies, and 199 libraries. The [study summary](current-study-summary.tsv) reconciles all species and conditions.

| Condition | Cells |
| --- | ---: |
| Control | 746,304 |
| Stimulated | 1,577,016 |
| Unassigned | 17,507 |
| Assigned-condition report cohort | 2,323,320 |

The 110,378 GSE202186 cell IDs matched the masked staging object and the separately stored author label table exactly. The master held no author labels on those rows. Every feature/library mask entry matched the staged feature plans after aligning feature IDs and library IDs. Per-library counts and mapped-feature totals matched the QC stored in the master.

The [GSM inventory](current-gsm-inventory.tsv) lists 213 locally verified accessions. GSE202186 contributes one pooled staging object. Its GSM coverage is unverified. GSE327907 contributes one author object and 16 accessions listed in its GEO family SOFT. The Human Cytokine Dictionary source was missing at inspection and does not enter these cohort totals.

The current master came from the streamed seven-study assembly and the GSE202186 append. Standard feature maps use Ensembl human release 115, rhesus release 112, and RefSeq GeneID rescue where available. GSE202186 uses the Ensembl mouse release 115 GTF. The unified rebuild uses the same mapping policy and incorporates GSE202186 during streaming.

## Scanpy status

Read-only feature selection on the current master verified **7,356** shared one-to-one orthologs across the 199 libraries. The fixed-name `development_scanpy_master.h5ad` contains **PCA only** for the earlier 2,230,449-cell master, with 2,230,399 eligible cells and 7,471 shared orthologs. Its recorded source signature is `development_harmonized.h5ad:24563413875:1795192837138487377`. Its graph slots are empty.

At inspection, the current master selected `development_harmonized.scanpy-927d31cc10808383.h5ad`, which had no saved checkpoint. The workspace contained no run log confirming current-master completion. The current ortholog count therefore establishes PCA input coverage. The active PCA notebook, existing checkpoint, and results remain in place. Process inspection was unavailable in the sandbox.

## Reference snapshots

SHA-256 values for the inputs at verification:

| File | SHA-256 |
| --- | --- |
| `baseline/library_audit.tsv` | `de7e8ffef71cc95ea8d81ed3c20428f1f5a8c17494cb525c14a06df6808f5217` |
| `baseline/feature_maps.tsv.gz` | `7337099127ada8f89f6e0d789bccf6d9c29d67bd66f2fef0edf646c6eba64ffb` |
| `scanpy_baseline/ensembl115_human_mouse_rhesus_one2one.tsv` | `339fca16a441657f89b59c7faa91c322681b582f6a6ab815da9481e966499025` |

## Rerun checks

The two-library fixture rebuilt a master and validated it on a second run with the same cell IDs, file timestamp, and sparse row pointers. A checkpoint fixture selected a matching PCA checkpoint and assigned a fresh path after the source changed. A 120-cell fixture in the existing `singlecell` environment ran PCA, resumed through neighbors, UMAP, and Leiden, and reused the complete checkpoint on the next call. The full current master was inspected read-only.
