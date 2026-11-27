# Review copy verification

Rebuilt on 2026-11-27 from the original workspace and its `.project-git` history. The separate upstream TranscriptFormer checkout was at `c943a89a4de9511a8ab1010715bf1cfa8827cc99` (tag `v0.6.1`). The previous handoff supplied documentation. The scale runner and standalone renderer came from the original workspace. Their only code change was setting the default project root to the current directory. The `print_qc.sh` wrapper now accepts environment variables for the project, environment and destination.

The tracked Scanpy notebook provided the active package entry point. The root Scanpy notebook supplied the source-matched UMAP display. Its stored outputs were removed. The empty exploratory notebook and archived notebooks are kept in the source workspace.

The historical `results/baseline/study_inventory.tsv` lists missing sources, and `human_cytokine_dictionary.json` records a missing source outside the current master. References to the two filenames were found in archived workflows. The review copy uses the current study summary, GSM inventory and staging manifest snapshots. The project-card PDF cites a separate historical `dataset_inspection/study_inventory.tsv`.

## Checks

| Check | Result |
| --- | --- |
| Existing unit tests | Both passed. The tests exercised streamed two-library assembly, masked author labels, rerun validation, and Scanpy checkpoint selection. |
| GEO entry points | Bash syntax and mocked transfers passed. The scripts created SOFT files, used the requested root, and reused completed downloads. |
| Current metadata | Read-only H5AD metadata matched the saved study summary at 2,340,827 cells, 120,939 features, eight studies, three species and 199 libraries. |
| Report assets | Decoded all PNGs with Pillow and opened all PDFs with PDFKit. The seven copied assets matched source SHA-256 hashes. The inference card was refreshed from completed original shards and written in the review copy. Dates and coverage are in [outputs/manifest.tsv](../outputs/manifest.tsv). |
| Notebook checks | Code cells parsed and stored outputs were cleared. The Scanpy notebook built the three-panel plot from the fixture's completed checkpoint. |
| Scanpy CLI | A 120-cell, three-species fixture with 60 synthetic orthologs passed inspection, PCA checkpoint creation, graph resume and final inspection. |
| TranscriptFormer scale and QC | CLI help and the scale runner's `--qc-only` mode operated on a three-shard synthetic run. The standalone renderer accepted default and custom snapshot paths and rejected output inside the run directory. The run file SHA-256 inventories matched before and after standalone rendering. The wrapper rendered into an isolated path with editor opening disabled. |
| Git payload | The inherited commit was inspected for large blobs, notebook outputs and credential patterns. Review graphics and PDFs are ignored by Git. |

Full GEO transfers, full restaging and assembly, and full-cohort Scanpy fitting require the source data. Model smoke and scale inference require TF-Exemplar artifacts and Apple MPS. Real inference was left running. The refreshed QC card is an operational snapshot of saved embeddings.
