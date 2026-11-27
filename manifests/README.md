# Staging manifest snapshots

These TSVs were copied from the verified workspace's `transcriptformer_results/baseline/`. Paths in the H5AD column are relative to that runtime baseline directory. Source paths with a study prefix are relative to the GEO data root.

`python -m cohort stage --restage` generates runtime manifests from downloaded sources. `python -m cohort stage` reads the runtime manifests alongside the staged libraries. The pooled GSE202186 library uses the validation H5AD and appears in the runtime library audit. The [study summary and GSM inventory](../provenance/current-master.md) cover the assembled cohort.
