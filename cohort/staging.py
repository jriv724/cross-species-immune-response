"""Refresh staging manifests and feature maps from local count inputs."""
import pandas as pd

from .config import BASE, DATA, MOUSE, MOUSE_CELLS, MOUSE_SPECIES, MOUSE_STUDY
from .feature_maps import audit_libraries, build_feature_maps
from .metadata import atomic_tsv, read_obs, verify_blinded


def run(*, restage=False):
    if restage:
        from . import author_objects, mouse_ifn, study_sources
        from .geo import load_geo_manifest
        from .mouse_sources import stage_circulating_mouse, stage_immune_dictionary

        stage_immune_dictionary()
        stage_circulating_mouse()

        geo = load_geo_manifest()
        study_sources.stage_gse218199(DATA, BASE, geo)
        study_sources.stage_direct(DATA, BASE, geo)
        mouse_ifn.join_mouse_hashtags(DATA, BASE, geo)
        mouse_ifn.call_mouse_hashtags(BASE)
        mouse_ifn.stage_mouse_ifn(DATA, BASE, geo)
        author_objects.export_rhesus_metadata(DATA, BASE)
        author_objects.stage_rhesus(DATA, BASE, geo)
        author_objects.stage_human_pbmc(DATA, BASE)

    mouse = read_obs(MOUSE)
    if len(mouse) != MOUSE_CELLS:
        raise ValueError("Unexpected Mouse Immune Dictionary cell count")
    verify_blinded(mouse)
    audit = audit_libraries()
    maps = build_feature_maps(audit)
    conditions = mouse["condition"].value_counts()
    mouse_row = pd.DataFrame([{
        "gse": MOUSE_STUDY, "species": MOUSE_SPECIES,
        "h5ad_file": str(MOUSE.relative_to(BASE)), "cells": len(mouse),
        "control": int(conditions.get("control", 0)),
        "stimulated": int(conditions.get("stimulated", 0)),
        "other_or_unassigned": int(conditions.get("unassigned", 0)),
    }])
    audit = pd.concat([audit, mouse_row], ignore_index=True)
    atomic_tsv(maps, BASE / "feature_maps.tsv.gz")
    atomic_tsv(audit, BASE / "library_audit.tsv")
    print(f"Staged {audit['cells'].sum():,} cells in {len(audit)} libraries")
    return audit
