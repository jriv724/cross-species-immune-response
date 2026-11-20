"""Exercise streamed assembly and checkpoint selection on tiny on-disk inputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from cohort import assembly, config, metadata, scanpy_baseline as baseline


class WorkflowTest(unittest.TestCase):
    def test_master_rerun_and_blinding(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            libraries = root / "libraries"
            libraries.mkdir()
            mouse = root / config.MOUSE.name
            standard = libraries / "GSE132642_GSM1.h5ad"
            for path, study, cell, genes in (
                (standard, "GSE132642", "standard", ["ENSMUSG1"]),
                (mouse, config.MOUSE_STUDY, "mouse", ["ENSMUSG1", "ENSMUSG2"]),
            ):
                obs = pd.DataFrame({
                    "gse": [study], "species": [config.MOUSE_SPECIES], "condition": ["control"],
                }, index=[cell])
                if study != config.MOUSE_STUDY:
                    obs["cell_type_author"] = "label"
                var = pd.DataFrame({"gene_id_original": genes}, index=genes)
                ad.AnnData(sparse.csr_matrix(np.ones((1, len(genes)), dtype=np.int32)),
                           obs=obs, var=var).write_h5ad(path)
            labels = root / "labels.tsv"
            labels.write_text("cell_id\tcell_type_author\nmouse\tlabel\n")
            staged = pd.DataFrame([
                (standard.stem, "GSE132642", config.MOUSE_SPECIES, 1, str(standard)),
                (mouse.stem, config.MOUSE_STUDY, config.MOUSE_SPECIES, 1, str(mouse)),
            ], columns=["library_id", "gse", "species", "cells", "h5ad_file"])
            maps = pd.DataFrame(columns=["h5ad_file"])
            from unittest.mock import patch

            master = root / "master.h5ad"
            with (patch.object(assembly, "MOUSE", mouse),
                  patch.object(assembly, "load_staging",
                               return_value=(staged, maps, metadata.read_obs(mouse))),
                  patch.object(assembly.plan_features, "__defaults__", (root,)),
                  patch.object(assembly.assemble_master, "__defaults__", (1024, root)),
                  patch.object(metadata.verify_blinded, "__defaults__", (mouse, labels))):
                assembly.run(master)
                stat = master.stat()
                assembly.run(master)
                self.assertEqual(stat.st_mtime_ns, master.stat().st_mtime_ns)
                with h5py.File(master, "r") as handle:
                    self.assertEqual(tuple(handle["X"].attrs["shape"]), (2, 2))
                    self.assertEqual(handle["X/indptr"][:].tolist(), [0, 1, 3])
                with self.assertRaises(FileExistsError):
                    var, remaps, mask, _ = assembly.plan_features(staged, maps)
                    assembly.assemble_master(staged, var, remaps, mask, master)

    def test_checkpoint_selection(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "source.h5ad"
            source.write_text("source version one")
            legacy = root / "legacy.h5ad"
            signature = baseline.source_signature(source)
            with h5py.File(legacy, "w") as handle:
                ad.io.write_elem(handle, "uns", {
                    "scanpy_master": {"stage": "pca", "source_signature": signature},
                })
                handle.create_group("X").attrs["shape"] = (2, 2)
                handle.create_dataset("obsm/X_pca", shape=(2, baseline.N_PCS))
                handle.create_dataset("obs/scanpy_eligible", shape=(2,))
            self.assertEqual(baseline.select_checkpoint(source, legacy), (legacy, "pca"))
            source.write_text("different source version")
            target, status = baseline.select_checkpoint(source, legacy)
            self.assertIsNone(status)
            self.assertNotEqual(target, legacy)
            self.assertEqual(baseline.select_checkpoint(source, legacy), (target, None))
            source.write_text("third source")
            self.assertNotEqual(baseline.select_checkpoint(source, legacy)[0], target)


if __name__ == "__main__":
    unittest.main()
