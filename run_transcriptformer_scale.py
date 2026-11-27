"""Run resumable TF-Exemplar inference on Apple MPS with logs and QC."""

import argparse
import fcntl
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from importlib import metadata
from itertools import zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import matplotlib
import numpy as np
import pandas as pd
import torch

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, StrMethodFormatter

SPECIES = {
    "Mus musculus": "mouse",
    "Macaca mulatta": "rhesus",
    "Homo sapiens": "human",
}
SPECIES_COLORS = {
    "Mus musculus": "#15756B",
    "Macaca mulatta": "#BA641E",
    "Homo sapiens": "#6451A2",
}
SPECIES_MARKERS = dict(zip(SPECIES, ("o", "^", "s")))
SHARD_SIZE = 1_000
DIMENSIONS = 2_048
QC_KEY = "tf_exemplar_qc"
LLH_OVERRIDE = "model.inference_config.output_keys=${oc.decode:'[embeddings, llh]'}"


def timestamp():
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")


def signature(path):
    stat = path.stat()
    return {"path": str(path.resolve()), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def replace_text(path, text):
    pending = path.with_suffix(path.suffix + ".tmp")
    pending.write_text(text, encoding="utf-8")
    pending.replace(path)


def write_json(path, payload):
    replace_text(path, json.dumps(payload, indent=2, allow_nan=False) + "\n")


def archive_qc(run_dir, run_id):
    names = [
        "qc_progress.png", "qc_shards.tsv", "qc_studies.tsv", "qc_conditions.tsv",
        "umap_preview.png", "umap_preview.tsv", "latest_run.json",
    ]
    reports = [run_dir / name for name in names if (run_dir / name).is_file()]
    if not reports:
        return None
    destination = run_dir / "archive" / run_id
    destination.mkdir(parents=True)
    config = run_dir / "run_config.json"
    if config.is_file():
        shutil.copy2(config, destination / config.name)
    for path in reports:
        path.replace(destination / path.name)
    print(f"Archived {len(reports)} reports to {destination}", flush=True)
    return str(destination.relative_to(run_dir))


def cli_logged(command, log_path):
    """Keep stdout and stderr on disk even when inference exits unsuccessfully."""
    env = {**os.environ, "PYTHONUNBUFFERED": "1"}
    env.setdefault("TQDM_MININTERVAL", "5")
    vocab_genes = None
    with log_path.open("x", encoding="utf-8", buffering=1) as log:
        log.write(f"Started {timestamp()}\nCommand {json.dumps(command)}\n")
        print(f"Log {log_path}", flush=True)
        with subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding="utf-8", errors="replace", env=env,
        ) as process:
            try:
                for line in process.stdout:
                    log.write(line)
                    print(line, end="", flush=True)
                    match = re.search(r"Filtered [\d,]+ genes to ([\d,]+) genes in vocab", line)
                    if match:
                        vocab_genes = int(match[1].replace(",", ""))
                status = process.wait()
            except BaseException:
                if process.poll() is None:
                    process.terminate()
                log.write(f"\nInterrupted {timestamp()}\n")
                raise
        log.write(f"\nFinished {timestamp()} · exit code {status}\n")
    if status:
        raise RuntimeError(f"TranscriptFormer exited with code {status}. See {log_path}")
    return vocab_genes


def group_counts(master, rows, returned, field):
    before = master.obs[field].iloc[rows].astype("string").fillna("Unknown").value_counts()
    after = master.obs.loc[returned, field].astype("string").fillna("Unknown").value_counts()
    return {
        str(label): {"input_cells": int(count), "embedded_cells": int(after.get(label, 0))}
        for label, count in before.items()
    }


def vector_metrics(vectors):
    norms = np.linalg.norm(np.asarray(vectors, dtype=np.float64), axis=1)
    metrics = {"embedding_dimensions": int(vectors.shape[1]), "zero_norm_cells": int((norms == 0).sum())}
    if len(norms):
        for percentile, value in zip((5, 50, 95), np.percentile(norms, (5, 50, 95))):
            metrics[f"embedding_norm_p{percentile:02d}"] = float(value)
    return metrics


def likelihood_metrics(values, n_cells, requested):
    if values is None:
        return {"llh_status": "missing" if requested else "not_requested"}
    scores = np.asarray(values)
    if scores.dtype.kind not in "fiu" or scores.shape not in ((n_cells,), (n_cells, 1)):
        return {"llh_status": "native_output_only", "llh_shape": str(scores.shape)}

    finite = scores[np.isfinite(scores)]
    metrics = {
        "llh_status": "ok" if finite.size == scores.size else "nonfinite",
        "llh_shape": str(scores.shape),
        "llh_finite_cells": int(finite.size),
        "llh_nonfinite_cells": int(scores.size - finite.size),
    }
    if finite.size:
        for percentile, value in zip((5, 50, 95), np.percentile(finite, (5, 50, 95))):
            metrics[f"llh_p{percentile:02d}"] = float(value)
    return metrics


def save_figure(fig, path):
    pending = path.with_name(f".{path.name}")
    try:
        fig.savefig(pending, dpi=160, bbox_inches="tight")
        pending.replace(path)
    finally:
        plt.close(fig)


def shard_plan(master):
    for species, name in SPECIES.items():
        positions = np.flatnonzero(master.obs["species"].eq(species).to_numpy())
        columns = np.flatnonzero(master.var["species"].eq(species).to_numpy())
        if len(positions) == 0 or len(columns) == 0:
            raise ValueError(f"Missing cells or features for {species}")
        for start in range(0, len(positions), SHARD_SIZE):
            rows = positions[start:start + SHARD_SIZE]
            yield f"{name}_{start:07d}_{start + len(rows):07d}", species, rows, columns


def interleave_shards(master, jobs):
    """Rotate through species and studies while retaining the original shard IDs and cells."""
    rng = np.random.default_rng(42)
    studies = master.obs["gse"].astype("string").fillna("Unknown")
    by_species = {species: {} for species in SPECIES}
    for job in jobs:
        _, species, rows, _ = job
        study = studies.iloc[rows].value_counts().idxmax()
        by_species[species].setdefault(study, []).append(job)

    species_queues = []
    for groups in by_species.values():
        study_queues = [groups[study] for study in sorted(groups)]
        for queue in study_queues:
            rng.shuffle(queue)
        species_queues.append([
            job for turn in zip_longest(*study_queues) for job in turn if job is not None
        ])
    return [job for turn in zip_longest(*species_queues) for job in turn if job is not None]


def infer_shard(master, job, run_dir, cli, checkpoint, rhesus_genes, batch_size, score_llh):
    stem, species, rows, columns = job
    ids = master.obs_names[rows].astype(object)
    var = master.var.iloc[columns][["ensembl_id"]].astype(object)
    var.index = var.index.astype(object)

    existing_input = run_dir / f"{stem}_counts.h5ad"
    raw_path = run_dir / f"{stem}_raw.h5ad"
    raw_run = raw_path.with_suffix(".json")
    output_path = run_dir / f"{stem}_embeddings.h5ad"
    timing = {"seconds": 0.0, "batch_size": 0}
    with TemporaryDirectory(dir=run_dir) as scratch:
        scratch = Path(scratch)
        if not raw_path.is_file():
            if existing_input.is_file():
                candidate = ad.read_h5ad(existing_input, backed="r")
                try:
                    if (
                        not candidate.obs_names.equals(ids)
                        or not candidate.var_names.equals(var.index)
                        or "master_cell_id" not in candidate.obs
                        or not pd.Index(candidate.obs["master_cell_id"]).equals(ids)
                        or not candidate.obs["assay"].eq("unknown").all()
                    ):
                        raise ValueError(f"{existing_input.name} differs from the planned shard.")
                finally:
                    candidate.file.close()
                model_input = existing_input
            else:
                model_input = scratch / "counts.h5ad"
                obs = pd.DataFrame(
                    {"master_cell_id": ids.to_numpy(), "assay": "unknown"}, index=ids
                )
                shard = ad.AnnData(
                    X=master.X[rows, :][:, columns].tocsr(), obs=obs, var=var
                )
                shard.write_h5ad(model_input, convert_strings_to_categoricals=False)
                del shard

            command = [
                str(cli), "inference",
                "--checkpoint-path", str(checkpoint),
                "--data-file", str(model_input),
                "--output-path", str(scratch),
                "--output-filename", raw_path.name,
                "--use-raw", "False",
                "--device", "mps",
                "--precision", "32",
                "--batch-size", str(batch_size),
                "--disable-compile-block-mask",
            ]
            if species == "Macaca mulatta":
                command.extend(["--pretrained-embedding", str(rhesus_genes)])
            if score_llh:
                command.extend(["--config-override", LLH_OVERRIDE])

            print(f"Running {stem} · {len(ids):,} cells", flush=True)
            log_dir = run_dir / "logs"
            log_dir.mkdir(exist_ok=True)
            log_path = log_dir / f"{stem}_{timestamp()}.log"
            started = time.perf_counter()
            vocab_genes = cli_logged(command, log_path)
            timing = {
                "seconds": time.perf_counter() - started,
                "batch_size": batch_size,
                "log_file": str(log_path.relative_to(run_dir)),
                "llh_requested": score_llh,
            }
            if vocab_genes is not None:
                timing["vocab_genes"] = vocab_genes
            write_json(raw_run, timing)
            (scratch / raw_path.name).replace(raw_path)
        elif raw_run.is_file():
            timing = json.loads(raw_run.read_text(encoding="utf-8"))

        # Keep the CLI output available if validation or publication fails.
        output = ad.read_h5ad(raw_path)
        returned = pd.Index(
            output.obs["master_cell_id"].to_numpy(dtype=object), name=ids.name
        )
        if returned.hasnans or not returned.is_unique or not returned.isin(ids).all():
            raise ValueError(f"{stem}: invalid master cell IDs in {raw_path.name}")

        vectors = output.obsm["embeddings"]
        if vectors.shape != (len(returned), DIMENSIONS) or not np.isfinite(vectors).all():
            raise ValueError(f"{stem}: invalid embeddings in {raw_path.name}")

        scores = likelihood_metrics(output.uns.get("llh"), len(returned), timing.get("llh_requested", False))
        if scores["llh_status"] in {"missing", "nonfinite"}:
            print(f"{stem} · count score status {scores['llh_status']}", file=sys.stderr, flush=True)
        missing = ids.difference(returned, sort=False)
        if len(missing):
            filtered_path = run_dir / f"{stem}_filtered.tsv"
            pd.Series(missing, name="master_cell_id").to_csv(
                scratch / filtered_path.name, sep="\t", index=False
            )
            (scratch / filtered_path.name).replace(filtered_path)

        output.obs_names = returned
        output.uns[QC_KEY] = {
            "shard": stem,
            "species": species,
            "input_cells": len(ids),
            "embedded_cells": len(returned),
            "input_genes": len(columns),
            **timing,
            **vector_metrics(vectors),
            **scores,
            "by_study": group_counts(master, rows, returned, "gse"),
            "by_condition": group_counts(master, rows, returned, "condition"),
        }
        pending = scratch / output_path.name
        output.write_h5ad(pending, convert_strings_to_categoricals=False)
        pending.replace(output_path)

    raw_path.unlink()
    raw_run.unlink(missing_ok=True)
    return output.uns[QC_KEY]


def read_qc(path, master, rows, columns):
    with h5py.File(path, "r") as handle:
        record = ad.io.read_elem(handle[f"uns/{QC_KEY}"])
        if "by_condition" not in record:
            returned = pd.Index(ad.io.read_elem(handle["obs/master_cell_id"]))
            ids = master.obs_names[rows]
            vectors = handle["obsm/embeddings"][:]
            if (
                len(returned) != record["embedded_cells"] or returned.hasnans
                or not returned.is_unique or not returned.isin(ids).all()
                or vectors.shape != (len(returned), DIMENSIONS) or not np.isfinite(vectors).all()
            ):
                raise ValueError(f"Invalid checkpoint {path}")
            llh = ad.io.read_elem(handle["uns/llh"]) if "uns/llh" in handle else None
            record.update(vector_metrics(vectors))
            record.update(likelihood_metrics(llh, len(returned), requested=False))
            record["input_genes"] = len(columns)
            record["checkpoint_origin"] = "legacy"
            record["by_condition"] = group_counts(master, rows, returned, "condition")
        return record


def coverage_table(master, records, field, record_key):
    grouped = {}
    for record in records.values():
        for label, counts in record[record_key].items():
            processed, embedded = grouped.get(label, (0, 0))
            grouped[label] = (
                processed + counts["input_cells"], embedded + counts["embedded_cells"]
            )
    totals = master.obs[field].astype("string").fillna("Unknown").value_counts().sort_index()
    table = pd.DataFrame.from_dict(
        grouped, orient="index", columns=["input_cells", "embedded_cells"]
    ).astype(np.int64).reindex(totals.index, fill_value=0)
    table["filtered_cells"] = table["input_cells"] - table["embedded_cells"]
    table["remaining"] = totals - table["input_cells"]
    return table.rename_axis(field)


def progress_chart(master, records, run_dir):
    columns = [
        "shard", "species", "input_cells", "embedded_cells", "seconds", "batch_size",
        "input_genes", "vocab_genes", "embedding_dimensions", "zero_norm_cells",
        "embedding_norm_p05", "embedding_norm_p50", "embedding_norm_p95",
        "llh_requested", "llh_status", "llh_shape", "llh_finite_cells", "llh_nonfinite_cells",
        "llh_p05", "llh_p50", "llh_p95", "log_file", "checkpoint_origin",
    ]
    metrics = pd.DataFrame.from_records(list(records.values()), columns=columns)
    metrics["filtered_cells"] = metrics["input_cells"] - metrics["embedded_cells"]
    metrics["retained_pct"] = 100 * metrics["embedded_cells"] / metrics["input_cells"]
    metrics["input_cells_per_sec"] = metrics["input_cells"] / metrics["seconds"].where(metrics["seconds"] > 0)
    replace_text(run_dir / "qc_shards.tsv", metrics.to_csv(sep="\t", index=False))

    species_totals = master.obs["species"].value_counts().reindex(SPECIES, fill_value=0)
    species_done = metrics.groupby("species")[["embedded_cells", "filtered_cells"]].sum()
    species_qc = species_done.reindex(species_totals.index, fill_value=0).astype(np.int64)
    species_qc["remaining"] = species_totals - species_qc.sum(axis=1)

    study_qc = coverage_table(master, records, "gse", "by_study")
    study_embeddings = pd.DataFrame(0, index=study_qc.index, columns=list(SPECIES), dtype=np.int64)
    for record in records.values():
        for study, counts in record["by_study"].items():
            study_embeddings.at[study, record["species"]] += int(counts["embedded_cells"])
    condition_qc = coverage_table(master, records, "condition", "by_condition")
    replace_text(run_dir / "qc_studies.tsv", study_qc.to_csv(sep="\t"))
    replace_text(run_dir / "qc_conditions.tsv", condition_qc.to_csv(sep="\t"))

    done = int(metrics["input_cells"].sum())
    embedded = int(metrics["embedded_cells"].sum())
    timed = metrics.loc[metrics["seconds"].gt(0)]
    rate = timed["input_cells"].sum() / timed["seconds"].sum() if len(timed) else 0
    eta = f" · {((master.n_obs - done) / rate / 86_400):.1f} days at observed rate" if rate else ""
    status = (
        f"{done:,}/{master.n_obs:,} processed · {embedded:,} embedded · "
        f"{done - embedded:,} filtered{eta}"
    )

    fig, axes = plt.subplots(3, 2, figsize=(14, 11), layout="constrained")
    fig.suptitle(f"TF-Exemplar inference QC\n{status}", fontweight="bold", color="#26343B")
    categories = ["embedded_cells", "filtered_cells", "remaining"]
    species_colors = [SPECIES_COLORS[species] for species in species_qc.index]
    filtered, remaining = "#AC595B", "#E5E9E7"
    status_segments = [("filtered_cells", "Filtered", filtered), ("remaining", "Remaining", remaining)]
    species_segments = [(species, name.title(), SPECIES_COLORS[species]) for species, name in SPECIES.items()]
    for ax, frame, title, embedded_segments in [
        (axes[0, 0], species_qc, "Coverage by species", [("embedded_cells", "Embedded", species_colors)]),
        (axes[0, 1], study_qc.join(study_embeddings), "Coverage by GEO study", species_segments),
    ]:
        total = frame[categories].sum(axis=1).replace(0, np.nan)
        left = np.zeros(len(frame))
        for column, label, color in embedded_segments + status_segments:
            width = frame[column].div(total).fillna(0).mul(100).to_numpy()
            ax.barh(
                frame.index.astype(str), width, left=left, height=.66,
                color=color, label=label,
            )
            left += width
        ax.set(title=title, xlabel="% of cohort stratum", xlim=(0, 100))
        ax.invert_yaxis()
    axes[0, 0].legend(
        handles=[Patch(facecolor=color, label=label) for _, label, color in status_segments],
        loc="lower center", bbox_to_anchor=(.5, -.36), ncol=2, frameon=False,
    )
    axes[0, 1].legend(
        handles=[Patch(facecolor=color, label=label) for _, label, color in species_segments],
        loc="lower center", bbox_to_anchor=(.5, -.36), ncol=3, frameon=False,
    )

    count_ax = axes[1, 0]
    counts = species_qc["embedded_cells"]
    bars = count_ax.barh(counts.index, counts, height=.52, color=species_colors)
    count_ax.bar_label(
        bars, labels=[f"{count:,}" for count in counts], padding=6,
        color="#26343B", fontweight="semibold",
    )
    count_ax.set(title="Embedded cells by species", xlabel="Cells embedded", xlim=(0, max(1, counts.max()) * 1.25))
    count_ax.invert_yaxis()
    count_ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    count_ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    count_ax.set_axisbelow(True)
    count_ax.grid(axis="x", color="#E5E9E7")

    recent = metrics.tail(100)
    shard_number = recent.index.to_numpy() + 1
    shard_species = recent["species"].to_numpy()

    def plot_shard_dots(ax, values):
        finite = np.isfinite(values)
        ax.plot(shard_number, values, color="#A5AFB2", linewidth=.9, zorder=2)
        for species, color in SPECIES_COLORS.items():
            keep = finite & (shard_species == species)
            ax.scatter(shard_number[keep], values[keep], color=color, marker=SPECIES_MARKERS[species], s=19, zorder=3)

    plot_shard_dots(axes[1, 1], recent["input_cells_per_sec"].to_numpy(dtype=float))
    axes[1, 1].set(title="Inference throughput", xlabel="Completed shard", ylabel="Input cells / second")
    species_keys = [
        Line2D([], [], marker=SPECIES_MARKERS[species], linestyle="none", color=SPECIES_COLORS[species], label=name.title())
        for species, name in SPECIES.items()
    ]
    axes[1, 1].legend(handles=species_keys, loc="lower center", bbox_to_anchor=(.5, -.39), ncol=3, frameon=False)
    for ax, key, title in [
        (axes[2, 0], "embedding_norm", "Embedding L2 norm"),
        (axes[2, 1], "llh", "Model count score (llh)"),
    ]:
        low, median, high = [
            pd.to_numeric(recent[f"{key}_p{p}"], errors="coerce").to_numpy(dtype=float)
            for p in ("05", "50", "95")
        ]
        ax.set(title=title, xlabel="Completed shard", ylabel="Median and 5–95% range")
        if np.isfinite(median).any():
            ax.fill_between(shard_number, low, high, color="#C2CDD0", alpha=.42)
            plot_shard_dots(ax, median)
        else:
            ax.text(0.5, 0.5, "Metrics pending", transform=ax.transAxes, ha="center", color="#526372")
    for ax in (axes[1, 1], *axes[2]):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E5E9E7")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)

    save_figure(fig, run_dir / "qc_progress.png")
    print(status, flush=True)


def run(args):
    deadline = time.monotonic() + 3600 * args.max_hours if args.max_hours is not None else None
    project = args.project.expanduser().resolve()
    results = project / "transcriptformer_results"
    source = results / "baseline/transcriptformer_inputs/development_harmonized.h5ad"
    weights = project / "transcriptformer/checkpoints"
    checkpoint = weights / "tf_exemplar"
    rhesus_genes = weights / "all_embeddings/macaca_mulatta_gene.h5"
    run_dir = results / "transcriptformer/tf_exemplar_scale_112426"
    cli = Path(sys.executable).with_name("transcriptformer")
    if not args.qc_only and not torch.backends.mps.is_available():
        raise RuntimeError("Run inference on the Mac in the TranscriptFormer environment with MPS.")
    if not args.qc_only and not cli.is_file():
        raise FileNotFoundError(cli)
    if args.log_likelihood and not args.qc_only:
        from omegaconf import OmegaConf

        probe = OmegaConf.create({"model": {"inference_config": {"output_keys": ["embeddings"]}}})
        key, value = LLH_OVERRIDE.split("=", 1)
        OmegaConf.update(probe, key, value)
        if list(probe.model.inference_config.output_keys) != ["embeddings", "llh"]:
            raise ValueError("The installed OmegaConf could not resolve the model count-score setting.")

    run_dir.mkdir(parents=True, exist_ok=True)
    config_path = run_dir / "run_config.json"
    config = {
        "master": signature(source),
        "checkpoint": signature(checkpoint / "model_weights.pt"),
        "checkpoint_config": signature(checkpoint / "config.json"),
        "rhesus_genes": signature(rhesus_genes),
        "shard_size": SHARD_SIZE,
        "species_order": list(SPECIES),
        "device": "mps",
        "precision": "32",
        "assay": "unknown",
    }

    with (run_dir / ".run.lock").open("a") as lock, pd.option_context("future.infer_string", False):
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f"Another run is active in {run_dir}") from exc
        if config_path.is_file():
            if json.loads(config_path.read_text(encoding="utf-8")) != config:
                raise ValueError("Run inputs changed. Review run_config.json before resuming.")
        else:
            replace_text(config_path, json.dumps(config, indent=2) + "\n")

        run_id = timestamp()
        archive = archive_qc(run_dir, run_id) if args.archive_qc else None
        run_history = run_dir / "runs"
        run_history.mkdir(exist_ok=True)
        versions = {}
        for package in ("transcriptformer", "torch", "anndata", "h5py", "numpy", "pandas", "matplotlib", "omegaconf"):
            try:
                versions[package] = metadata.version(package)
            except metadata.PackageNotFoundError:
                versions[package] = None
        state = {
            "run_id": run_id,
            "status": "running",
            "started_utc": datetime.now(timezone.utc).isoformat(),
            "command": [sys.executable, *sys.argv],
            "python": sys.version,
            "platform": platform.platform(),
            "package_versions": versions,
            "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "inputs": config,
            "batch_size": args.batch_size,
            "max_new_shards": args.max_shards,
            "max_hours": args.max_hours,
            "shard_order": "species_and_study_interleaved" if args.interleave else "master_order",
            "llh_requested": args.log_likelihood,
            "archive": archive,
            "qc_only": args.qc_only,
        }
        latest_run = run_dir / "latest_run.json"
        run_record = run_history / f"{run_id}.json"
        write_json(run_record, state)
        write_json(latest_run, state)
        master = None
        records = {}
        new_shards = 0
        try:
            master = ad.read_h5ad(source, backed="r")
            if not master.obs_names.is_unique or not master.obs["species"].isin(SPECIES).all():
                raise ValueError("Master cell IDs or species labels need review.")
            jobs = list(shard_plan(master))
            state["total_shards"] = len(jobs)
            state["input_cells"] = int(master.n_obs)
            for stem, species, rows, columns in jobs:
                path = run_dir / f"{stem}_embeddings.h5ad"
                if path.is_file():
                    record = read_qc(path, master, rows, columns)
                    if record["shard"] != stem or record["species"] != species or record["input_cells"] != len(rows):
                        raise ValueError(f"QC record disagrees with the planned shard: {path}")
                    records[stem] = record

            progress_chart(master, records, run_dir)
            if args.qc_only:
                return

            pending = [job for job in jobs if job[0] not in records]
            if args.interleave:
                pending = interleave_shards(master, pending)
            for job in pending:
                stem = job[0]
                if deadline is not None and time.monotonic() >= deadline:
                    state["pause_reason"] = "time_limit"
                    print("Time limit reached. Completed shards are saved.", flush=True)
                    break
                state["active_shard"] = stem
                write_json(latest_run, state)
                records[stem] = infer_shard(
                    master, job, run_dir, cli, checkpoint, rhesus_genes,
                    args.batch_size, args.log_likelihood,
                )
                new_shards += 1
                state["last_completed_shard"] = state.pop("active_shard")
                progress_chart(master, records, run_dir)

                if args.max_shards is not None and new_shards >= args.max_shards:
                    break
            state["status"] = "complete" if len(records) == len(jobs) else "paused"
        except KeyboardInterrupt:
            state["status"] = "interrupted"
            raise
        except Exception as exc:
            state["status"] = "failed"
            state["error"] = f"{type(exc).__name__}: {exc}"
            raise
        finally:
            if master is not None:
                master.file.close()
            if state["status"] == "running" and args.qc_only:
                state["status"] = "qc_complete"
            state["finished_utc"] = datetime.now(timezone.utc).isoformat()
            state["completed_shards"] = len(records)
            state["new_shards"] = new_shards
            state["processed_cells"] = sum(int(row["input_cells"]) for row in records.values())
            state["embedded_cells"] = sum(int(row["embedded_cells"]) for row in records.values())
            state["filtered_cells"] = state["processed_cells"] - state["embedded_cells"]
            write_json(run_record, state)
            write_json(latest_run, state)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path.cwd())
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument("--max-shards", type=int, help="Limit the number of new shards in this invocation.")
    parser.add_argument("--max-hours", type=float, help="Stop at a shard boundary after this many elapsed hours.")
    parser.add_argument("--interleave", action="store_true", help="Rotate through species and GEO studies among pending shards.")
    parser.add_argument("--qc-only", action="store_true", help="Refresh charts from saved embeddings.")
    parser.add_argument("--archive-qc", action="store_true", help="Archive existing QC reports before refreshing them.")
    parser.add_argument("--log-likelihood", action="store_true", help="Request the model's native count score for new shards.")
    options = parser.parse_args()
    if options.batch_size < 1 or (
        options.max_shards is not None and options.max_shards < 1
    ):
        parser.error("Batch size and shard limit must be positive.")
    if options.max_hours is not None and (not math.isfinite(options.max_hours) or options.max_hours <= 0):
        parser.error("The time limit must be a positive, finite number of hours.")
    run(options)
