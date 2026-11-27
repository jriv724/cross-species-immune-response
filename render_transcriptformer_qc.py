"""Render the approved QC card from completed embedding shards in a live run."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import anndata as ad
import h5py
import matplotlib
import numpy as np
import pandas as pd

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

def signature(path):
    stat = path.stat()
    return {"path": str(path.resolve()), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}

def replace_text(path, text):
    pending = path.with_suffix(path.suffix + ".tmp")
    pending.write_text(text, encoding="utf-8")
    pending.replace(path)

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


def read_master_metadata(source):
    """Read only the metadata needed to calculate coverage and restore legacy QC."""
    with h5py.File(source, "r") as handle:
        obs = handle["obs"]
        index = pd.Index(ad.io.read_elem(obs[obs.attrs["_index"]]))
        metadata = pd.DataFrame(
            {name: ad.io.read_elem(obs[name]) for name in ("species", "gse", "condition")},
            index=index,
        )
        var = pd.DataFrame({"species": ad.io.read_elem(handle["var/species"])})
    if not index.is_unique or not metadata["species"].isin(SPECIES).all():
        raise ValueError("Master cell IDs or species labels need review.")
    return SimpleNamespace(obs=metadata, obs_names=index, var=var, n_obs=len(index))


def render_snapshot(project, output_dir=None):
    results = project.expanduser().resolve() / "transcriptformer_results"
    source = results / "baseline/transcriptformer_inputs/development_harmonized.h5ad"
    live = (results / "transcriptformer/tf_exemplar_scale_112426").resolve()
    output = (output_dir or live.with_name("qc_snapshot")).expanduser().resolve()
    if output.is_relative_to(live):
        raise ValueError("Choose a snapshot output directory outside the live inference directory.")

    config = json.loads((live / "run_config.json").read_text(encoding="utf-8"))
    if (config["master"] != signature(source) or config["shard_size"] != SHARD_SIZE
            or config["species_order"] != list(SPECIES)):
        raise ValueError("The master or shard plan differs from the saved run configuration.")

    # Completed shards appear atomically. Capture their names before reading any data.
    suffix = "_embeddings.h5ad"
    saved = {path.name.removesuffix(suffix): path for path in live.glob(f"*{suffix}")}
    prior_table = live / "qc_shards.tsv"
    prior_order = (
        pd.read_csv(prior_table, sep="\t", usecols=["shard"], dtype=str)["shard"].tolist()
        if prior_table.is_file() else []
    )
    order = [stem for stem in prior_order if stem in saved]
    order.extend(sorted(saved.keys() - set(order), key=lambda stem: (saved[stem].stat().st_mtime_ns, stem)))

    with pd.option_context("future.infer_string", False):
        master = read_master_metadata(source)
        jobs = {stem: (species, rows, columns) for stem, species, rows, columns in shard_plan(master)}
        records = {}
        for stem in order:
            if stem not in jobs:
                raise ValueError(f"Unrecognized completed shard: {saved[stem]}")
            species, rows, columns = jobs[stem]
            record = read_qc(saved[stem], master, rows, columns)
            if record["shard"] != stem or record["species"] != species or record["input_cells"] != len(rows):
                raise ValueError(f"QC record disagrees with the planned shard: {saved[stem]}")
            records[stem] = record

    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        progress_chart(master, records, stage)
        (stage / "qc_progress.png").replace(output / "qc_progress.png")
    print(f"QC snapshot saved to {output / 'qc_progress.png'}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, help="Write the QC card here.")
    options = parser.parse_args()
    render_snapshot(options.project, options.output_dir)
