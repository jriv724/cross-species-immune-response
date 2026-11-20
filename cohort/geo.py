"""Read a sample manifest from the local GEO family SOFT files."""
import pandas as pd

from .config import DATA, STUDIES


def parse_characteristics(value):
    parsed = {}
    if pd.isna(value):
        return parsed

    for entry in str(value).split(" | "):
        name, separator, content = entry.partition(":")
        if separator:
            parsed[name.strip().lower()] = content.strip()

    return parsed


def load_geo_manifest(data_dir=DATA):
    # Inspect sample metadata from the downloaded GEO SOFT files.
    # No expression matrices are loaded.

    sample_records = []

    for study_dir in (data_dir / gse for gse in sorted(STUDIES)):
        soft_files = sorted(study_dir.glob("*family.soft"))
        if not soft_files:
            raise FileNotFoundError(f"No family SOFT file in {study_dir}")

        current = None

        with soft_files[0].open("rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                line = line.rstrip("\n")

                if line.startswith("^"):
                    if current is not None:
                        sample_records.append(current)
                        current = None

                    if line.startswith("^SAMPLE = "):
                        current = {
                            "gse": study_dir.name,
                            "sample_id": line.split(" = ", 1)[1],
                        }

                elif current is not None and line.startswith("!Sample_"):
                    key, separator, value = line.partition(" = ")
                    if separator:
                        field = key.removeprefix("!Sample_")
                        current.setdefault(field, []).append(value)

            if current is not None:
                sample_records.append(current)

    sample_metadata = pd.DataFrame([
        {
            key: " | ".join(value) if isinstance(value, list) else value
            for key, value in record.items()
        }
        for record in sample_records
    ])

    if sample_metadata.empty:
        raise ValueError("No GEO sample metadata found.")

    # Build the sample manifest from local GEO metadata.

    characteristics = sample_metadata["characteristics_ch1"].map(
        parse_characteristics
    )

    def get_characteristic(record, *names):
        for name in names:
            value = record.get(name)
            if value:
                return value
        return pd.NA


    # Read sequencer names from the PLATFORM sections of the same SOFT files.
    platform_names = {}

    for study_dir in (data_dir / gse for gse in sorted(STUDIES)):
        soft_path = study_dir / f"{study_dir.name}_family.soft"
        current_platform = None

        with soft_path.open("rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith("^"):
                    current_platform = (
                        line.partition(" = ")[2].strip()
                        if line.startswith("^PLATFORM = ")
                        else None
                    )
                elif current_platform and line.startswith("!Platform_title = "):
                    platform_names[current_platform] = (
                        line.partition(" = ")[2].strip()
                    )


    sample_manifest = sample_metadata[
        ["gse", "sample_id", "title", "platform_id"]
    ].copy()

    sample_manifest["species"] = sample_metadata["organism_ch1"]

    sample_manifest["sequencing_platform"] = (
        sample_manifest["platform_id"].map(platform_names)
    )

    sample_manifest["tissue"] = characteristics.map(
        lambda record: get_characteristic(record, "tissue")
    )
    sample_manifest["source_original"] = sample_metadata["source_name_ch1"]

    sample_manifest["batch"] = characteristics.map(
        lambda record: get_characteristic(record, "batch id", "batch")
    )
    sample_manifest["donor_id"] = characteristics.map(
        lambda record: get_characteristic(record, "subject id", "animal id")
    )
    sample_manifest["condition_original"] = characteristics.map(
        lambda record: get_characteristic(record, "treatment")
    )
    sample_manifest["time_original"] = characteristics.map(
        lambda record: get_characteristic(record, "time", "treatment time")
    )
    sample_manifest["cell_type_original"] = characteristics.map(
        lambda record: get_characteristic(record, "cell type")
    )
    sample_manifest["library_type"] = characteristics.map(
        lambda record: get_characteristic(record, "library type")
    )
    sample_manifest["cells_reported"] = pd.to_numeric(
        characteristics.map(
            lambda record: get_characteristic(
                record, "cells detected_by_cellranger_multi"
            )
        ),
        errors="coerce",
    ).astype("Int64")

    # Keep assay chemistry unresolved until supported by the protocols.
    sample_manifest["assay"] = pd.NA
    sample_manifest["characteristics_original"] = (
        sample_metadata["characteristics_ch1"]
    )

    print("Sequencing platforms")
    print(
        sample_manifest[
            ["platform_id", "sequencing_platform"]
        ].drop_duplicates().to_string(index=False)
    )

    print("\nGSE329692 — expression libraries only")
    print(
        sample_manifest.loc[
            sample_manifest["gse"].eq("GSE329692")
            & sample_manifest["library_type"].eq("mRNA"),
            ["sample_id", "species", "batch", "cells_reported"],
        ].to_string(index=False)
    )

    print("\nMetadata preview")

    return sample_manifest
