"""Write a project card and tables derived from the same master metadata."""
from .config import ASSIGNED, MASTER, MOUSE_STUDY, QC_DIR, STUDIES
from .metadata import atomic_tsv, inspect_master

PROVENANCE = {
    "GSE132642": ("Circulating immune cells", "Untreated, saline, LPS"),
    "GSE218199": ("Blood PBMCs", "Mock, LPS, HSV-1, Sendai virus"),
    "GSE242117": ("Spleen / peritoneal cavity", "PBS, IFN-alpha (1–3 h)"),
    "GSE292114": ("Blood PBMCs", "Control, IL-15/IL-15R-alpha (0–24 h)"),
    "GSE306664": ("PBMCs / enriched subsets", "Fresh or unstimulated, type I/II/III IFNs"),
    "GSE327907": ("Blood PBMCs", "Baseline, LPS, IFN-alpha and other stimuli"),
    "GSE329692": ("Blood PBMCs", "Untreated, cytokines, T-cell activation"),
    MOUSE_STUDY: ("Mouse lymph nodes", "PBS and cytokine perturbations"),
}


def write_card(path, shape, qc, studies, inventory):
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle

    figure = Figure(figsize=(960 / 72, 560 / 72))
    axes = figure.add_axes((0, 0, 1, 1), xlim=(0, 960), ylim=(0, 560))
    axes.set_axis_off()

    def text(x, y, value, size=11, bold=False, color="#142735"):
        return axes.text(x, y, str(value), fontsize=size,
                         weight="bold" if bold else "normal", color=color)

    verified_gsm = int(inventory["status"].eq("verified").sum())
    axes.add_patch(Rectangle((0, 430), 960, 130, color="#102936"))
    text(36, 507, "Cross-species immune response", 27, True, "#FFFFFF")
    text(36, 475, f"{studies['assigned_cells'].sum():,} assigned-condition cells"
         f"  |  {len(STUDIES)} GEO studies  |  {verified_gsm} verified GSM accessions",
         15, True, "#FFFFFF")
    text(36, 447, f"Full master: {shape[0]:,} cells × {shape[1]:,} native features"
         f"  |  {len(qc)} staged libraries  |  {studies['unassigned'].sum():,} unassigned cells",
         11, color="#D0E4EB")
    text(36, 408, "Report population includes control and stimulated cells from all eight studies.", 11)

    columns = (36, 125, 240, 405, 665, 766, 855)
    for x, title in zip(columns, ("Study", "Species", "Tissue", "Experimental arms",
                                  "Control", "Stimulated", "Assigned")):
        text(x, 380, title, bold=True)
    names = {"Homo sapiens": "Human", "Macaca mulatta": "Rhesus macaque", "Mus musculus": "Mouse"}
    for i, row in enumerate(studies.itertuples(index=False)):
        y = 356 - 24 * i
        if i % 2 == 0:
            axes.add_patch(Rectangle((30, y - 7), 900, 21, color="#EDF3F5"))
        values = (row.gse, names[row.species], *PROVENANCE[row.gse], f"{row.control:,}",
                  f"{row.stimulated:,}", f"{row.assigned_cells:,}")
        for x, value in zip(columns, values):
            artist = text(x, y, value, size=10)
            if x == columns[0]:
                artist.set_url(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={row.gse}")
    text(36, 123, "GSE202186 contributes pooled expression. Its GSM count is unverified.", 11)
    text(36, 105, "Author cell-type labels are joined by cell ID after inference for blinded evaluation.", 11)
    original = qc["original_umis"].sum()
    retained = qc["mapped_umis"].sum() / original if original else float("nan")
    text(36, 73, f"Full-master mapping QC: {retained:.2%} UMIs retained  |  "
         f"{qc['zero_mapped_cells'].sum():,} cells with zero mapped expression", 11)
    text(36, 49, "GSM inventory comes from local GEO family SOFT and the staged cohort.", 9)
    figure.savefig(path, metadata={"Title": "Cross-species immune response cohort"})


def run(source=MASTER, output_dir=QC_DIR, *, read_only=False):
    shape, qc, by_condition, studies, inventory = inspect_master(source)
    print(f"{shape[0]:,} cells × {shape[1]:,} features in {len(qc)} libraries")
    print(studies.to_string(index=False))
    print(f"Assigned ({', '.join(ASSIGNED)}): {studies['assigned_cells'].sum():,} cells")
    print(f"Verified GSM accessions: {inventory['status'].eq('verified').sum()}")
    if not read_only:
        for name, table in (
            ("development_library_qc.tsv", qc),
            ("development_by_condition.tsv", by_condition),
            ("development_study_summary.tsv", studies),
            ("development_gsm_inventory.tsv", inventory),
        ):
            atomic_tsv(table, output_dir / name)
        write_card(output_dir / "development_cohort_report.pdf", shape, qc, studies, inventory)
    return shape, qc, by_condition, studies, inventory
