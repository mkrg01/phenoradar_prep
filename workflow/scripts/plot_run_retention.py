"""Show how many runs remain after each observed reason for exclusion."""
from collections import Counter

from common import atomic_writer
from figure_colors import HISTOGRAM_BAR_COLOR


def retention_rows(audit, build_runs, build_cutoff=None, analysis_cutoff=None):
    """Use the recorded decision once per run, even when several ranks disagree."""
    counts = Counter()
    for row in audit:
        reason = row["reason"]
        if not reason:
            continue
        build = row["run"] in build_runs
        if row["tree_qc"] == "exclude":
            ranks = reason.removeprefix("tree_").split(";")
            label = (f"Conflicting {ranks[0]} placement" if len(ranks) == 1
                     else "Conflict at multiple ranks")
            key = (8, label)
        elif reason == "sequence_screen" or (build and row["sequence_screen"] == "discordant"):
            key = (3, "Low support for registered taxon")
        elif reason == "taxid_unresolved":
            key = (1, "Unresolved NCBI TaxID")
        elif reason == "below_completeness_threshold":
            cutoff = build_cutoff if build else analysis_cutoff
            label = (f"Marker completeness < {float(cutoff) * 100:g}%" if cutoff not in (None, "")
                     else "Low marker completeness")
            key = (2 if build else 6, label)
        elif build:
            key = (0, "Excluded accessions")
        elif reason == "exclude_species":
            key = (4, "Excluded species or samples")
        elif reason == "outside_species_list":
            key = (5, "Outside target species list")
        elif reason == "missing_completeness":
            key = (6, "Missing marker completeness")
        else:
            key = (7, "Other pre-tree exclusions")
        counts[key] += 1
    remaining = len(audit)
    rows = [("Before exclusions", 0, remaining)]
    for key, count in sorted(counts.items()):
        remaining -= count
        rows.append((key[1], count, remaining))
    return rows


def plot_retention(rows, destination):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    with plt.rc_context({"svg.fonttype": "none", "font.size": 7, "axes.linewidth": .55,
                         "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                         "axes.spines.top": False, "axes.spines.right": False}):
        height = 61 + 18 * len(rows)
        fig = plt.figure(figsize=(105 / 25.4, height / 72))
        try:
            ax = fig.add_axes([.452, 34 / height, .39, 18 * len(rows) / height])
            initial = rows[0][2]
            ax.barh(range(len(rows)), [row[2] for row in rows], height=.58, color=HISTOGRAM_BAR_COLOR)
            ax.set(ylim=(len(rows)-.5, -.5), xlim=(0, initial * 1.03), xlabel="No. of runs retained")
            ax.set_yticks(range(len(rows)), [row[0] for row in rows])
            ax.tick_params(axis="y", length=0, pad=5)
            ax.tick_params(axis="x", labelsize=6.5, length=2.5, width=.55, pad=2)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=3 if initial >= 10000 else 6, integer=True))
            ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
            for i, (_, count, retained) in enumerate(rows):
                fits = retained / initial > .32
                ax.annotate(f"{retained:,}", (retained, i), xytext=(-3 if fits else 3, 0),
                            textcoords="offset points", color="white" if fits else "#21272D",
                            va="center", ha="right" if fits else "left")
                ax.text(1.33, i, f"{count:,}" if count else "–", va="center", ha="right",
                        transform=ax.get_yaxis_transform())
            for x, title in [(-.04, "Reason for exclusion"), (1.33, "Excluded")]:
                ax.annotate(title, (x, 1), xycoords="axes fraction", xytext=(0, 5),
                            textcoords="offset points", ha="right", color="#535E66")
            with atomic_writer(destination, "wb") as handle:
                fig.savefig(handle, format="svg")
        finally:
            plt.close(fig)
