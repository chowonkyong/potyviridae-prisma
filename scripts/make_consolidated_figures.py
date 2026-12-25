#!/usr/bin/env python3
"""Fresh consolidated figures for the Potyviridae PRISMA manuscript.

Redrawn from source tables in source_data/ plus verified aggregate values
transcribed from the v2 manuscript text/figure labels where no record level
table is available in this workspace (each such block is marked VERIFIED
AGGREGATE below and listed in README_figure_inventory.md). No old figure
image is reused or montaged. Panels whose source data are missing (annual
counts, sequence length histogram bins, host by country pairwise flows,
complete-like split within mismatch paths) are not redrawn; see README.
"""
import csv, json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, PathPatch, Polygon as MplPolygon
from matplotlib.path import Path
import matplotlib.colors as mcolors
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "source_data")
OUT = os.path.join(HERE, "..", "figures")
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "axes.titlesize": 13, "axes.titleweight": "bold",
    "axes.labelsize": 11.5, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 300, "savefig.dpi": 300,
})
BLUE, TEAL, ORANGE, RED, GREY, PURPLE, GREEN = (
    "#2f6fd0", "#0e8a7b", "#e07b1f", "#c93a3a", "#8a94a6", "#7b5cc9", "#2e9e5b")

def panel(ax, letter, title):
    ax.set_title(title, loc="left", pad=10)
    ax.text(-0.07, 1.04, letter.lower(), transform=ax.transAxes, fontsize=17,
            fontweight="bold", va="bottom", ha="left")

def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)

def ital(name):
    """Italic genus/species, roman spp./hybrid."""
    parts = name.split(" ")
    out = []
    for p in parts:
        out.append(p if p in ("spp.", "hybrid") else r"$\it{" + p + "}$")
    return " ".join(out)

# ---------------------------------------------------------------- source data
def read_csv(name, delim=","):
    with open(os.path.join(SRC, name), newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter=delim))

t1 = read_csv("table01_prisma_stratification.csv")
t2 = read_csv("table02_metadata_mismatch.csv")
hosts = read_csv("table03_top_hosts.csv")
countries = read_csv("top20_sample_countries.tsv", delim="\t")

N_INC = 36106
assert int([r for r in t1 if r["stratum_or_step"] == "Included"][0]["records_n"]) == N_INC
assert int([r for r in t1 if r["stratum_or_step"] == "Identification"][0]["records_n"]) == 37021
strata = {r["stratum_or_step"]: int(r["records_n"]) for r in t1}
assert strata["Complete_like_monopartite_genome"] == 6997
assert strata["Bymovirus_RNA1_complete_like"] == 134
assert strata["Bymovirus_RNA2_complete_like"] == 128
meta = {r["metric_or_path"]: int(r["records_n"]) for r in t2
        if r["section"] == "Metadata_Completeness"}
assert meta["ICTV binomial assigned"] == 34449
assert round(34449 / N_INC * 100, 2) == 95.41
mismatch_paths = []
for r in t2:
    if r["section"] == "Top_Mismatch_Path":
        path = r["metric_or_path"].split(": ", 1)[1]
        a, b = path.split(" → ")
        mismatch_paths.append((a, b, int(r["records_n"])))
# VERIFIED AGGREGATE: paths 11-12 from v2 Figure 7 labels
mismatch_paths += [("Nigeria", "United States", 100), ("Kenya", "Australia", 89)]
assert mismatch_paths[0] == ("China", "South Korea", 218)

# VERIFIED AGGREGATE: genus counts/shares, v2 Figure 2 labels (sum checked)
genera = [  # name, records, complete-like %, ICTV assigned %
    ("Potyvirus", 31454, 20.7, 95.6), ("Bymovirus", 1325, 19.8, 99.8),
    ("Poacevirus", 1153, 7.6, 99.7), ("Ipomovirus", 1067, 13.4, 97.5),
    ("Tritimovirus", 523, 27.1, 100.0), ("Macluravirus", 199, 23.6, 66.3),
    ("Unclassified", 171, 33.9, 0.0), ("Roymovirus", 105, 16.2, 98.1),
    ("Arepavirus", 51, 25.5, 98.0), ("Rymovirus", 33, 51.5, 97.0),
    ("Phragmivirus", 9, 66.7, 100.0), ("Brambyvirus", 8, 87.5, 100.0),
    ("Bevemovirus", 5, 100.0, 60.0), ("Celavirus", 3, 66.7, 100.0),
]
assert sum(g[1] for g in genera) == N_INC, sum(g[1] for g in genera)

# VERIFIED AGGREGATE: top species label totals, v2 Figure S2B labels.
# NOTE: task headline counts PVY 4,652 / PPV 2,844 / TuMV 2,448 differ from
# these label totals by 6/2/2; reconciliation is an author query in the text.
species = [
    ("Potyvirus yituberosi", 4658), ("Potyvirus plumpoxi", 2846),
    ("Potyvirus rapae", 2450), ("Potyvirus sacchari", 1780),
    ("Potyvirus citrulli", 1747), ("Potyvirus papayanuli", 1686),
    ("Potyvirus cucurbitaflavitesselati", 1637), ("Poacevirus sacchari", 1050),
    ("Bymovirus triticitesselati", 877), ("Potyvirus capsivenamaculae", 839),
    ("Potyvirus glycitesselati", 828), ("Potyvirus phaseovulgaris", 729),
    ("Potyvirus yamtesselati", 713), ("Potyvirus sorghitesselati", 711),
    ("Potyvirus lactucae", 610),
]

# VERIFIED AGGREGATE: host context, v2 text/Figure 1
host_context = [("Natural or field", 29784), ("Missing host", 4850),
                ("Experimental or clone", 1434), ("Model host", 38)]
assert sum(v for _, v in host_context) == N_INC

# VERIFIED AGGREGATE: hosts ranked 16-20, v2 Figure S1B labels
hosts_16_20 = [("Triticum spp.", 534), ("Passiflora edulis", 482),
               ("Saccharum hybrid", 459), ("Cucurbita spp.", 455),
               ("Capsicum annuum", 425)]

# VERIFIED AGGREGATE: complete-like monopartite sample country counts,
# v2 Figure 4C labels (top eight)
complete_country = [("China", 1145), ("Japan", 753), ("United States", 688),
                    ("South Korea", 403), ("Turkey", 310), ("Australia", 304),
                    ("South Africa", 192), ("Iran", 190)]
# VERIFIED AGGREGATE: submitter country counts, v2 Figure 4B labels +
# positive values in top20 table. Countries absent here are not zero.
submitter_country = {"China": 7968, "France": 2778, "United States": 2739,
                     "Japan": 2731, "Turkey": 2389, "India": 2092,
                     "South Korea": 1466, "Iran": 1048, "Australia": 1042,
                     "Spain": 912, "Argentina": 781, "Poland": 356,
                     "Italy": 353}
# VERIFIED AGGREGATE: mismatched records by host, v2 Figure 6B labels
host_mismatched = [("Manihot esculenta", 419, 74), ("Allium sativum", 347, 206),
                   ("Solanum tuberosum", 281, 94), ("Lactuca sativa", 240, 11),
                   ("Cucumis sativus", 205, 15), ("Cucumis melo", 183, 15),
                   ("Carica papaya", 151, 9), ("Zea mays", 138, 66),
                   ("Cucurbita pepo", 127, 32), ("Raphanus sativus", 108, 106)]
# VERIFIED AGGREGATE: host mismatch rate numerator/denominator, v2 Figure 8B
host_rate = [("Allium sativum", 347, 609), ("Cucumis melo", 183, 591),
             ("Raphanus sativus", 108, 597), ("Cucurbita pepo", 127, 736),
             ("Ipomoea batatas", 90, 556), ("Solanum tuberosum", 281, 2060),
             ("Carica papaya", 151, 1137), ("Saccharum spp.", 92, 1388),
             ("Nicotiana tabacum", 56, 1384), ("Prunus armeniaca", 31, 765),
             ("Triticum spp.", 11, 494), ("Glycine max", 9, 603)]
# VERIFIED AGGREGATE: country host breadth, v2 Figure 8A labels
breadth = [("China", 7756, 349), ("Turkey", 2472, 76), ("India", 2122, 233),
           ("United States", 1851, 170), ("Japan", 1165, 76),
           ("Iran", 1063, 101), ("Spain", 889, 73), ("Australia", 639, 118),
           ("Brazil", 623, 119)]
# VERIFIED AGGREGATE: top hosts total vs mismatched, v2 Figure 7B labels
host_total_mm = [("Solanum tuberosum", 2869, 281), ("Saccharum spp.", 1504, 92),
                 ("Carica papaya", 1503, 151), ("Nicotiana tabacum", 1427, 56),
                 ("Ipomoea batatas", 850, 90), ("Cucurbita pepo", 845, 127),
                 ("Prunus armeniaca", 782, 31), ("Allium sativum", 687, 347),
                 ("Glycine max", 652, 9), ("Cucumis melo", 619, 183)]

sample_country = {r["country"]: int(r["sample_records_n"]) for r in countries}
assert sample_country["China"] == 7756 and len(sample_country) == 20

# ---------------------------------------------------------------- map helper
with open(os.path.join(SRC, "ne_110m_admin_0_countries.geojson")) as f:
    NE = json.load(f)["features"]
NE_NAME = {"United States": "United States of America"}

def draw_map(ax, values, cmap_name, title):
    cmap = plt.get_cmap(cmap_name)
    vals = np.array(list(values.values()), dtype=float)
    norm = mcolors.LogNorm(vmin=max(50, vals.min()), vmax=vals.max())
    for feat in NE:
        name = feat["properties"]["NAME"]
        if name == "Antarctica":
            continue
        geom = feat["geometry"]
        polys = ([geom["coordinates"]] if geom["type"] == "Polygon"
                 else geom["coordinates"])
        v = None
        for k, val in values.items():
            if NE_NAME.get(k, k) == name:
                v = val
        face = cmap(norm(v)) if v else "#dbe2ec"
        for poly in polys:
            ring = np.array(poly[0], dtype=float)
            ring[:, 1] = np.clip(ring[:, 1], -58, 84)
            ax.add_patch(MplPolygon(ring, closed=True, facecolor=face,
                                    edgecolor="#aeb9c8", linewidth=0.35))
    ax.set_xlim(-170, 185); ax.set_ylim(-58, 84)
    ax.set_aspect(1.15); ax.axis("off"); ax.set_title(title, loc="left", pad=10)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = plt.colorbar(sm, ax=ax, shrink=0.62, pad=0.01)
    cb.set_label("Records (n, log scale)", fontsize=10)
    cb.ax.tick_params(labelsize=9.5)

def ribbon(ax, x0, y0a, y0b, x1, y1a, y1b, color, alpha=0.45):
    """Smooth curved flow ribbon between two vertical spans."""
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a),
             (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor=color,
                           edgecolor="none", alpha=alpha))

# ================================================================ Figure 1
fig, axes = plt.subplots(2, 2, figsize=(14.5, 10))
ax = axes[0, 0]; panel(ax, "A", "PRISMA guided screening")
ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
boxes = [
    (5, 8.7, "Retrieved from NCBI nuccore\nn = 37,021", "#e3ecfa", BLUE),
    (5, 6.1, "Excluded  n = 915\nlength < 200 nt 787 · noise 120\nnon Potyviridae taxonomy 8 · duplicates 0",
     "#fbe7e7", RED),
    (5, 3.2, "Included records\nn = 36,106  (97.53%)", "#e2f2e9", GREEN),
    (5, 1.0, "Complete-like monopartite genomes\nn = 6,997 (19.38%)",
     "#fdf0dd", ORANGE),
]
for x, y, txt, fc, ec in boxes:
    ax.add_patch(FancyBboxPatch((x - 4.3, y - 0.85), 8.6, 1.7,
                                boxstyle="round,pad=0.12", facecolor=fc,
                                edgecolor=ec, linewidth=1.6))
    ax.text(x, y, txt, ha="center", va="center", fontsize=11.5)
for y0, y1 in [(7.85, 6.95), (5.25, 4.05), (2.35, 1.85)]:
    ax.annotate("", xy=(5, y1), xytext=(5, y0),
                arrowprops=dict(arrowstyle="->", lw=1.8, color="#333333"))

ax = axes[0, 1]; panel(ax, "B", "Genome strata of included records")
labels = ["Partial or subgenomic", "Complete-like\nmonopartite",
          "Bymovirus segment\nunknown", "Near-complete-like\nmonopartite",
          "Bymovirus RNA1\ncomplete-like", "Bymovirus RNA2\ncomplete-like",
          "Unclassified length\nonly complete-like"]
vals = [strata["Partial_or_subgenomic"], strata["Complete_like_monopartite_genome"],
        strata["Bymovirus_segment_unknown"],
        strata["Near_complete_like_monopartite_genome"],
        strata["Bymovirus_RNA1_complete_like"],
        strata["Bymovirus_RNA2_complete_like"],
        strata["Complete_like_length_only_unclassified"]]
cols = [GREY, TEAL, PURPLE, "#7fc4b8", "#9a7fd4", "#c0aee6", "#b9c2cf"]
y = np.arange(len(labels))[::-1]
ax.barh(y, vals, color=cols, height=0.62)
ax.set_yticks(y, labels); ax.set_xscale("log"); ax.set_xlim(30, 90000)
ax.set_xlabel("Records (n, log scale)")
for yi, v in zip(y, vals):
    ax.text(v * 1.12, yi, f"{v:,} ({v/N_INC*100:.2f}%)", va="center", fontsize=10.5)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = axes[1, 0]; panel(ax, "C", "Host context of included records")
vals = [v for _, v in host_context]
ax.barh(np.arange(4)[::-1], vals, color=[GREEN, GREY, ORANGE, PURPLE], height=0.6)
ax.set_yticks(np.arange(4)[::-1], [k for k, _ in host_context])
ax.set_xlabel("Records (n)"); ax.set_xlim(0, 36000)
for yi, v in zip(np.arange(4)[::-1], vals):
    ax.text(v + 600, yi, f"{v:,} ({v/N_INC*100:.1f}%)", va="center", fontsize=10.5)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = axes[1, 1]; panel(ax, "D", "ICTV binomial assignment")
cats = ["Assigned", "Unassigned\n(GenBank label kept)"]
vals = [34449, N_INC - 34449]
ax.barh([1, 0], vals, color=[TEAL, GREY], height=0.55)
ax.set_yticks([1, 0], cats); ax.set_xlabel("Records (n)"); ax.set_xlim(0, 42000)
for yi, v in zip([1, 0], vals):
    ax.text(v + 700, yi, f"{v:,} ({v/N_INC*100:.2f}%)", va="center", fontsize=11)
ax.grid(axis="x", ls="--", alpha=0.35)
save(fig, "Figure1_screening_strata.png")

# ================================================================ Figure 2
fig = plt.figure(figsize=(15, 11))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.15])
ax = fig.add_subplot(gs[0, 0]); panel(ax, "A", "Records by genus")
names = [g[0] for g in genera]; vals = [g[1] for g in genera]
y = np.arange(len(names))[::-1]
ax.barh(y, vals, color=[GREY if n == "Unclassified" else
                        PURPLE if n == "Bymovirus" else BLUE for n in names],
        height=0.65)
ax.set_yticks(y, [ital(n) if n != "Unclassified" else n for n in names])
ax.set_xscale("log"); ax.set_xlim(1, 220000)
ax.set_xlabel("Included records (n, log scale)")
for yi, v in zip(y, vals):
    ax.text(v * 1.15, yi, f"{v:,}", va="center", fontsize=9.5)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[0, 1]); panel(ax, "B", "Complete-like and ICTV assignment by genus")
y = np.arange(len(names))[::-1]
ax.barh(y + 0.2, [g[2] for g in genera], height=0.38, color=TEAL,
        label="Complete-like share")
ax.barh(y - 0.2, [g[3] for g in genera], height=0.38, color=ORANGE,
        label="ICTV binomial assigned")
ax.set_yticks(y, [ital(n) if n != "Unclassified" else n for n in names])
ax.set_xlabel("Share of genus records (%)"); ax.set_xlim(0, 118)
for yi, g in zip(y, genera):
    ax.text(g[2] + 1.5, yi + 0.2, f"{g[2]:.1f}%", va="center", fontsize=8.8)
    ax.text(g[3] + 1.5, yi - 0.2, f"{g[3]:.1f}%", va="center", fontsize=8.8)
ax.legend(frameon=False, fontsize=10, loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=2)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[1, 0]); panel(ax, "C", "Top fifteen species labels")
sn = [s[0] for s in species]; sv = [s[1] for s in species]
y = np.arange(len(sn))[::-1]
ax.barh(y, sv, color=[TEAL if i < 3 else "#b9c9dd" for i in range(len(sn))],
        height=0.65)
ax.set_yticks(y, [ital(n) for n in sn], fontsize=9.5)
ax.set_xlabel("Included records (n)"); ax.set_xlim(0, 5600)
for yi, v in zip(y, sv):
    ax.text(v + 90, yi, f"{v:,}", va="center", fontsize=9.5)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[1, 1]); panel(ax, "D", "Sequence length by genome stratum")
# length range and median parsed from table01 length_range_nt
rows = []
for key, lab in [("Complete_like_monopartite_genome", "Complete-like monopartite"),
                 ("Near_complete_like_monopartite_genome", "Near-complete-like monopartite"),
                 ("Bymovirus_RNA1_complete_like", "Bymovirus RNA1 complete-like"),
                 ("Bymovirus_RNA2_complete_like", "Bymovirus RNA2 complete-like"),
                 ("Partial_or_subgenomic", "Partial or subgenomic"),
                 ("Bymovirus_segment_unknown", "Bymovirus segment unknown")]:
    r = [x for x in t1 if x["stratum_or_step"] == key][0]
    rng, med = r["length_range_nt"].split(" (med ")
    lo, hi = [int(s.replace(",", "")) for s in rng.split("–")]
    rows.append((lab, lo, hi, int(med.rstrip(")").replace(",", ""))))
y = np.arange(len(rows))[::-1]
for yi, (lab, lo, hi, med) in zip(y, rows):
    ax.plot([lo, hi], [yi, yi], color=BLUE, lw=7, alpha=0.35,
            solid_capstyle="round")
    ax.plot(med, yi, "o", color=TEAL, ms=9, zorder=3)
    ax.text(hi + 250, yi, f"median {med:,} nt", va="center", fontsize=10)
ax.set_yticks(y, [r[0] for r in rows], fontsize=10)
ax.set_xlabel("Sequence length (nt)"); ax.set_xlim(0, 15500)
ax.grid(axis="x", ls="--", alpha=0.35)
save(fig, "Figure2_genus_species_length.png")

# ================================================================ Figure 3
fig = plt.figure(figsize=(15, 11))
gs = fig.add_gridspec(2, 2)
ax = fig.add_subplot(gs[0, 0]); panel(ax, "A", "")
draw_map(ax, sample_country, "Blues", "Sample country, top twenty countries")
ax = fig.add_subplot(gs[0, 1]); panel(ax, "B", "")
draw_map(ax, submitter_country, "Reds", "Submitter or reference country, largest counts")

ax = fig.add_subplot(gs[1, 0]); panel(ax, "C", "Top twenty sample countries")
items = sorted(sample_country.items(), key=lambda kv: -kv[1])
y = np.arange(len(items))[::-1]
ax.barh(y, [v for _, v in items], color="#b3541e", height=0.65)
ax.set_yticks(y, [k for k, _ in items], fontsize=9.5)
ax.set_xlabel("Included records (n)"); ax.set_xlim(0, 9200)
for yi, (_, v) in zip(y, items):
    ax.text(v + 130, yi, f"{v:,}", va="center", fontsize=9.5)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[1, 1])
panel(ax, "D", "Complete-like monopartite genomes by sample country")
y = np.arange(len(complete_country))[::-1]
ax.barh(y, [v for _, v in complete_country], color=GREEN, height=0.62)
ax.set_yticks(y, [k for k, _ in complete_country])
ax.set_xlabel("Complete-like monopartite records (n)"); ax.set_xlim(0, 1400)
for yi, (_, v) in zip(y, complete_country):
    ax.text(v + 25, yi, f"{v:,}", va="center", fontsize=10.5)
ax.grid(axis="x", ls="--", alpha=0.35)
save(fig, "Figure3_geography.png")

# ================================================================ Figure 4
fig = plt.figure(figsize=(15, 11))
gs = fig.add_gridspec(2, 2, width_ratios=[1.2, 1])
ax = fig.add_subplot(gs[:, 0]); panel(ax, "A", "Top fifteen hosts")
hn = [r["host_or_source"] for r in hosts]
ht = [int(r["records_n"]) for r in hosts]
hc = [int(r["complete_genomes_n"]) for r in hosts]
y = np.arange(len(hn))[::-1]
ax.barh(y, hc, color=TEAL, height=0.65, label="Complete-like monopartite")
ax.barh(y, [t - c for t, c in zip(ht, hc)], left=hc, color="#b9c9dd",
        height=0.65, label="Other records")
ax.set_yticks(y, [ital(n) for n in hn])
ax.set_xlabel("Included records (n)"); ax.set_xlim(0, 3500)
for yi, t, c in zip(y, ht, hc):
    ax.text(t + 60, yi, f"{t:,} ({c/t*100:.0f}% complete-like)",
            va="center", fontsize=9.5)
ax.legend(frameon=False, fontsize=10, loc="lower right")
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[0, 1]); panel(ax, "B", "Hosts ranked 16 to 20")
y = np.arange(len(hosts_16_20))[::-1]
ax.barh(y, [v for _, v in hosts_16_20], color=BLUE, height=0.6)
ax.set_yticks(y, [ital(n) for n, _ in hosts_16_20])
ax.set_xlabel("Included records (n)"); ax.set_xlim(0, 660)
for yi, (_, v) in zip(y, hosts_16_20):
    ax.text(v + 12, yi, f"{v:,}", va="center", fontsize=10.5)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[1, 1])
panel(ax, "C", "Host to largest sample country flow")
# ribbons from each top host to its largest sample country (table03)
flows = []
for r in hosts[:8]:
    top = r["top_sample_country"]
    ctry, n = top.rsplit(" (", 1)
    flows.append((r["host_or_source"], ctry, int(n.rstrip(")"))))
dest = {}
for _, c, n in flows:
    dest[c] = dest.get(c, 0) + n
dest_items = sorted(dest.items(), key=lambda kv: -kv[1])
ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
scale = (9.4 - 0.2 - 0.22 * (len(flows) - 1)) / sum(n for _, _, n in flows)
# left spans in host order
left, yy = {}, 9.4
for h, c, n in flows:
    hgt = max(n * scale, 0.16)
    left[h] = (yy - hgt, yy); yy -= hgt + 0.22
right, yy = {}, 9.4
for c, n in dest_items:
    hgt = max(n * scale, 0.16)
    right[c] = [yy - hgt, yy, yy]  # bottom, top, cursor
    yy -= hgt + 0.22
cols = plt.get_cmap("tab10").colors
for i, (h, c, n) in enumerate(flows):
    y0b, y0t = left[h]
    r = right[c]; y1t = r[2]; y1b = y1t - (y0t - y0b); r[2] = y1b
    ribbon(ax, 3.4, y0b, y0t, 6.8, y1b, y1t, cols[i % 10], alpha=0.5)
for h, c, n in flows:
    y0b, y0t = left[h]
    ax.add_patch(plt.Rectangle((3.25, y0b), 0.15, y0t - y0b, color="#263238"))
    ax.text(3.1, (y0b + y0t) / 2, f"{ital(h)} ({n:,})", ha="right", va="center",
            fontsize=9.3)
for c, n in dest_items:
    yb, yt, _ = right[c]
    ax.add_patch(plt.Rectangle((6.8, yb), 0.15, yt - yb, color="#263238"))
    ax.text(7.1, (yb + yt) / 2, f"{c} ({n:,})", ha="left", va="center",
            fontsize=10, fontweight="bold")
ax.text(3.3, 9.85, "Host", ha="center", fontsize=11, fontweight="bold")
ax.text(6.9, 9.85, "Largest sample country", ha="center", fontsize=11,
        fontweight="bold")
save(fig, "Figure4_hosts.png")

# ================================================================ Figure 5
fig = plt.figure(figsize=(15, 11))
gs = fig.add_gridspec(2, 2)
ax = fig.add_subplot(gs[0, 0]); panel(ax, "A", "Top twelve country mismatch paths")
y = np.arange(len(mismatch_paths))[::-1]
ax.barh(y, [n for _, _, n in mismatch_paths], color=RED, height=0.65)
ax.set_yticks(y, [f"{a} → {b}" for a, b, _ in mismatch_paths], fontsize=9.8)
ax.set_xlabel("Mismatched records (n)"); ax.set_xlim(0, 265)
for yi, (_, _, n) in zip(y, mismatch_paths):
    ax.text(n + 5, yi, f"{n} ({n/5026*100:.1f}%)", va="center", fontsize=9.8)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[0, 1])
panel(ax, "B", "Mismatch flow, top ten paths")
ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
paths10 = mismatch_paths[:10]
src_tot, dst_tot = {}, {}
for a, b, n in paths10:
    src_tot[a] = src_tot.get(a, 0) + n
    dst_tot[b] = dst_tot.get(b, 0) + n
scale = (9.3 - 0.2 - 0.28 * 8) / sum(n for _, _, n in paths10)
left, yy = {}, 9.3
for a in dict.fromkeys(a for a, _, _ in paths10):
    hgt = max(src_tot[a] * scale, 0.18)
    left[a] = [yy - hgt, yy, yy]; yy -= hgt + 0.28
right, yy = {}, 9.3
for b, n in sorted(dst_tot.items(), key=lambda kv: -kv[1]):
    hgt = max(n * scale, 0.18)
    right[b] = [yy - hgt, yy, yy]; yy -= hgt + 0.5
cols = plt.get_cmap("tab10").colors
for i, (a, b, n) in enumerate(paths10):
    hgt = max(n * scale, 0.05)
    l, r = left[a], right[b]
    y0t, y0b = l[2], l[2] - hgt; l[2] = y0b
    y1t, y1b = r[2], r[2] - hgt; r[2] = y1b
    ribbon(ax, 3.2, y0b, y0t, 6.9, y1b, y1t, cols[i % 10], alpha=0.55)
for a, (yb, yt, _) in left.items():
    ax.add_patch(plt.Rectangle((3.05, yb), 0.15, yt - yb, color=TEAL))
    ax.text(2.9, (yb + yt) / 2, a, ha="right", va="center", fontsize=10)
for b, (yb, yt, _) in right.items():
    ax.add_patch(plt.Rectangle((6.9, yb), 0.15, yt - yb, color=ORANGE))
    ax.text(7.2, (yb + yt) / 2, f"{b} ({dst_tot[b]:,})", ha="left",
            va="center", fontsize=10.5, fontweight="bold")
ax.text(3.1, 9.8, "Sample country", ha="center", fontsize=11, fontweight="bold")
ax.text(7.0, 9.8, "Submitter country", ha="center", fontsize=11, fontweight="bold")

ax = fig.add_subplot(gs[1, 0]); panel(ax, "C", "Hosts with most mismatched records")
y = np.arange(len(host_mismatched))[::-1]
ax.barh(y, [c for _, _, c in host_mismatched], color=TEAL, height=0.65,
        label="Complete-like monopartite")
ax.barh(y, [t - c for _, t, c in host_mismatched],
        left=[c for _, _, c in host_mismatched], color=ORANGE, height=0.65,
        label="Other records")
ax.set_yticks(y, [ital(n) for n, _, _ in host_mismatched])
ax.set_xlabel("Mismatched records (n)"); ax.set_xlim(0, 510)
for yi, (_, t, c) in zip(y, host_mismatched):
    ax.text(t + 9, yi, f"{t} ({c} complete-like)", va="center", fontsize=9.8)
ax.legend(frameon=False, fontsize=10, loc="lower right")
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[1, 1]); panel(ax, "D", "Host mismatch rate")
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p * 100, (c - h) * 100, (c + h) * 100
host_rate = sorted(host_rate, key=lambda r: -r[1]/r[2])
y = np.arange(len(host_rate))[::-1]
for yi, (name, k, n) in zip(y, host_rate):
    p, lo, hi = wilson(k, n)
    ax.barh(yi, p, color=RED if p > 40 else ORANGE if p > 25 else TEAL,
            height=0.62)
    ax.errorbar(p, yi, xerr=[[p - lo], [hi - p]], color="black", capsize=3, lw=1.2)
    ax.text(hi + 1.5, yi, f"{p:.1f}% ({k:,}/{n:,})", va="center", fontsize=9.8)
ax.set_yticks(y, [ital(n) for n, _, _ in host_rate])
ax.set_xlabel("Mismatch rate (% of comparable records, Wilson 95% CI)")
ax.set_xlim(0, 78); ax.grid(axis="x", ls="--", alpha=0.35)
save(fig, "Figure5_mismatch.png")

# ================================================================ Figure 6
fig = plt.figure(figsize=(15, 11))
gs = fig.add_gridspec(2, 2)
ax = fig.add_subplot(gs[0, 0]); panel(ax, "A", "Country host breadth")
comp = dict(complete_country)
for name, n, h in breadth:
    share = comp[name] / n * 100 if name in comp else None
    ax.scatter(n, h, s=170, color=TEAL if share else GREY,
               edgecolor="black", zorder=3)
    off = {"Brazil": (-72, 16), "Australia": (-28, -24), "Spain": (-58, -18),
           "Japan": (10, -16), "Turkey": (10, 6), "Iran": (10, 8)}.get(name, (8, 8))
    ax.annotate(f"{name} (H = {h})", (n, h), textcoords="offset points",
                xytext=off, fontsize=10)
ax.set_xscale("log"); ax.set_xlim(300, 22000); ax.set_ylim(0, 400)
ax.set_xlabel("Sampled records in country (n, log scale)")
ax.set_ylabel("Unique hosts (n)")
ax.grid(ls="--", alpha=0.35)

ax = fig.add_subplot(gs[0, 1]); panel(ax, "B", "Metadata completeness")
fields = [("ICTV binomial assigned", meta["ICTV binomial assigned"]),
          ("Sample country", meta["sample_country"]),
          ("Host", meta["host_scientific"]),
          ("Submitter or reference country", meta["submitter_ref_country"]),
          ("Analysis year", meta["analysis_year (after fallback)"])]
y = np.arange(len(fields))[::-1]
for yi, (lab, v) in zip(y, fields):
    pct = v / N_INC * 100
    ax.barh(yi, pct, color=GREEN, height=0.6)
    ax.barh(yi, 100 - pct, left=pct, color="#d6455b", height=0.6)
    ax.text(pct / 2, yi, f"{pct:.1f}%", ha="center", va="center",
            color="white", fontsize=11, fontweight="bold")
    if 100 - pct > 7:
        ax.text(pct + (100 - pct) / 2, yi, f"{100-pct:.1f}%", ha="center",
                va="center", color="white", fontsize=10.5, fontweight="bold")
ax.set_yticks(y, [f[0] for f in fields])
ax.set_xlabel("Share of included records (%)"); ax.set_xlim(0, 100)
ax.legend(handles=[mpatches.Patch(color=GREEN, label="Present"),
                   mpatches.Patch(color="#d6455b", label="Missing")],
          frameon=False, fontsize=10, loc="lower center",
          bbox_to_anchor=(0.5, -0.16), ncol=2)
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[1, 0]); panel(ax, "C", "Top ten hosts, total and mismatched")
y = np.arange(len(host_total_mm))[::-1]
ax.barh(y + 0.2, [t for _, t, _ in host_total_mm], height=0.38, color=BLUE,
        label="All included records")
ax.barh(y - 0.2, [m for _, _, m in host_total_mm], height=0.38, color=TEAL,
        label="Mismatched records")
ax.set_yticks(y, [ital(n) for n, _, _ in host_total_mm])
ax.set_xlabel("Records (n)"); ax.set_xlim(0, 3600)
for yi, (_, t, m) in zip(y, host_total_mm):
    ax.text(t + 60, yi + 0.1, f"{t:,} all / {m} mismatched", va="center",
            fontsize=9.8)
ax.legend(frameon=False, fontsize=10, loc="lower right")
ax.grid(axis="x", ls="--", alpha=0.35)

ax = fig.add_subplot(gs[1, 1]); panel(ax, "D", "Country comparability")
cats = ["Comparable,\nsame country", "Comparable,\nmismatched",
        "Not comparable\n(one field missing)"]
vals = [26666 - 5026, 5026, N_INC - 26666]
ax.barh([2, 1, 0], vals, color=[GREEN, RED, GREY], height=0.58)
ax.set_yticks([2, 1, 0], cats); ax.set_xlabel("Records (n)")
ax.set_xlim(0, 26500)
for yi, v in zip([2, 1, 0], vals):
    lab = f"{v:,} ({v/N_INC*100:.1f}% of included)"
    if yi == 1:
        lab += "; 18.85% of comparable"
    ax.text(v + 500, yi, lab, va="center", fontsize=10.5)
ax.grid(axis="x", ls="--", alpha=0.35)
save(fig, "Figure6_breadth_metadata.png")

print("done")
