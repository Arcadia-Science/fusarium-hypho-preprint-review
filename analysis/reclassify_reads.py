"""Reclassify 1,000 random reads per file from the figshare deposit and draw the composition figure.

Usage:
    python analysis/reclassify_reads.py --data DATA_DIR --pr2 PR2.fasta.gz \
        --bac16s bacteria.16SrRNA.fna.gz --arc16s archaea.16SrRNA.fna.gz [--out results] [--work work]

DATA_DIR holds the three zips from figshare 10.6084/m9.figshare.32896301.
Writes sample_composition.csv and composition_by_sample.png to --out.
About 27 min on 2 CPUs (minimap2 dominates).
"""
import argparse
import random
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from common import read_figshare, build_reference, map_and_assign

ap = argparse.ArgumentParser()
ap.add_argument("--data", required=True); ap.add_argument("--pr2", required=True)
ap.add_argument("--bac16s", required=True); ap.add_argument("--arc16s", required=True)
ap.add_argument("--out", default="results"); ap.add_argument("--work", default="work")
ap.add_argument("--per-file", type=int, default=1000); ap.add_argument("--seed", type=int, default=42)
a = ap.parse_args()
OUT, WORK = Path(a.out), Path(a.work)
OUT.mkdir(parents=True, exist_ok=True); WORK.mkdir(parents=True, exist_ok=True)

reads, qc = read_figshare(a.data)

rng = random.Random(a.seed)
sub = WORK / "sub.fa"
with open(sub, "w") as out:
    for sid in sorted(reads):
        for h, s in rng.sample(reads[sid], min(a.per_file, len(reads[sid]))):
            out.write(f">{h}\n{s}\n")

ref, tax = build_reference(a.pr2, a.bac16s, a.arc16s, WORK)
R = map_and_assign(sub, ref, tax, WORK, "sub")
R.drop(columns="hdr").to_csv(WORK / "read_assignments.csv", index=False)


def group16(r):
    if r.cat_t == "no hit": return "No match (one ~500 bp artifact)"
    if r.cat_t == "below threshold": return "Below 85% identity"
    if r.genus_t in ("Enterobacter", "Pantoea"): return r.genus_t
    return "Other bacteria"


def group18(r):
    if r.cat_t in ("no hit", "below threshold"): return "Unassigned"
    if r.genus_t == "Colpodida_X": return "Colpodida_X"
    if r.genus_t == "Colpoda": return "Colpoda steinii"
    if r.genus_t in ("Paracercomonas", "Acanthamoeba"): return r.genus_t
    if r.cat_t == "Fungi": return "Fungi"
    if r.cat_t == "Plants": return "Plant (Gossypium)"
    return "Other eukaryotes"


R["grp"] = [group16(r) if r.gene == "16S" else group18(r) for r in R.itertuples()]
R["run"] = R["sample"].str.split("_").str[0]
R["label"] = R["sample"].str.split("_").str[1]

order = [("XL27JL", l) for l in ["R1", "R2", "R3", "G1", "G2", "G3", "G4", "G5", "G6"]] + \
        [("7RHHSH", f"G{i}") for i in range(1, 7)] + [("BJ3GCK", l) for l in ["SP11", "SP12", "SP21", "SP22"]]
cats16 = ["Enterobacter", "Pantoea", "Other bacteria", "Below 85% identity", "No match (one ~500 bp artifact)"]
cats18 = ["Colpodida_X", "Colpoda steinii", "Paracercomonas", "Acanthamoeba", "Other eukaryotes", "Fungi",
          "Plant (Gossypium)", "Unassigned"]
col16 = {"Enterobacter": "#2F6DB5", "Pantoea": "#E08A1E", "Other bacteria": "#9DB4CF",
         "Below 85% identity": "#D9D9D9", "No match (one ~500 bp artifact)": "#555555"}
col18 = {"Colpodida_X": "#1B7F79", "Colpoda steinii": "#6CC2BB", "Paracercomonas": "#7B4FA0",
         "Acanthamoeba": "#D4A017", "Other eukaryotes": "#C9C3DD", "Fungi": "#8C5A3C",
         "Plant (Gossypium)": "#9AAE6A", "Unassigned": "#D9D9D9"}


def shares(gene, cats):
    d = R[R.gene == gene]
    t = pd.crosstab([d.run, d.label], d.grp, normalize="index").mul(100)
    return t.reindex(columns=cats, fill_value=0).reindex(order)


s16, s18 = shares("16S", cats16), shares("18S", cats18)

tab = qc.join(R.groupby("sample").size().rename("reads_classified"), on="sample")
for gene, s in (("16S", s16), ("18S", s18)):
    flat = s.copy(); flat.index = [f"{r}_{l}_{gene}" for r, l in flat.index]
    flat.columns = [f"pct_{c}" for c in flat.columns]
    tab = tab.merge(flat.round(1), left_on="sample", right_index=True, how="left")
tab.to_csv(OUT / "sample_composition.csv", index=False)

# robustness: key shares at 80, 85 and 90% identity
rob = []
for t in (0.80, 0.85, 0.90):
    ok = (R.ident >= t) & (R.qcov >= 0.7)
    g = np.where(ok, R.genus, "x"); c = np.where(ok, R.cat, "x")
    for s_, idx in R.groupby("sample").groups.items():
        rob.append(dict(sample=s_, cutoff=t,
                        **{k: round(100 * np.mean(g[idx] == k), 1) for k in ("Enterobacter", "Pantoea", "Colpodida_X", "Colpoda", "Paracercomonas", "Acanthamoeba")},
                        Fungi=round(100 * np.mean(c[idx] == "Fungi"), 1)))
pd.DataFrame(rob).to_csv(OUT / "robustness_identity_cutoffs.csv", index=False)

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                     "savefig.bbox": "tight"})
fig, axes = plt.subplots(2, 1, figsize=(5.45, 5.4), sharex=True, gridspec_kw={"hspace": 0.38})
x = np.arange(len(order))
titles = (r"16S: $\it{Enterobacter}$ dominates only the SP files", "18S: G files hold almost no fungal reads")
for ax, s, cats, cols_, title in ((axes[0], s16, cats16, col16, titles[0]), (axes[1], s18, cats18, col18, titles[1])):
    bottom = np.zeros(len(x))
    for c in cats:
        ax.bar(x, s[c].values, bottom=bottom, color=cols_[c], width=0.8, label=c, linewidth=0)
        bottom += s[c].values
    ax.set_ylim(0, 100); ax.set_xlim(-0.6, len(x) - 0.4)
    ax.set_ylabel("% of reads"); ax.set_title(title, loc="left")
    for b in (2.5, 8.5, 14.5):
        ax.axvline(b, color="white", lw=2.5)
    h, l = ax.get_legend_handles_labels()
    leg = ax.legend(h[::-1], l[::-1], loc="upper left", bbox_to_anchor=(1.01, 1.0), handlelength=1.0, borderaxespad=0)
    for t_ in leg.get_texts():
        if t_.get_text() in ("Enterobacter", "Pantoea", "Paracercomonas", "Acanthamoeba", "Colpoda steinii"):
            t_.set_fontstyle("italic")
        if t_.get_text().startswith("No match"):
            t_.set_text("No match (~500 bp\nPCR artifact)")
axes[1].set_xticks(x); axes[1].set_xticklabels([l for _, l in order], rotation=90)
for xpos, name in ((4, "XL27JL"), (11.5, "7RHHSH"), (16.5, "BJ3GCK")):
    axes[1].annotate(name, xy=(xpos, 0), xycoords=("data", "axes fraction"), xytext=(0, -28),
                     textcoords="offset points", ha="center", va="top", fontsize=7, color="#555555")
for ax, letter in zip(axes, "ab"):
    ax.text(-0.14, 1.06, letter, transform=ax.transAxes, fontweight="bold", fontsize=10)
fig.savefig(OUT / "composition_by_sample.png")
plt.close(fig)
print("wrote", OUT / "sample_composition.csv", OUT / "composition_by_sample.png")
