"""Full-depth fungal read count in the G-file 18S libraries, plus the primer-bias checks.

Usage:
    python analysis/fungal_check_fulldepth.py --data DATA_DIR --pr2 PR2.fasta.gz \
        --bac16s bacteria.16SrRNA.fna.gz --arc16s archaea.16SrRNA.fna.gz [--out results] [--work work]

Maps every read from the twelve G-file 18S libraries (57,898 reads), then:
  1. counts reads whose best hit is fungal, at any identity and at >= 85% identity;
  2. tabulates fungal phyla in the rhizosphere 18S files (a hint of primer bias);
  3. lists the most common 22-nt read ends (the primer sites).
About 27 min on 2 CPUs.
"""
import argparse
from collections import Counter
from pathlib import Path

import pandas as pd

from common import read_figshare, build_reference, map_and_assign

ap = argparse.ArgumentParser()
ap.add_argument("--data", required=True); ap.add_argument("--pr2", required=True)
ap.add_argument("--bac16s", required=True); ap.add_argument("--arc16s", required=True)
ap.add_argument("--out", default="results"); ap.add_argument("--work", default="work")
ap.add_argument("--limit", type=int, default=None, help="reads per file, for a quick test (default: all)")
a = ap.parse_args()
OUT, WORK = Path(a.out), Path(a.work)
OUT.mkdir(parents=True, exist_ok=True); WORK.mkdir(parents=True, exist_ok=True)

reads, _ = read_figshare(a.data)
ref, tax = build_reference(a.pr2, a.bac16s, a.arc16s, WORK)

g18 = WORK / "g18_all.fa"
with open(g18, "w") as out:
    for sid in sorted(reads):
        if "_G" in sid and sid.endswith("_18S"):
            for h, s in reads[sid][:a.limit]:
                out.write(f">{h}\n{s}\n")
R = map_and_assign(g18, ref, tax, WORK, "g18_all")

per = R.groupby("sample").agg(
    reads=("q", "size"),
    fungal_any_identity=("cat", lambda c: int((c == "Fungi").sum())),
    fungal_85=("cat_t", lambda c: int((c == "Fungi").sum())),
    plant_85=("cat_t", lambda c: int((c == "Plants").sum())),
    protist_85=("cat_t", lambda c: int((c == "Protist").sum())))
per["pct_protist_85"] = (100 * per.protist_85 / per.reads).round(1)
per.to_csv(OUT / "g18_fulldepth_fungal_counts.csv")
print(per.to_string())
print("total fungal (any identity):", int(per.fungal_any_identity.sum()), "of", int(per.reads.sum()))
print(R[R.cat == "Fungi"][["sample", "genus", "ident", "qcov"]].round(3).to_string(index=False))

# fungal phyla in rhizosphere 18S (all reads)
rz = WORK / "rhizo18.fa"
with open(rz, "w") as out:
    for sid in sorted(reads):
        if "_R" in sid and sid.endswith("_18S"):
            for h, s in reads[sid][:a.limit]:
                out.write(f">{h}\n{s}\n")
Rz = map_and_assign(rz, ref, tax, WORK, "rhizo18")
fz = Rz[Rz.cat_t == "Fungi"]
print("\nRhizosphere fungal reads by phylum:")
print(fz.hdr.str.split("|").str[8].value_counts().to_string())

# primer sites: most common 22-nt read ends, both orientations
def rc(s): return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
ends = Counter()
for l in open(g18):
    if not l.startswith(">"):
        s = l.strip(); ends[s[:22]] += 1; ends[rc(s)[:22]] += 1
print("\nMost common 22-nt read ends:", ends.most_common(6))
