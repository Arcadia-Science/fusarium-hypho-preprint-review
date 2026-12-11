"""Shared helpers: read the figshare zips, build the reference, map with minimap2, assign taxa."""
import gzip
import os
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

PAF_COLS = ["q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "nm", "bl", "mapq"]


def parse_name(name):
    """'XL27JL_10_R118S.fastq' -> ('XL27JL', 'R1', '18S'); '7RHHSH_1_18SG1.fastq' -> ('7RHHSH', 'G1', '18S')."""
    run, _, rest = os.path.basename(name)[:-6].split("_", 2)
    if rest[:3] in ("16S", "18S"):
        return run, rest[3:], rest[:3]
    return run, rest[:-3], rest[-3:]


def mean_q(q):
    """Mean Phred quality, averaged as error probabilities."""
    q = np.frombuffer(q.encode(), dtype=np.uint8).astype(float) - 33
    return -10 * np.log10(np.mean(10 ** (-q / 10)))


def read_figshare(data_dir):
    """Reads kept per sample (mean Q >= 10, 400-3,000 bp) and a QC table."""
    reads, qc = {}, []
    for z in sorted(Path(data_dir).glob("*.zip")):
        with zipfile.ZipFile(z) as zf:
            for n in zf.namelist():
                if not n.endswith(".fastq"):
                    continue
                run, label, gene = parse_name(n)
                sid = f"{run}_{label}_{gene}"
                lines = zf.read(n).decode().splitlines()
                kept = []
                for i in range(0, len(lines) - 3, 4):
                    s, q = lines[i + 1].strip(), lines[i + 3].strip()
                    if 400 <= len(s) <= 3000 and mean_q(q) >= 10:
                        kept.append((f"{sid}_{i // 4 + 1}", s))
                reads[sid] = kept
                lens = np.array([len(s) for _, s in kept])
                qc.append(dict(sample=sid, run=run, label=label, gene=gene, reads_raw=len(lines) // 4,
                               reads_kept=len(kept), median_read_len=int(np.median(lens)),
                               pct_reads_under_1000bp=round(100 * np.mean(lens < 1000), 1)))
    return reads, pd.DataFrame(qc)


def _fasta_records(path):
    with gzip.open(path, "rt") as fh:
        hdr, seq = None, []
        for line in fh:
            if line.startswith(">"):
                if hdr:
                    yield hdr, "".join(seq)
                hdr, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
        if hdr:
            yield hdr, "".join(seq)


def classify(src, hdr):
    """Category and genus from a PR2 or NCBI 16S header."""
    if src == "NCBI16S":
        return "Bacteria/Archaea", hdr.split(" ", 1)[1].split()[0].strip("[]")
    f = hdr.split("|")
    organelle, domain = f[2], f[4]
    genus = f[11] if len(f) > 11 else "NA"
    if organelle and organelle != "nucleus":
        return f"organelle ({organelle})", genus
    if domain in ("Bacteria", "Archaea"):
        return "Bacteria/Archaea", genus
    lineage = "|".join(f[4:])
    if "Fungi" in lineage:
        return "Fungi", genus
    if "Metazoa" in lineage:
        return "Metazoa", genus
    if "Streptophyta" in lineage or "Embryophyceae" in lineage:
        return "Plants", genus
    return "Protist", genus


def build_reference(pr2_gz, bac_gz, arc_gz, work):
    """Combined FASTA (short ids) plus a taxonomy table indexed by id."""
    comb, rows, i = Path(work) / "combined.fa", [], 0
    with open(comb, "w") as out:
        for src, path in (("PR2", pr2_gz), ("NCBI16S", bac_gz), ("NCBI16S", arc_gz)):
            for hdr, seq in _fasta_records(path):
                out.write(f">r{i}\n{seq}\n")
                rows.append((f"r{i}", src, hdr))
                i += 1
    tax = pd.DataFrame(rows, columns=["rid", "src", "hdr"])
    tax[["cat", "genus"]] = [classify(s, h) for s, h in zip(tax.src, tax.hdr)]
    return comb, tax.set_index("rid")


def map_and_assign(fasta, reference, tax, work, tag, threads=None, min_ident=0.85, min_cov=0.7):
    """minimap2 map-ont with base-level alignment; best hit per read; thresholds as in the report."""
    paf = Path(work) / f"{tag}.paf"
    threads = threads or os.cpu_count()
    subprocess.run(f"minimap2 -x map-ont -c --secondary=no -K 5M -t {threads} {reference} {fasta} > {paf}",
                   shell=True, check=True)
    hits = pd.read_csv(paf, sep="\t", header=None, usecols=range(12), names=PAF_COLS)
    hits = hits.sort_values("nm", ascending=False).drop_duplicates("q")
    hits["ident"] = hits.nm / hits.bl
    hits["qcov"] = (hits.qe - hits.qs) / hits.qlen
    hits = hits.join(tax[["cat", "genus", "hdr"]], on="t")
    names = [l[1:].strip() for l in open(fasta) if l.startswith(">")]
    R = pd.DataFrame({"q": names})
    R["sample"] = R.q.str.rsplit("_", n=1).str[0]
    R["gene"] = R["sample"].str[-3:]
    R = R.merge(hits[["q", "ident", "qcov", "cat", "genus", "hdr"]], on="q", how="left")
    ok = (R.ident >= min_ident) & (R.qcov >= min_cov)
    R["cat_t"] = np.where(R.ident.isna(), "no hit", np.where(ok, R.cat, "below threshold"))
    R["genus_t"] = np.where(ok, R.genus, R.cat_t)
    return R
