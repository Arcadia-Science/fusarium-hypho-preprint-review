# Reanalysis of deposited amplicon reads: *Fusarium* hyphosphere preprint

Code and results from our reading of the bioRxiv preprint
**"Hyphosphere Hunting Grounds: Fungal Hyphae Guide a Protist Predator to its Bacterial Prey"**
(Abeysinghe et al. 2026, [doi:10.64898/2026.11.22.768452](https://doi.org/10.64898/2026.11.22.768452)).
The analysis uses only the amplicon reads the authors shared openly on figshare
([doi:10.6084/m9.figshare.32896301](https://doi.org/10.6084/m9.figshare.32896301), CC BY 4.0). We thank them for sharing the data.

**Contributors:** Cameron MacQuarrie (Arcadia Science), with analysis code written and run with Claude Opus 5.5 (Anthropic).

We share this in the spirit of open science. When authors share their data, others can look at it closely, comment publicly and build on it. That kind of open exchange helps the whole community strengthen the science, and we hope this reanalysis is useful to the authors and to other readers.

## Summary of observations

The full write-up, including questions for the authors, is in [`results/REPORT.md`](results/REPORT.md). These are observations from one classification method applied to the deposited files. The authors may have context we don't, especially on how the files map to the samples in the preprint.

**Strengths**
- **A clear, testable hypothesis** about whether fungal hyphae shape where a protist predator meets its bacterial prey.
- **Open data.** Per-sample 16S and 18S reads are shared under CC BY 4.0, which made this check possible.
- **The colpodid ciliate result reproduces.** A colpodid close to *Paracolpoda steinii* is 71–91% of every G file in both runs, and the result holds at identity cutoffs from 80% to 90%.
- **Consistent replicates** and **full-length Nanopore amplicons** for both markers, all reads at least Q10.

**Open points**
- **Sample labels.** The deposit holds 19 samples labelled R1–R3, G1–G6 (in two runs) and SP11–SP22. We couldn't tell which files correspond to which baiting generation.
- **Bacterial composition differs from what we expected.** In our classification:
  - *Enterobacter* is most abundant in the SP files.
  - One set of G-file 16S libraries is mostly *Pantoea*.
  - The other is mostly an unmatched ~500 bp product.
- **Few *Fusarium* reads in G-file 18S.** Of 57,898 reads, 24 have a fungal best hit and 12 are *Fusarium*. Primer bias against ascomycetes is a likely explanation: rhizosphere fungal reads are 258 of 276 Basidiomycota and 1 Ascomycota.

## Layout

```
analysis/
  common.py                   read the figshare zips, build the reference, map, assign taxa
  reclassify_reads.py         1,000 reads per file -> sample_composition.csv, composition_by_sample.png,
                              robustness_identity_cutoffs.csv
  fungal_check_fulldepth.py   all G-file 18S reads -> g18_fulldepth_fungal_counts.csv, primer-bias checks
results/
  REPORT.md                   observations, questions for the authors, limits
  sample_composition.csv      one row per file: QC and genus-group shares (16S and 18S)
  g18_fulldepth_fungal_counts.csv
  robustness_identity_cutoffs.csv
  composition_by_sample.png
environment.yml
LICENSE                       MIT (code)
```

## Reproducing

1. Create the environment: `conda env create -f environment.yml && conda activate hypho-review`.
2. Download the three FASTQ zips from figshare 32896301 into a folder at the repository root, say `data/`.
3. Download the references into, say, `refs/`:
   - PR2 v5.1: `https://github.com/pr2database/pr2database/releases/download/v5.1.0.0/pr2_version_5.1.0_SSU_taxo_long.fasta.gz`
   - NCBI RefSeq Targeted Loci 16S: `https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz` and `https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Archaea/archaea.16SrRNA.fna.gz`
4. Run:

```bash
cd analysis
REFS="--pr2 ../refs/pr2_version_5.1.0_SSU_taxo_long.fasta.gz --bac16s ../refs/bacteria.16SrRNA.fna.gz --arc16s ../refs/archaea.16SrRNA.fna.gz"
python reclassify_reads.py       --data ../data $REFS --out ../results --work ../work
python fungal_check_fulldepth.py --data ../data $REFS --out ../results --work ../work
```

Each mapping script takes about 25–30 minutes on 2 CPUs. `fungal_check_fulldepth.py --limit 30` runs a quick test on 30 reads per file. Subsampling uses seed 42, so results should match the committed tables, apart from ties in best-hit order.

## Method in brief

The analysis code was written and run with Claude Opus 5.5 (Anthropic).


- **Filtering:** mean Q ≥ 10 and 400–3,000 bp. Every deposited read already passes, so the uploaded files appear to be filtered.
- **Subsampling:** 1,000 random reads per file.
- **Mapping:** `minimap2 -x map-ont -c --secondary=no` against PR2 v5.1 plus NCBI RefSeq 16S, keeping each read's best hit.
- **Assignment:** a hit counts at ≥ 85% identity over ≥ 70% of the read. Key shares move by at most 0.6 percentage points at 80% or 90%.
- **Unmatched 16S reads:** checked for mutual overlap with `minimap2 -x ava-ont`, and three representatives were BLASTed against NCBI core_nt.

## Limitations

- Best-hit assignment differs from the authors' classifier (Emu), so genus calls are best read at family level.
- We couldn't map deposited labels to the preprint's groups, so group statistics (diversity, β-NTI) were not redone.
- Primer match to *Fusarium* couldn't be tested: PR2 sequences are trimmed short of the primer sites, and we don't have the primer sequences.
- Only three unmatched 16S reads were checked by BLAST.

## Data sources and licensing

| Source | License / terms | How it is used here |
|---|---|---|
| Preprint text and figures | CC BY-NC-ND 4.0 (bioRxiv) | Cited only. No figures, figure-derived values or text from the preprint are reproduced or analysed |
| Amplicon reads, figshare 32896301 (De la Vega & Abeysinghe 2026) | CC BY 4.0 | Reanalysed with attribution; derived tables and figure included. Reads not copied here because of their size |
| PR2 v5.1 (Guillou et al. 2013, *Nucleic Acids Res* 41:D597) | MIT | Not redistributed; downloaded by the user |
| NCBI RefSeq Targeted Loci 16S | Public NCBI data | Not redistributed; downloaded by the user |

**This repository's license.** Code in `analysis/` is under the MIT license (see [`LICENSE`](LICENSE)). The tables, figure and report in `results/` are adaptations of CC BY 4.0 data and are shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

**Attribution for the derived results.** The tables and figure in `results/` are adapted from "A New Dimension of Cross-Kingdom Interaction in the Hyphosphere" by Esau De la Vega and Gayan Abeysinghe, figshare, [doi:10.6084/m9.figshare.32896301](https://doi.org/10.6084/m9.figshare.32896301), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: reads were subsampled, classified against PR2 and NCBI 16S, and summarized per sample. The original authors have not reviewed or endorsed this reanalysis.
