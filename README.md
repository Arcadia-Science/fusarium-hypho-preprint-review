# Review and reanalysis: *Fusarium* hyphosphere protist preprint

Code and results from a critical read of the bioRxiv preprint
**"Hyphosphere Hunting Grounds: Fungal Hyphae Guide a Protist Predator to its Bacterial Prey"**
(Abeysinghe et al. 2026, [doi:10.64898/2026.11.22.768452](https://doi.org/10.64898/2026.11.22.768452)),
including a reanalysis of the amplicon reads the authors deposited on figshare
([doi:10.6084/m9.figshare.32896301](https://doi.org/10.6084/m9.figshare.32896301)).

## Main findings

The full write-up is in [`results/REPORT.md`](results/REPORT.md).

- **Motility statistics, in general terms** (`statistics_checks.py`, generic parameters only). A 45° null can't separate guidance from confinement in a water film along a fibre: confinement alone gives a few degrees (check 3). MSD exponents fitted over different lag windows aren't comparable, and one pooled fit over straight tracks of different speeds gives α ≈ 1 instead of 2 (checks 2 and 4). With a handful of tracks or replicates per group, Mann-Whitney p-values have high floors (check 1).
- **Deposited reads vs the paper.** The deposit holds 19 samples labelled R1–R3, G1–G6 (in two runs) and SP11–SP22, not the 5 rhizosphere, 5 G1 and 5 G2 samples described.
  - *Enterobacter* dominates only the SP files.
  - The G-file 16S libraries are mostly one ~500 bp product whose closest NCBI matches are PCR artifacts, or are *Pantoea*.
  - *Paracercomonas* appears only in the SP files.
- **Almost no *Fusarium* in "hyphal tip" 18S.** Of 57,898 G-file reads, 24 have a fungal best hit and 12 are *Fusarium*. This may be primer bias: rhizosphere fungal reads are 258 of 276 Basidiomycota and 1 Ascomycota.
- **What holds up.** A colpodid close to *Paracolpoda steinii* is 74–91% of every G file.

## Layout

```
analysis/
  common.py                   read the figshare zips, build the reference, map, assign taxa
  reclassify_reads.py         1,000 reads per file -> sample_composition.csv, composition_by_sample.png,
                              robustness_identity_cutoffs.csv
  fungal_check_fulldepth.py   all G-file 18S reads -> g18_fulldepth_fungal_counts.csv, primer-bias checks
  statistics_checks.py        Mann-Whitney p floors, MSD and alignment simulations (numpy only, seconds)
results/
  REPORT.md                   claim-by-claim comparison with the preprint
  sample_composition.csv      one row per file: QC and genus-group shares (16S and 18S)
  g18_fulldepth_fungal_counts.csv
  robustness_identity_cutoffs.csv
  composition_by_sample.png
environment.yml
```

## Reproducing

1. Create the environment: `conda env create -f environment.yml && conda activate hypho-review`.
2. Download the three FASTQ zips from figshare 32896301 into a folder, say `data/`.
3. Download the references:
   - PR2 v5.1: `https://github.com/pr2database/pr2database/releases/download/v5.1.0.0/pr2_version_5.1.0_SSU_taxo_long.fasta.gz`
   - NCBI RefSeq Targeted Loci 16S: `https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz` and `.../Archaea/archaea.16SrRNA.fna.gz`
4. Run, from the repository root:

```bash
python analysis/statistics_checks.py
cd analysis
python reclassify_reads.py      --data ../data --pr2 PR2 --bac16s BAC --arc16s ARC --out ../results --work ../work
python fungal_check_fulldepth.py --data ../data --pr2 PR2 --bac16s BAC --arc16s ARC --out ../results --work ../work
```

Each mapping script takes about 25–30 minutes on 2 CPUs. Subsampling uses seed 42, so results should match the committed tables, apart from ties in best-hit order.

## Method in brief

- **Filtering:** mean Q ≥ 10 and 400–3,000 bp. Every deposited read already passes, so the uploaded files appear to be filtered.
- **Subsampling:** 1,000 random reads per file.
- **Mapping:** `minimap2 -x map-ont -c --secondary=no` against PR2 v5.1 plus NCBI RefSeq 16S, keeping each read's best hit.
- **Assignment:** a hit counts at ≥ 85% identity over ≥ 70% of the read. Key shares move by at most 0.6 percentage points at 80% or 90%.
- **The artifact reads:** checked for mutual overlap with `minimap2 -x ava-ont`, and three representatives were BLASTed against NCBI core_nt.

## Limitations

- Best-hit assignment is not the authors' classifier (Emu), so genus calls are best read at family level.
- Deposited labels can't be mapped to the paper's groups, so the group statistics (diversity, β-NTI) were not redone.
- Primer match to *Fusarium* couldn't be tested: PR2 sequences are trimmed short of the primer sites, and the primer sequences aren't available.
- The statistics checks use generic parameters, not values from the preprint. The authors' tracking data are not posted, so their tracks were not reanalysed.

## Data sources and licensing

| Source | License / terms | How it is used here |
|---|---|---|
| Preprint text and figures | CC BY-NC-ND 4.0 (bioRxiv) | Cited only, by claim. No figures, figure-derived values, text or numbers from the preprint are reproduced or analysed |
| Amplicon reads, figshare 32896301 (De la Vega & Abeysinghe 2026, [doi:10.6084/m9.figshare.32896301](https://doi.org/10.6084/m9.figshare.32896301)) | CC BY 4.0 | Reanalysed with attribution; derived tables and figure included. Reads not copied here because of their size; download from figshare |
| PR2 v5.1 (Guillou et al. 2013, *Nucleic Acids Res* 41:D597) | MIT | Not redistributed; downloaded by the user |
| NCBI RefSeq Targeted Loci 16S | NCBI public data | Not redistributed; downloaded by the user |

**Attribution for the derived results.** The tables and figure in `results/` are adapted from "A New Dimension of Cross-Kingdom Interaction in the Hyphosphere" by Esau De la Vega and Gayan Abeysinghe, figshare, [doi:10.6084/m9.figshare.32896301](https://doi.org/10.6084/m9.figshare.32896301), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: reads were subsampled, classified against PR2 and NCBI 16S, and summarized per sample. The original authors have not reviewed or endorsed this reanalysis.

Not included on purpose: the preprint PDF, supplement, figures and text (CC BY-NC-ND does not allow adapted versions), and the raw reads and reference databases (size; downloaded by the scripts' user).
