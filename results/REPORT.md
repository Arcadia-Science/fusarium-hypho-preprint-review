# Reanalysis of the deposited amplicon reads for Abeysinghe et al. 2026

Preprint: bioRxiv [10.64898/2026.11.22.768452](https://doi.org/10.64898/2026.11.22.768452) (CC BY-NC-ND; cited only, no content reproduced).
Data: De la Vega & Abeysinghe 2026, figshare [10.6084/m9.figshare.32896301](https://doi.org/10.6084/m9.figshare.32896301), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: subsampled, classified and summarized per sample; not reviewed or endorsed by the original authors.

## What was analysed
The figshare deposit holds three Nanopore runs (7RHHSH, BJ3GCK, XL27JL): 19 samples, each with one 16S and one 18S file of about 4,900 reads. Every read already has mean quality of at least Q10 and is 400 to 3,000 bp, so the files appear to be filtered before upload. From each file, 1,000 reads were drawn at random. Each read was aligned with minimap2 (map-ont, base-level) to PR2 v5.1 plus NCBI RefSeq 16S, and its best hit was kept when identity was at least 85% over at least 70% of the read. Changing the cutoff to 80% or 90% moved no key share by more than 0.6 percentage points.

The deposited labels are R1 to R3, G1 to G6 (in two runs) and SP11, SP12, SP21, SP22. The preprint describes five replicates each of rhizosphere, first and second baiting generations. No file says which samples belong to which generation, so results below are given per file, under its deposited label.

![Read composition per deposited file](composition_by_sample.png)

Share of each file's 1,000 subsampled reads assigned to each group (minimap2 best hit to PR2 v5.1 plus NCBI RefSeq 16S, at least 85% identity over at least 70% of the read). Labels are the deposited file names, grouped by sequencing run. (a) 16S. "No match" reads form one product of about 500 bp whose closest NCBI entries are labelled PCR-generated artifacts. (b) 18S. Colpodida_X and *Colpoda steinii* are PR2 names; *Colpoda steinii* is an older name for *Paracolpoda steinii*.

## Claim by claim

**Claim: bacteria on baited hyphae converge on *Enterobacter*.** Not supported by the G files. *Enterobacter* is 3.7 to 9.7% of reads in XL27JL G1 to G6 and absent from 7RHHSH G1 to G6, where *Pantoea* is 52 to 57%. Only the SP files are *Enterobacter*-dominated (63 to 88%), and their 18S is 94 to 95% *Paracercomonas*, which looks like a protist culture rather than hyphal tips.

**Most G-file 16S reads are one PCR artifact.** In XL27JL G1 to G6, 78 to 94% of reads match nothing in either reference; in 7RHHSH G1 to G6, 37 to 41%. These reads are about 500 bp, well short of a full-length 27F/1492R amplicon (about 1,500 bp), have 40% GC, and overlap one another across all runs. NCBI BLAST places them nearest entries labelled PCR-generated artifacts (77 to 81% identity), with Enterobacterales 16S next. Emu, the classifier named in the preprint, has no fixed identity floor, so this product could be counted as Enterobacteriaceae. That would be one route to *Enterobacter* dominance; it cannot be confirmed without the authors' Emu output.

**G-file 18S libraries contain almost no *Fusarium* DNA.** At full depth (all 57,898 reads, same method), 24 reads had a fungal best hit (0.04%), 18 at 85% identity or more; only 12 were *Fusarium* or *Gibberella*, and the six 7RHHSH files had none. Samples cut from *Fusarium* hyphae would be expected to be rich in *Fusarium* 18S. Two explanations fit. The samples may not be hyphal tips. Or the 18S primers amplify *Fusarium* poorly: the read ends match the conserved 5' and 3' ends of eukaryotic 18S, but of 276 fungal reads in the rhizosphere subsample, 258 are Basidiomycota and only 1 is Ascomycota, which points to a bias against ascomycetes such as *Fusarium*. Primer-site mismatch could not be tested here because PR2 reference sequences are trimmed short of the primer sites; the primer sequences would settle it.

**Fungal reads in the 18S data.** Fungi are 6.9 to 10.9% of rhizosphere 18S reads here, mostly *Psathyrella* (4.6 to 7.9%) and other Agaricomycetes. A protist-only summary of these files needs fungal reads removed explicitly.

**Claim: a colpodid ciliate, *Paracolpoda steinii*, takes over after baiting.** Supported. Colpodida_X plus *Colpoda steinii* make up 74 to 91% of every G file.

**Claim: *Paracercomonas* is part of the hyphosphere community.** Not found in the G files: 0.0 to 0.1% of every G file, but 94 to 95% of the SP files.

**Claim: *Acanthamoeba* appears after one baiting round and is lost by the next.** Consistent with XL27JL G1 to G3 (6.7 to 9.9%) and G4 to G6 (0.0%), if those are the two generations. That would make three replicates per generation in this run rather than five. 7RHHSH G1 to G6 have no *Acanthamoeba*.

## Limits of this reanalysis
- 1,000 of about 4,900 reads per file; a share's standard error is about 1.5 percentage points at most. The fungal count in the G-file 18S libraries was repeated at full depth (g18_fulldepth_fungal_counts.csv).
- Best-hit assignment, not Emu's model; genus calls such as *Enterobacter* rest on a median identity of 95%, so read them at family level.
- The mapping of deposited labels to generations is unknown; group statistics (alpha, beta diversity, beta-NTI) were not redone.
- The deposit holds reads only, with no consensus sequences, scripts or classifier tables.
