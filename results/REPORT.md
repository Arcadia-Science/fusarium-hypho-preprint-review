# Reanalysis of the deposited amplicon reads for Abeysinghe et al. 2026

Preprint: bioRxiv [10.64898/2026.11.22.768452](https://doi.org/10.64898/2026.11.22.768452) (CC BY-NC-ND; cited only, no content reproduced).
Data: De la Vega & Abeysinghe 2026, figshare [10.6084/m9.figshare.32896301](https://doi.org/10.6084/m9.figshare.32896301), used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes made: subsampled, classified and summarized per sample; not reviewed or endorsed by the original authors.

We thank the authors for making their reads openly available, which made this reanalysis possible. What follows is our reading of the deposited files with one classification method. It may differ from the authors' results for reasons we can't see from the deposit alone, and we've listed the questions we would most like to ask them.

## Strengths
- **A clear, testable hypothesis.** The preprint asks whether fungal hyphae shape where a protist predator meets its bacterial prey, a cross-kingdom interaction in soil that is hard to study and makes specific predictions.
- **Open data under a permissive license.** The reads are on figshare under CC BY 4.0, per sample and per marker, so the results can be checked independently. Many amplicon studies share only summary tables or nothing.
- **The central protist result holds up.** A colpodid ciliate is 71 to 91% of the 18S reads in every one of the twelve G files, across two sequencing runs. Moving the identity cutoff from 85% to 80% or 90% changed no key share by more than 0.6 percentage points.
- **Consistent replicates.** Files that look like replicates agree closely: *Paracercomonas* is 94 to 95% of SP 18S reads, and *Pantoea* is 52 to 57% of 7RHHSH G 16S reads.
- **Full-length markers for both kingdoms.** Both 16S and 18S were sequenced as long Nanopore amplicons, and every deposited read is at least Q10. Long reads can resolve taxa more finely than the short single-region amplicons common in soil surveys.
- **The 18S assay picks up soil eukaryotes broadly.** The rhizosphere 18S files contain protists and fungi (*Psathyrella* and other Agaricomycetes), so the assay is not limited to one group.

## What was analysed
The figshare deposit holds three Nanopore runs (7RHHSH, BJ3GCK, XL27JL): 19 samples, each with one 16S and one 18S file of about 4,900 reads (one file has 3,484). Every read already has mean quality of at least Q10 and is 400 to 3,000 bp, so the files appear to be filtered before upload. From each file, 1,000 reads were drawn at random. Each read was aligned with minimap2 (map-ont, base-level) to PR2 v5.1 plus NCBI RefSeq 16S, and its best hit was kept when identity was at least 85% over at least 70% of the read. Changing the cutoff to 80% or 90% moved no key share by more than 0.6 percentage points.

The deposited labels are R1 to R3, G1 to G6 (in two runs) and SP11, SP12, SP21, SP22. The preprint describes five replicates each of rhizosphere, first and second baiting generations. We couldn't tell from the files which samples belong to which generation, so results are given per file, under its deposited label.

![Read composition per deposited file](composition_by_sample.png)

Share of each file's 1,000 subsampled reads assigned to each group (minimap2 best hit to PR2 v5.1 plus NCBI RefSeq 16S, at least 85% identity over at least 70% of the read). Labels are the deposited file names, grouped by sequencing run. (a) 16S. "Unmatched ~500 bp product" reads match neither reference; they overlap one another as a single product. (b) 18S. Colpodida_X and *Colpoda steinii* are PR2 names; *Colpoda steinii* is an older name for *Paracolpoda steinii*.

## Observations

**A colpodid ciliate dominates the G files.** Colpodida_X plus *Colpoda steinii* make up 71 to 91% of every G file, in line with the preprint's report that a colpodid ciliate, *Paracolpoda steinii*, takes over after baiting.

***Acanthamoeba* in one set of G files only.** *Acanthamoeba* is 6.7 to 9.9% of XL27JL G1 to G3 and absent from XL27JL G4 to G6, which would fit the preprint's description of *Acanthamoeba* appearing after one baiting round and declining by the next, if those files are the two generations. In that case this run would hold three replicates per generation. 7RHHSH G1 to G6 contain no *Acanthamoeba*.

**Bacterial composition of the G files.** In our classification, *Enterobacter* is 3.7 to 9.7% of reads in XL27JL G1 to G6 and is not detected in 7RHHSH G1 to G6, where *Pantoea* is 52 to 57%. The four SP files are 63 to 88% *Enterobacter*, and their 18S is 94 to 95% *Paracercomonas*. The preprint reports *Enterobacter* dominance on baited hyphae; we may be missing how the files map to its samples.

**An unmatched ~500 bp product in the 16S files.** In XL27JL G1 to G6, 78 to 94% of 16S reads match neither reference; in 7RHHSH G1 to G6, 37 to 41%. These reads are about 500 bp, shorter than a full-length 27F/1492R amplicon (about 1,500 bp), have 40% GC, and overlap one another across runs, so they appear to be one product. Their closest NCBI BLAST matches (three representatives checked) are entries described as PCR-generated artifacts, at 77 to 81% identity, followed by Enterobacterales 16S. Classifiers without a fixed identity floor, such as Emu, may place such reads in Enterobacteriaceae, which could account for some difference between our numbers and the preprint's.

**Few *Fusarium* reads in the G-file 18S libraries.** At full depth (all 57,898 reads, same method), 24 reads had a fungal best hit (0.04%), 18 at 85% identity or more; 12 were *Fusarium* or *Gibberella*, and the six 7RHHSH files had none. We expected more *Fusarium* 18S in samples taken from *Fusarium* hyphae. One likely explanation is primer bias: of 276 fungal reads in the rhizosphere subsample, 258 are Basidiomycota and 1 is Ascomycota, which suggests these primers amplify ascomycetes such as *Fusarium* poorly. We couldn't test primer-site matching directly because PR2 reference sequences are trimmed short of the primer sites.

**Fungal reads in the rhizosphere 18S files.** Fungi are 6.9 to 10.9% of rhizosphere 18S reads, mostly *Psathyrella* (4.6 to 7.9%) and other Agaricomycetes. Any protist-only summary of these files would need fungal reads removed.

## Questions for the authors
- Which deposited files correspond to the rhizosphere, first and second generation samples, and what are the SP samples?
- What are the 18S primer sequences, and do they match *Fusarium* 18S?
- Is the ~500 bp 16S product known to them, and how was it classified?
- Could the classifier output (Emu tables) be shared, so the two analyses can be compared directly?

## Limits of this reanalysis
- 1,000 of about 4,900 reads per file; a share's standard error is about 1.5 percentage points at most. The fungal count in the G-file 18S libraries was repeated at full depth (g18_fulldepth_fungal_counts.csv).
- Best-hit assignment, not Emu's model; genus calls such as *Enterobacter* rest on a median identity of 95%, so read them at family level.
- The mapping of deposited labels to generations is unknown; group statistics (alpha, beta diversity, beta-NTI) were not redone.
- Only three of the unmatched 16S reads were checked by BLAST.
