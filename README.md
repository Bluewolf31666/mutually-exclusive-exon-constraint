# Data and code: use and constraint of mutually exclusive exons

[![DOI](https://img.shields.io/badge/DOI-10.21203%2Frs.3.rs--12244768%2Fv1-0f7c7c)](https://doi.org/10.21203/rs.3.rs-12244768/v1)
[![Dataset DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.25781229-0f7c7c)](https://doi.org/10.5281/zenodo.25781229)
[![GitHub release](https://img.shields.io/github/v/release/Bluewolf31666/mutually-exclusive-exon-constraint?label=release&color=0f7c7c)](https://github.com/Bluewolf31666/mutually-exclusive-exon-constraint/releases/tag/v1.0.0)
[![Website](https://img.shields.io/badge/website-bluewolf31666.github.io-0f7c7c)](https://bluewolf31666.github.io/mutually-exclusive-exon-constraint/)
[![Licenses](https://img.shields.io/badge/licenses-CC%20BY%204.0%20%C2%B7%20CC%20BY--NC%204.0%20%C2%B7%20MIT-5f7384)](LICENSE.md)

Tables and scripts for the paper "Within human genes, the more-used exon of a mutually exclusive pair evolves under stronger constraint".

- Author: Hyeon Ho Choi, Independent researcher, Incheon, Republic of Korea. ORCID [0000-0003-4248-4587](https://orcid.org/0000-0003-4248-4587)
- Preprint: Choi HH (2026). Within human genes, the more-used exon of a mutually exclusive pair evolves under stronger constraint. *Research Square* preprint, posted 31 December 2026. https://doi.org/10.21203/rs.3.rs-12244768/v1
- Data and code DOI: [10.5281/zenodo.25781229](https://doi.org/10.5281/zenodo.25781229) (version 1.0.0). Dataset citation details are in `CITATION.cff`
- Project website: [bluewolf31666.github.io/mutually-exclusive-exon-constraint](https://bluewolf31666.github.io/mutually-exclusive-exon-constraint/) — overview, an interactive table of the 124 pairs, figures and reproducibility details
- Related files: main text, Supplementary Information, Supplementary Tables S1-S6

## Recompute the results

Tested with Python 3.13 and the package versions in `requirements.txt`. No data download is needed. The two scripts take about a minute.

    python -m venv .venv && source .venv/bin/activate
    pip install -r requirements.txt
    python code/make_supplement.py
    python code/make_figures.py

Results are written to `output/`:

| File in output/ | Item in the paper |
| --- | --- |
| figure1_twin_exon_use.png to figure4_PHKB.png | Figures 1 to 4 |
| figureS1_phyloP_without_genes.png, figureS2_divergence_checks.png | Figures S1 and S2 |
| Supplementary_Tables_S1-S6.xlsx | Tables S1 to S6 (the published copy is in `supplement/`) |

With these versions the figures match the published ones pixel by pixel. Other versions may shift the lettering slightly.

Both scripts also take a data folder and an output folder as arguments. `code/mxe_stats.py` holds the paired model and the gene resampling. Resampling uses a fixed seed. Table S6 and the joined-exon values in Table S3 are records and are not recomputed.

## Conventions

- Coordinates are GRCh38, 1-based and inclusive.
- Twin A (also `x`) is the exon with the lower genomic coordinate, twin B (also `y`) the other.
- A share is the fraction of reads for either twin that carry twin A, from 0 to 1.
- `obs`/`ox` are observed and `exp`/`ex` expected variant counts. Expected counts are relative: only the ratio between twins has meaning.

## data/

| File | Content |
| --- | --- |
| swap_pairs.csv | The 124 pairs: coordinates, annotation, GTEx junction and pext shares, ClinVar counts |
| conservation_by_pair.csv | 99 pairs: shares, variant counts, Nei-Gojobori counts, phyloP and phastCons means |
| codeml_by_pair.csv | codeml M0 estimates by pair. Suffixes: main (F3x4), F1x4, tree2 (other order of cow, dog, horse), kfix (fixed kappa) |
| codeml_raw.csv | The same estimates by exon, before pairs with dS above 10 are left out (`d`: twin; `v`: setting) |
| codeml_joined_exons.csv | codeml on exons joined into one alignment |
| codeml_alignments.fasta, .json | Codon alignments, human and up to nine mammals, from NCBI RefSeq transcripts |
| exon_sequences.json | Human exon sequences in transcript direction, with the start of the first full codon |
| phyloP100way_by_exon.json, phyloP470way_by_exon.json, phastCons100way_by_exon.json | UCSC scores by base, in order of genomic coordinate for both strands |
| paired_coding_variants_by_cpg.csv | gnomAD v4.1 missense and synonymous counts, by CpG stratum |
| paired_missense_by_conserved_residue.csv | Missense counts at residues conserved or changed among mammals |
| paired_splice_variants.csv | Splice-site variant counts, LOEUF below 0.6 |
| why_tests_by_pair.csv | Missense counts by AlphaMissense class and by residue shared between twins |
| vastdb_swap_pairs.csv | Mean VastDB shares by sample group |
| swap_pairs_new_data.csv | Shares from public short-read and long-read data outside GTEx |
| long_read_check.csv | ENCODE PacBio read counts by tissue |
| second_phkb_scan.csv, second_phkb_disease_tissue.csv | Screen for the PHKB pattern, and the affected tissue assigned to each gene |

## original_scripts/

The scripts that built these tables from the public sources, kept as a record. They read intermediate files from temporary folders (`/tmp/...`) and from a working folder written here as `PROJECT/`, and do not run on their own. Settings are described in the main text and the Supplementary Methods.

| Script | Step |
| --- | --- |
| exons.py, swap_pipeline.py | Exons, pairs, exon use, annotation and ClinVar counts |
| fetch.py, export_counts_by_cpg.py | gnomAD variants, and observed and expected counts by CpG stratum |
| homolog.py | Protein identity and shared residues between twins |
| lr.py, lr_count.py | ENCODE long-read counts |
| paired_test.py, why_test.py, why_brain_and_patient_search.py | Paired models of human variants |
| vastdb_check.py | Shares from VastDB |
| orthologs_extract.py, conservation_and_interaction.py, codeml_check.py | Mammalian sequences, alignments, Nei-Gojobori counts and codeml |
| bigwig_scores.py, phylop_leave_out.py | phyloP and phastCons scores, and the check without influential genes |
| second_phkb_scan.py, second_phkb_filter.py | Screen for the PHKB pattern |
| role_test.py | Splice-site variants in exons outside the pairs (not part of the paper) |

## Sources and terms

The licence of each file is in `LICENSE.md`: CC BY-NC 4.0 for tables that hold VastDB values, CC BY 4.0 for the other data, MIT for the code.

| Source | Used for | Terms |
| --- | --- | --- |
| GTEx v10 | Junction shares | Open. Requires the acknowledgement below and the release number |
| gnomAD v4.1 | Variant counts, LOEUF, pext | CC0. Do not attempt to re-identify individuals |
| VastDB | Shares, as means over samples | Article under CC BY-NC 4.0. No separate licence for the database was found |
| recount3 | Short-read shares outside GTEx | Public domain |
| ENCODE | Long-read counts | Open for unrestricted use |
| UCSC Genome Browser | phyloP and phastCons scores | Free for any use. Credit UCSC |
| NCBI RefSeq, ClinVar (21 December 2026) | Sequences, classifications | No NCBI restriction on use or distribution |
| AlphaMissense | Variant counts by score class | CC BY 4.0 |

Annotation: MANE v1.5, GENCODE v50. Divergence: codeml, PAML 4.10.10.

GTEx acknowledgement: The Genotype-Tissue Expression (GTEx) Project was supported by the Common Fund of the Office of the Director of the National Institutes of Health, and by NCI, NHGRI, NHLBI, NIDA, NIMH, and NINDS. The data used for the analyses described in this manuscript were obtained from the GTEx Portal on 12/25/26 (release v10, dbGaP accession number phs000424.v10.p2).

Junction table: `GTEx_Analysis_2022-06-06_v10_STARv2.7.10a_junctions.gct` (name stored in the downloaded file), obtained 25 December 2026.

## Citation

> Choi HH (2026). Within human genes, the more-used exon of a mutually exclusive pair evolves under stronger constraint. Research Square preprint. https://doi.org/10.21203/rs.3.rs-12244768/v1

Data and code (version 1.0.0):

> Choi HH (2026). Data and code for: Within human genes, the more-used exon of a mutually exclusive pair evolves under stronger constraint (Version 1.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25781229
