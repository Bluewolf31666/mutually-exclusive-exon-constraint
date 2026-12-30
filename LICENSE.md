# Licences

This repository holds parts under three licences.

| Part | Files | Licence |
| --- | --- | --- |
| Tables that hold VastDB values | `data/vastdb_swap_pairs.csv`, `data/conservation_by_pair.csv`, `data/codeml_by_pair.csv`, `data/paired_coding_variants_by_cpg.csv`, `data/paired_missense_by_conserved_residue.csv`, `data/second_phkb_scan.csv`, and `supplement/Supplementary_Tables_S1-S6.xlsx` | [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) |
| Other data | All other files in `data/` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Code | `code/`, `original_scripts/` | MIT, text in `LICENSE-MIT.txt` |
| Project website | `docs/` | Mixed: HTML, CSS, JavaScript, SVG and website files under MIT; page text and figures under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); `docs/pairs.json` and the embedded table data under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) |

In `docs/`, the project website follows the same split: HTML, CSS, JavaScript and SVG (`docs/index.html`, `docs/assets/favicon.svg`, `docs/build_pairs.py`, `docs/robots.txt`, `docs/sitemap.xml`, `docs/.nojekyll`) are under MIT; `docs/pairs.json` and the table embedded in `docs/index.html`, which join `data/swap_pairs.csv` with the VastDB-based `data/conservation_by_pair.csv` and `data/codeml_by_pair.csv`, are under CC BY-NC 4.0; and the page text and figures (`docs/assets/figures/`, `docs/assets/og-image.png`) are under CC BY 4.0.

The first group holds means over samples computed from VastDB, not the VastDB tables. The VastDB article (Tapial et al. 2017, doi:10.1101/gr.220962.117) is under CC BY-NC 4.0. We found no separate licence for the database itself, so the non-commercial licence is a cautious choice made here and not a term stated by VastDB for its data.
