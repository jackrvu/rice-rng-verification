# rice-rng-verification

**Analysis by Jack Vu, Rice University**

Do numbers in published figures match the output of a random number generator? These are reproducible checks of three papers with Rice University authors.

**A match is not a finding of fabrication, misconduct or intent.** It does not show who produced the numbers, how or why, or that a paper's findings are wrong. There may be explanations the published files do not show.

| Paper | Result | Report |
|---|---|---|
| Zhou et al., *Nature* 2019, Ext. Data Figs. 2a and 7 | **All 1,920** resistance values below 37 K match MATLAB `randn` output to all 8 decimals. Their temperatures equal readings from the 300 K end of the same column, minus 263 K. In Fig. 7's data, the 24- and 48-second sheets are identical; no generator match was found in that file. | [PDF](reports/nature_2019.pdf) |
| Escobar et al., *Neural Development* 2024, Fig. 3e and Supp. Figs. 1, 3 | **At least 1,044 of 1,405** plotted correlations match MATLAB `rand`. That includes **all 178 values for pairs of ec5 neurons**, the paper's key group; 30 of those are higher than the random number in their place, many by round amounts. The averages in the text include the generated values. In Supp. Fig. 1, **all three columns for Hydra 5 repeat other animals' values**, some moved by whole steps. Both were already in the 2023 preprint. | [PDF](reports/neural_development_2024.pdf) |
| Donnarumma et al., *Scientific Reports* 2021, Fig. 10c-d | The dots' heights are **one daily value plus numbers from MATLAB's `randn`**, reused across all eight days in each panel. For each day, both panels share the same centre and spread but use different random numbers, so the dots cannot be one set of 30 measured values. The article does not mention added noise. Preprint files show the panels were added during revision, in October 2020. The files do not show why the noise was added. It **makes one of the paper's three main results look far stronger than it is**. On the eight real daily values, the link with maze complexity is borderline (*r* = -0.71, *p* = 0.047) and depends on two days. Separately, the paper's one significance test (*F* = 4.197, *p* < 0.05) does not fit its own Figure 12, which gives *F* of at most 2.88 (*p* = 0.094). | [PDF](reports/scientific_reports_2021.pdf) |

### Other checks

These papers with Rice University authors were flagged elsewhere for repeated or inconsistent content, not for generated numbers. **Most of these could be slips in preparing files or figures.** None shows that a paper's conclusions are wrong. Each report says what was not tested. Rice authors are co-authors on many of them, not always the lead.

| Paper | Result | Report |
|---|---|---|
| Malojirao et al., *Communications Biology* 2025, Figs. 4, 7, 9, S7 | Western blot values for **different proteins share decimal endings, fixed by row**: the sixth row ends in 15689 in all 14 tables tested. Across the file, 60 of 265 values repeat an ending, against at most 5 in 20,000 random trials. In two cell survival experiments, 16 of 20 paired values differ by an exact whole number. | [PDF](reports/hemin_2025.pdf) |
| Ziojła et al., *Nature Communications* 2025, Figs. 2B-D, 3C | The source sheet for one gene comparison **holds a different one** (3,226 of 3,228 genes). The published plot looks right. Eight columns are printed twice in each knockout group. | [PDF](reports/stemcell_2025.pdf) |
| Lee et al., *Nature Communications* 2023, Supp. Fig. 28 | Two implants' recordings **share all eight electrode readings for 118 of 241 hours**. | [PDF](reports/oxygenation_2023.pdf) |
| Cheng et al., *Nature Communications* 2024, Fig. 3a | In the X-ray scan after treatment, **34 readings in a row appear twice**. | [PDF](reports/pfas_2024.pdf) |
| Guo et al., *Nature Communications* 2020, Fig. 3h | In **7 of 23** sets of three, one reading equals the average of the other two. Elsewhere in the file: 2 of 1,671. | [PDF](reports/protac_2020.pdf) |
| Stanford et al., *Science Advances* 2024, Data S8 | **Five pairs of replicates differ by an exact whole number** in one sheet. None do in the other four. | [PDF](reports/prostate_2024.pdf) |
| Zhao et al., *Nature Communications* 2025, Tables S2-S4 | **Three rows of element values are the same in three tables**, though the membranes' spectra differ. | [PDF](reports/nanofiltration_2025.pdf) |
| Fagundes et al., *Psychoneuroendocrinology* 2019, Table 1 | **24 of 26** standard deviations repeat across two different splits of the same people. Recomputed without them, the four significant depression findings hold. | [PDF](reports/psychoneuroendocrinology_2019.pdf) |
| Wu et al., *Nature Communications* 2025, Supp. Fig. S7 | **Two pairs of different membranes show the same spot** (r = 0.99 and 0.88). | [PDF](reports/membranes_2025.pdf) |
| Chen et al., *Science Advances* 2023, Supp. Figs. S5, S28 | Raw and flash-heated samples **share one photograph** (r = 1.00). It seems to belong to the raw sample. | [PDF](reports/battery_2023.pdf) |
| Sahin et al., *Science Advances* 2025, Fig. 5C-D | The radiation-only tumour section is **the same tissue in both panels** (r = 0.93). | [PDF](reports/yttria_2025.pdf) |
| Holcomb et al., *Journal of Neuroinflammation* 2025, Figs. 7, 8 | Close-ups labelled 3 and 35 days after injury **show the same cells** (r = 0.92). | [PDF](reports/neuroinflammation_2025.pdf) |
| Chen et al., *Nanoscale Research Letters* 2016, Supp. Fig. S2 | Two doses **share one cell picture** (r = 1.00). | [PDF](reports/plasmonic_2016.pdf) |

**Authors.** I emailed corresponding authors of the first three papers on 27 December 2026. The authors of the papers under "Other checks" have not yet been contacted.

**Sources.** Every check runs on the paper's own published files, from the journal or from [PubMed Central's open data](https://pmc-oa-opendata.s3.amazonaws.com/). Hashes are below or in `results/`. The dot positions in `data/` were read from those files by `code/extract_dots.py`. [Blacklight](https://blacklight.science) reported the *Nature* resistance match, temperature shift and duplicated sheet, and the [Metascience Observatory](https://metascienceobservatory.org) flagged the other two figures, before these checks; the ten runs in the Hydra recipe test are the Observatory's. [anomalies.io](https://anomalies.io) and [audit.science](https://audit.science) flagged the papers under "Other checks"; each report says what is new. AI tools assisted with the code, checks and drafting.

**Corrections.** If something here is wrong, please open an issue.

## Run

```
pip install -r requirements.txt
cd code
python matlab_rng.py        # generator self-test
python extract_dots.py 13064_2024_194_MOESM4_ESM.pdf RODENT_ARTICLE.pdf   # optional: rebuilds data/
python verify_rodent.py
python trace_rodent.py PREPRINT_V1.pdf PREPRINT_V2.pdf   # both from https://doi.org/10.1101/2020.03.02.967489
python check_rodent_rest.py ARTICLE.pdf SUPPLEMENT.pdf PREPRINT_V1.pdf PREPRINT_V2.pdf   # a few minutes
python scan_rodent_seeds.py 0 499 ARTICLE.pdf SUPPLEMENT.pdf PREPRINT_V1.pdf PREPRINT_V2.pdf   # other seeds and generators; needs gcc
python verify_hydra.py
python verify_hydra_more.py 13064_2024_194_MOESM2_ESM.pdf   # Additional file 2 of the article
python verify_hydra_preprint.py PREPRINT.pdf   # https://doi.org/10.1101/2023.03.19.533365
python verify_nature.py 41586_2019_1486_MOESM4_ESM.xlsx
python verify_nature_ed7.py 41586_2019_1486_MOESM8_ESM.xlsx
python verify_hemin.py 42003_2025_7983_MOESM3_ESM.xlsx PMC12006456.1.pdf   # source data, then article PDF
python verify_grief.py
python verify_probiotic.py 12974_2025_3419_Fig7_HTML.jpg 12974_2025_3419_Fig8_HTML.jpg   # PubMed Central web figures
python verify_images.py DIR     # DIR holds the PDFs named at the top of the script
python verify_sheets.py DIR     # DIR holds the workbooks named in the script
```

| File (not redistributed here) | From | SHA-256 |
|---|---|---|
| `41586_2019_1486_MOESM4_ESM.xlsx` | [Nature article](https://doi.org/10.1038/s41586-019-1486-7) | `2305a6c60b5b18874aeb3af4c0ae698df286268ddaa25b5fb99eea16362e9160` |
| `41586_2019_1486_MOESM8_ESM.xlsx` | [Nature article](https://doi.org/10.1038/s41586-019-1486-7) | `8ca5b96598bb7a0f4e179f7878420ddf172d21eec2ea075fdaded75646a28f38` |
| `13064_2024_194_MOESM4_ESM.pdf` | [Neural Development article](https://doi.org/10.1186/s13064-024-00194-2) | `896e8bac52183de586e857d2c616614b35e1c436c7d18ec6c8d3fa08538dc297` |
| `13064_2024_194_MOESM2_ESM.pdf` | [Neural Development article](https://doi.org/10.1186/s13064-024-00194-2) | `66d105029d0f4a6fdbe4ef6566a7dc318d639c86b07c1c1c8de342ca71d1649e` |
| Article PDF | [Scientific Reports article](https://doi.org/10.1038/s41598-020-79744-7) | `88351a4b6318b1be3eaea68df18d308fad14670a288dc67566cafaabeeae822f` |
| `42003_2025_7983_MOESM3_ESM.xlsx` | [Communications Biology article](https://doi.org/10.1038/s42003-025-07983-3) | `1ac3d5feba81c8a8af1254091209cd363312adb63db0802eceef78f3ed20e8a3` |
| `PMC12006456.1.pdf` | [PubMed Central open data](https://pmc-oa-opendata.s3.amazonaws.com/PMC12006456.1/PMC12006456.1.pdf) | `03b51171fc28f4b68ae2c38d926c6f56c272de6d051b83e0d8c80ee42b12e4f0` |
