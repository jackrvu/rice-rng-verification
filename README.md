# rice-rng-verification

**Analysis by Jack Vu, Rice University**

Do numbers in published figures match the output of a random number generator? These are reproducible checks of three papers with Rice University authors.

**A match is not a finding of fabrication, misconduct or intent.** It does not show who produced the numbers, how or why, or that a paper's findings are wrong. There may be explanations the published files do not show.

| Paper | Result | Report |
|---|---|---|
| Zhou et al., *Nature* 2019, Ext. Data Figs. 2a and 7 | **All 1,920** resistance values below 37 K match MATLAB `randn` output to all 8 decimals. Their temperatures equal readings from the 300 K end of the same column, minus 263 K. In Fig. 7's data, the 24- and 48-second sheets are identical; no generator match was found in that file. | [PDF](reports/nature_2019.pdf) |
| Escobar et al., *Neural Development* 2024, Supp. Fig. 3 | **1,044 of 1,405** plotted values match rescaled MATLAB `rand` output. 200 other seeds: 21.5 on average, 33 at most. The averages of all the dots at the three time points equal the averages the article reports, to three decimals. | [PDF](reports/neural_development_2024.pdf) |
| Donnarumma et al., *Scientific Reports* 2021, Fig. 10c-d | In each panel, one 30-number sequence fits the vertical positions of the dots across all eight days after a separate shift and scaling for each day. The two sequences come from a reconstruction of MATLAB’s `randn`. The figure alone cannot establish what the dots represent or whether the scatter was added for display. | [PDF](reports/scientific_reports_2021.pdf) |

### Other checks

These two papers were flagged for repeated content, not for generated numbers.

| Paper | Result | Report |
|---|---|---|
| Fagundes et al., *Psychoneuroendocrinology* 2019, Table 1 | The same 99 people are split by grief and by depression, yet **24 of 26** standard deviations repeat. The grief columns fit the table's overall spreads far better than the depression columns. Recomputed without the repeated numbers, the four significant depression findings hold. | [PDF](reports/psychoneuroendocrinology_2019.pdf) |
| Holcomb et al., *Journal of Neuroinflammation* 2025, Figs. 7 and 8 | Close-ups labelled 3 days (o2) and 35 days (g2) after injury **show the same cells**: r = 0.92, against at most 0.57 for the other 143 panel pairs. The paper's cell counts were not tested. | [PDF](reports/neuroinflammation_2025.pdf) |

**Authors.** I emailed corresponding authors of the first three papers on 27 December 2026. The authors of the two papers under "Other checks" have not yet been contacted.

**Sources.** The first three checks run on the journal's own published files, listed below. The other two use the table and figures on PubMed Central ([PMC6889080](https://pmc.ncbi.nlm.nih.gov/articles/PMC6889080/), [PMC12010691](https://pmc.ncbi.nlm.nih.gov/articles/PMC12010691/)). The dot positions in `data/` were read from those files by `code/extract_dots.py`. [Blacklight](https://blacklight.science) reported the *Nature* resistance match, temperature shift and duplicated sheet, and the [Metascience Observatory](https://metascienceobservatory.org) flagged the other two figures, before these checks; the ten runs in the Hydra recipe test are the Observatory's. [anomalies.io](https://anomalies.io) flagged the two papers under "Other checks". AI tools assisted with the code, checks and drafting.

**Corrections.** If something here is wrong, please open an issue.

## Run

```
pip install -r requirements.txt
cd code
python matlab_rng.py        # generator self-test
python extract_dots.py 13064_2024_194_MOESM4_ESM.pdf RODENT_ARTICLE.pdf   # optional: rebuilds data/
python verify_rodent.py
python verify_hydra.py
python verify_nature.py 41586_2019_1486_MOESM4_ESM.xlsx
python verify_nature_ed7.py 41586_2019_1486_MOESM8_ESM.xlsx
python verify_grief.py
python verify_probiotic.py 12974_2025_3419_Fig7_HTML.jpg 12974_2025_3419_Fig8_HTML.jpg   # PubMed Central web figures
```

| File (not redistributed here) | From | SHA-256 |
|---|---|---|
| `41586_2019_1486_MOESM4_ESM.xlsx` | [Nature article](https://doi.org/10.1038/s41586-019-1486-7) | `2305a6c60b5b18874aeb3af4c0ae698df286268ddaa25b5fb99eea16362e9160` |
| `41586_2019_1486_MOESM8_ESM.xlsx` | [Nature article](https://doi.org/10.1038/s41586-019-1486-7) | `8ca5b96598bb7a0f4e179f7878420ddf172d21eec2ea075fdaded75646a28f38` |
| `13064_2024_194_MOESM4_ESM.pdf` | [Neural Development article](https://doi.org/10.1186/s13064-024-00194-2) | `896e8bac52183de586e857d2c616614b35e1c436c7d18ec6c8d3fa08538dc297` |
| Article PDF | [Scientific Reports article](https://doi.org/10.1038/s41598-020-79744-7) | `88351a4b6318b1be3eaea68df18d308fad14670a288dc67566cafaabeeae822f` |
