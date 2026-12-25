# Potyviridae PRISMA metadata audit

Curated data, figures and analysis code for the manuscript
"A PRISMA guided metadata audit of 36,106 *Potyviridae* sequence records
from NCBI" (Scientific Data Article, in preparation).

## Key numbers

- Retrieved from NCBI nuccore (`Potyviridae[Organism]`): 37,021 records
- Excluded: 915 (length < 200 nt 787, noise 120, non-*Potyviridae*
  taxonomy 8, duplicates 0)
- Included: 36,106 records (97.53%)
- Complete-like monopartite genomes: 6,997 (19.38%)
- ICTV binomial assigned: 34,449 of 36,106 (95.41%); 13 ICTV genera,
  264 species (ICTV Master Species List 41)
- Sample versus submitter/reference country mismatch: 5,026 of 26,666
  comparable records (18.85%), 148 sample countries

Complete-like is a length based operational class (at least 90% of the
genus typical genome length). It is not proof that a genome is complete
or correctly named. A mismatch path shows attribution disagreement only.
It does not show virus movement.

## Contents

- `figures/` - consolidated main Figures 1 to 6 (PNG, lowercase bold
  panel labels a, b, c, d). Figure 1a is the PRISMA guided screening
  flow. SHA-256 hashes are in `figures/SHA256SUMS.txt`.
- `data/` - manuscript Tables 1 to 4 as CSV.
- `source_data/` - source tables used to draw the figures, plus the
  Natural Earth country boundaries
  (`ne_110m_admin_0_countries.geojson`) for the Figure 3 choropleths.
- `scripts/potyviridae_prisma.py` - the single analysis pipeline
  (download, filter, stratify, trends, extract, audit, complete,
  tables, check). Run `python scripts/potyviridae_prisma.py --help`.
  For existing data, do not rerun download/filter; rerun from stratify.
- `scripts/make_consolidated_figures.py` - redraws Figures 1 to 6 from
  `source_data/` into `figures/`. Some panels use verified aggregate
  values marked `VERIFIED AGGREGATE` in the script, transcribed from the
  manuscript where no record level table is in this package.
- `requirements.txt`, `LICENSE` (MIT, code), `DATA_LICENSE.md`
  (CC BY 4.0, data and figures), `.zenodo.json`.

## Record level data

The curated record level tables (37,021 screened records, of which
36,106 included and 915 excluded) and the annual record count table
are in `data/` (see `data/README_record_level.md`).

## Reproduce the figures

```bash
pip install -r requirements.txt
python scripts/make_consolidated_figures.py
```

## Citation

Please cite the manuscript and the archived release of this repository.
Zenodo DOI: [to be added after the v1.0.0 release]
