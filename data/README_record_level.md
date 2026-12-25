# Record level files

Included in this package (verified 2026-12-25):

- `03_tobrfv_stratified_records.tsv` - curated included records,
  36,106 data rows, 56 columns. The `tobrfv` in the filename is kept
  by the pipeline for compatibility; the content is Potyviridae.
- `02_prisma_included_records.tsv` - included records before
  stratification, 36,106 data rows, 24 columns.
- `annual_record_counts.csv` - analysis year counts for the 26,177
  included records with an analysis year.

- `02_prisma_screened_records.tsv` - all screened records with
  `prisma_status` and `exclusion_reason`, 37,021 data rows,
  24 columns. Included 36,106; excluded 915 (sequence length
  below 200 nt 787, synthetic/patent/vector/unclassified noise 120,
  non-Potyviridae taxonomy 8). Verified 2026-12-25: the included
  accession set matches `02_prisma_included_records.tsv` exactly,
  with no duplicate accession versions.
