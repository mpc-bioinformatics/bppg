# bppg

## 0.99.3

- `Biostrings` added as dependency
- `aggregateReplicate` and `calculatePeptideRatios` now assert amount of levels
- Function titles are updated

## 0.99.2

- Replaced limma::strsplit2 with base strsplit.
- In `normalizePeptideIntensities()` the normalized assay is now added to the object given
- `digestFASTA()` now supports `Biostrings::AAStringSet`
- Numeric assays are now saved as matrices
- `generateGraphsFromQuantData()` now no longer ignores the `colData(D)$group` information
- `readFpPeptideTable()` and `readMqPeptideTable()` now accepts colnames and indices for `further_columns_to_keep`
- Added and updated assertion checks where they were missing or not helpful
- Small update to vignette
- Update to descriptions

## 0.99.1

Updated CITATION.

## 0.99.0

Initial submission to BioConductor.
