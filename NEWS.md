# bppg 

# 0.99.2
- replaced limma::strsplit2 with base strsplit.
- in `normalizePeptideIntensities()` the normalized assay is added to the object given
- `digestFASTA()` now supports `Biostrings::AAStringSet`
- numerric assays are now saved in matrices
- `generateGraphsFromQuantData()` now longer ignores the `colData(D)$group` information

# 0.99.1
Updated CITATION.

# 0.99.0
Initial submission to BioConductor.
