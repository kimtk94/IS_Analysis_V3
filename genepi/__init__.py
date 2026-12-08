"""genepi: shared, dependency-free genetic-epidemiology toolkit for all studies.

Every study (IS, CKD, MUSCLE, ocular, CKM, ...) should import these helpers
instead of re-implementing them in scripts or inline workflow YAML.

Modules
-------
tsvio      TSV/gzip I/O, numeric parsing, sha256, provenance checkpoints
download   bounded, hash-recording HTTP streaming (size/time caps)
columns    summary-statistic column alias standardization
harmonize  allele/strand/palindrome harmonization
stats      normal P values, Benjamini-Hochberg
mr         Wald ratio, fixed-effect IVW with Cochran's Q
coloc      approximate Bayes factors and coloc ABF posteriors (H0-H4)
"""
__version__ = "0.1.0"
