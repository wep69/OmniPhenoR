# Reference audit for OmniPhenoR 0.4.0

Scientific references promoted into package documentation are recorded in:

```text
inst/metadata/reference_verification.csv
```

The 0.4.0 source snapshot contains 37 reference records. Every record has two populated verification-source fields, and reference keys are unique.

The 0.4.0 longitudinal layer adds metadata-checked references covering:

- parametric plant growth curves and Richards growth modeling;
- growing degree-day calculation;
- mixed-effects and longitudinal modeling;
- generalized estimating equations as longitudinal background;
- functional data analysis and sparse/irregular FPCA;
- changepoint detection;
- Savitzky-Golay smoothing background;
- disease progress/AUDPC;
- high-throughput field phenotyping and plant phenomics.

Entries with a source discrepancy are retained as `verified_with_note` rather than silently harmonized. In particular, the Shaner & Finney historical Phytopathology record retains the original 1977 volume/page metadata while documenting the misleading metadata exposed by a modern APS rehosting page. The Ramsay & Silverman book record similarly preserves the edition/page-count note recorded in the ledger.

The bibliography used by the vignettes is:

```text
vignettes/references.bib
```

During local release validation, verify again that every Rmd citation key exists in the bibliography and that every new scientific citation promoted after this snapshot receives at least two metadata-verification sources before freeze.
