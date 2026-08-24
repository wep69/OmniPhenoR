# Scientific reference metadata verification

Verification dates: **2026-08-23 to 2026-08-24**.

The scientific references used to justify formulas, image-analysis methods, and integration choices in OmniPhenoR are checked against **at least two metadata sources per reference**. The machine-readable ledger is `inst/metadata/reference_verification.csv`; the citation database used by the vignettes is `vignettes/references.bib`.

## Verification rules

1. DOI, title, author list, year, venue, volume/issue, and pages/article number are compared when those fields exist.
2. A publisher, DOI landing page, or primary proceedings record is preferred as one source. The second source is an independent scholarly index, institutional repository, project citation page, or bibliographic database.
3. Disagreements are never silently harmonized. They are recorded in the ledger.
4. Formula definitions are not inferred from title metadata. For indices with naming ambiguity, OmniPhenoR uses explicit canonical names and exposes alternatives under distinct names.
5. Version 0.2.0 adds verified records for U-Net, image-data augmentation, dropout-based uncertainty, neural-network calibration, and machine-learning data leakage.

## Important resolved ambiguity: NGRDI

The visible-index literature and software do not always use `NGRDI` for the same formula. OmniPhenoR defines canonical `NGRDI = (G-R)/(G+R)`, retains `GRVI` as an alias for this two-channel form, and names the three-channel denominator variant `(G-R)/(R+G+B)` as `NGRDI3`. This prevents a study from changing its numerical definition merely by changing software.

## RGB citation granularity in 0.2.0

The 0.1.0 development catalog temporarily attached the same secondary key to every RGB index. This was scientifically over-broad. In 0.2.0, the catalog no longer assigns a generic `reference_key` when a primary formula source has not yet been mapped at the individual-index level. Existing verified references remain available in the bibliography and ledger, but an index is not attributed to a paper merely because that paper or software collection contains a broad index list.

## Important bibliographic discrepancy: Laws (1980)

The DOI, author, title, year, and SPIE volume are stable. Secondary bibliographies index the page range as either 376-380 or 376-381. PubMed/PMC bibliographies and several recent scholarly sources give **376-381**, which is retained in the BibTeX entry; the discrepancy remains documented here and in the CSV ledger.

## Version 0.2.0 records

The five new machine-learning references were independently double-checked on 2026-08-24. U-Net was checked against Springer DOI metadata and DBLP; the augmentation survey against Springer Nature and DBLP; Gal and Ghahramani against PMLR and DBLP; Guo et al. against PMLR and DBLP; and Kapoor and Narayanan against PubMed and Princeton University.

## Status

All references presently in `references.bib` have two-source metadata evidence in the CSV ledger. A new factual bibliographic record must be added to the verification ledger before it is cited in a release vignette.


## 0.3.0 interoperability references

The release ledger now includes PlantCV v4, LeafMachine2, the original YOLO paper, Mask R-CNN, and Microsoft COCO. Every added scientific reference has at least two metadata sources in `inst/metadata/reference_verification.csv`. The Mask R-CNN pagination discrepancy between CVF and DBLP is retained as a verification note. Backend software/model licensing is maintained separately in `inst/metadata/backend_licenses.csv` and should be rechecked before release because licensing terms can change independently of paper metadata.

## 0.4.0 longitudinal phenotyping references

Version 0.4.0 adds independently checked records for plant growth-curve analysis, Richards growth, growing degree days, mixed-effects modeling, generalized estimating equations, functional data analysis, sparse/irregular FPCA, changepoint detection, Savitzky-Golay smoothing, disease progress/AUDPC, field high-throughput phenotyping, and plant phenomics. Every promoted record has at least two sources in `inst/metadata/reference_verification.csv`.

Two discrepancies are intentionally retained rather than silently reconciled. The Ramsay and Silverman functional-data book has a page-count/edition metadata difference across sources, and the modern APS rehosting of the historical Shaner and Finney paper exposes misleading current metadata; the original 1977 *Phytopathology* volume/page record is retained with the discrepancy documented in the ledger.

Before freezing 0.4.0 locally, rerun the ledger consistency checks in `LOCAL_VALIDATION.md` and double-check any reference added after this snapshot against at least two metadata sources.
