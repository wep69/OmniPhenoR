# OmniPhenoR 1.0.0 Reference Audit

Date: 2026-08-24

## Ledger integrity

- Consolidated reference records: **50**
- Duplicate keys: **0**
- Records without `source_1`: **0**
- Records without `source_2`: **0**
- BibTeX keys cited by vignettes but absent from `references.bib`: **0**

Every promoted ledger record contains two recorded metadata-verification sources.

`references.bib` contains 49 entries. The following ledger record is
currently verification-only and is not cited by the vignettes:

```text
PlantPhenomics2025_Spatiotemporal
```

## Living standards

For the 1.0.0 freeze, verify again from official sources:

- MIAPPE current checklist/data-model version;
- BrAPI current v2 specification target;
- FAIR principle wording used by the audit;
- current CRAN status/version constraints for optional `arrow`, `duckdb`,
  `httr2`, mixed-model, and computer-vision dependencies.

## Rule

A metadata ledger entry is evidence that the reference was checked against two
sources. It does not remove the requirement to recheck living standards or URLs
that may have changed before submission.
