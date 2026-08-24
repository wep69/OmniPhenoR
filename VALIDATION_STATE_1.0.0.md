# OmniPhenoR 1.0.0 Static Audit

Date: 2026-08-24

Status: **PASS**

```text
R files                               48
public exports                        223
S3 methods                            20
implementation blocks                 240

missing export definitions             0
missing export documentation           0
duplicate function definitions         0
missing S3 definitions                 0
R structural-balance issues            0

test files                             42
test_that blocks                       131
expectation calls                      355

Rmd vignettes                          44
precompiled HTML                       44
vignette metadata issues               0
vignette artifact records              44
stale vignette hashes                  0
missing vignette rebuild scripts       0

reference records                      50
references without two sources         0
duplicate reference keys               0
missing cited BibTeX keys              0

API compatibility records              223
API ledger entries missing in NAMESPACE 0
historical exports missing from 1.0    0
validation scratch files               0
```

This is a structural/static audit. It is not a substitute for parsing and
executing the package with R. Final release freeze requires the local protocol
in `LOCAL_VALIDATION_1.0.0.md`.

See also `INTEGRATED_VALIDATION_0.1_TO_1.0.md`.
