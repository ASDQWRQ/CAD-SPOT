# CAD-SPOT study-r1: section and spatial sensitivity analyses

This is a study companion, **not a new version of the scoring algorithm**.
The included CAD-SPOT v2.3.0 core is unchanged (commit
`6c29bd1d0010690307f37e5e44e316449af7596b`). The [original release](https://github.com/ASDQWRQ/CAD-SPOT/releases/tag/v2.3.0)
contains the earlier study drivers, original benchmark and raw-data preparation instructions.

## Reproduce the additional analyses

Download **CAD-SPOT_study-r1.zip** and **SHA256SUMS.txt** from the
[study-r1 release](https://github.com/ASDQWRQ/CAD-SPOT/releases/tag/study-r1).
Verify the checksum and extract once. From the directory containing
`Software`, `Primary`, `PDAC_Transfer` and `Revision_20261218`, use a clean
Python 3.12 environment (tested on Windows, Python 3.12.16):

```sh
python -m pip install -r Revision_20261218/requirements.txt
python Revision_20261218/revision_analysis.py
python Revision_20261218/verify_results.py
```

The recorded run set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 before starting
Python. No GPU, workbook, account, image download or raw counts are required.
The same commands work from the repository root at this tag. Run only the
desired component with `--stage meta`, `--stage spatial` or
`--stage heteroscedasticity`. Verification expects all stages at their
defaults. Reruns replace generated files under `Revision_20261218/Results`;
use a fresh extraction for a clean replay. Reference outputs are separate in
`Revision_20261218/Expected`.

## What the commands check

* S25-S26: per-section estimates and Paule-Mandel random-effects summaries at
  6, 12 and 18 pitches. Variances use the archived spatial block draws, not
  independent-spot formulas. The script does not regenerate those draws.
* S27-S29: three ranking modes, their outlier and fixed-budget overlaps,
  and ten paired-coordinate shuffles per cohort. Each section has a separate
  25-location budget. The default is per-spot; the weighted and legacy modes
  require positive neighbor support. A changed list is not evidence of accuracy.
* S30-S31: 40 replicates per noise scenario. Products using rank residuals and
  spline residuals are exploratory calculations, not new core CLI modes.
* S32: the same driver as `revision_analysis.py`, provided separately in the
  study workbook. S24 describes patient metadata; it is not a model input.

The verifier compares seven tables, all 13 section IDs, ordered keys, scores,
flags and fixed-budget comparisons across six coordinate files. Floating-point
tables use relative and absolute tolerances of 1e-8; flags and counts must agree.
Use the archived environment if library changes affect ties or spline fits.
The driver tests default priority agreement against the original archived
outputs at tolerance 1e-10 before saving the comparisons.

## Provenance and terms

Prepared data: NCBI Gene Expression Omnibus
[GSE211956](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211956)
(20,109 ovarian spots, eight sections) and
[GSE274103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274103)
(23,392 pancreatic spots, five sections). The input files are a subset of
`Reproducibility_Archive.zip` (SHA-256
`0417e8e11b1030e220d23e553c5726a121a23d060a199d3ba7742808ab812ec5`).
Study code is MIT licensed; see `Software/LICENSE.txt`. Original data and
third-party dependencies remain subject to their respective terms. Outputs
are inspection priorities, not pathology labels or error-controlled discoveries.
