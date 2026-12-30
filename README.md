# BBBTransfer 0.3.1

Apply a **frozen mouse endothelial reference (v1.0.1)** to a cohort of normalized expression profiles. This package measures relative transcriptional changes. No score is calibrated against permeability. The bundled reference comes from a cortex versus median eminence comparison (Pfau et al., doi:10.1038/s41593-024-01743-y). This release starts at the frozen gene table. It does not refit clusters, identify cell types or process raw sequencing files.

## Contents of this release candidate

This source tree includes the fitted reference tables, study scripts, tests and a synthetic example. Research matrices, archived checks, paper figures and manuscript files are excluded. Run the example to verify the software. Reproducing the paper requires the original study inputs. Review permission to share the code, tables and data before enabling public access. No software license has been selected.

## Install and run

Use Python 3.12 in an isolated environment. From this directory:

    python -m pip install .
    python -m unittest discover -s tests -v
    bbbtransfer example/synthetic.csv --ids ensembl --out example_run

Install the optional comparisons with `python -m pip install ".[benchmark]"`. Study scripts require additional inputs. See [study/README.md](study/README.md).

    import pandas as pd
    from bbbtransfer import BBBTransfer
    x = pd.read_csv("example/synthetic.csv", index_col=0)
    model = BBBTransfer.load_reference("1.0.1")
    result = model.analyse(x, ids="ensembl", min_coverage=0.8)
    print(result.coverage)
    print(result.scores[["P1", "P2", "L", "G"]])
    result.save("output")

`model.score(x, ids="ensembl")` returns the scores alone. `model.decompose(x, ids="ensembl")` returns the contributions and directions. The example uses simulated numbers for six fictional samples and the mapped identifiers from the frozen reference. It contains no case-study measurements. Its z scores depend on these six columns. It is unsuitable as a rank background or to reproduce the 52-mouse study.

## Input and interpretation

- Supply normalized log expression with unique gene identifiers in rows and unique samples in columns. Never supply raw counts, missing values, or one sample. Group identifiers, animal IDs and metadata belong outside the numeric matrix.
- The default is exact case-sensitive mouse gene symbols. Ensembl mode strips numeric version suffixes and uses only unique IDs from the archived mouse mapping (400/444 before filtering). It is not a general orthology service. Ambiguous IDs are not merged.
- Each call estimates gene means and population standard deviations across the supplied samples. SD ≤ 1e-12, absent genes and unavailable identifiers are excluded. Weights are renormalized over retained genes. Report coverage by arm before interpreting any contrast. A new cohort can change all z scores. Do not combine raw scores across studies or use these cohort transforms as held-out predictions.
- Coverage is the retained fraction of absolute weight. Set a justified minimum before analysis. The default of zero is an arithmetic minimum only. Both P1 directions are required. With the default a completely missing P2 yields NaN. A positive minimum also checks both P2 directions. The four secondary axes are oriented means over available variable genes and return NaN if absent. The minimum does not apply to these axes.
- P1_cortex + P1_ME = P1. These use the same P1 denominator. P1_L and P1_G use separate denominators. L and G use the **full** reference with separate denominators. Positive L means lower cortex-enriched expression, positive G means higher ME-enriched expression. D = L − G. A fall in both signatures requires a contrast with L > 0 and G < 0. D alone cannot identify this pattern.
- Outputs include scores by sample, coverage, mapping by gene, and module-normalized additive contributions by gene and sample. The full benchmark requires the entire normalized expression matrix as background. See the study scripts, especially the separate mass-matched comparisons. Rank comparisons call GSEApy and an independent Python implementation of the centered singscore formula. No R runtime is required. The Python implementation has not been compared against the R package binary.
- `bbbtransfer.ranks.rank_scores(x, result.mapping)` expects the same prepared, normalized **whole** matrix that generated the mapping. Use `model.prepare(x, "ensembl").sort_index()` first. Order matters for tied ssGSEA hits. The primary benchmark sorts by identifier and reports a reversed-order sensitivity analysis.

See the accompanying case study for provenance, methods, disclosure and limitations. Software redistribution terms must be confirmed by the authors before public release.

## Compare scoring rules

With the optional benchmark dependencies and the entire normalized transcriptome:

    from bbbtransfer.ranks import compare
    comparison = compare(x, ids="ensembl")
    print(comparison.filter(regex="^P1_"))

Use an unfiltered genome-wide matrix here, not the six-sample example. The function sorts identifiers, checks basic input structure, and returns the weighted, equal-gene, equal-arm z, directed singscore and ssGSEA results. The suffix _mass denotes a post hoc recombination of the same arm scores with reference absolute weight fractions. Inspect the coverage table separately. A size check cannot establish that the input is truly genome-wide.

## Continuous sensitivity (0.3.1)

    from bbbtransfer.sensitivity import sweep, crossing
    import numpy as np
    # Each matrix has one row per mouse and columns L, G in that order.
    case = result.scores.loc[result.scores.index.str.contains("Case"), ["L", "G"]]
    control = result.scores.loc[result.scores.index.str.contains("Control"), ["L", "G"]]
    d, g = sweep(case, control, np.linspace(0, 1, 101))
    threshold = crossing(*(case.mean() - control.mean()))

Use the six-sample example for this interface check only. A threshold is an exact interior zero of the contrast of the two supplied components. It depends on the definition and units of those components. NaN means no strict reversal. The sweep recomputes the pooled SD at every weight, returning NaN for undefined standardised effects. See study/sensitivity.py for P2 and study/matched.py for matched controls.

## New in 0.3.1

    bbbtransfer-audit example/arms.csv --alpha 0.9 --out audit_run

This example uses fictional component scores. Pass one signature and one case/control contrast at a time. Use sample,group,method,L,G with identical biological units across methods, at least two units per group. Include z and at least one other method. Supply signed arm scores normalized separately within each arm. For the existing P1 model use P1_L and P1_G, not the additive contributions P1_cortex and P1_ME. For cortical loss L invert the cortical expression score once. Use the same retained cortical fraction for all methods. For a study with pooled samples enter one row per independent pool per method.

The audit writes effects, 101 points from equal to supplied weights, method comparisons and fixed-transform omissions. Absence of an interior root is blank. Undefined endpoint g raises an error. An intermediate zero-variance g is blank. Positive gain indicates a smaller absolute difference between signed Hedges g values relative to z at the supplied weight versus the comparison method at equal weights. symmetric_gain averages both mixed assignments minus both matched assignments. mean_term + sd_term equals the change in absolute g, using the average of the two possible replacement orders. No term is causal and agreement does not measure accuracy.

Python equivalents are bbbtransfer.audit.audit(frame, alpha), decompose(case, control, alpha) and gaps(z_equal, z_ref, rank_equal, rank_ref). See study/README.md for the upstream replay boundary.

### 0.3.1 • Fixed-z midpoint diagnostic
The audit adds midpoints.csv and keeps the original comparison columns. Call bbbtransfer.audit.midpoint(z_ref, rank_equal, rank_ref) on signed Hedges g. Only the rank arm weight changes. If rank_ref exceeds rank_equal, the absolute gap narrows above their midpoint and widens below it. Reverse this rule for a decrease. No unique boundary exists for identical endpoints. Changes ≤ 1e−10 in absolute gap are treated as ties. This post hoc identity measures agreement only. It does not estimate a biological threshold or assess the symmetric comparison.

## Reproduce V6 figures and paired effects
Install this source tree on Python 3.12 with python -m pip install . matplotlib. Extract the companion tables so that tables/S1 through tables/S14 sit alongside verify.py. In that directory run

    python verify.py
    python paired.py
    python plots.py

Verification starts from signed score components and tests the native comparisons, midpoint arithmetic and matched gene identities. plots.py reads the archived source data and writes the current figures. For synthetic inputs run the two CLI examples above. Compare to example/expected.csv (selected columns) and example/expected_audit (all audit outputs). Use numerical tolerance 1e-8. No biological conclusions can be drawn from synthetic fixtures.

Reference membership is supplied in bbbtransfer/reference.csv. Clustering from the original regional profiles and the historical null sampling cannot be repeated from this archive. The recorded z controls can be decoded using tables/S11. These separate controls are not a reconstruction of the missing historical draws.
