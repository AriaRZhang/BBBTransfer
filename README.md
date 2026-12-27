# BBBTransfer 0.2.0

Apply a **frozen mouse endothelial reference (v1.0.1)** to a cohort of normalized expression profiles. This package measures relative transcriptional changes. No score is calibrated against permeability. The bundled reference comes from a cortex versus median eminence comparison (Pfau et al., doi:10.1038/s41593-024-01743-y). This release starts at the frozen gene table. It does not refit clusters, identify cell types or process raw sequencing files.

## Scope of this private snapshot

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

## Continuous sensitivity (0.2.0)

    from bbbtransfer.sensitivity import sweep, crossing
    import numpy as np
    # Each matrix has one row per mouse and columns L, G in that order.
    case = result.scores.loc[result.scores.index.str.contains("Case"), ["L", "G"]]
    control = result.scores.loc[result.scores.index.str.contains("Control"), ["L", "G"]]
    d, g = sweep(case, control, np.linspace(0, 1, 101))
    threshold = crossing(*(case.mean() - control.mean()))

Use the six-sample example for this interface check only. A threshold is an exact interior zero of the contrast of the two supplied components. It depends on the definition and units of those components. NaN means no strict reversal. The sweep recomputes the pooled SD at every weight, returning NaN for undefined standardised effects. See study/sensitivity.py for P2 and study/matched.py for matched controls.
