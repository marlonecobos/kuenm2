# Maxent-like Generalized Linear Models (GLM)

This function fits a Generalized Linear Model (GLM) to binary
presence-background data. It allows for the specification of custom
weights, with a default in which presences have a weight of 1 and
background 100.

## Usage

``` r
glm_mx(formula, family = binomial(link = "cloglog"), data,
       weights = NULL, ...)
```

## Arguments

- formula:

  A formula specifying the model to be fitted, in the format used by
  [`glm`](https://rdrr.io/r/stats/glm.html).

- family:

  A description of the error distribution and link function to be used
  in the model. Defaults to `binomial(link = "cloglog")`, which is
  commonly used for presence-background data.

- data:

  A `data.frame` containing the variables in the model. Must include a
  column named `pr_bg` that indicates whether a record is a presence (1)
  or background (0), and at least another column with an independent
  variable (predictor).

- weights:

  Optional. A numeric vector of weights for each observation. If not
  provided, default weights of 1 for presences and 100 for background
  are used.

- ...:

  Additional arguments to be passed to
  [`glm`](https://rdrr.io/r/stats/glm.html).

## Value

A fitted [`glm`](https://rdrr.io/r/stats/glm.html) object. The model
object includes the minimum and maximum values of the non-factor
variables in the dataset, stored as `model$varmin` and `model$varmax`.

## Details

For more details about glms using presence and background emulating what
Maxent does, see Fithian and Hastie (2013) <doi:10.1214/13-AOAS667>.

Because presence-background weighting (e.g., 1 for presences and 100 for
background) shifts the model intercept downward, `glm_mx()` computes and
stores two maxnet-style normalization constants derived from the
background linear predictors: a scaling offset (`alpha`) and the
background entropy (`entropy`), following Phillips et al. (2017)
<doi:10.1111/ecog.03049>. These values allow downstream predictions in
`predict_glm_mx()` to remove arbitrary effects of background weights and
sample size, producing 0–1 suitability values directly comparable to
maxnet outputs.

To ensure predictions are invariant to presence-background weights and
background sample size, `predict_glm_mx()` uses the normalization offset
(`alpha`) and background entropy (`entropy`) stored in the fitted
`glm_mx` object. For `type = "raw"`, the linear predictor \\\eta\\ is
transformed as \\\exp(\eta + \alpha)\\; for `type = "cloglog"`, as \\1 -
\exp(-\exp(\eta + \alpha + H))\\, anchoring an average presence site
near \\1 - e^{-1} \approx 0.632\\; and for `type = "cumulative"`,
cumulative probabilities are computed from \\\exp(\eta + \alpha)\\ for
numerical stability. Options `type = "link"` and `type = "response"`
return the standard, unshifted GLM predictions.
