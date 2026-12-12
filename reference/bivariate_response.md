# Bivariate response plot for fitted models

A plot of suitability in a two-dimensional environmental space to show
the prediction response based on two variables.

## Usage

``` r
bivariate_response(models, variable1 , variable2, modelID = NULL,
                   n = 500, new_data = NULL, extrapolate = TRUE,
                   extrapolation_factor = 0.1, add_bar = TRUE ,
                   add_limits = TRUE, colors = NULL, breaks = 10,
                   xlab = NULL, ylab = NULL, ...)
```

## Arguments

- models:

  an object of class `fitted_models` returned by the
  [`fit_selected()`](https://marlonecobos.github.io/kuenm2/reference/fit_selected.md)
  function.

- variable1:

  (character) name of the variable to be plotted in x axis.

- variable2:

  (character) name of the variable to be plotted in y axis.

- modelID:

  (character) name of the ModelID presents in the fitted object. Default
  = NULL.

- n:

  (numeric) the number of breaks for plotting grid. Default = 500.

- new_data:

  a `SpatRaster`, data.frame, or matrix of variables representing
  conditions of interest to check responses. Default = NULL.

- extrapolate:

  (logical) whether to allow extrapolation to study the behavior of the
  response outside the calibration limits. Ignored if `new_data` is
  defined. Default = TRUE.

- extrapolation_factor:

  (numeric) a value used to calculate how much to expand the training
  region for extrapolation. Larger values produce extrapolation farther
  from training limits. Default = 0.1.

- add_bar:

  (logical) whether to add bar legend. Default = TRUE.

- add_limits:

  (logical) whether to add calibration limits if `extrapolate = TRUE` or
  `new_data` is defined. Default = TRUE.

- colors:

  a set of colors for values of suitability above the threshold from
  omission error. The default, NULL uses
  `hcl.colors(breaks, "Blue-Yellow")`.

- breaks:

  (numeric) integer number to define number of color breaks to use, if
  `colors` is not defined. Default = 10.

- xlab:

  (character) a label for the x axis. The default, NULL, uses the name
  defined in `variable1`.

- ylab:

  (character) a label for the y axis. The default, NULL, uses the name
  defined in `variable2`.

- ...:

  additional arguments passed to
  [`image`](https://rdrr.io/r/graphics/image.html).

## Value

A bivariate plot considering `variable1` and `variable2`.

## See also

[`response_curve()`](https://marlonecobos.github.io/kuenm2/reference/response_curve.md)

## Examples

``` r
# Example with glmnet
# Import example of fitted_models (output of fit_selected())
data(fitted_model_maxnet, package = "kuenm2")

# Get model ID
model_id <- names(fitted_model_maxnet$Models)[1]

# Response curve (notice response affected by covariance)
bivariate_response(models = fitted_model_maxnet, modelID = model_id,
                   variable1 = "bio_1", variable2 = "bio_12")


# Example with glm
data(calib_results_glm, package = "kuenm2")

# Fit models
fm_glm <- fit_selected(calibration_results = calib_results_glm,
                       n_replicates = 4)
#> Fitting replicates...
#> 
  |                                                  | 0 % ~calculating  
  |+++++++++++++                                     | 25% ~00s          
  |+++++++++++++++++++++++++                         | 50% ~00s          
  |++++++++++++++++++++++++++++++++++++++            | 75% ~00s          
  |++++++++++++++++++++++++++++++++++++++++++++++++++| 100% elapsed=00s  
#> 
#> Fitting full models...
#> 
  |                                                  | 0 % ~calculating  
  |++++++++++++++++++++++++++++++++++++++++++++++++++| 100% elapsed=00s  
# Get model ID
model_id <- names(fm_glm$Models)[1]
# Response curve
bivariate_response(models = fm_glm, modelID = model_id,
                   variable1 = "bio_1", variable2 = "bio_12")
```
