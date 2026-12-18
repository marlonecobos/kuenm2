# 5. Project Models to a Single Scenario

## Summary

- [Description](#description)
- [Getting ready](#getting-ready)
- [Fitted models](#fitted-models)
- [Model predictions](#model-predictions)
  - [Predict to SpatRaster](#predict-to-spatraster)
  - [Predict to data.frame](#predict-to-data.frame)
- [Options for predictions](#options-for-predictions)
  - [Output type](#output-type)
  - [Clamping variables](#clamping-variables)
  - [No extrapolation](#no-extrapolation)
- [Binarize predictions](#binarize-predictions)
- [Saving Predictions](#saving-predictions)
- [Detecting changes in predictions](#detecting-changes-in-predictions)

------------------------------------------------------------------------

## Description

Once selected models have been fit and explored, projections to single
or multiple scenarios can be performed. The
[`predict_selected()`](https://marlonecobos.github.io/kuenm2/reference/predict_selected.md)
function is designed for projections to single scenarios (i.e., a single
set of new data). This vignette contains examples of how to use many of
the options available for model predictions.

  

## Getting ready

At this point it is assumed that `kuenm2` is installed (if not, see the
[Main guide](https://marlonecobos.github.io/kuenm2/)). Load `kuenm2` and
any other required packages, and define a working directory (if needed).

Note: functions from other packages (i.e., not from base R or `kuenm2`)
used in this guide will be displayed as `package::function()`.

``` r

# Load packages
library(kuenm2)
library(terra)

# Current directory
getwd()

# Define new directory
#setwd("YOUR/DIRECTORY")  # uncomment and modify if setting a new directory

# Saving original plotting parameters
original_par <- par(no.readonly = TRUE)
```

  

## Fitted models

To predict using the selected models, a `fitted_models` object is
required. For detailed information on model fitting, check the vignette
[Fit and Explore Selected
Models](https://marlonecobos.github.io/kuenm2/articles/model_exploration.md).
The `fitted_models` object generated in that vignette is included as an
example dataset within the package. Let’s load it.

``` r

# Import fitted_model_maxnet
data("fitted_model_maxnet", package = "kuenm2")

# Print fitted models
fitted_model_maxnet
#> fitted_models object summary
#> ============================
#> Species: Araucaria angustifolia 
#> Algortihm: maxnet 
#> Number of fitted models: 1 
#> Models fitted with 4 replicates
```

  

To compare the results, let’s obtain a `fitted_models` object generated
using the GLM algorithm:

``` r

# Get calib_results_glm
data(calib_results_glm, package = "kuenm2")

# Fit models
fitted_model_glm <- fit_selected(calibration_results = calib_results_glm,
                                 n_replicates = 4)
#> Fitting replicates...
#> 
#> Fitting full models...
# Print fitted models
fitted_model_glm
#> fitted_models object summary
#> ============================
#> Species: Araucaria angustifolia 
#> Algortihm: glm 
#> Number of fitted models: 1 
#> Models fitted with 4 replicates
```

  

## Model predictions

To predict selected models for a single scenario, you need a
`fitted_models` object and the corresponding variables. These variables
can be provided as either a `SpatRaster` or a `data.frame`. The names of
the variables (or columns in the `data.frame`) must precisely match
those used for model calibration or those used when running PCA (if
`do_pca = TRUE` was set in the
[`prepare_data()`](https://marlonecobos.github.io/kuenm2/reference/prepare_data.md)
function; see [Prepare Data for Model
Calibration](https://marlonecobos.github.io/kuenm2/articles/prepare_data.md)
for more details).

  

### Predict to SpatRaster

Let’s use the same raster variables that were used to prepare the data
and calibrate the models. These are included as example data within the
package:

``` r

# Import raster layers
var <- rast(system.file("extdata", "Current_variables.tif", package = "kuenm2"))

# Plot raster layers
terra::plot(var)
```

![](model_predictions_files/figure-html/Import%20raster%20layers-1.png)

  

Let’s check which variables were used to calibrate our models. They are
available in the `calibration_data` element of the object:

``` r

# Variables used to calibrate maxnet models
colnames(fitted_model_maxnet$calibration_data)
#> [1] "pr_bg"    "bio_1"    "bio_7"    "bio_12"   "bio_15"   "SoilType"

# Variables used to calibrate glms
colnames(fitted_model_glm$calibration_data)
#> [1] "pr_bg"    "bio_1"    "bio_7"    "bio_12"   "bio_15"   "SoilType"
```

  

The first column, “pr_bg”, indicates the presence (1) and background (0)
records, while the other columns represent the environmental variables.
In this case, the variables are `bio_1`, `bio_7`, `bio_12`, `bio_15`,
and `SoilType`. All these variables are present in the `SpatRaster`
(`var`) imported, so, we can predict our models to this raster. Let’s
begin by predicting the maxnet model:

``` r

p_maxnet <- predict_selected(models = fitted_model_maxnet, new_variables = var,
                             progress_bar = FALSE)
```

  

By default,
[`predict_selected()`](https://marlonecobos.github.io/kuenm2/reference/predict_selected.md)
computes consensus metrics (mean, median, range, and standard deviation)
across replicates for each model (when replicates are present), as well
as a general consensus across all replicates of all selected models (see
details below). In this case, the output is a `list` containing
`SpatRasters` for predictions, the consensus for each model, and the
general consensus:

``` r

# See objects in the output of predict_selected
names(p_maxnet)
#> [1] "Model_1"           "General_consensus"
```

  

Let’s plot the general consensus:

``` r

terra::plot(p_maxnet$General_consensus)
```

![](model_predictions_files/figure-html/plot%20maxnet%20general-1.png)

  

We can also plot the results for each replicate and the consensus for
each model:

``` r

# Predictions for each replicate from model 1
terra::plot(p_maxnet$Model_1$Replicates)
```

![](model_predictions_files/figure-html/plot%20models%20maxnet-1.png)

``` r


# Consensus across each replicate from model 1
terra::plot(p_maxnet$Model_1$Model_consensus)
```

![](model_predictions_files/figure-html/plot%20models%20maxnet-2.png)

  

For comparison, let’s predict the GLM:

``` r

# Predict glm 
p_glm <- predict_selected(models = fitted_model_glm, 
                          new_variables = var,
                          progress_bar = FALSE)
# See selected models that were predicted
names(p_glm)
#> [1] "Model_1"           "General_consensus"

# Compare general consensus (mean) between maxnet and glm
par(mfrow = c(1, 2))  # Set grid to plot
terra::plot(p_maxnet$General_consensus$mean, main = "Maxnet")
terra::plot(p_glm$General_consensus$mean, main = "GLM")
```

![](model_predictions_files/figure-html/compare-1.png)

  

### Predict to data.frame

Instead of a `SpatRaster`, we can also predict the models to a
`data.frame` with the variable values. As an example, let’s convert the
raster variables `var` to a `data.frame`:

``` r

var_df <- as.data.frame(var)
head(var_df)
#>        bio_1    bio_7 bio_12   bio_15 SoilType
#> 113 22.54865 14.10875    781 58.20645       NA
#> 114 22.88480 13.79350    771 58.16463       17
#> 115 22.61382 13.08625    711 57.74809       16
#> 116 22.10115 12.75275    635 59.93526       16
#> 117 21.67059 12.50475    588 61.06926       17
#> 118 21.28764 11.98300    601 55.52884       17
```

  

Note that each column stores the values for each variable. Let’s predict
our Maxnet models to this `data.frame`:

``` r

p_df <- predict_selected(models = fitted_model_maxnet, 
                         new_variables = var_df,  # Now, a data.frame
                         progress_bar = FALSE) 
```

  

Now, instead of `SpatRaster` objects, the function returns `data.frame`
objects with the predictions:

``` r

# Results by replicate of the model 1
head(p_df$Model_1$Replicates)
#>   Replicate_1 Replicate_2 Replicate_3 Replicate_4
#> 1          NA          NA          NA          NA
#> 2 0.006076803  0.01208182  0.01587910  0.02228794
#> 3 0.006363481  0.01266655  0.01693057  0.02574827
#> 4 0.007793469  0.01425823  0.02162971  0.03460266
#> 5 0.009971911  0.01696946  0.02803213  0.04568424
#> 6 0.015637261  0.02669894  0.03887684  0.06434727

# Consensus across replicates of the model 1
head(p_df$Model_1$Model_consensus)
#>       median       mean       stdev      range
#> 1         NA         NA          NA         NA
#> 2 0.01398046 0.01408142 0.006798308 0.01621114
#> 3 0.01479856 0.01542722 0.008135454 0.01938479
#> 4 0.01794397 0.01957102 0.011505429 0.02680919
#> 5 0.02250080 0.02516444 0.015569804 0.03571233
#> 6 0.03278789 0.03639008 0.020915592 0.04871000

# General consensus across all replicates of all models
head(p_df$General_consensus)
#>       median       mean       stdev      range
#> 1         NA         NA          NA         NA
#> 2 0.01398046 0.01408142 0.006798308 0.01621114
#> 3 0.01479856 0.01542722 0.008135454 0.01938479
#> 4 0.01794397 0.01957102 0.011505429 0.02680919
#> 5 0.02250080 0.02516444 0.015569804 0.03571233
#> 6 0.03278789 0.03639008 0.020915592 0.04871000
```

  

## Options for predictions

### General consensus across replicates or across models

When multiple models or replicates are predicted,
[`predict_selected()`](https://marlonecobos.github.io/kuenm2/reference/predict_selected.md)
can summarize the overall consensus in two ways via
`consensus_general_across`:

- **`"replicates"` (default):** Pools predictions across all replicates
  of all selected models before computing each consensus metric. In this
  case, dispersion metrics such as `range` and `stdev` reflect overall
  variability across both replicates and models.
- **`"models"`:** First summarizes each selected model’s central
  tendency across its replicates (using `"median"` if requested,
  otherwise `"mean"`), and then computes each consensus metric across
  those per-model summaries. In this case, dispersion metrics such as
  `range` and `stdev` reflect variability across models.

For example, when multiple models are selected and
`consensus_general_across = "models"`, the function computes a
central-tendency summary across replicates for each selected model, and
then takes the `mean`, `median`, `range`, and `stdev` across those model
summaries. Note that in this example `fitted_model_maxnet` contains only
one selected model (`Model_1`), so both options reuse the single model’s
consensus and the resulting difference maps are zero everywhere.

In theory, the choice between pooling across replicates or summarizing
across models has less impact on central tendency metrics such as the
mean, while having a stronger effect on dispersion metrics like standard
deviation and range.

``` r

# Compute general consensus across all replicates (default behavior)
p_across_replicates <- predict_selected(models = fitted_model_maxnet,
                                        new_variables = var,
                                        consensus_general_across = "replicates",
                                        progress_bar = FALSE)

# Compute general consensus across model-level summaries
p_across_models <- predict_selected(models = fitted_model_maxnet,
                                    new_variables = var,
                                    consensus_general_across = "models",
                                    progress_bar = FALSE)

# Compute pairwise differences for each consensus metric (replicates minus models)
p_difference <- lapply(names(p_across_models$General_consensus), function(x) {
  rx <- c(p_across_replicates$General_consensus[[x]],
          p_across_models$General_consensus[[x]])
  terra::diff(rx)
})

# Combine into a single SpatRaster and plot differences across metrics
p_difference <- terra::rast(p_difference)
terra::plot(p_difference,
            main = paste("Difference:",
                         names(p_across_models$General_consensus)))
```

![](model_predictions_files/figure-html/unnamed-chunk-3-1.png)

### Output type

Maxnet models produce four different types of output for their
predictions: raw, cumulative, logistic, and cloglog. These are described
in [Merow et
al. 2013](https://nsojournals.onlinelibrary.wiley.com/doi/10.1111/j.1600-0587.2013.07872.x)
and [Phillips et
al. 2017](https://nsojournals.onlinelibrary.wiley.com/doi/10.1111/ecog.03049).

All four output types are monotonically related; thus, rank-based
metrics for model fit (e.g., omission rate and partial ROC) will be
identical. However, the output types have different scaling, which leads
to distinct interpretations and visually different prediction maps.

- **Raw (or exponential) output** is interpreted as a Relative
  Occurrence Rate (ROR). The ROR sums to 1 when predicted to the data
  used to train the model.
- **Cumulative output** assigns to a location the sum of all raw values
  less than or equal to the raw value for that location, and then
  rescales this to range between 0 and 100. Cumulative output can be
  interpreted in terms of an omission rate because thresholding at a
  value of *c* to predict a suitable/unsuitable cell will omit
  approximately *c*% of presences.
- **Cloglog output (Default)** transforms the raw values into a scale of
  relative suitability ranging between 0 and 1, using a logistic
  transformation based on a user-specified parameter ‘$`\tau`$’, which
  represents the probability of presence at ‘average’ presence
  locations. In this context, the tau value defaults to
  $`\tau \approx 0.632`$.
- **Logistic output** is similar to Cloglog, but it assumes that
  $`\tau = 0.5`$.

Let’s examine the differences between these four output types for Maxnet
models:

``` r

p_cloglog <- predict_selected(models = fitted_model_maxnet, new_variables = var, 
                              type = "cloglog", progress_bar = FALSE)
p_logistic <- predict_selected(models = fitted_model_maxnet, new_variables = var, 
                              type = "logistic", progress_bar = FALSE)
p_cumulative <- predict_selected(models = fitted_model_maxnet, new_variables = var, 
                                 type = "cumulative", progress_bar = FALSE)
p_raw <- predict_selected(models = fitted_model_maxnet, new_variables = var, 
                          type = "raw", progress_bar = FALSE)

# Plot the differences
par(mfrow = c(2, 2))
terra::plot(p_cloglog$General_consensus$mean, main = "Cloglog (Default)",
            zlim = c(0, 1))
terra::plot(p_logistic$General_consensus$mean, main = "Logistic", 
            zlim = c(0, 1))
terra::plot(p_cumulative$General_consensus$mean, main = "Cumulative",
            zlim = c(0, 1))
terra::plot(p_raw$General_consensus$mean, main = "Raw", zlim = c(0, 1))
```

![](model_predictions_files/figure-html/output%20types-1.png)

  

### Clamping variables

By default, predictions are performed with free extrapolation
(`extrapolation_type = "E"`). This can be problematic when the peak of
suitability occurs at the extremes of a variable’s range. For example,
let’s examine the response curve of the Maxnet model for `bio_1` (Annual
Mean Temperature):

``` r

response_curve(models = fitted_model_maxnet, variable = "bio_1", 
               extrapolation_factor = 1)
```

![](model_predictions_files/figure-html/response%20bio_1-1.png)

  

Note that higher suitability occurs at low values of the temperature
range. However, the lower limit of the calibration data used to fit the
models (dashed line) is at 13.1ºC. The assumption that suitability will
remain stable and then decrease at lower values of `bio_1` is based on
model extrapolation (the area to the left of the dashed line).
Suitability may decrease only at extremely low values, but the training
data are insufficient for the model to reliably predict this pattern.

One way to address this is by clamping the variables. This means that
all prediction values outside the training range (both below the lower
value and above the upper value) are set to the prediction values found
at the limits of the range. For example, in the calibration data for the
Maxnet models, the lower and upper limits for `bio_1` are 13.1ºC and
25.5ºC, respectively:

``` r

range(fitted_model_maxnet$calibration_data$bio_1)
#> [1] 13.14854 25.50059
```

  

To observe the effect of clamping this variable, let’s create a
hypothetical scenario where `bio_1` has very low values:

``` r

# From bio_1, reduce values
new_bio1 <- var$bio_1 - 5

# Create new scenario
new_var <- var

# Replace bio_1 with new_bio1 in this scenario
new_var$bio_1 <- new_bio1

# Plot the differences
par(mfrow = c(1, 2))
brks <- seq(8, 26, by = 2)

terra::plot(
  var$bio_1,
  main = "Original bio_1",
  type = "interval",
  breaks = brks
)

terra::plot(
  new_var$bio_1,
  main = "New bio_1",
  type = "interval",
  breaks = brks
)
```

![](model_predictions_files/figure-html/create%20scenario-1.png)

  

Let’s predict the Maxnet models for this new scenario with both free
extrapolation (`extrapolation_type = "E"`) and with clamped variables
(`extrapolation_type = "EC"`):

``` r

# Predict to hypothetical scenario with free extrapolation
p_free_extrapolation <- predict_selected(models = fitted_model_maxnet, 
                                         new_variables = new_var,  # New scenario
                                         consensus = "mean",
                                         extrapolation_type = "E",  # Free extrapolation (Default)
                                         progress_bar = FALSE)

# Predict to hypothetical scenario with clamping
p_clamping <- predict_selected(models = fitted_model_maxnet, 
                               new_variables = new_var,  # New scenario
                               consensus = "mean",
                               extrapolation_type = "EC",  # Extrapolation with clamping
                               progress_bar = FALSE)

# Get and see differences
p_difference <- p_free_extrapolation$General_consensus$mean - p_clamping$General_consensus$mean

# Plot the differences
par(mfrow = c(2, 2))
terra::plot(p_free_extrapolation$General_consensus$mean, 
            main = "Free extrapolation", zlim = c(0, 1))
terra::plot(p_clamping$General_consensus$mean, main = "Clamping",
             zlim = c(0, 1))
terra::plot(p_difference, main = "Difference")
terra::plot(new_bio1, main = "Hypothetical bio_1", type = "interval")
```

![](model_predictions_files/figure-html/unnamed-chunk-4-1.png)

  

Note that when we clamp the variables, regions with extremely low values
of (the hypothetical) `bio_1` exhibit higher predicted suitability
values compared to when free extrapolation is allowed.

By default, when `extrapolation_type = "EC"` is set, all variables are
clamped. You can specify which variables to clamp using the
`var_to_restrict` argument.

  

### No extrapolation

A more rigorous approach is to *predict with no extrapolation*. Here
regions outside the limits of the training data are assigned a
suitability value of 0. Let’s proceed to observe the differences:

``` r

# Predict to hypothetical scenario with no extrapolation
p_no_extrapolation <- predict_selected(models = fitted_model_maxnet, 
                                       new_variables = new_var,  # New scenario
                                       consensus = "mean",
                                       extrapolation_type = "NE",  # No extrapolation
                                       progress_bar = FALSE)
# Plot the differences
par(mfrow = c(2, 2))
terra::plot(p_free_extrapolation$General_consensus$mean, main = "Free extrapolation",
            zlim = c(0, 1))
terra::plot(p_clamping$General_consensus$mean, main = "Clamping",
            zlim = c(0, 1))
terra::plot(p_no_extrapolation$General_consensus$mean, main = "No extrapolation",
            zlim = c(0, 1))
terra::plot(new_bio1, main = "Hypothetical bio_1", type = "interval")
```

![](model_predictions_files/figure-html/no%20extrapolation-1.png)

  

In this example, a large portion of the predicted area shows zero
suitability. This is because, in this hypothetical scenario, much of the
region has temperature (bio_1) values lower than those in the training
data, which has a minimum of 13.1ºC. Suitability values greater than
zero are only in areas where `bio_1` falls within the training range.

By default, when `extrapolation_type = "NE"` is set, all variables are
considered for this process. You can specify a subset of variables to be
considered for extrapolation using the `var_to_restrict` argument.

  

## Binarize predictions

The `fitted_models` object stores the thresholds that can be used to
classify model predictions into suitable and unsuitable areas. These
thresholds correspond to the omission error rate used during model
selection (e.g., 5% or 10%).

You can access the omission error rate used to calculate the thresholds
directly from the object:

``` r

# Get omission error used to select models and calculate the thesholds
## For maxnet model
fitted_model_maxnet$omission_rate
#> [1] 10

## For glm
fitted_model_glm$omission_rate
#> [1] 10
```

  

In both models, a 10% omission error rate was used to calculate the
thresholds. This means that when predictions are binarized,
approximately 10% of the presence records used to train models will fall
into areas classified as unsuitable.

The thresholds are summarized in two ways: the mean and median across
replicates for each model, and the consensus mean and median across all
selected models (when more than one model is selected). Let’s check the
thresholds for the general consensus:

``` r

# For maxnet
fitted_model_maxnet$thresholds$consensus
#> $mean
#> [1] 0.3384239
#> 
#> $median
#> [1] 0.3355752

# For glm
fitted_model_glm$thresholds$consensus
#> $mean
#> [1] 0.1538282
#> 
#> $median
#> [1] 0.1562745
```

  

Let’s use these threshold values to binarize models predictions:

``` r

# Get the threshold values for models (general consensus)
thr_mean_maxnet <- fitted_model_maxnet$thresholds$consensus$mean  # Maxnet
thr_mean_glm <- fitted_model_glm$thresholds$consensus$mean  # glm

# Binarize models
mean_maxnet_bin <- (p_maxnet$General_consensus$mean >= thr_mean_maxnet) * 1
mean_glm_bin <- (p_glm$General_consensus$mean >= thr_mean_glm) * 1

# Compare results
par(mfrow = c(1, 2))  # Set grid to plot
terra::plot(mean_maxnet_bin, main = "Maxnet")
terra::plot(mean_glm_bin, main = "GLM")
```

![](model_predictions_files/figure-html/binarize%20models-1.png)

  

``` r

# Reset plotting parameters
par(original_par) 
```

  

## Saving predictions

We can save the predictions to the disk by setting `write_files = TRUE`.
When this option is enabled, you must provide a directory path in the
`out_dir` argument.

If `new_variables` is a `SpatRaster`, the function will save files as
GeoTIFF (.tif) files. If `new_variables` is a `data.frame`, the function
will save the output files as Comma Separated Value (.csv) files.

``` r

p_save <- predict_selected(models = fitted_model_maxnet, 
                           new_variables = var, 
                           write_files = TRUE,  # To save to the disk
                           write_replicates = TRUE,  # To save predictions for each replicate
                           out_dir = tempdir(),  # Directory to save the results (temporary directory)
                           progress_bar = FALSE)
```

  

Alternatively, we can use
[`writeRaster()`](https://rspatial.github.io/terra/reference/writeRaster.html)
to save specific output predictions manually. For example, to save only
the mean layer from the general consensus results:

``` r

terra::writeRaster(p_maxnet$General_consensus$mean, 
                   filename = file.path(tempdir(), "Mean_consensus.tif"))
```

  

## Detecting changes in predictions

To compare predictions between two single scenarios representing
different time periods (e.g., present vs. future or present vs. past),
the function
[`prediction_changes()`](https://marlonecobos.github.io/kuenm2/reference/prediction_changes.md)
can be used. This function helps to identify **loss (contraction)**,
**gain (expansion)**, and **stability (no change)** of suitable areas.

As an example, we will project the fitted model to a **single GCM**
representing future climatic conditions:

``` r

# Read layers representing future conditions
future_var <- terra::rast(system.file("extdata",
                                      "wc2.1_10m_bioc_ACCESS-CM2_ssp585_2081-2100.tif",
                                      package = "kuenm2"))
```

  

Next, we need to rename the variables so that they match the variable
names used when fitting the models. After that, we will also append the
static soil variable to the set of future variables.

``` r

# renaming layers to match names of variables used to fit the model
names(future_var) <- sub("bio0", "bio", names(future_var))
names(future_var) <- sub("bio", "bio_", names(future_var))
names(var)
#> [1] "bio_1"    "bio_7"    "bio_12"   "bio_15"   "SoilType"
names(future_var)
#> [1] "bio_1"  "bio_7"  "bio_12" "bio_15"

# Adding soil layer to future variable set
future_var <- c(future_var, var$SoilType)
```

  

Now we can generate predictions under future environmental conditions:

``` r

# Predict
p_future <- predict_selected(models = fitted_model_maxnet,
                             new_variables = future_var, 
                             progress_bar = FALSE)

# Plot consensus (mean)
terra::plot(c(p_maxnet$General_consensus$mean,
              p_future$General_consensus$mean),
            main = c("Present", "Future (SSP 585, 2081-2100)"))
```

![](model_predictions_files/figure-html/unnamed-chunk-6-1.png)

  

To identify how suitable areas change between scenarios, we can use
[`prediction_changes()`](https://marlonecobos.github.io/kuenm2/reference/prediction_changes.md).
This function computes binary layers from the predictions using the
threshold stored in the fitted models, compares current and future
predictions, and then classifies each cell as gain, loss, or stable.

``` r

# Compute changes between scenarios
p_changes <- prediction_changes(current_predictions = p_maxnet$General_consensus$mean,
                                new_predictions = p_future$General_consensus$mean,
                                fitted_models = fitted_model_maxnet,
                                predicted_to = "future")

# Plot result
terra::plot(p_changes)
```

![](model_predictions_files/figure-html/detect%20changes-1.png)

  

In this example, we are comparing current and future predictions, so we
set `predicted_to = "future"`. If a comparison with past predictions is
needed, this argument should be set accordingly to ensure that
categories of change or stability are assigned correctly.

The
[`prediction_changes()`](https://marlonecobos.github.io/kuenm2/reference/prediction_changes.md)
function is designed to compute changes between single scenarios,
meaning that the new scenario is represented by one set of layers. If
projections include multiple GCMs, the function
[`projection_changes()`](https://marlonecobos.github.io/kuenm2/reference/projection_changes.md)
should be used instead. For more details on projecting models and
detecting changes with summaries across multiple scenarios, see the
vignette [6. Project Models to Multiple
Scenarios](https://marlonecobos.github.io/kuenm2/articles/model_projections.md).
