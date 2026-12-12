# SpatVector Representing Calibration Area for *Araucaria angustifolia*

A spatial vector defining the calibration area used to extract
background points for fitting models of *Araucaria angustifolia*. The
polygon was derived from Trindade et al. (2025), using dispersal
simulations from the grinnell package (Machado-Stredel et al., 2021).

## Format

A `SpatVector` object.

## Value

No return value. Used with function
[`vect`](https://rspatial.github.io/terra/reference/vect.html) to bring
raster variables to analysis.

## References

Machado-Stredel, F., Cobos, M. E., & Peterson, A. T. (2021). A
simulation-based method for selecting calibration areas for ecological
niche models and species distribution models. Frontiers of Biogeography,
13(4). Trindade, W. C. F., Zwiener, V., Peterson, A. T., & Marques, M.
C. (2025). Life‐History Strategies Drive Plant Species Richness Patterns
in the Atlantic Forest Hotspot. Journal of Biogeography, 52(12), e70103.

## Examples

``` r
m <- terra::vect(system.file("extdata",
                             "m.gpkg",
                              package = "kuenm2"))
terra::plot(m)
```
