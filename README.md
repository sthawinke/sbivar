SBIVAR: Spatial BIVARiate association tests across disjoint coordinate
sets<img src='inst/Sbivar.jpg' align='right' height='20%' width='20%'/>
================

This repo provides code for performing bivariate association tests
between different spatial modalities measured on the same or consecutive
slices, possibly with disjoint coordinate sets. A common coordinate
framework as obtained from alignment is considered given. An extensive
description of the methods is available in our
[preprint](https://www.biorxiv.org/content/10.64898/2026.06.19.732250v1).

The package can be installed from BioConductor as follows:

``` r
BiocManager::install("sbivar")
```

Alternatively, the latest devel version can be installed from GitHub
(with suggested packages through dependencies = TRUE) as follows:

``` r
remotes::install_github("sthawinke/sbivar", build_vignettes = TRUE, dependencies = TRUE)
```

Once installed, you can load the package

``` r
library(sbivar)
```

As example dataset, we use the one by [Vicari et
al. (2024)](https://doi.org/10.1038/s41587-023-01937-y), which includes
replicated measurements of spatial transcriptomics and metabolomics
coprofiled on mouse brain sections. A subset of the data is available in
the *sbivar* package and can be loaded as:

``` r
data(Vicari)
```

This object consists of four lists of length six: *MetaboliteCoords* and
*TranscriptCoords* for the coordinates, and *TranscriptOutcomes* and
*MetaboliteOutcomes* for the feature measurements. Have a look at the
aligned coordinates:

``` r
par(mfrow = c(2, 3))
plotCoordsMulti(Vicari$TranscriptCoords, Vicari$MetaboliteCoords, cex = 0.1)
```

![](README_files/figure-gfm/plotvicari-1.png)<!-- -->

``` r
par(mfrow = c(1, 1))
```

## Single-image analysis

The Vicari data consist of six images which could be analysed jointly,
but for didactical purposes we also analyse a single image here, the
sample “V11L12-109_A1”.

``` r
singleSample <- "V11L12-109_A1"
singleStxCoords <- Vicari$TranscriptCoords[[singleSample]]
singleStx <- Vicari$TranscriptOutcomes[[singleSample]]
singleMetCoords <- Vicari$MetaboliteCoords[[singleSample]]
singleMet <- Vicari$MetaboliteOutcomes[[singleSample]]
```

Prepare multithreading

``` r
library(BiocParallel)
nCores <- 2
if (.Platform$OS.type == "unix") {
    # On unix-based systems (linux and macOS), use MulticoreParam
    register(MulticoreParam(nCores, stop.on.error = FALSE))
} else {
    # On windows, use SnowParam
    register(SnowParam(workers = nCores, type = "SOCK", stop.on.error = FALSE))
}
```

Now analyse this single sample using bivariate Moran’s I.

``` r
moranRes <- sbivar(singleStx, singleMet, singleStxCoords, singleMetCoords,
    method = "Moran's I"
)
```

    ## Starting sbivar analysis of a single image on 2 computing cores

    ## Testing significance of bivariate Moran's I for 25 feature pairs

    ## Calculating bivariate Moran's I statistics ...

    ## Fitting variograms for first modality (5 features) ...

    ## Fitting variograms for second modality (5 features) ...

    ## Calculating variances of bivariate Moran's I statistics ...

Have a look at the results:

``` r
topPairs(moranRes) 
```

    ##  Modality_X Modality_Y  Ixy_5e.06  Ixy_2e.04   Ixy_0.02 SE.Ixy._5e.06
    ##        Pcp4   Dopamine  1.691e-04  1.313e-04  6.216e-05     4.471e-05
    ##     mt.Atp6  Histidine  5.175e-05  2.628e-05  6.816e-06     1.826e-05
    ##        Fth1  Histidine -1.456e-05 -2.624e-05 -1.000e-05     1.823e-05
    ##        Pcp4  Histidine  2.982e-05  1.237e-05  3.039e-06     1.823e-05
    ##        Fth1 Tocopherol -1.414e-05 -1.423e-05 -3.451e-06     1.812e-05
    ##     mt.Atp6    Taurine  1.486e-06  1.481e-05  4.818e-06     1.812e-05
    ##  SE.Ixy._2e.04 SE.Ixy._0.02      pVal    pAdj
    ##      4.148e-05    2.877e-05 0.0004217 0.01054
    ##      7.456e-06    3.729e-06 0.0011550 0.01444
    ##      7.831e-06    3.391e-06 0.0019250 0.01604
    ##      6.870e-06    3.390e-06 0.1168000 0.43100
    ##      7.565e-06    2.874e-06 0.1362000 0.43100
    ##      7.116e-06    3.146e-06 0.1462000 0.43100

Plot the most significantly spatially associated gene-metabolite pair
Pcp4–Dopamine:

``` r
plotTopPair(moranRes, singleStx, singleMet, singleStxCoords, singleMetCoords)
```

![](README_files/figure-gfm/toppairsingle-1.png)<!-- -->

Write the results to a spreadsheet

``` r
writeSbivarToXlsx(moranRes, file = "myfile.xlsx")
```

## Multi-image analysis

Next, we analyse the six images jointly. First construct a variable
identifying the mouse, consisting of the first 10 characters of the
names:

``` r
mouse <- substr(names(Vicari$TranscriptOutcomes), 1, 10)
```

For the multi-image case, we use GAMs as measure of spatial association,
with a negative binomial outcome distribution for the transcriptome
data, and a gamma outcome distribution for the metabolome data. A
log-link is used in both cases.

``` r
multiGAMRes <- sbivar(
    X = Vicari$TranscriptOutcomes, Y = Vicari$MetaboliteOutcomes,
    Cx = Vicari$TranscriptCoords, Ey = Vicari$MetaboliteCoords,
    method = "GAMs", control = list("families" = list("X" = mgcv::nb(), "Y" = Gamma(lin = "log")))
)
```

    ## Starting sbivar analysis (GAMs) of 6 images on 2 computing cores

    ## Image 1 of 6

    ## Image 2 of 6

    ## Image 3 of 6

    ## Image 4 of 6

    ## Image 5 of 6

    ## Image 6 of 6

Next we plug the calculated correlations between the spline surfaces
into a linear model, with random effects for the individual mice:

``` r
design <- data.frame("mouse" = mouse)
multiGAMLmms <- fitLinModels(multiGAMRes, design, Formula = ~ (1 | mouse))
```

    ## Fitting 25 mixed effects models on 2 cores

Extract the results for the desired parameter (the intercept)

``` r
multiGAMLmmsRes <- extractResultsMulti(multiGAMLmms, design)
topPairs(multiGAMLmmsRes, parameter = "Intercept")
```

    ##  Modality_X Modality_Y Estimate      SE     pVal   pAdj
    ##        Fth1       GABA   0.4126 0.10220 0.009935 0.1617
    ##       Sparc Tocopherol  -0.1969 0.05513 0.016000 0.1617
    ##     mt.Atp6       GABA  -0.4231 0.12470 0.019400 0.1617
    ##       Sparc    Taurine  -0.3737 0.12020 0.026610 0.1663
    ##        Gnas   Dopamine  -0.2579 0.10240 0.053190 0.2208
    ##        Gnas Tocopherol   0.2059 0.08377 0.057400 0.2208

No features are significantly associated after multiplicity correction.
For illustration, we plot the feature pair with the smallest p-values
nevertheless:

``` r
plotTopPair(multiGAMLmmsRes,
    Xl = Vicari$TranscriptOutcomes, Yl = Vicari$MetaboliteOutcomes,
    Cxl = Vicari$TranscriptCoords, Eyl = Vicari$MetaboliteCoords
)
```

![](README_files/figure-gfm/topPairMulti-1.png)<!-- -->

A more extensive description of the sbivar functionality can be found in
the vignette, accessed by calling

``` r
browseVignettes("sbivar")
```
