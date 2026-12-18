# Losing the Ash: Did Emerald Ash Borer Tree Removal Warm Madison?

**[Live report with interactive map](https://akhilavg1425.github.io/eab-canopy-heat-madison/)** · [Two-page summary (PDF)](docs/project_summary.pdf) · GEOG 560, UW–Madison, December 2026

![Ash loss, canopy change, baseline heat and relative warming by hexagon](images/hexagon_maps.png)

## Question

Emerald ash borer was confirmed in Madison in late 2013. The City then removed thousands of public street ash trees, and the removals were uneven across neighborhoods. I used that unevenness to ask whether the areas that lost more ash, or more street canopy, warmed more relative to the rest of the city.

## Answer

Ash loss by itself did not warm Madison's neighborhoods, but net loss of street canopy did.

- **Ash loss.** The top and bottom ash-loss quartiles differed in relative warming by 0.03 °C (Welch t = 0.28, p = 0.78), so I fail to reject H₀. High-loss areas were already about 1.7 °C hotter in 2015 and were still 1.7 °C hotter in 2022-24.
- **Canopy.** Hexagons that lost the most street canopy warmed 0.61 °C more than those that gained the most (p < 0.001). In first-difference OLS, each percentage point of canopy lost goes with 0.20 °C of relative warming (95% CI 0.13 to 0.27, adjusted R² = 0.22). Ash loss and canopy change were only weakly correlated (r = −0.16).
- **Spatial models.** OLS residuals were clustered (Moran's I = 0.31). The spatial lag model fit best (AIC 1439 vs 1558) and kept the canopy effect at 0.23 °C per point.
- **GWR.** Local canopy effects ranged from 0 to 0.32 °C per point and were significant in 28% of hexagons, mostly on the west side and in the southeast.
- **Random forest.** Spatial-block CV RMSE was 0.779 °C against 0.802 °C for OLS. A hinge test found 0.32 °C of cooling per point where canopy grew, but only 0.04 °C per point where it declined.

Replanting and the growth of other trees made up for much of the ash loss, and net canopy is what tracks temperature. These results show association, not cause: the City chose which trees to remove.

![Street canopy change vs LST change](images/canopy_vs_lst.png)

## Data

- Four nearly cloud-free July Landsat 8/9 Level-2 surface temperature scenes (2015 ×2, 2022, 2024) from USGS EarthExplorer.
- City of Madison street tree inventories for 2016, 2019, 2024 and 2025 (City of Madison Urban Forestry, via GeoData@Wisconsin). Live street ash fell from 23,463 in 2016 to 10,663 in 2024, almost all of it after 2019.

Scene IDs and download steps are in [data/README.md](data/README.md).

## Methods

- **Units.** 665 hexagons, 500 m across. Lakes masked with the Landsat water flag.
- **Canopy.** Street canopy estimated from each tree's trunk diameter with a USDA urban tree allometric equation (McPherson et al. 2016).
- **Outcome.** For each scene I subtracted the city-wide mean land temperature from every pixel. The outcome is each hexagon's change in that anomaly from 2015 to 2022/24, so a positive value means it warmed relative to the city.
- **Models.** Welch t-test on ash-loss quartiles, first-difference OLS, spatial lag and spatial error models, GWR, random forest with spatially blocked cross-validation, a hinge test for a threshold, and a scene-level time series.

## Limitations

There are only four scenes, and the 2015 baseline comes after EAB was found. Canopy rests on one allometric equation and leaves out private trees. I could not control for impervious-surface change directly. LST is a late-morning surface measure, not air temperature.

## Repository

```
index.html                 rendered R Notebook (the live report)
analysis/eab_lst_analysis.R R code from the notebook, in order
docs/project_summary.pdf   two-page summary
images/                    figures used in this README
data/README.md             input data sources (raw files not tracked)
```

## Run it

Install R 4.1 or later (the script uses the native pipe) and the packages loaded at the top of the script: `sf`, `terra`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `viridis`, `spdep`, `spatialreg`, `ranger`, `knitr`, `kableExtra`, `cowplot`, `htmltools`, `classInt` and `scales`. GWR is written by hand in the script, so it needs no extra package. Put the inputs in `data/` and run the script from the repository root. The interactive-map section reads Leaflet 1.9.4 from `lib/leaflet/`, so download Leaflet there first or skip that section.

## Credits

Akhila Vattaluri Gangireddigari, GEOG 560, University of Wisconsin–Madison. Landsat data courtesy of the U.S. Geological Survey. Street tree inventories courtesy of City of Madison Urban Forestry via GeoData@Wisconsin.

References: Fotheringham, Brunsdon & Charlton (2002), *Geographically Weighted Regression*; McPherson, van Doorn & Peper (2016), *Urban Tree Database and Allometric Equations*, USDA FS GTR PSW-253; Roberts et al. (2017), *Ecography* 40(8); Ziter et al. (2019), *PNAS* 116(15).
