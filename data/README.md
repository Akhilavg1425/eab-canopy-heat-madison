# Input data

The raw inputs are not stored in this repository (about 20 MB in total). They are free to download. Place them in this `data/` folder and the script in `analysis/` finds them by file name.

## Landsat Collection 2 Level-2 surface temperature

Source: [USGS EarthExplorer](https://earthexplorer.usgs.gov/), WRS-2 path 24, row 30. For each scene, download the `ST_B10` band (surface temperature) and the `QA_PIXEL` band (cloud and water flags).

| Scene ID | Date |
|---|---|
| LC08_L2SP_024030_20150715_20200908_02_T1 | 15 July 2015 |
| LC08_L2SP_024030_20150731_20200908_02_T1 | 31 July 2015 |
| LC08_L2SP_024030_20220718_20220725_02_T1 | 18 July 2022 |
| LC09_L2SP_024030_20240731_20240801_02_T1 | 31 July 2024 |

## City of Madison street tree inventories

Source: City of Madison Urban Forestry, distributed through [GeoData@Wisconsin](https://geodata.wisc.edu/). Search for the dataset names below and download the zipped layers.

| File | Format |
|---|---|
| Madison_City_StreetTrees_2016.zip | File geodatabase |
| Madison_City_StreetTrees_2019.zip | Shapefile |
| Madison_City_StreetTrees_2024.zip | Shapefile |
| Madison_City_Urban_Forestry_Street_Trees_2025.zip | Shapefile |

The script unzips each archive the first time it runs.
