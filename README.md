# NO<sub>2</sub> and aerosol over the Niger Delta (Sentinel-5P TROPOMI)

Satellite analysis of tropospheric NO<sub>2</sub> and absorbing aerosol index over the Niger Delta, Nigeria, from December 2023 to January 2025. NASA FIRMS heat sources are used as a proxy for gas flaring sites.

## Background

In 2023 I volunteered at the National Space Research and Development Agency (NASRDA) in Nigeria, where I worked with Sentinel-5P TROPOMI data on NO<sub>2</sub> and aerosols over the Niger Delta. The aim was to understand how satellite observations can track air pollution from sources such as gas flaring and oil-related activity.

This repository is a complete, reproducible version of that analysis. The code was written in 2026 with AI assistance (Claude) and run on real data from Google Earth Engine and NASA FIRMS. No synthetic data is used.

## Study area and period

- Area: 4.0 to 6.5°N, 5.0 to 8.5°E (Niger Delta)
- Period: 1 December 2023 to 31 January 2025
- Seasons: dry = November to March, wet = April to October

## Data

| Data | Source |
|---|---|
| Tropospheric NO<sub>2</sub> column | Sentinel-5P OFFL L3 NO<sub>2</sub> (`COPERNICUS/S5P/OFFL/L3_NO2`) in Google Earth Engine |
| Absorbing aerosol index | Sentinel-5P OFFL L3 AER_AI (`COPERNICUS/S5P/OFFL/L3_AER_AI`) in Google Earth Engine |
| Heat sources (flare proxy) | NASA FIRMS VIIRS S-NPP and NOAA-20 (375 m), standard processing |

Earth Engine already removes low quality pixels before the data reach the user (qa_value above 0.75 for NO<sub>2</sub> and 0.8 for the aerosol index, according to the Earth Engine dataset documentation). The qa_value itself is not available in the Level-3 data, so the number of removed pixels cannot be counted.

## Methods

1. Mean NO<sub>2</sub> was calculated for the whole period and for each month, and converted from mol/m² to µmol/m².
2. Months were grouped into dry and wet seasons and compared. December and January were also compared between years.
3. The number of valid observations per pixel was counted for each month and compared with the number of days in the month.
4. FIRMS detections were combined (S-NPP and NOAA-20), cut to the study area and period, and filtered to static sources (type 2 and 3) with low confidence removed. Repeated detections were merged into 218 unique sites (about 1 km grid).
5. Mean aerosol index was mapped for the whole period.

## Results

**Mean NO<sub>2</sub> with flare sites**

![Mean NO2 with flare sites](Figures/Maps/map_mean_NO2_with_flares.png)

Mean NO<sub>2</sub> over the area was about 27.5 µmol/m². The highest values are around 7.0°E, 4.8°N, and many flare sites lie near areas of higher NO<sub>2</sub>. Many sites also lie in areas of moderate NO<sub>2</sub>, and other sources (traffic, power, burning) also add NO<sub>2</sub>, so this map does not show that flaring causes the patterns.

**Monthly NO<sub>2</sub>**

![Monthly NO2](Figures/Chart/line_monthly_NO2.png)

Monthly mean NO<sub>2</sub> was lowest in July 2024 (about 13 µmol/m²) and highest in January 2025 (about 37 µmol/m²).

**Seasonal and year-to-year change**

![NO2 by season](Figures/Chart/bar_NO2_by_season.png)

![Year-to-year change](Figures/Chart/bar_NO2_year_to_year.png)

The dry season averaged about 31 µmol/m² and the wet season about 17 µmol/m². December 2024 (about 34) was higher than December 2023 (about 29), and January 2025 (about 37) was slightly higher than January 2024 (about 36). With only 14 months of data, these year-to-year differences are suggestive only.

**Valid data**

![Days without valid data](Figures/Chart/bar_days_without_valid_NO2.png)

Valid NO<sub>2</sub> data were available on about 27 of 31 days per pixel in dry-season months, but only about 6 to 9 days in July to September, mainly because of cloud cover. Wet-season averages are therefore less certain.

**Aerosol index**

![Aerosol index](Figures/Maps/map_aerosol_index.png)

The mean absorbing aerosol index was about 0.11 (range about -0.09 to 0.32), with lower values over the southern Delta and higher values to the north. The range is small, so the variation is modest.

## Limitations

- FIRMS static sources are a proxy for gas flares, not a dedicated flare inventory.
- The data are coarse (a few kilometres), so individual flares cannot be resolved.
- NO<sub>2</sub> also comes from traffic, power generation and biomass burning, so no causal link to flaring is claimed.
- Cloud cover leaves far fewer valid observations in the wet season.
- The record is only 14 months long.
- The aerosol index shows UV-absorbing aerosol such as smoke and dust. It is not a direct measure of pollution, and the cause of its spatial pattern was not investigated.

## How to run

1. Open `niger_delta_no2_tropomi.ipynb` in Google Colab.
2. Sign up for Google Earth Engine (free for non-commercial use) and create a Cloud project. Put its ID in the settings cell in place of `YOUR-PROJECT-ID`.
3. Request the FIRMS data at https://firms.modaps.eosdis.nasa.gov/download/ (country Nigeria, VIIRS S-NPP and NOAA-20, 2023-12-01 to 2025-01-31, CSV). Upload the two CSV files to `MyDrive/NigerDelta_TROPOMI/data/` in Google Drive. The notebook reads them as `fire_archive_J1V-C2_857914.csv` and `fire_archive_SV-C2_857915.csv`. If your files have different names, change them in the flare cell.
4. Run the cells from top to bottom.

## Files

- `niger_delta_no2_tropomi.ipynb`: the analysis notebook
- `*.png`: figures from the notebook

## Data credits

Contains modified Copernicus Sentinel data (Sentinel-5P TROPOMI), accessed through Google Earth Engine. Fire data from NASA FIRMS (LANCE, NASA ESDIS).