# # NO2 and aerosol over the Niger Delta
# I used satellite data (Sentinel-5P) to look at NO2 and aerosol from Dec 2023 to Jan 2025.
# The red dots are heat sources from NASA FIRMS. I use them as a guess for gas flares.

# ## settings


import ee
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from google.colab import drive

PROJECT_ID = 'YOUR-PROJECT-ID'
WEST, SOUTH, EAST, NORTH = 5.0, 4.0, 8.5, 6.5
START_DATE = '2023-12-01'
END_DATE = '2025-02-01'   # end date is not included
DATA_FOLDER = '/content/drive/MyDrive/NigerDelta_TROPOMI/data/'

# ## Connect to Drive and Earth Engine


drive.mount('/content/drive')
ee.Authenticate()
ee.Initialize(project=PROJECT_ID)
region = ee.Geometry.Rectangle([WEST, SOUTH, EAST, NORTH])
print("Connected")

# ## Get the flare sites


# load both files and join them
noaa20 = pd.read_csv(DATA_FOLDER + 'fire_archive_J1V-C2_857914.csv')
snpp = pd.read_csv(DATA_FOLDER + 'fire_archive_SV-C2_857915.csv')
fires = pd.concat([noaa20, snpp], ignore_index=True)
print("All detections:", len(fires))

# keep study area
fires = fires[(fires['latitude'] >= SOUTH) & (fires['latitude'] <= NORTH) &
              (fires['longitude'] >= WEST) & (fires['longitude'] <= EAST)]
print("In study area:", len(fires))

# keep study dates
fires['acq_date'] = pd.to_datetime(fires['acq_date'])
fires = fires[(fires['acq_date'] >= START_DATE) & (fires['acq_date'] < END_DATE)]
print("In study dates:", len(fires))

 (flare proxy), type 0 is vegetation fire
fires = fires[fires['type'].isin([2, 3])]
print("Static sources:", len(fires))

# drop low confidence
fires = fires[fires['confidence'] != 'l'].copy()
print("After confidence filter:", len(fires))

# merge repeats into sites (about 1 km)
fires['lat_round'] = fires['latitude'].round(2)
fires['lon_round'] = fires['longitude'].round(2)
sites = fires.groupby(['lat_round', 'lon_round']).size().reset_index(name='detections')
print("Unique sites:", len(sites))

# ## Get the monthly NO2


no2_band = 'tropospheric_NO2_column_number_density'
no2_collection = ee.ImageCollection('COPERNICUS/S5P/OFFL/L3_NO2').select(no2_band)

months = pd.date_range(START_DATE, '2025-01-01', freq='MS')

rows = []
for start in months:
    end = start + pd.offsets.MonthBegin(1)
    days_in_month = (end - start).days
    monthly = no2_collection.filterDate(start.strftime('%Y-%m-%d'), end.strftime('%Y-%m-%d'))

    # mean NO2 (mol/m2)
    mean_value = monthly.mean().reduceRegion(
        reducer=ee.Reducer.mean(), geometry=region,
        scale=5000, maxPixels=1e9).get(no2_band).getInfo()

    # average number of valid days per pixel
    valid_days = monthly.count().reduceRegion(
        reducer=ee.Reducer.mean(), geometry=region,
        scale=5000, maxPixels=1e9).get(no2_band).getInfo()

    rows.append({'month': start,
                 'no2_umol': mean_value * 1e6,   # mol/m2 to umol/m2
                 'days_in_month': days_in_month,
                 'valid_days': valid_days,
                 'days_without_valid_data': days_in_month - valid_days})
    print(start.strftime('%Y-%m'), round(mean_value * 1e6, 1), round(valid_days, 1), "of", days_in_month)

df = pd.DataFrame(rows)

# ## Map of NO2 with flare sites


# get an Earth Engine image as a grid of numbers
def get_grid(image, band):
    image = image.reproject(crs='EPSG:4326', crsTransform=[0.05, 0, WEST, 0, -0.05, NORTH])
    result = image.sampleRectangle(region=region, defaultValue=-9999).getInfo()
    grid = np.array(result['properties'][band])
    grid[grid == -9999] = np.nan
    return grid

# mean NO2 for the whole period, in umol/m2
mean_no2 = no2_collection.filterDate(START_DATE, END_DATE).mean()
no2_grid = get_grid(mean_no2, no2_band) * 1e6
print("Grid shape:", no2_grid.shape)
print("Mean NO2 (umol/m2):", np.nanmean(no2_grid))

plt.figure(figsize=(9, 7))
img = plt.imshow(no2_grid, extent=[WEST, EAST, SOUTH, NORTH], origin='upper', cmap='viridis')
plt.colorbar(img, label='Mean tropospheric NO2 column (µmol/m²)')
plt.scatter(sites['lon_round'], sites['lat_round'], s=8, c='red',
            edgecolor='white', linewidth=0.3,
            label='VIIRS static thermal sources (flare proxy)')
plt.xlabel('Longitude (°E)')
plt.ylabel('Latitude (°N)')
plt.title('Mean tropospheric NO2 and flaring hotspots, Niger Delta\n'
          'Dec 2023 to Jan 2025 (Sentinel-5P TROPOMI, NASA FIRMS VIIRS)')
plt.legend(loc='lower left')
plt.grid(alpha=0.3)
plt.show()

# ## Line chart of monthly NO2


plt.figure(figsize=(10, 5))
plt.plot(df['month'], df['no2_umol'], marker='o', color='darkred', label='Monthly mean NO2')
plt.xticks(df['month'], df['month'].dt.strftime('%Y-%m'), rotation=45)
plt.xlabel('Month')
plt.ylabel('Mean tropospheric NO2 column (µmol/m²)')
plt.title('Monthly mean tropospheric NO2 over the Niger Delta\nDec 2023 to Jan 2025')
plt.grid(alpha=0.3)
plt.legend()
plt.show()

# ##Bar chart by season


# dry = Nov to Mar, wet = Apr to Oct
def season_period(date):
    if date < pd.Timestamp('2024-04-01'):
        return 'Dry 2023/24\n(Dec-Mar)'
    elif date < pd.Timestamp('2024-11-01'):
        return 'Wet 2024\n(Apr-Oct)'
    else:
        return 'Dry 2024/25\n(Nov-Jan)'

df['period'] = df['month'].apply(season_period)
season_means = df.groupby('period', sort=False)['no2_umol'].mean()
print(season_means)

plt.figure(figsize=(7, 5))
plt.bar(season_means.index, season_means.values, color=['orange', 'steelblue', 'orange'])
plt.xlabel('Season period')
plt.ylabel('Mean tropospheric NO2 column (µmol/m²)')
plt.title('Mean NO2 by season, Niger Delta\n(Dry = Nov to Mar, Wet = Apr to Oct)')
plt.show()

# ## Bar chart: this year vs last year


values = df.set_index('month')['no2_umol']
first_year = [values[pd.Timestamp('2023-12-01')], values[pd.Timestamp('2024-01-01')]]
second_year = [values[pd.Timestamp('2024-12-01')], values[pd.Timestamp('2025-01-01')]]

plt.figure(figsize=(8, 5))
plt.bar([-0.2, 0.8], first_year, width=0.4, label='Dec 2023 and Jan 2024')
plt.bar([0.2, 1.2], second_year, width=0.4, label='Dec 2024 and Jan 2025')
plt.xticks([0, 1], ['December', 'January'])
plt.ylim(0, 45)
plt.xlabel('Month')
plt.ylabel('Mean tropospheric NO2 column (µmol/m²)')
plt.title('Year-to-year change in NO2, Niger Delta')
plt.legend(loc='upper center', ncol=2, fontsize=8)
plt.show()

# ## Bar chart of days with no good data


# low quality pixels are already removed by Earth Engine (qa_value > 0.75)
plt.figure(figsize=(10, 5))
plt.bar(df['month'].dt.strftime('%Y-%m'), df['days_without_valid_data'], color='gray')
plt.xlabel('Month')
plt.ylabel('Days per pixel without valid NO2 data')
plt.title('Days without valid NO2 retrievals after quality filtering (qa_value > 0.75)\n'
          'Niger Delta, Dec 2023 to Jan 2025 (mainly cloud cover)')
plt.xticks(rotation=45)
plt.grid(axis='y', alpha=0.3)
plt.show()

# ## Map of aerosol


aer_band = 'absorbing_aerosol_index'
aer_collection = ee.ImageCollection('COPERNICUS/S5P/OFFL/L3_AER_AI').select(aer_band)

mean_aer = aer_collection.filterDate(START_DATE, END_DATE).mean()
aer_grid = get_grid(mean_aer, aer_band)
print("Mean aerosol index:", np.nanmean(aer_grid))
print("Min and max:", np.nanmin(aer_grid), np.nanmax(aer_grid))

plt.figure(figsize=(9, 7))
img = plt.imshow(aer_grid, extent=[WEST, EAST, SOUTH, NORTH], origin='upper', cmap='YlOrBr')
plt.colorbar(img, label='Mean absorbing aerosol index (unitless)')
plt.xlabel('Longitude (°E)')
plt.ylabel('Latitude (°N)')
plt.title('Mean absorbing aerosol index, Niger Delta\n'
          'Dec 2023 to Jan 2025 (Sentinel-5P TROPOMI)')
plt.grid(alpha=0.3)
plt.show()
