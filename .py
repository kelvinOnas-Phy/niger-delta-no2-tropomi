# NO2 and aerosol over the Niger Delta
# Sentinel-5P data from Dec 2023 to Jan 2025
# Red dots = VIIRS thermal anomalies (used as flare proxy)

import ee
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from google.colab import drive

PROJECT_ID = 'YOUR-PROJECT-ID'   # replace with your own Earth Engine / Google Cloud project ID
WEST, SOUTH, EAST, NORTH = 5.0, 4.0, 8.5, 6.5
START_DATE = '2023-12-01'
END_DATE = '2025-02-01'          # end date exclusive
DATA_FOLDER = '/content/drive/MyDrive/NigerDelta_TROPOMI/data/'

# mount Drive, authenticate, set up the study box
drive.mount('/content/drive')
ee.Authenticate()
ee.Initialize(project=PROJECT_ID)
region = ee.Geometry.Rectangle([WEST, SOUTH, EAST, NORTH])
print(f"Earth Engine initialised (project {PROJECT_ID}); "
      f"box {WEST}-{EAST} E, {SOUTH}-{NORTH} N")


# ---------- load and clean FIRMS data ----------
noaa20 = pd.read_csv(DATA_FOLDER + 'fire_archive_J1V-C2_857914.csv')
snpp = pd.read_csv(DATA_FOLDER + 'fire_archive_SV-C2_857915.csv')
fires = pd.concat([noaa20, snpp], ignore_index=True)
print(f"{len(fires)} detections in the two VIIRS archives (NOAA-20 + S-NPP)")

# study area
fires = fires[(fires['latitude'] >= SOUTH) & (fires['latitude'] <= NORTH) &
              (fires['longitude'] >= WEST) & (fires['longitude'] <= EAST)]
print(f"{len(fires)} inside the study box")

# study period
fires['acq_date'] = pd.to_datetime(fires['acq_date'])
fires = fires[(fires['acq_date'] >= START_DATE) & (fires['acq_date'] < END_DATE)]
print(f"{len(fires)} within {START_DATE} to {END_DATE} (exclusive)")

# FIRMS type: 0 = presumed vegetation fire, 1 = active volcano,
# 2 = other static land source, 3 = offshore. Keep 2 and 3 as the flare proxy.
fires = fires[fires['type'].isin([2, 3])]
print(f"{len(fires)} static sources (type 2 or 3)")

# VIIRS confidence is categorical (l / n / h = low / nominal / high).
# Only 'l' is dropped; nominal and high are kept.
fires = fires[fires['confidence'] != 'l'].copy()
print(f"{len(fires)} left after dropping low-confidence detections")

# group nearby detections into sites (~1 km)
fires['lat_round'] = fires['latitude'].round(2)
fires['lon_round'] = fires['longitude'].round(2)
sites = fires.groupby(['lat_round', 'lon_round']).size().reset_index(name='detections')
print(f"{len(sites)} distinct sites on the 0.01° (~1 km) grid")


# ---------- monthly NO2 ----------
no2_band = 'tropospheric_NO2_column_number_density'
no2_collection = ee.ImageCollection('COPERNICUS/S5P/OFFL/L3_NO2').select(no2_band)

months = pd.date_range(START_DATE, '2025-01-01', freq='MS')
rows = []

for start in months:
    end = start + pd.offsets.MonthBegin(1)
    days_in_month = (end - start).days

    monthly = no2_collection.filterDate(start.strftime('%Y-%m-%d'), end.strftime('%Y-%m-%d'))

    mean_val = monthly.mean().reduceRegion(
        reducer=ee.Reducer.mean(),
        geometry=region,
        scale=5000,
        maxPixels=1e9
    ).get(no2_band).getInfo()

    # count() gives the number of valid (unmasked) retrievals at each pixel in
    # the month; reduceRegion(mean) then averages that over the region. So
    # valid_days is the mean number of valid retrievals per pixel, not an exact
    # count of calendar days with a retrieval somewhere in the box. Likewise,
    # days_without_valid_data is an average per-pixel gap, not a day count.
    valid_days = monthly.count().reduceRegion(
        reducer=ee.Reducer.mean(),
        geometry=region,
        scale=5000,
        maxPixels=1e9
    ).get(no2_band).getInfo()

    rows.append({
        'month': start,
        'no2_umol': mean_val * 1e6,          # convert to µmol/m²
        'days_in_month': days_in_month,
        'valid_days': valid_days,
        'days_without_valid_data': days_in_month - valid_days
    })
    print(f"{start:%Y-%m}  NO2 = {mean_val * 1e6:5.1f} µmol/m², "
          f"~{valid_days:.1f} valid retrievals per pixel out of {days_in_month} days")

df = pd.DataFrame(rows)


# ---------- helper to get grid ----------
def get_grid(image, band):
    image = image.reproject(crs='EPSG:4326', crsTransform=[0.05, 0, WEST, 0, -0.05, NORTH])
    result = image.sampleRectangle(region=region, defaultValue=-9999).getInfo()
    grid = np.array(result['properties'][band])
    grid[grid == -9999] = np.nan
    return grid


# ---------- mean NO2 map + flare sites ----------
mean_no2 = no2_collection.filterDate(START_DATE, END_DATE).mean()
no2_grid = get_grid(mean_no2, no2_band) * 1e6
print(f"NO2 grid: {no2_grid.shape[0]} x {no2_grid.shape[1]} cells (0.05°)")
print(f"Domain-mean NO2: {np.nanmean(no2_grid):.1f} µmol/m²")

plt.figure(figsize=(9, 7))
img = plt.imshow(no2_grid, extent=[WEST, EAST, SOUTH, NORTH], origin='upper', cmap='viridis')
plt.colorbar(img, label='Mean tropospheric NO2 (µmol/m²)')
plt.scatter(sites['lon_round'], sites['lat_round'], s=8, c='red',
            edgecolor='white', linewidth=0.3, label='VIIRS static sources (flare proxy)')
plt.xlabel('Longitude')
plt.ylabel('Latitude')
plt.title('Mean tropospheric NO2 and flaring hotspots\nNiger Delta, Dec 2023 – Jan 2025')
plt.legend(loc='lower left')
plt.grid(alpha=0.3)
plt.show()


# ---------- monthly time series ----------
plt.figure(figsize=(10, 5))
plt.plot(df['month'], df['no2_umol'], marker='o', color='darkred')
plt.xticks(df['month'], df['month'].dt.strftime('%Y-%m'), rotation=45)
plt.xlabel('Month')
plt.ylabel('Mean tropospheric NO2 (µmol/m²)')
plt.title('Monthly mean NO2 over the Niger Delta')
plt.grid(alpha=0.3)
plt.show()


# ---------- seasonal means ----------
# Dry = Nov-Mar, Wet = Apr-Oct; the record is split into three periods.
def get_period(date):
    if date < pd.Timestamp('2024-04-01'):
        return 'Dry\nDec 2023 – Mar 2024'
    elif date < pd.Timestamp('2024-11-01'):
        return 'Wet\nApr 2024 – Oct 2024'
    else:
        return 'Dry\nNov 2024 – Jan 2025'

df['period'] = df['month'].apply(get_period)
season_means = df.groupby('period', sort=False)['no2_umol'].mean()
print(season_means)

plt.figure(figsize=(7, 5))
plt.bar(season_means.index, season_means.values, color=['orange', 'steelblue', 'orange'])
plt.ylabel('Mean NO2 (µmol/m²)')
plt.title('Mean NO2 by season\n(Dry = Nov–Mar, Wet = Apr–Oct)')
plt.show()


# ---------- year-to-year comparison ----------
values = df.set_index('month')['no2_umol']
first = [values[pd.Timestamp('2023-12-01')], values[pd.Timestamp('2024-01-01')]]
second = [values[pd.Timestamp('2024-12-01')], values[pd.Timestamp('2025-01-01')]]

plt.figure(figsize=(8, 5))
plt.bar([-0.2, 0.8], first, width=0.4, label='Dec 2023 / Jan 2024')
plt.bar([0.2, 1.2], second, width=0.4, label='Dec 2024 / Jan 2025')
plt.xticks([0, 1], ['December', 'January'])
plt.ylim(0, 1.15 * max(first + second))   # headroom scales with the data
plt.ylabel('Mean NO2 (µmol/m²)')
plt.title('Year-to-year change in NO2')
plt.legend()
plt.show()


# ---------- missing data days ----------
# Per-pixel average gap (see valid_days note above), mostly cloud.
plt.figure(figsize=(10, 5))
plt.bar(df['month'].dt.strftime('%Y-%m'), df['days_without_valid_data'], color='gray')
plt.xlabel('Month')
plt.ylabel('Mean days without valid NO2 per pixel')
plt.title('Days with no valid retrievals (mainly cloud)')
plt.xticks(rotation=45)
plt.grid(axis='y', alpha=0.3)
plt.show()


# ---------- aerosol index map ----------
aer_band = 'absorbing_aerosol_index'
aer_collection = ee.ImageCollection('COPERNICUS/S5P/OFFL/L3_AER_AI').select(aer_band)

mean_aer = aer_collection.filterDate(START_DATE, END_DATE).mean()
aer_grid = get_grid(mean_aer, aer_band)
print(f"Domain-mean AAI: {np.nanmean(aer_grid):.2f} "
      f"(range {np.nanmin(aer_grid):.2f} to {np.nanmax(aer_grid):.2f})")

plt.figure(figsize=(9, 7))
img = plt.imshow(aer_grid, extent=[WEST, EAST, SOUTH, NORTH], origin='upper', cmap='YlOrBr')
plt.colorbar(img, label='Absorbing Aerosol Index')
plt.xlabel('Longitude')
plt.ylabel('Latitude')
plt.title('Mean absorbing aerosol index\nNiger Delta, Dec 2023 – Jan 2025')
plt.grid(alpha=0.3)
plt.show()
