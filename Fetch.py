import os
import csv
import sys
import tempfile
import time
from io import BytesIO
import numpy as np
import pandas as pd
import requests
from scipy.io import netcdf_file

os.makedirs("Data", exist_ok=True)

CSV_PATH = "Data/Archive/MlrRaindata.csv"
IMD_CSV_PATH = "Data/IMD_Mangaluru_0.25deg.csv"
os.makedirs(os.path.dirname(CSV_PATH), exist_ok=True)
ARCHIVE_URL = "https://archive-api.open-meteo.com/v1/archive"
IMD_URL = "https://www.imdpune.gov.in/cmpg/Griddata/RF25.php"
LAT, LON = 12.9141, 74.8560
START, END = "1980-01-01", "2025-12-31"
TIMEZONE = "Asia/Kolkata"
RAIN_PARAMS = {
    "latitude": LAT,
    "longitude": LON,
    "start_date": START,
    "end_date": END,
    "daily": "precipitation_sum",
    "timezone": TIMEZONE,
    "models": "era5",
}

if "--imd-only" not in sys.argv and not os.path.exists(CSV_PATH):
    response = requests.get(ARCHIVE_URL, params=RAIN_PARAMS, timeout=90)
    response.raise_for_status()
    payload = response.json()
    dates = payload["daily"]["time"]
    rain = [
        np.nan if val is None else val
        for val in payload["daily"]["precipitation_sum"]
    ]
    with open(CSV_PATH, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["date", "precip_mm"])
        writer.writerows(zip(dates, rain))


def fetch_imd_rainfall():
    if os.path.exists(IMD_CSV_PATH):
        return

    def download_year(year, netcdf_path):
        for attempt in range(1, 6):
            try:
                with requests.post(
                    IMD_URL,
                    data={"RF25": str(year)},
                    headers={"User-Agent": "Mangaluru rainfall comparison"},
                    stream=True,
                    timeout=(30, 300),
                ) as response:
                    response.raise_for_status()
                    disposition = response.headers.get("Content-Disposition", "")
                    if f"ind{year}_rfp25.nc" not in disposition:
                        raise ValueError(
                            f"Unexpected IMD response for {year}: "
                            f"{disposition or 'missing filename'}"
                        )

                    with open(netcdf_path, "wb") as netcdf_file_handle:
                        for chunk in response.iter_content(chunk_size=1024 * 1024):
                            if chunk:
                                netcdf_file_handle.write(chunk)
                return
            except requests.RequestException as error:
                if attempt == 5:
                    raise RuntimeError(
                        f"Could not download IMD rainfall for {year} after 5 attempts"
                    ) from error
                wait = 15 * attempt
                print(
                    f"IMD download for {year} failed ({error}); retrying in {wait}s",
                    flush=True,
                )
                time.sleep(wait)

    frames = []
    with tempfile.TemporaryDirectory() as temp_dir:
        for year in range(1980, 2025):
            netcdf_path = os.path.join(temp_dir, f"ind{year}_rfp25.nc")
            download_year(year, netcdf_path)

            dataset = netcdf_file(netcdf_path, "r", mmap=False)
            try:
                latitude = np.asarray(dataset.variables["LATITUDE"][:])
                longitude = np.asarray(dataset.variables["LONGITUDE"][:])
                lat_index = int(np.abs(latitude - LAT).argmin())
                lon_index = int(np.abs(longitude - LON).argmin())
                grid_lat, grid_lon = latitude[lat_index], longitude[lon_index]
                if not np.isclose(grid_lat, 13.0) or not np.isclose(grid_lon, 74.75):
                    raise ValueError(
                        f"Unexpected nearest IMD grid cell: {grid_lat}, {grid_lon}"
                    )

                time_variable = dataset.variables["TIME"]
                time_units = time_variable.units.decode("ascii")
                if not time_units.startswith("days since "):
                    raise ValueError(f"Unsupported IMD time units: {time_units}")
                origin = pd.Timestamp(time_units[len("days since "):])
                dates = origin + pd.to_timedelta(np.asarray(time_variable[:]), unit="D")
                expected_days = pd.date_range(f"{year}-01-01", f"{year}-12-31")
                if not dates.equals(expected_days):
                    raise ValueError(f"Unexpected IMD dates in annual file for {year}")

                rainfall_variable = dataset.variables["RAINFALL"]
                rainfall_units = rainfall_variable.units.decode("ascii")
                if rainfall_units != "mm":
                    raise ValueError(f"Unexpected IMD rainfall units: {rainfall_units}")
                rainfall = np.asarray(
                    rainfall_variable[:, lat_index, lon_index], dtype=float
                )
                missing = float(rainfall_variable.missing_value)
                rainfall[rainfall == missing] = float("nan")
                frames.append(pd.DataFrame({"date": dates, "precip_mm": rainfall}))
            finally:
                dataset.close()
            print(f"Extracted IMD grid cell for {year}", flush=True)
            if year < 2024:
                time.sleep(3)

    imd_rain = pd.concat(frames, ignore_index=True)
    if imd_rain["date"].duplicated().any() or imd_rain["date"].dt.year.nunique() != 45:
        raise ValueError("IMD annual files did not form a unique 1980–2024 daily series")
    imd_rain.to_csv(IMD_CSV_PATH, index=False, date_format="%Y-%m-%d")
    print(
        f"Saved {IMD_CSV_PATH} ({len(imd_rain)} days; "
        f"{imd_rain['precip_mm'].isna().sum()} missing)"
    )


if "--imd-only" in sys.argv:
    fetch_imd_rainfall()
    raise SystemExit(0)


CSV_PATH1 = "Data/NoaaOniData.csv"
URL1 = "https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt"

CENTER_MONTH = {
    "DJF": 1, "JFM": 2, "FMA": 3, "MAM": 4,
    "AMJ": 5, "MJJ": 6, "JJA": 7, "JAS": 8,
    "ASO": 9, "SON": 10, "OND": 11, "NDJ": 12,
}

if not os.path.exists(CSV_PATH1):
    response = requests.get(URL1, timeout=90)
    response.raise_for_status()
    raw_text = response.text

    rows = []
    for line in raw_text.splitlines()[1:]:
        parts = line.split()
        if len(parts) < 4 or parts[0] not in CENTER_MONTH:
            continue
        seas, yr, _, anom = parts[:4]
        rows.append((int(yr), CENTER_MONTH[seas], seas, float(anom)))

    rows.sort()

    with open(CSV_PATH1, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["year", "center_month", "season", "oni"])
        writer.writerows(rows)

CSV_PATH2 = "Data/IodDmiData.csv"
URL2 = "https://psl.noaa.gov/gcos_wgsp/Timeseries/Data/dmi.had.long.data"

if not os.path.exists(CSV_PATH2):
    response = requests.get(URL2, timeout=90)
    response.raise_for_status()
    raw_dmi = response.text

    dmi_rows = []
    for line in raw_dmi.splitlines()[1:]:
        parts = line.split()
        if len(parts) != 13 or not parts[0].isdigit():
            continue
        yr = int(parts[0])
        for month, val_str in enumerate(parts[1:], start=1):
            val = float(val_str)
            if val <= -999.0:  # Ignore NOAA missing-value placeholders (-9999)
                continue
            dmi_rows.append((yr, month, val))

    dmi_rows.sort()

    with open(CSV_PATH2, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["year", "month", "dmi"])
        writer.writerows(dmi_rows)

GROUNDWATER_FILES = {
    "CGWB_Surathkal_Quarterly_Groundwater_1991_2020.csv": (
        "https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/"
        "resource/3dacbc24-b45c-4ffe-8099-f69728ca711b/download/"
        "gwl_manual_quarterly_cgwb_ka_1991_2020.csv"
    ),
    "CGWB_Surathkal_Quarterly_Groundwater_2021_2025.csv": (
        "https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/"
        "resource/7b76b032-99a5-4725-8a5b-125346e7aebf/download/"
        "gwl_manual_quarterly_cgwb_ka_2021_2025.csv"
    ),
}

GROUNDWATER_COLUMNS = [
    "Station",
    "District",
    "Latitude",
    "Longitude",
    "Data Acquisition Time",
    "Groundwater Level Quarterly Manual (meter)",
]

groundwater_failures = []

for filename, url in GROUNDWATER_FILES.items():
    path = os.path.join("Data", filename)
    if os.path.exists(path):
        continue
    content_bytes = None
    for attempt in range(1, 6):
        try:
            response = requests.get(url, timeout=(30, 90))
            response.raise_for_status()
            content_bytes = response.content
            break
        except requests.RequestException as error:
            if attempt == 5:
                groundwater_failures.append((filename, str(error)))
                print(
                    f"Warning: could not download {filename} after 5 attempts: "
                    f"{error}"
                )
            else:
                time.sleep(2 * attempt)
    if content_bytes is None:
        continue
    content = content_bytes.lstrip().lower()
    if not content or content.startswith((b"<!doctype html", b"<html")):
        raise ValueError(f"Groundwater resource did not return CSV data: {url}")
    groundwater = pd.read_csv(BytesIO(content_bytes))
    missing_columns = set(GROUNDWATER_COLUMNS) - set(groundwater.columns)
    if missing_columns:
        raise ValueError(f"Missing columns in groundwater resource: {sorted(missing_columns)}")
    surathkal = groundwater.loc[
        groundwater["Station"].astype(str).str.strip().str.lower().eq("surathkal"),
        GROUNDWATER_COLUMNS,
    ]
    if surathkal.empty:
        raise ValueError(f"No Surathkal records found in groundwater resource: {url}")
    surathkal.to_csv(path, index=False)
    print(f"Saved {path} ({len(surathkal)} Surathkal records)")

# Download ET0 in five-year chunks, using the same location and period as rainfall.
ET0_PATH = "Data/MlrET0.csv"
ET0_VARS = [
    "et0_fao_evapotranspiration",
    "precipitation_sum",
]


def parse_et0(payload):
    daily = payload["daily"]
    return pd.DataFrame({
        "date": pd.to_datetime(daily["time"]),
        "et0_mm": daily["et0_fao_evapotranspiration"],
        "precip_check": daily["precipitation_sum"],
    })


def fetch_et0_chunk(start_date, end_date):
    params = {
        "latitude": LAT,
        "longitude": LON,
        "start_date": start_date,
        "end_date": end_date,
        "daily": ",".join(ET0_VARS),
        "timezone": TIMEZONE,
        "models": "era5",
    }

    for attempt in range(5):
        response = requests.get(ARCHIVE_URL, params=params, timeout=90)
        if response.status_code == 200:
            return parse_et0(response.json())
        print(
            f"HTTP {response.status_code}: {response.text[:200]} "
            f"(retry {attempt + 1}/5)"
        )
        time.sleep(15 * (attempt + 1))

    raise RuntimeError(f"Could not download ET0 from {start_date} to {end_date}")


if not os.path.exists(ET0_PATH):
    chunks = []
    start_year = int(START[:4])
    end_year = int(END[:4])
    chunk_start = start_year
    while chunk_start <= end_year:
        chunk_end = min(chunk_start + 4, end_year)
        start_date = f"{chunk_start}-01-01"
        end_date = f"{chunk_end}-12-31"
        print(f"Downloading ET0 {start_date} to {end_date} ...")
        chunks.append(fetch_et0_chunk(start_date, end_date))
        chunk_start = chunk_end + 1
        if chunk_start <= end_year:
            time.sleep(2)

    et0 = (
        pd.concat(chunks)
        .drop_duplicates("date")
        .sort_values("date")
        .reset_index(drop=True)
    )
    missing_et0 = int(et0["et0_mm"].isna().sum())
    if missing_et0:
        print(f"{missing_et0} missing ET0 values; filling by linear interpolation")
        et0["et0_mm"] = et0["et0_mm"].interpolate(limit_direction="both")
    et0[["date", "et0_mm", "precip_check"]].to_csv(ET0_PATH, index=False)
    print(f"Saved {ET0_PATH} ({len(et0)} days)")

    if os.path.exists(CSV_PATH):
        rain = pd.read_csv(CSV_PATH, parse_dates=["date"])
        common = rain.merge(et0, on="date")
        difference = (common["precip_mm"] - common["precip_check"]).abs()
        if len(difference):
            max_difference = difference.max()
            print(
                f"Rain consistency check: {len(common)} common days, "
                f"max difference = {max_difference:.3f} mm, "
                f"mean = {difference.mean():.4f} mm"
            )
            if max_difference > 0.5:
                print("Warning: ET0 precipitation differs from the rainfall CSV.")
            else:
                print("Rain consistency check passed.")

    monsoon = et0[et0["date"].dt.month.isin([6, 7, 8, 9])]
    print(f"JJAS mean ET0 = {monsoon['et0_mm'].mean():.2f} mm/day")

if groundwater_failures:
    failed_files = ", ".join(filename for filename, _ in groundwater_failures)
    raise RuntimeError(
        "ET0 processing completed, but these groundwater resources could not "
        f"be downloaded: {failed_files}"
    )