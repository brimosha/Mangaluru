import os
import csv
import time
from io import BytesIO
import pandas as pd
import requests

os.makedirs("Data", exist_ok=True)

CSV_PATH = "Data/MlrRaindata.csv"
ARCHIVE_URL = "https://archive-api.open-meteo.com/v1/archive"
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
}

if not os.path.exists(CSV_PATH):
    response = requests.get(ARCHIVE_URL, params=RAIN_PARAMS, timeout=90)
    response.raise_for_status()
    payload = response.json()
    dates = payload["daily"]["time"]
    rain = [
        val if val is not None else 0.0
        for val in payload["daily"]["precipitation_sum"]
    ]
    with open(CSV_PATH, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["date", "precip_mm"])
        writer.writerows(zip(dates, rain))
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

for filename, url in GROUNDWATER_FILES.items():
    path = os.path.join("Data", filename)
    if os.path.exists(path):
        continue
    response = requests.get(url, timeout=90)
    response.raise_for_status()
    content = response.content.lstrip().lower()
    if not content or content.startswith((b"<!doctype html", b"<html")):
        raise ValueError(f"Groundwater resource did not return CSV data: {url}")
    groundwater = pd.read_csv(BytesIO(response.content))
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