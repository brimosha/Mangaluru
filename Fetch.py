import os
import json 
import csv
import urllib.request
import numpy as np
import matplotlib.pyplot as plt

os.makedirs("Data", exist_ok=True)

CSV_PATH="Data/MlrRaindata.csv"
URL = "https://archive-api.open-meteo.com/v1/archive?latitude=12.9141&longitude=74.8560&start_date=1980-01-01&end_date=2025-12-31&daily=precipitation_sum&timezone=Asia%2FKolkata"

if not os.path.exists(CSV_PATH):
    with urllib.request.urlopen(URL) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    dates = payload["daily"]["time"]
    rain = [val if val is not None else 0.0
        for val in payload["daily"]["precipitation_sum"]]
    with open(CSV_PATH, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["date", "precip_mm"])
        writer.writerows(zip(dates, rain))
else:
    dates, rain = [], []
    with open(CSV_PATH, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            dates.append(row["date"])
            rain.append(float(row["precip_mm"]))


CSV_PATH1 = "Data/NoaaOniData.csv"
URL1 = "https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt"

CENTER_MONTH = {
    "DJF": 1, "JFM": 2, "FMA": 3, "MAM": 4,
    "AMJ": 5, "MJJ": 6, "JJA": 7, "JAS": 8,
    "ASO": 9, "SON": 10, "OND": 11, "NDJ": 12,
}

if not os.path.exists(CSV_PATH1):
    with urllib.request.urlopen(URL1) as resp:
        raw_text = resp.read().decode("utf-8")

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