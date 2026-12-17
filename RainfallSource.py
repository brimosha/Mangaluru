import numpy as np


RAINFALL_CSV = "Data/IMD_Mangaluru_0.25deg.csv"
ERA5_RAINFALL_CSV = "Data/Archive/MlrRaindata.csv"


def classify_oni(values):
    oni = np.asarray(values, dtype=float)
    if not np.isfinite(oni).all():
        raise ValueError("ONI values must be finite before phase classification.")
    return np.select(
        [oni >= 0.5, oni <= -0.5],
        ["El Niño", "La Niña"],
        default="Neutral",
    )
