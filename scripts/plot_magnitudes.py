import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter
import sys
import os

def plot_simulation_data(csv_filepath, magnitude="energy"):
    if not os.path.exists(csv_filepath):
        print(f"ERROR: The file '{csv_filepath}' was not found.")
        sys.exit(1)
        
    df = pd.read_csv(csv_filepath, sep=";")
    df.columns = df.columns.str.strip()

    if "energy" in df.columns and "time" in df.columns:
        dt = df["time"].diff().mean()
        df["energy_dissipation"] = -savgol_filter(df["kinetic_energy"], window_length=20, polyorder=1, deriv=1, delta=dt)
        df["energy_variation"] = (df["energy"] - df["energy"][0]) / df["energy"][0]
        df["energy_variation_%"] = df["energy_variation"] * 100
    else:
        print('Warning: "energy" or "time" column missing. Cannot calculate energy dissipation.')

    if magnitude not in df.columns:
        print(f'Error: Magnitude "{magnitude}" not found in the dataset.')
        print(f"Available magnitudes are: {", ".join(df.columns)}")
        sys.exit(1)

    plt.figure(figsize=(10, 6))
    plt.plot(df["time"], df[magnitude], color="b", linewidth=1.5, label=magnitude)
    plt.xlabel("time", fontsize=12)
    plt.ylabel(magnitude, fontsize=12)
    
    plt.legend(loc="best")
    plt.tight_layout()

    plt.show()

if __name__ == "__main__":
    # FILE_PATH = "./runs/kelvin_helmholtz/kelvin_helmholtz_magnitudes.csv" 
    FILE_PATH = "./runs/taylor_green/taylor_green_magnitudes.csv" 

    MAGNITUDE_TO_PLOT = "kinetic_energy" 
    # MAGNITUDE_TO_PLOT = "energy_dissipation" 
    # MAGNITUDE_TO_PLOT = "kinetic_energy"     
    # MAGNITUDE_TO_PLOT = "energy_variation_%" 
    
    plot_simulation_data(FILE_PATH, MAGNITUDE_TO_PLOT)