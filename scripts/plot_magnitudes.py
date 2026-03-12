import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter
import sys
import os

def plot_simulation_data(csv_filepath, magnitudes, normalize=False):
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

    plt.figure(figsize=(10, 6))
    plt.xlabel("time", fontsize=12)

    for mag in magnitudes:
        x = df["time"]
        y = df[mag]

        if normalize:
            y /= y[0]

        plt.plot(x, y, linewidth=1.5, label=mag)
        
        if mag not in df.columns:
            print(f'Error: Magnitude "{mag}" not found in the dataset.')
            print(f"Available magnitudes are: {", ".join(df.columns)}")
            sys.exit(1)

    
    plt.legend(loc="best")
    plt.tight_layout()

    plt.show()

if __name__ == "__main__":
    file_path = "./runs/atmospheric_flow/atmospheric_flow_magnitudes.csv" 

    magnitudes = ["energy", "kinetic_energy", "mass", "xMomentum", "zMomentum", "zMomentum"]

    plot_simulation_data(file_path, magnitudes, normalize=True)