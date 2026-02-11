import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

def plot_terrain(file_path):
    try:
        data = pd.read_csv(file_path, header=None).values
        
        Ny, Nx = data.shape
        print(f"Loaded terrain grid of size: {Nx} columns x {Ny} rows")

        x = np.linspace(0, Nx - 1, Nx)
        y = np.linspace(0, Ny - 1, Ny)
        X, Y = np.meshgrid(x, y)

        fig = plt.figure(figsize=(16, 6))

        ax1 = fig.add_subplot(1, 2, 1)
        im = ax1.imshow(data, origin='lower', cmap='terrain')
        plt.colorbar(im, ax=ax1, label='Elevation (Z)')
        ax1.set_title("2D Terrain Heatmap (Top View)")
        ax1.set_xlabel("Grid X (i)")
        ax1.set_ylabel("Grid Y (j)")

        ax2 = fig.add_subplot(1, 2, 2, projection='3d')
        surf = ax2.plot_surface(X, Y, data, cmap='terrain', edgecolor='none', alpha=0.8)
        ax2.set_title("3D Surface Reconstruction")
        ax2.set_xlabel("X")
        ax2.set_ylabel("Y")
        ax2.set_zlabel("Z")
        
        ax2.view_init(elev=30, azim=225)

        plt.tight_layout()
        plt.show()

    except FileNotFoundError:
        print(f"Error: The file '{file_path}' was not found.")
    except Exception as e:
        print(f"An error occurred: {e}")

if __name__ == "__main__":
    plot_terrain('./outputs/terrain_output.csv')