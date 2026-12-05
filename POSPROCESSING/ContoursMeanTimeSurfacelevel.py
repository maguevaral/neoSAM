"""Time-averaged surface-level contour plot of a SAM output variable.

Reads a SAM NetCDF output file, computes the mean of a requested variable
over the entire simulated period, and draws a SINGLE contour map of the
surface level over the simulation domain. The map is saved to the
requested output file.

Usage:
    python ContoursMeanTimeSurfacelevel.py <inputfile> <outputfile> <variable>

If a uv environment is set up, the same command can be run as:
    uv run ContoursMeanTimeSurfacelevel.py <inputfile> <outputfile> <variable>

Arguments:
    inputfile       Path to the input SAM NetCDF (.cdf/.nc) file.
    outputfile      Full path (including filename) of the output PNG,
                    e.g. /path/to/mean_contour.png. Parent directories
                    are created automatically if they do not exist.
    variable        Name of the variable to plot (e.g. pt, hum, topo).

Notes:
    * The mean is taken over the whole simulated time period.
    * Only the SURFACE level is plotted, so exactly one figure is produced.
      The surface is identified as the vertical level with the lowest mean
      altitude (from the 'alt' variable); if 'alt' is absent the first
      vertical level is used as a fallback.
"""

import sys  # Import sys for command line arguments
import os  # Import os for file path manipulations
import netCDF4 as nc  # Import netcdf4 to read CDF files
import numpy as np  # Import numpy for numerical operations
import matplotlib.pyplot as plt  # Import matplotlib for plotting
import cartopy.crs as ccrs  # Import cartopy crs for map projections
import cartopy.feature as cfeature  # Import cartopy features for borders/coastlines
from pathlib import Path  # Import Path for easier path handling


def main():
    # Check if the correct number of arguments are provided
    if len(sys.argv) != 4:
        print("Usage: python ContoursMeanTimeSurfacelevel.py "
              "<inputfile> <outputfile> <variable>")
        sys.exit(1)

    # Get input file, output file and variable name from arguments
    file_path = sys.argv[1]  # The path to the CDF file
    output_file = sys.argv[2]  # The full path of the output PNG
    var_name = sys.argv[3]  # The name of the variable to plot

    # Ensure the input file exists
    if not os.path.exists(file_path):
        print(f"Error: File {file_path} not found.")
        sys.exit(1)

    # Ensure the parent directory of the output file exists
    out_file = Path(output_file)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    # Open the NetCDF file
    ds = nc.Dataset(file_path, 'r')  # Open the dataset in read-only mode

    # Check if the requested variable exists in the file
    if var_name not in ds.variables:
        print(f"Error: Variable {var_name} not found in {file_path}")
        print("Available variables:", list(ds.variables.keys()))
        sys.exit(1)

    # Extract the variable data and coordinates
    data = ds.variables[var_name][:]  # Read the data into a numpy array
    lon = ds.variables['lon'][:]  # Read longitude
    lat = ds.variables['lat'][:]  # Read latitude

    # Average over the time dimension if it exists in the variable's dimensions
    var_dims = ds.variables[var_name].dimensions
    if 'time' in var_dims:
        time_axis = var_dims.index('time')  # Find the index of the 'time' dimension
        n_steps = data.shape[time_axis]
        print(f"Averaging {var_name} over the time axis (axis {time_axis}, "
              f"{n_steps} steps)...")
        data_mean = np.mean(data, axis=time_axis)  # Compute the mean over the time axis
    else:
        print(f"Variable {var_name} has no time dimension. Using existing values.")
        data_mean = data

    # After time-averaging the field may still carry vertical levels
    # (z, y, x). Keep only the SURFACE level so that exactly one figure is
    # produced. The surface is the vertical level with the lowest mean
    # altitude (from 'alt'); fall back to index 0 if 'alt' is absent.
    if data_mean.ndim == 3:
        if 'alt' in ds.variables:
            alt = ds.variables['alt'][:]  # Read altitude (z, y, x)
            mean_alt_per_level = np.nanmean(alt, axis=tuple(range(1, alt.ndim)))
            surface_idx = int(np.nanargmin(mean_alt_per_level))
        else:
            surface_idx = 0  # Fallback: first vertical level
        print(f"Variable has {data_mean.shape[0]} vertical levels. "
              f"Using the surface level (index {surface_idx}) for a single map...")
        data_mean = data_mean[surface_idx]

    if data_mean.ndim != 2:
        print(f"Error: Unsupported dimensionality {data_mean.ndim} for variable {var_name}")
        sys.exit(1)

    # Prepare a 2D longitude/latitude grid for plotting (lon/lat are stored
    # with a vertical dimension in SAM output; take the first level).
    plot_lon = lon[0] if lon.ndim == 3 else lon
    plot_lat = lat[0] if lat.ndim == 3 else lat

    ds.close()  # Close the NetCDF file

    # Build and save the single contour figure
    create_plot(file_path, var_name, plot_lon, plot_lat, data_mean, out_file)


def create_plot(original_file, var_name, lon, lat, field, out_file):
    """Create a single surface-level contour plot with a geographic background."""
    # The output path is provided directly by the user
    output_path = out_file

    # Create a figure with a PlateCarree projection (equidistant cylindrical)
    fig = plt.figure(figsize=(12, 10))
    ax = plt.axes(projection=ccrs.PlateCarree())

    # Zoom the map to the simulation domain (with a small margin)
    lon_span = float(lon.max() - lon.min())
    lat_span = float(lat.max() - lat.min())
    lon_pad = max(0.1 * lon_span, 0.5)
    lat_pad = max(0.1 * lat_span, 0.5)
    ax.set_extent([lon.min() - lon_pad, lon.max() + lon_pad,
                   lat.min() - lat_pad, lat.max() + lat_pad],
                  crs=ccrs.PlateCarree())

    # Add a light satellite-like background using Cartopy stock image
    ax.stock_img()  # Adds a low-res satellite image background

    # Add natural earth features
    ax.add_feature(cfeature.COASTLINE, linewidth=1, edgecolor='black')  # Coastlines
    ax.add_feature(cfeature.BORDERS, linewidth=0.8, edgecolor='gray')  # Country borders

    # Create the filled contour plot
    contour = ax.contourf(lon, lat, field, transform=ccrs.PlateCarree(),
                          cmap='viridis', levels=20)

    # Add a colorbar to indicate the scale of the variable
    cbar = plt.colorbar(contour, ax=ax, orientation='vertical', shrink=0.7)
    cbar.set_label(var_name)

    # Add a title with file name and variable
    plt.title(f"Time Average of {var_name} (surface level)\n"
              f"File: {Path(original_file).name}")

    # Add gridlines for reference
    ax.gridlines(draw_labels=True, alpha=0.5, linestyle='--')

    # Save the plot
    plt.savefig(output_path, bbox_inches='tight', dpi=300)
    print(f"Saved plot to: {output_path}")
    plt.close(fig)  # Close figure to free memory


if __name__ == "__main__":
    main()