"""List the variables available in a SAM NetCDF output file.

Opens a SAM NetCDF output file and prints, to the terminal, a neatly
aligned table with every variable it contains, its dimensions
(time / z / y / x), its shape and its number of dimensions. This is
useful to discover which variable names can be passed to the plotting
scripts.

Usage:
    python VariablesList.py <inputfile>

If a uv environment is set up, the same command can be run as:
    uv run VariablesList.py <inputfile>

Arguments:
    inputfile    Path to the input SAM NetCDF (.cdf/.nc) file.
"""

import sys  # Import sys for command line arguments
import os  # Import os for file existence checks
import netCDF4 as nc  # Import netcdf4 to read CDF files


def main():
    # Check if the correct number of arguments are provided
    if len(sys.argv) != 2:
        print("Usage: python VariablesList.py <inputfile>")
        sys.exit(1)

    # Get the input file path from the arguments
    file_path = sys.argv[1]

    # Ensure the input file exists
    if not os.path.exists(file_path):
        print(f"Error: File {file_path} not found.")
        sys.exit(1)

    # Open the NetCDF file in read-only mode
    ds = nc.Dataset(file_path, 'r')

    # Build one row per variable: name, dimensions, shape and rank
    rows = []
    for name, var in ds.variables.items():
        dims_str = "(" + ", ".join(var.dimensions) + ")"
        shape_str = str(tuple(var.shape))
        rows.append((name, dims_str, shape_str, str(var.ndim)))

    # Column headers and dynamically computed widths for a neat, aligned table
    headers = ["Variable", "Dimensions", "Shape", "NDims"]
    widths = [
        max(len(h), max((len(r[i]) for r in rows), default=0))
        for i, h in enumerate(headers)
    ]

    # Print the table title, header and separator
    print(f"Variables available in: {file_path}")
    print()
    print("  ".join(h.ljust(w) for h, w in zip(headers, widths)))
    print("  ".join("-" * w for w in widths))

    # Print one line per variable
    for row in rows:
        print("  ".join(cell.ljust(w) for cell, w in zip(row, widths)))

    # Print a summary line with the total number of variables
    print()
    print(f"Total variables: {len(rows)}")

    ds.close()  # Close the NetCDF file


if __name__ == "__main__":
    main()