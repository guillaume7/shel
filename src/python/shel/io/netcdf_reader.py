"""
NetCDF I/O utilities for SHEL.

This module provides functions for reading and writing NetCDF files.
"""

import logging
import os
from typing import Any, Dict, Optional, Tuple

import numpy as np
import xarray as xr
from numpy.typing import NDArray

logger = logging.getLogger(__name__)


def read_variable(file_path: str, variable_name: str) -> NDArray:
    """
    Read a variable from a NetCDF file.

    Args:
        file_path: Path to the NetCDF file
        variable_name: Name of the variable to read

    Returns:
        Array containing the variable data

    Raises:
        FileNotFoundError: If the file doesn't exist
        KeyError: If the variable doesn't exist in the file
    """
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"NetCDF file not found: {file_path}")

    with xr.open_dataset(file_path) as ds:
        if variable_name not in ds:
            raise KeyError(f"Variable '{variable_name}' not found in file {file_path}")

        data = ds[variable_name].values

    logger.info("Read variable '%s' from %s", variable_name, file_path)
    return data


def read_grid(file_path: str) -> Tuple[NDArray, NDArray, Dict[str, Any]]:
    """
    Read grid coordinates from a NetCDF file.

    Args:
        file_path: Path to the NetCDF file

    Returns:
        Tuple containing x-coordinates, y-coordinates, and grid attributes

    Raises:
        FileNotFoundError: If the file doesn't exist
        KeyError: If required coordinate variables are not found
    """
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"NetCDF file not found: {file_path}")

    with xr.open_dataset(file_path) as ds:
        # Look for common coordinate variable names
        x_vars = ["x", "lon", "longitude", "x_rho", "x_t"]
        y_vars = ["y", "lat", "latitude", "y_rho", "y_t"]

        # Find x-coordinate
        x_var = next((var for var in x_vars if var in ds), None)
        if x_var is None:
            raise KeyError(f"No x-coordinate variable found in {file_path}")

        # Find y-coordinate
        y_var = next((var for var in y_vars if var in ds), None)
        if y_var is None:
            raise KeyError(f"No y-coordinate variable found in {file_path}")

        # Get coordinate values
        x: NDArray = ds[x_var].values
        y: NDArray = ds[y_var].values

        # Get grid attributes
        grid_attrs = {
            "dx": float(np.diff(x).mean()) if len(x) > 1 else 1.0,
            "dy": float(np.diff(y).mean()) if len(y) > 1 else 1.0,
            "nx": len(x),
            "ny": len(y),
            "x_origin": float(x.min()),
            "y_origin": float(y.min()),
        }

    logger.info(
        "Read grid from %s: %sx%s cells", file_path, grid_attrs["nx"], grid_attrs["ny"]
    )
    return x, y, grid_attrs


def read_bathymetry(file_path: str, variable_name: Optional[str] = None) -> NDArray:
    """
    Read bathymetry data from a NetCDF file.

    Args:
        file_path: Path to the NetCDF file
        variable_name: Name of the bathymetry variable (if None, tries common names)

    Returns:
        Bathymetry array

    Raises:
        FileNotFoundError: If the file doesn't exist
        KeyError: If the bathymetry variable cannot be found
    """
    if not os.path.exists(file_path):
        raise FileNotFoundError(f"NetCDF file not found: {file_path}")

    with xr.open_dataset(file_path) as ds:
        # If variable name not provided, try common bathymetry variable names
        if variable_name is None:
            common_names = [
                "h",
                "depth",
                "bathy",
                "bathymetry",
                "topo",
                "topography",
                "d",
            ]
            for name in common_names:
                if name in ds:
                    variable_name = name
                    break

        if variable_name is None or variable_name not in ds:
            raise KeyError(f"Bathymetry variable not found in {file_path}")

        bathy: NDArray = ds[variable_name].values

    logger.info("Read bathymetry from %s using variable '%s'", file_path, variable_name)
    return bathy


def write_model_state(state: Dict[str, Any], file_path: str) -> None:
    """
    Write model state to a NetCDF file.

    Args:
        state: Model state dictionary
        file_path: Path to save the NetCDF file
    """
    # Create coordinate arrays
    nx = state["grid"]["nx"]
    ny = state["grid"]["ny"]
    dx = state["grid"]["dx"]
    dy = state["grid"]["dy"]
    x_origin = state["grid"]["x_origin"]
    y_origin = state["grid"]["y_origin"]

    x = x_origin + np.arange(nx) * dx + dx / 2
    y = y_origin + np.arange(ny) * dy + dy / 2
    x_u = x_origin + np.arange(nx + 1) * dx
    y_v = y_origin + np.arange(ny + 1) * dy

    # Diagnostics may be nested under state["diagnostics"]["integrated"]
    diagnostics = state.get("diagnostics", {})
    integ = diagnostics.get("integrated", diagnostics)

    # Base attributes always present
    base_attrs = {
        "title": "SHEL model output",
        "time": state["time"],
        "step": state["step"],
        "gravity": state["parameters"]["gravity"],
        "viscosity": state["parameters"]["viscosity"],
        "bottom_drag_coef": state["parameters"]["bottom_drag_coef"],
    }

    # Optional diagnostic attributes (only include if available)
    opt_names = [
        "kinetic_energy",
        "potential_energy",
        "total_energy",
        "volume",
        "enstrophy",
        "potential_enstrophy",
    ]
    diag_attrs = {name: integ[name] for name in opt_names if name in integ}

    data_vars: Dict[str, Any] = {
        "eta": (["y", "x"], np.array(state["fields"]["eta"])),
        "u": (["y", "x_u"], np.array(state["fields"]["u"])),
        "v": (["y_v", "x"], np.array(state["fields"]["v"])),
        "d": (["y", "x"], np.array(state["fields"]["d"])),
        "H": (["y", "x"], np.array(state["fields"]["H"])),
    }
    tracers = state["fields"].get("tracers")
    if isinstance(tracers, dict):
        for tname, tarr in tracers.items():
            var_key = "tracer" if tname == "tracer" else f"tracer_{tname}"
            if var_key not in data_vars:
                data_vars[var_key] = (["y", "x"], np.array(tarr))

    # Create dataset
    ds = xr.Dataset(
        data_vars=data_vars,
        coords={
            "x": ("x", x),
            "y": ("y", y),
            "x_u": ("x_u", x_u),
            "y_v": ("y_v", y_v),
        },
        attrs={**base_attrs, **diag_attrs},
    )

    # Save to file
    ds.to_netcdf(file_path)
    logger.info("Wrote model state to %s", file_path)


def append_timeseries(timeseries_data: Dict[str, Any], file_path: str) -> None:
    """
    Append timeseries data to a NetCDF file.

    Args:
        timeseries_data: Dictionary containing timeseries data
        file_path: Path to the NetCDF file
    """
    # Check if file exists
    if os.path.exists(file_path):
        # Append to existing file
        with xr.open_dataset(file_path) as ds:
            # Create new dataset with the new data point
            new_ds = xr.Dataset(
                data_vars={
                    var: (["time"], [value])
                    for var, value in timeseries_data.items()
                    if var != "time"
                },
                coords={"time": (["time"], [timeseries_data["time"]])},
            )

            # Combine datasets and write to file
            combined_ds = xr.concat([ds, new_ds], dim="time")
            combined_ds.to_netcdf(file_path + ".tmp")

        # Replace original file with updated file
        os.replace(file_path + ".tmp", file_path)
    else:
        # Create new file
        ds = xr.Dataset(
            data_vars={
                var: (["time"], [value])
                for var, value in timeseries_data.items()
                if var != "time"
            },
            coords={"time": (["time"], [timeseries_data["time"]])},
        )
        ds.to_netcdf(file_path)

    logger.info("Appended timeseries data to %s", file_path)
