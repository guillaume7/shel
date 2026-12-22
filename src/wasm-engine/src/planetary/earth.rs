//! Real Earth global bathymetry & continental relief from NOAA ETOPO1 (2° grid).
//!
//! Embeds a compact 180 × 90 (`2°` longitude × `2°` latitude, 16,200 little-endian `i16` samples =
//! 32.4 KB raw) slice of the public-domain NOAA ETOPO1 Global Relief Model (`altitude` in meters:
//! negative below sea level down to oceanic trenches, positive above sea level up to continental
//! mountain belts).
//!
//! Provides bilinear interpolation for:
//! - Real coastlines (`is_earth_land`: continents, islands, Drake Passage, Bering Strait,
//!   Mediterranean, Red Sea, Indonesian Throughflow)
//! - Real ocean bathymetry (`earth_ocean_depth_m`: Mid-Atlantic Ridge, East Pacific Rise,
//!   Indian Ocean ridges, abyssal plains, continental shelves/slopes, oceanic trenches)
//! - Full signed Earth relief (`earth_relief_m`: ocean floor `< 0` and land topography `>= 0`).

const NLON: usize = 180;
const NLAT: usize = 90;

/// Little-endian `i16` elevation grid (`[NLAT][NLON]`), `lat = -89 + 2*j`, `lon = -179 + 2*i` [m].
static ETOPO_2DEG_LE: &[u8; NLON * NLAT * 2] = include_bytes!("etopo2deg.bin");

#[inline]
fn sample_etopo_cell(ilon: usize, ilat: usize) -> f64 {
    let idx = (ilat * NLON + ilon) * 2;
    i16::from_le_bytes([ETOPO_2DEG_LE[idx], ETOPO_2DEG_LE[idx + 1]]) as f64
}

/// Bilinearly interpolated real NOAA ETOPO1 elevation [m] at `(lon_rad, lat_rad)`.
///
/// Negative values denote ocean depth below mean sea level; `>= 0.0` denotes land.
#[inline]
pub fn etopo_elevation_m(lon_rad: f64, lat_rad: f64) -> f64 {
    let mut lon_deg = lon_rad.to_degrees();
    while lon_deg < -180.0 {
        lon_deg += 360.0;
    }
    while lon_deg >= 180.0 {
        lon_deg -= 360.0;
    }
    let lat_deg = lat_rad.to_degrees().clamp(-89.0, 89.0);

    // Grid cell centers at lon = -179 + 2*i, lat = -89 + 2*j
    let fx = (lon_deg + 179.0) * 0.5;
    let fy = (lat_deg + 89.0) * 0.5;

    let i0_raw = fx.floor() as isize;
    let tx = fx - (i0_raw as f64);
    let i0 = i0_raw.rem_euclid(NLON as isize) as usize;
    let i1 = (i0 + 1) % NLON;

    let j0 = (fy.floor() as isize).clamp(0, (NLAT - 1) as isize) as usize;
    let j1 = (j0 + 1).min(NLAT - 1);
    let ty = (fy - (j0 as f64)).clamp(0.0, 1.0);

    let z00 = sample_etopo_cell(i0, j0);
    let z10 = sample_etopo_cell(i1, j0);
    let z01 = sample_etopo_cell(i0, j1);
    let z11 = sample_etopo_cell(i1, j1);

    let z0 = z00 * (1.0 - tx) + z10 * tx;
    let z1 = z01 * (1.0 - tx) + z11 * tx;
    z0 * (1.0 - ty) + z1 * ty
}

/// Returns `true` if `(lon_rad, lat_rad)` lies on land (`ETOPO1 elevation >= 0 m`).
#[inline]
pub fn is_earth_land(lon_rad: f64, lat_rad: f64) -> bool {
    etopo_elevation_m(lon_rad, lat_rad) >= 0.0
}

/// Real NOAA ETOPO1 ocean depth `D(lon, lat)` [m] (`> 0` in ocean, `0.0` on land),
/// clamped to `[250 m, 6500 m]` for numerical stability on coarse planetary grids.
#[inline]
pub fn earth_ocean_depth_m(lon_rad: f64, lat_rad: f64, _base_depth_m: f64) -> f64 {
    let elev = etopo_elevation_m(lon_rad, lat_rad);
    if elev >= 0.0 {
        return 0.0;
    }
    (-elev).clamp(250.0, 6500.0)
}

/// Full signed real Earth relief [m] (`< 0` ocean floor, `>= 0` continental topography).
#[inline]
pub fn earth_relief_m(lon_rad: f64, lat_rad: f64) -> f64 {
    etopo_elevation_m(lon_rad, lat_rad)
}
