//! Equiangular Gnomonic Cubed-Sphere Grid (`6 × nc × nc` with `ng = 2` ghost rings).
//!
//! Pure geometry & topology module designed to power both Phase 1 (2D spherical SWE)
//! and Phase 2 (3D baroclinic planetary primitive equations / Held–Suarez / Global OGCM).
//!
//! Panel layout (all 6 faces right-handed with outward normal `+r`):
//! - 0: Equatorial +x (`lon in [-45°, +45°]`), r ∝ ( 1,  X,  Y)
//! - 1: Equatorial +y (`lon in [ 45°, 135°]`), r ∝ (-X,  1,  Y)
//! - 2: Equatorial -x (`lon in [135°, 225°]`), r ∝ (-1, -X,  Y)
//! - 3: Equatorial -y (`lon in [-135°,-45°]`), r ∝ ( X, -1,  Y)
//! - 4: North Polar +z,                       r ∝ (-Y,  X,  1)
//! - 5: South Polar -z,                       r ∝ ( Y,  X, -1)

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

pub const NUM_PANELS: usize = 6;
pub const NG: usize = 2;

/// Single tap in a precomputed Lagrange halo interpolation stencil.
#[derive(Debug, Clone, Copy)]
pub struct HaloTap {
    pub src_idx: usize,
    pub weight: f64,
}

/// Precomputed interpolation metadata for one ghost cell `(panel, ii, jj)`.
#[derive(Debug, Clone)]
pub struct GhostCellMap {
    /// Destination padded index on receiving panel.
    pub dst_idx: usize,
    /// Nearest interior source cell index (used for discrete land/ocean mask copy).
    pub nearest_src_idx: usize,
    /// Analytic covariant basis vectors `a1, a2` at the ghost point on receiving panel.
    pub a1: [f64; 3],
    pub a2: [f64; 3],
    /// Contravariant inverse metric components at the ghost point.
    pub g_inv11: f64,
    pub g_inv12: f64,
    pub g_inv22: f64,
    /// Non-zero cubic Lagrange interpolation taps from the owning neighbor panel.
    pub taps: Vec<HaloTap>,
}

/// Pair of shared cube-edge boundary flux faces for exact mass conservation across the 12 edges.
#[derive(Debug, Clone, Copy)]
pub struct EdgeFluxPair {
    /// Panel `a` (0..6) and its edge slot:
    /// `0 = West (i=0)`, `1 = East (i=nc)`, `2 = South (j=0)`, `3 = North (j=nc)`.
    pub panel_a: usize,
    pub edge_a: u8,
    pub idx_a: usize,
    /// Twin panel `b` and its matching edge slot.
    pub panel_b: usize,
    pub edge_b: u8,
    pub idx_b: usize,
    /// Sign `s in {+1.0, -1.0}` such that `flux_a_outward == s * flux_b_outward`
    /// where flux is stored along panel's positive `+xi` (edges 0,1) or `+eta` (edges 2,3) direction.
    /// Specifically, in panel coordinates:
    /// `F_avg_a = 0.5 * (F_a + sign_b_to_a * F_b)`, `F_avg_b = sign_b_to_a * F_avg_a`.
    pub sign_b_to_a: f64,
}

/// Full precomputed equiangular gnomonic cubed-sphere grid.
#[derive(Debug, Clone)]
pub struct CubedSphereGrid {
    pub nc: usize,
    pub ns: usize,
    pub radius: f64,
    pub omega: f64,
    pub dxi: f64,
    pub dxi_sq: f64,
    /// Total padded cells across all 6 panels (`6 * ns * ns`).
    pub total_padded: usize,
    /// Total active interior cells (`6 * nc * nc`).
    pub total_interior: usize,

    // Per-padded-cell analytic geometry (`len = 6 * ns * ns`):
    pub r_xyz: Vec<[f64; 3]>,
    pub lon: Vec<f64>,
    pub lat: Vec<f64>,
    pub coriolis: Vec<f64>,
    pub sqrt_g: Vec<f64>,
    pub inv_sqrt_g: Vec<f64>,
    pub g11: Vec<f64>,
    pub g12: Vec<f64>,
    pub g22: Vec<f64>,
    pub g_inv11: Vec<f64>,
    pub g_inv12: Vec<f64>,
    pub g_inv22: Vec<f64>,
    pub a1: Vec<[f64; 3]>,
    pub a2: Vec<[f64; 3]>,
    pub e_east: Vec<[f64; 3]>,
    pub e_north: Vec<[f64; 3]>,
    /// Cell area `sqrt_g * dxi * dxi` [m^2].
    pub cell_area: Vec<f64>,

    /// Metric `sqrt_g` and `g_inv11` at `xi`-faces (`6 * (nc + 1) * nc`).
    pub sqrt_g_xface: Vec<f64>,
    pub g_inv11_xface: Vec<f64>,
    /// Metric `sqrt_g` and `g_inv22` at `eta`-faces (`6 * nc * (nc + 1)`).
    pub sqrt_g_yface: Vec<f64>,
    pub g_inv22_yface: Vec<f64>,

    /// Minimum physical grid spacing across the sphere [m] (for CFL diagnostics).
    pub min_dx_m: f64,
    /// Total surface area of the discrete sphere [m^2] (`sum cell_area` ≈ `4*pi*R^2`).
    pub total_sphere_area: f64,

    /// Precomputed 6-face ghost halo mappings.
    pub ghost_maps: Vec<GhostCellMap>,
    /// Precomputed 12-edge exact twin pairs (`12 * nc` pairs) for conservative flux matching.
    pub edge_pairs: Vec<EdgeFluxPair>,
}

#[inline]
pub fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// Unnormalized gnomonic cube point `q(X, Y)` and its linear derivatives `q_X, q_Y`.
#[inline]
fn panel_q_and_derivs(panel: usize, x: f64, y: f64) -> ([f64; 3], [f64; 3], [f64; 3]) {
    match panel {
        0 => ([1.0, x, y], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        1 => ([-x, 1.0, y], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        2 => ([-1.0, -x, y], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]),
        3 => ([x, -1.0, y], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        4 => ([-y, x, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
        5 => ([y, x, -1.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        _ => panic!("Invalid cubed-sphere panel index {panel}"),
    }
}

/// Map `(panel, xi, eta)` to unit sphere Cartesian point `r = (x, y, z)`.
#[inline]
pub fn panel_xi_eta_to_xyz(panel: usize, xi: f64, eta: f64) -> [f64; 3] {
    let x = xi.tan();
    let y = eta.tan();
    let (q, _, _) = panel_q_and_derivs(panel, x, y);
    let inv_delta = 1.0 / (1.0 + x * x + y * y).sqrt();
    [q[0] * inv_delta, q[1] * inv_delta, q[2] * inv_delta]
}

/// Exact inverse mapping: unit sphere Cartesian point `r` -> `(panel, xi, eta)`.
#[inline]
pub fn xyz_to_panel_xi_eta(r: [f64; 3]) -> (usize, f64, f64) {
    let [x, y, z] = r;
    let ax = x.abs();
    let ay = y.abs();
    let az = z.abs();
    if ax >= ay && ax >= az {
        if x >= 0.0 {
            (0, (y / x).atan(), (z / x).atan())
        } else {
            (2, (y / x).atan(), (-z / x).atan())
        }
    } else if ay >= ax && ay >= az {
        if y >= 0.0 {
            (1, (-x / y).atan(), (z / y).atan())
        } else {
            (3, (-x / y).atan(), (-z / y).atan())
        }
    } else if z >= 0.0 {
        (4, (y / z).atan(), (-x / z).atan())
    } else {
        (5, (-y / z).atan(), (-x / z).atan())
    }
}

/// Analytic covariant basis vectors `(a1, a2)` = `(R * dr/dxi, R * dr/deta)` at `(panel, xi, eta)`.
#[inline]
pub fn panel_basis_vectors(panel: usize, xi: f64, eta: f64, radius: f64) -> ([f64; 3], [f64; 3]) {
    let x = xi.tan();
    let y = eta.tan();
    let sx = 1.0 + x * x;
    let sy = 1.0 + y * y;
    let d2 = 1.0 + x * x + y * y;
    let d3 = d2 * d2.sqrt();
    let (q, qx, qy) = panel_q_and_derivs(panel, x, y);
    let c1 = radius * sx / d3;
    let c2 = radius * sy / d3;
    let a1 = [
        c1 * (d2 * qx[0] - x * q[0]),
        c1 * (d2 * qx[1] - x * q[1]),
        c1 * (d2 * qx[2] - x * q[2]),
    ];
    let a2 = [
        c2 * (d2 * qy[0] - y * q[0]),
        c2 * (d2 * qy[1] - y * q[1]),
        c2 * (d2 * qy[2] - y * q[2]),
    ];
    (a1, a2)
}

/// Analytic metric `(sqrt_g, g11, g12, g22, g_inv11, g_inv12, g_inv22)` at `(xi, eta)`.
#[inline]
pub fn metric_at(xi: f64, eta: f64, radius: f64) -> (f64, f64, f64, f64, f64, f64, f64) {
    let x = xi.tan();
    let y = eta.tan();
    let sx = 1.0 + x * x;
    let sy = 1.0 + y * y;
    let d2 = 1.0 + x * x + y * y;
    let delta = d2.sqrt();
    let r2 = radius * radius;
    let fac = r2 * sx * sy / (d2 * d2);
    let g11 = fac * sx;
    let g12 = -fac * x * y;
    let g22 = fac * sy;
    let sqrt_g = r2 * sx * sy / (d2 * delta);
    let inv_fac = d2 / (r2 * sx * sy);
    let g_inv11 = inv_fac * sy;
    let g_inv12 = inv_fac * x * y;
    let g_inv22 = inv_fac * sx;
    (sqrt_g, g11, g12, g22, g_inv11, g_inv12, g_inv22)
}

/// Geographic unit tangent vectors `(e_east, e_north)` at unit sphere point `r`.
#[inline]
pub fn geo_basis_at_xyz(r: [f64; 3]) -> (f64, f64, [f64; 3], [f64; 3]) {
    let lat = r[2].clamp(-1.0, 1.0).asin();
    let lon = r[1].atan2(r[0]);
    let (slon, clon) = lon.sin_cos();
    let (slat, clat) = lat.sin_cos();
    let e_east = [-slon, clon, 0.0];
    let e_north = [-slat * clon, -slat * slon, clat];
    (lon, lat, e_east, e_north)
}

/// 4-point cubic Lagrange weights for evaluating a polynomial at `s` given nodes `0, 1, 2, 3`.
#[inline]
fn lagrange4_weights(s: f64) -> [f64; 4] {
    let w0 = -(s - 1.0) * (s - 2.0) * (s - 3.0) / 6.0;
    let w1 = s * (s - 2.0) * (s - 3.0) / 2.0;
    let w2 = -s * (s - 1.0) * (s - 3.0) / 2.0;
    let w3 = s * (s - 1.0) * (s - 2.0) / 6.0;
    [w0, w1, w2, w3]
}

impl CubedSphereGrid {
    pub fn new(nc: usize, radius: f64, omega: f64) -> Self {
        assert!(nc >= 4, "Cubed-sphere nc must be >= 4, got {nc}");
        let ns = nc + 2 * NG;
        let dxi = FRAC_PI_2 / (nc as f64);
        let dxi_sq = dxi * dxi;
        let total_padded = NUM_PANELS * ns * ns;
        let total_interior = NUM_PANELS * nc * nc;

        let mut r_xyz = vec![[0.0; 3]; total_padded];
        let mut lon = vec![0.0; total_padded];
        let mut lat = vec![0.0; total_padded];
        let mut coriolis = vec![0.0; total_padded];
        let mut sqrt_g = vec![0.0; total_padded];
        let mut inv_sqrt_g = vec![0.0; total_padded];
        let mut g11 = vec![0.0; total_padded];
        let mut g12 = vec![0.0; total_padded];
        let mut g22 = vec![0.0; total_padded];
        let mut g_inv11 = vec![0.0; total_padded];
        let mut g_inv12 = vec![0.0; total_padded];
        let mut g_inv22 = vec![0.0; total_padded];
        let mut a1 = vec![[0.0; 3]; total_padded];
        let mut a2 = vec![[0.0; 3]; total_padded];
        let mut e_east = vec![[0.0; 3]; total_padded];
        let mut e_north = vec![[0.0; 3]; total_padded];
        let mut cell_area = vec![0.0; total_padded];

        let mut min_dx_m = f64::INFINITY;
        let mut total_sphere_area = 0.0;

        for p in 0..NUM_PANELS {
            for jj in 0..ns {
                let eta = -FRAC_PI_4 + ((jj as f64) - (NG as f64) + 0.5) * dxi;
                for ii in 0..ns {
                    let xi = -FRAC_PI_4 + ((ii as f64) - (NG as f64) + 0.5) * dxi;
                    let idx = p * ns * ns + jj * ns + ii;
                    let r = panel_xi_eta_to_xyz(p, xi, eta);
                    let (lo, la, ee, en) = geo_basis_at_xyz(r);
                    let (sg, c11, c12, c22, ci11, ci12, ci22) = metric_at(xi, eta, radius);
                    let (va1, va2) = panel_basis_vectors(p, xi, eta, radius);
                    r_xyz[idx] = r;
                    lon[idx] = lo;
                    lat[idx] = la;
                    coriolis[idx] = 2.0 * omega * la.sin();
                    sqrt_g[idx] = sg;
                    inv_sqrt_g[idx] = 1.0 / sg;
                    g11[idx] = c11;
                    g12[idx] = c12;
                    g22[idx] = c22;
                    g_inv11[idx] = ci11;
                    g_inv12[idx] = ci12;
                    g_inv22[idx] = ci22;
                    a1[idx] = va1;
                    a2[idx] = va2;
                    e_east[idx] = ee;
                    e_north[idx] = en;
                    let area = sg * dxi_sq;
                    cell_area[idx] = area;

                    if ii >= NG && ii < NG + nc && jj >= NG && jj < NG + nc {
                        total_sphere_area += area;
                        let dx_local = (1.0 / ci11.sqrt()) * dxi;
                        let dy_local = (1.0 / ci22.sqrt()) * dxi;
                        min_dx_m = min_dx_m.min(dx_local).min(dy_local);
                    }
                }
            }
        }

        // Face metrics for conservative flux evaluation
        let xface_per_panel = (nc + 1) * nc;
        let yface_per_panel = nc * (nc + 1);
        let mut sqrt_g_xface = vec![0.0; NUM_PANELS * xface_per_panel];
        let mut g_inv11_xface = vec![0.0; NUM_PANELS * xface_per_panel];
        let mut sqrt_g_yface = vec![0.0; NUM_PANELS * yface_per_panel];
        let mut g_inv22_yface = vec![0.0; NUM_PANELS * yface_per_panel];

        for p in 0..NUM_PANELS {
            for j in 0..nc {
                let eta = -FRAC_PI_4 + (j as f64 + 0.5) * dxi;
                for i in 0..=nc {
                    let xi = -FRAC_PI_4 + (i as f64) * dxi;
                    let (sg, _, _, _, ci11, _, _) = metric_at(xi, eta, radius);
                    let fidx = p * xface_per_panel + j * (nc + 1) + i;
                    sqrt_g_xface[fidx] = sg;
                    g_inv11_xface[fidx] = ci11;
                }
            }
            for j in 0..=nc {
                let eta = -FRAC_PI_4 + (j as f64) * dxi;
                for i in 0..nc {
                    let xi = -FRAC_PI_4 + (i as f64 + 0.5) * dxi;
                    let (sg, _, _, _, _, _, ci22) = metric_at(xi, eta, radius);
                    let fidx = p * yface_per_panel + j * nc + i;
                    sqrt_g_yface[fidx] = sg;
                    g_inv22_yface[fidx] = ci22;
                }
            }
        }

        // Precompute 6-face ghost halo cubic Lagrange stencils
        let mut ghost_maps = Vec::with_capacity(total_padded - total_interior);
        for p in 0..NUM_PANELS {
            for jj in 0..ns {
                for ii in 0..ns {
                    let is_interior = ii >= NG && ii < NG + nc && jj >= NG && jj < NG + nc;
                    if is_interior {
                        continue;
                    }
                    let dst_idx = p * ns * ns + jj * ns + ii;
                    let r_g = r_xyz[dst_idx];
                    let (q, xi_q, eta_q) = xyz_to_panel_xi_eta(r_g);
                    // Continuous interior cell coordinates in [0, nc-1]
                    let fx = (xi_q + FRAC_PI_4) / dxi - 0.5;
                    let fy = (eta_q + FRAC_PI_4) / dxi - 0.5;

                    let near_i = fx.round().clamp(0.0, (nc - 1) as f64) as usize;
                    let near_j = fy.round().clamp(0.0, (nc - 1) as f64) as usize;
                    let nearest_src_idx = q * ns * ns + (near_j + NG) * ns + (near_i + NG);

                    // 4-point stencil start index clamped inside [0, nc - 4]
                    let ix0 = (fx.floor() as isize - 1).clamp(0, (nc as isize) - 4) as usize;
                    let iy0 = (fy.floor() as isize - 1).clamp(0, (nc as isize) - 4) as usize;
                    let wx = lagrange4_weights(fx - ix0 as f64);
                    let wy = lagrange4_weights(fy - iy0 as f64);

                    let mut taps = Vec::with_capacity(16);
                    for ky in 0..4 {
                        if wy[ky].abs() < 1e-14 {
                            continue;
                        }
                        for kx in 0..4 {
                            let w = wx[kx] * wy[ky];
                            if w.abs() < 1e-14 {
                                continue;
                            }
                            let src_idx = q * ns * ns + (iy0 + ky + NG) * ns + (ix0 + kx + NG);
                            taps.push(HaloTap { src_idx, weight: w });
                        }
                    }

                    ghost_maps.push(GhostCellMap {
                        dst_idx,
                        nearest_src_idx,
                        a1: a1[dst_idx],
                        a2: a2[dst_idx],
                        g_inv11: g_inv11[dst_idx],
                        g_inv12: g_inv12[dst_idx],
                        g_inv22: g_inv22[dst_idx],
                        taps,
                    });
                }
            }
        }

        // Precompute exact twin edge flux pairs across the 12 cube edges (for machine-precision mass conservation)
        let edge_pairs = build_edge_flux_pairs(nc, dxi, radius);

        Self {
            nc,
            ns,
            radius,
            omega,
            dxi,
            dxi_sq,
            total_padded,
            total_interior,
            r_xyz,
            lon,
            lat,
            coriolis,
            sqrt_g,
            inv_sqrt_g,
            g11,
            g12,
            g22,
            g_inv11,
            g_inv12,
            g_inv22,
            a1,
            a2,
            e_east,
            e_north,
            cell_area,
            sqrt_g_xface,
            g_inv11_xface,
            sqrt_g_yface,
            g_inv22_yface,
            min_dx_m,
            total_sphere_area,
            ghost_maps,
            edge_pairs,
        }
    }

    /// Padded array index for interior cell `(panel, i, j)` where `i, j in 0..nc`.
    #[inline]
    pub fn idx(&self, panel: usize, i: usize, j: usize) -> usize {
        panel * self.ns * self.ns + (j + NG) * self.ns + (i + NG)
    }

    /// Raw padded array index for `(panel, ii, jj)` where `ii, jj in 0..ns`.
    #[inline]
    pub fn raw_idx(&self, panel: usize, ii: usize, jj: usize) -> usize {
        panel * self.ns * self.ns + jj * self.ns + ii
    }

    /// Dense interior index `0..(6*nc*nc)` matching JS/WebGL packing order `(panel, j, i)`.
    #[inline]
    pub fn interior_idx(&self, panel: usize, i: usize, j: usize) -> usize {
        panel * self.nc * self.nc + j * self.nc + i
    }

    #[inline]
    pub fn xface_idx(&self, panel: usize, i_face: usize, j: usize) -> usize {
        panel * ((self.nc + 1) * self.nc) + j * (self.nc + 1) + i_face
    }

    #[inline]
    pub fn yface_idx(&self, panel: usize, i: usize, j_face: usize) -> usize {
        panel * (self.nc * (self.nc + 1)) + j_face * self.nc + i
    }

    /// Convert covariant `(u1, u2)` to contravariant `(u_con1, u_con2)` at padded `idx`.
    #[inline]
    pub fn cov_to_con(&self, idx: usize, u1: f64, u2: f64) -> (f64, f64) {
        let uc1 = self.g_inv11[idx] * u1 + self.g_inv12[idx] * u2;
        let uc2 = self.g_inv12[idx] * u1 + self.g_inv22[idx] * u2;
        (uc1, uc2)
    }

    /// Convert covariant `(u1, u2)` to physical 3D tangent velocity `v = (vx, vy, vz)` [m/s].
    #[inline]
    pub fn cov_to_xyz(&self, idx: usize, u1: f64, u2: f64) -> [f64; 3] {
        let (uc1, uc2) = self.cov_to_con(idx, u1, u2);
        let a1 = self.a1[idx];
        let a2 = self.a2[idx];
        [
            uc1 * a1[0] + uc2 * a2[0],
            uc1 * a1[1] + uc2 * a2[1],
            uc1 * a1[2] + uc2 * a2[2],
        ]
    }

    /// Convert covariant `(u1, u2)` to geographic `(u_east, v_north)` [m/s].
    #[inline]
    pub fn cov_to_geo(&self, idx: usize, u1: f64, u2: f64) -> (f64, f64) {
        let v = self.cov_to_xyz(idx, u1, u2);
        (dot3(v, self.e_east[idx]), dot3(v, self.e_north[idx]))
    }

    /// Convert geographic `(u_east, v_north)` [m/s] to covariant `(u1, u2)` at padded `idx`.
    #[inline]
    pub fn geo_to_cov(&self, idx: usize, u_east: f64, v_north: f64) -> (f64, f64) {
        let ee = self.e_east[idx];
        let en = self.e_north[idx];
        let v = [
            u_east * ee[0] + v_north * en[0],
            u_east * ee[1] + v_north * en[1],
            u_east * ee[2] + v_north * en[2],
        ];
        (dot3(v, self.a1[idx]), dot3(v, self.a2[idx]))
    }

    /// Exchange ghost halos for a scalar field (4th-order cubic Lagrange interpolation).
    pub fn exchange_scalar_halo(&self, field: &mut [f64]) {
        // Note: all `src_idx` in `ghost_maps` are interior cells, so writing to `dst_idx`
        // (strictly ghost cells) never aliases any `src_idx`.
        for g in &self.ghost_maps {
            let mut val = 0.0;
            for tap in &g.taps {
                val += tap.weight * field[tap.src_idx];
            }
            field[g.dst_idx] = val;
        }
    }

    /// Exchange discrete `u8` mask halos using nearest interior source cell.
    pub fn exchange_mask_halo(&self, mask: &mut [u8]) {
        for g in &self.ghost_maps {
            mask[g.dst_idx] = mask[g.nearest_src_idx];
        }
    }

    /// Exchange ghost halos for covariant velocity `(u1, u2)` via singularity-free 3D Cartesian
    /// velocity interpolation and analytic re-projection onto the receiving panel's basis `(a1, a2)`.
    pub fn exchange_vector_halo(
        &self,
        u1: &mut [f64],
        u2: &mut [f64],
        vx_scratch: &mut [f64],
        vy_scratch: &mut [f64],
        vz_scratch: &mut [f64],
    ) {
        // Compute 3D tangent velocity on interior cells only
        let ns = self.ns;
        let nc = self.nc;
        for p in 0..NUM_PANELS {
            let base = p * ns * ns;
            for j in 0..nc {
                let row = base + (j + NG) * ns + NG;
                for i in 0..nc {
                    let idx = row + i;
                    let v = self.cov_to_xyz(idx, u1[idx], u2[idx]);
                    vx_scratch[idx] = v[0];
                    vy_scratch[idx] = v[1];
                    vz_scratch[idx] = v[2];
                }
            }
        }

        // Interpolate 3D vector to every ghost cell and project onto receiving panel's (a1, a2)
        for g in &self.ghost_maps {
            let mut vx = 0.0;
            let mut vy = 0.0;
            let mut vz = 0.0;
            for tap in &g.taps {
                let w = tap.weight;
                let s = tap.src_idx;
                vx += w * vx_scratch[s];
                vy += w * vy_scratch[s];
                vz += w * vz_scratch[s];
            }
            let v = [vx, vy, vz];
            u1[g.dst_idx] = dot3(v, g.a1);
            u2[g.dst_idx] = dot3(v, g.a2);
        }
    }
}

/// Build the exact `12 * nc` shared boundary flux pairs across cube edges.
fn build_edge_flux_pairs(nc: usize, dxi: f64, radius: f64) -> Vec<EdgeFluxPair> {
    #[derive(Clone, Copy)]
    struct EdgeFace {
        panel: usize,
        edge: u8, // 0=W(i=0), 1=E(i=nc), 2=S(j=0), 3=N(j=nc)
        idx: usize,
        r: [f64; 3],
        /// Unit tangent normal along panel's positive flux direction (`+a^1` for edges 0,1; `+a^2` for edges 2,3).
        dir_n: [f64; 3],
    }

    let mut all_faces = Vec::with_capacity(NUM_PANELS * 4 * nc);
    for p in 0..NUM_PANELS {
        // Edge 0: West (xi = -pi/4), Edge 1: East (xi = +pi/4)
        for (edge, xi) in [(0u8, -FRAC_PI_4), (1u8, FRAC_PI_4)] {
            for j in 0..nc {
                let eta = -FRAC_PI_4 + (j as f64 + 0.5) * dxi;
                let r = panel_xi_eta_to_xyz(p, xi, eta);
                let (_, a2) = panel_basis_vectors(p, xi, eta, radius);
                // Positive contravariant `u^1` normal is proportional to `a2 x r`?
                // Wait: `a1 x a2 = +sqrt_g * r`, so `a2 x r` points along `+grad(xi)` (i.e., `+u^1`)!
                let n_raw = cross3(a2, r);
                let inv = 1.0 / norm3(n_raw);
                all_faces.push(EdgeFace {
                    panel: p,
                    edge,
                    idx: j,
                    r,
                    dir_n: [n_raw[0] * inv, n_raw[1] * inv, n_raw[2] * inv],
                });
            }
        }
        // Edge 2: South (eta = -pi/4), Edge 3: North (eta = +pi/4)
        for (edge, eta) in [(2u8, -FRAC_PI_4), (3u8, FRAC_PI_4)] {
            for i in 0..nc {
                let xi = -FRAC_PI_4 + (i as f64 + 0.5) * dxi;
                let r = panel_xi_eta_to_xyz(p, xi, eta);
                let (a1, _) = panel_basis_vectors(p, xi, eta, radius);
                // Positive contravariant `u^2` normal is proportional to `r x a1` (along `+grad(eta)`).
                let n_raw = cross3(r, a1);
                let inv = 1.0 / norm3(n_raw);
                all_faces.push(EdgeFace {
                    panel: p,
                    edge,
                    idx: i,
                    r,
                    dir_n: [n_raw[0] * inv, n_raw[1] * inv, n_raw[2] * inv],
                });
            }
        }
    }

    let mut used = vec![false; all_faces.len()];
    let mut pairs = Vec::with_capacity(12 * nc);
    for a in 0..all_faces.len() {
        if used[a] {
            continue;
        }
        let fa = all_faces[a];
        let mut best_b = None;
        let mut best_dist = f64::INFINITY;
        for b in (a + 1)..all_faces.len() {
            if used[b] || all_faces[b].panel == fa.panel {
                continue;
            }
            let fb = all_faces[b];
            let dx = fa.r[0] - fb.r[0];
            let dy = fa.r[1] - fb.r[1];
            let dz = fa.r[2] - fb.r[2];
            let d2 = dx * dx + dy * dy + dz * dz;
            if d2 < best_dist {
                best_dist = d2;
                best_b = Some(b);
            }
        }
        let b = best_b.expect("Every cube edge face must have a twin");
        assert!(
            best_dist < 1e-24,
            "Cube edge twin mismatch: dist^2 = {best_dist}"
        );
        used[a] = true;
        used[b] = true;
        let fb = all_faces[b];
        let d = dot3(fa.dir_n, fb.dir_n);
        assert!(
            d.abs() > 0.999999,
            "Cube edge normals not collinear: dot = {d}"
        );
        let sign_b_to_a = if d >= 0.0 { 1.0 } else { -1.0 };
        pairs.push(EdgeFluxPair {
            panel_a: fa.panel,
            edge_a: fa.edge,
            idx_a: fa.idx,
            panel_b: fb.panel,
            edge_b: fb.edge,
            idx_b: fb.idx,
            sign_b_to_a,
        });
    }
    assert_eq!(pairs.len(), 12 * nc);
    pairs
}
