//! Wave 5B (Epic E5.1): MOHID-Style Closed-Polygon Flux Boxes & Transports.
//!
//! Mirrors `ModuleBoxDif` (`BOXFLUXES : 1`):
//! - Rasterizes closed vertex polygons onto water T-cells (`mask_t != 0`) once at init.
//! - Zero heap allocation when `cfg.flux_boxes` is empty.
//! - Computes online per-box volumes, mean levels, tracer masses, and exact
//!   C-grid face-integrated inter-box volume & tracer fluxes satisfying the
//!   discrete divergence theorem.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::config::FluxBoxPolygonConfig;
use crate::grid::Grid;

/// Even-odd ray-casting point-in-polygon test in 2D `(x, y)` coordinates.
pub fn point_in_polygon(px: f64, py: f64, poly: &[[f64; 2]]) -> bool {
    let n = poly.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let xi = poly[i][0];
        let yi = poly[i][1];
        let xj = poly[j][0];
        let yj = poly[j][1];
        let crosses_y = (yi > py) != (yj > py);
        if crosses_y {
            let x_intersect = (xj - xi) * (py - yi) / (yj - yi) + xi;
            if px < x_intersect {
                inside = !inside;
            }
        }
        j = i;
    }
    inside
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FluxBoxMeta {
    pub id: u32,
    pub name: String,
    pub cell_count: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BoxTelemetryEntry {
    pub id: u32,
    pub name: String,
    pub cell_count: usize,
    pub wet_cell_count: usize,
    pub volume_m3: f64,
    pub mean_eta_m: f64,
    pub tracer_mass: f64,
    pub mean_tracer: f64,
    pub net_flux_in_m3_s: f64,
    pub net_tracer_flux_in: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BoxInterfaceFlux {
    pub from_box_id: u32,
    pub to_box_id: u32,
    pub volume_flux_m3_s: f64,
    pub tracer_flux: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FluxBoxesTelemetry {
    pub time: f64,
    pub boxes: Vec<BoxTelemetryEntry>,
    pub interfaces: Vec<BoxInterfaceFlux>,
}

/// Rasterized flux-box lookup table (`-1` outside any box, else index into `boxes`).
#[derive(Debug, Clone)]
pub struct FluxBoxesState {
    boxes: Vec<FluxBoxMeta>,
    box_index_map: Vec<i32>,
}

impl FluxBoxesState {
    /// Rasterize polygon configs onto `grid` water cells. Returns `None` when empty.
    pub fn new(configs: &[FluxBoxPolygonConfig], grid: &Grid) -> Option<Self> {
        if configs.is_empty() {
            return None;
        }
        let nt = grid.nt();
        let mut boxes: Vec<FluxBoxMeta> = configs
            .iter()
            .map(|c| FluxBoxMeta {
                id: c.id,
                name: c.name.clone(),
                cell_count: 0,
            })
            .collect();
        let mut box_index_map = vec![-1i32; nt];

        for j in 0..grid.ny {
            let yc = grid.y_origin + (j as f64 + 0.5) * grid.dy;
            for i in 0..grid.nx {
                let it = grid.idx_t(j, i);
                if grid.mask_t[it] == 0 {
                    continue;
                }
                let xc = grid.x_origin + (i as f64 + 0.5) * grid.dx;
                for (b_idx, bcfg) in configs.iter().enumerate() {
                    if point_in_polygon(xc, yc, &bcfg.vertices_xy) {
                        box_index_map[it] = b_idx as i32;
                        boxes[b_idx].cell_count += 1;
                        break;
                    }
                }
            }
        }

        Some(Self {
            boxes,
            box_index_map,
        })
    }

    pub fn box_index_map(&self) -> &[i32] {
        &self.box_index_map
    }

    pub fn boxes(&self) -> &[FluxBoxMeta] {
        &self.boxes
    }

    /// Approximate heap bytes owned by this flux-box lookup state.
    pub fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        let meta_strings: usize = self.boxes.iter().map(|b| b.name.capacity()).sum();
        self.box_index_map.capacity() * size_of::<i32>()
            + self.boxes.capacity() * size_of::<FluxBoxMeta>()
            + meta_strings
    }

    /// Compute instantaneous box volumes, mean elevations, tracer masses, and C-grid inter-box fluxes.
    #[allow(clippy::too_many_arguments)]
    pub fn compute_telemetry(
        &self,
        time: f64,
        eta: &[f64],
        h: &[f64],
        u: &[f64],
        v: &[f64],
        tracer: &[f64],
        wet_t: &[u8],
        fmu: &[u8],
        fmv: &[u8],
        grid: &Grid,
    ) -> FluxBoxesTelemetry {
        let nb = self.boxes.len();
        let nx = grid.nx;
        let ny = grid.ny;
        let dx = grid.dx;
        let dy = grid.dy;
        let cell_area = dx * dy;

        let mut wet_counts = vec![0usize; nb];
        let mut vol_sums = vec![0.0f64; nb];
        let mut eta_sums = vec![0.0f64; nb];
        let mut tr_mass_sums = vec![0.0f64; nb];
        let mut net_flux_in = vec![0.0f64; nb];
        let mut net_tr_flux_in = vec![0.0f64; nb];

        for k in 0..grid.nt() {
            let bi = self.box_index_map[k];
            if bi >= 0 && wet_t[k] != 0 {
                let b = bi as usize;
                wet_counts[b] += 1;
                vol_sums[b] += h[k] * cell_area;
                eta_sums[b] += eta[k];
                tr_mass_sums[b] += h[k] * tracer[k] * cell_area;
            }
        }

        // Canonical interface flux accumulator keyed by (min_id, max_id).
        // Positive sign means transport from `min_id` into `max_id`.
        let mut iface_map: BTreeMap<(u32, u32), (f64, f64)> = BTreeMap::new();

        let mut record_oriented_face =
            |idx_from: i32, idx_to: i32, q_from_to: f64, tr_from_to: f64| {
                if idx_from >= 0 {
                    let b = idx_from as usize;
                    net_flux_in[b] -= q_from_to;
                    net_tr_flux_in[b] -= tr_from_to;
                }
                if idx_to >= 0 {
                    let b = idx_to as usize;
                    net_flux_in[b] += q_from_to;
                    net_tr_flux_in[b] += tr_from_to;
                }
                if idx_from >= 0 && idx_to >= 0 && idx_from != idx_to {
                    let id_a = self.boxes[idx_from as usize].id;
                    let id_b = self.boxes[idx_to as usize].id;
                    if id_a < id_b {
                        let entry = iface_map.entry((id_a, id_b)).or_insert((0.0, 0.0));
                        entry.0 += q_from_to;
                        entry.1 += tr_from_to;
                    } else if id_b < id_a {
                        let entry = iface_map.entry((id_b, id_a)).or_insert((0.0, 0.0));
                        entry.0 -= q_from_to;
                        entry.1 -= tr_from_to;
                    }
                }
            };

        // 1. All U-faces (West boundary i=0, interior i=1..nx, East boundary i=nx)
        for j in 0..ny {
            // West outer face (into cell (j, 0))
            {
                let iu0 = grid.idx_u(j, 0);
                if fmu[iu0] != 0 {
                    let it0 = grid.idx_t(j, 0);
                    let b0 = self.box_index_map[it0];
                    if b0 >= 0 {
                        let q = h[it0].max(0.0) * u[iu0] * dy;
                        let tr = q * tracer[it0];
                        record_oriented_face(-1, b0, q, tr);
                    }
                }
            }
            // Interior U-faces between (j, i-1) and (j, i)
            for i in 1..nx {
                let iu = grid.idx_u(j, i);
                if fmu[iu] == 0 {
                    continue;
                }
                let it_l = grid.idx_t(j, i - 1);
                let it_r = grid.idx_t(j, i);
                let bl = self.box_index_map[it_l];
                let br = self.box_index_map[it_r];
                if bl != br && (bl >= 0 || br >= 0) {
                    let h_face = 0.5 * (h[it_l] + h[it_r]).max(0.0);
                    let vel = u[iu];
                    let q = h_face * vel * dy;
                    let c_up = if vel >= 0.0 {
                        tracer[it_l]
                    } else {
                        tracer[it_r]
                    };
                    record_oriented_face(bl, br, q, q * c_up);
                }
            }
            // East outer face (out of cell (j, nx-1))
            {
                let iue = grid.idx_u(j, nx);
                if fmu[iue] != 0 {
                    let it_e = grid.idx_t(j, nx - 1);
                    let be = self.box_index_map[it_e];
                    if be >= 0 {
                        let q = h[it_e].max(0.0) * u[iue] * dy;
                        let tr = q * tracer[it_e];
                        record_oriented_face(be, -1, q, tr);
                    }
                }
            }
        }

        // 2. All V-faces (South boundary j=0, interior j=1..ny, North boundary j=ny)
        for i in 0..nx {
            // South outer face (into cell (0, i))
            {
                let iv0 = grid.idx_v(0, i);
                if fmv[iv0] != 0 {
                    let it0 = grid.idx_t(0, i);
                    let b0 = self.box_index_map[it0];
                    if b0 >= 0 {
                        let q = h[it0].max(0.0) * v[iv0] * dx;
                        let tr = q * tracer[it0];
                        record_oriented_face(-1, b0, q, tr);
                    }
                }
            }
            // Interior V-faces between (j-1, i) and (j, i)
            for j in 1..ny {
                let iv = grid.idx_v(j, i);
                if fmv[iv] == 0 {
                    continue;
                }
                let it_s = grid.idx_t(j - 1, i);
                let it_n = grid.idx_t(j, i);
                let bs = self.box_index_map[it_s];
                let bn = self.box_index_map[it_n];
                if bs != bn && (bs >= 0 || bn >= 0) {
                    let h_face = 0.5 * (h[it_s] + h[it_n]).max(0.0);
                    let vel = v[iv];
                    let q = h_face * vel * dx;
                    let c_up = if vel >= 0.0 {
                        tracer[it_s]
                    } else {
                        tracer[it_n]
                    };
                    record_oriented_face(bs, bn, q, q * c_up);
                }
            }
            // North outer face (out of cell (ny-1, i))
            {
                let ivn = grid.idx_v(ny, i);
                if fmv[ivn] != 0 {
                    let it_n = grid.idx_t(ny - 1, i);
                    let bn = self.box_index_map[it_n];
                    if bn >= 0 {
                        let q = h[it_n].max(0.0) * v[ivn] * dx;
                        let tr = q * tracer[it_n];
                        record_oriented_face(bn, -1, q, tr);
                    }
                }
            }
        }

        let boxes = (0..nb)
            .map(|b| {
                let wc = wet_counts[b];
                let vol = vol_sums[b];
                BoxTelemetryEntry {
                    id: self.boxes[b].id,
                    name: self.boxes[b].name.clone(),
                    cell_count: self.boxes[b].cell_count,
                    wet_cell_count: wc,
                    volume_m3: vol,
                    mean_eta_m: if wc > 0 { eta_sums[b] / (wc as f64) } else { 0.0 },
                    tracer_mass: tr_mass_sums[b],
                    mean_tracer: if vol > 1.0e-12 {
                        tr_mass_sums[b] / vol
                    } else {
                        0.0
                    },
                    net_flux_in_m3_s: net_flux_in[b],
                    net_tracer_flux_in: net_tr_flux_in[b],
                }
            })
            .collect();

        let interfaces = iface_map
            .into_iter()
            .map(|((from_box_id, to_box_id), (volume_flux_m3_s, tracer_flux))| {
                BoxInterfaceFlux {
                    from_box_id,
                    to_box_id,
                    volume_flux_m3_s,
                    tracer_flux,
                }
            })
            .collect();

        FluxBoxesTelemetry {
            time,
            boxes,
            interfaces,
        }
    }
}
