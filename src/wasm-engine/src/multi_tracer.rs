//! Wave 6 (Epic E6.0): Multi-species conservative advection-diffusion container.
//!
//! Stores N coupled scalar concentration fields sharing ONE reusable set of 2D
//! transport scratch buffers (`tr_stage`, `tr_rhs`, `flux_u`, `flux_v`), keeping
//! temporary workspace overhead O(1) independent of species count N.

use std::collections::HashMap;

use crate::config::RiverDischargeConfig;
use crate::discharges::eval_discharge_flow_m3s;
use crate::grid::Grid;
use crate::tracer::compute_tracer_step_dt_bc;

/// Container for N coupled scalar fields on a 2D Arakawa T-grid.
#[derive(Debug, Clone)]
pub struct MultiTracerState {
    pub names: Vec<String>,
    pub fields: Vec<Vec<f64>>,
    tr_stage: Vec<f64>,
    tr_rhs: Vec<f64>,
    flux_u: Vec<f64>,
    flux_v: Vec<f64>,
}

impl MultiTracerState {
    /// Allocate `names.len()` T-grid fields initialized uniformly from `init_values`.
    pub fn new(names: &[&str], init_values: &[f64], grid: &Grid) -> Self {
        assert_eq!(names.len(), init_values.len());
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();

        let mut fields = Vec::with_capacity(names.len());
        for &val in init_values {
            let mut f = vec![0.0; nt];
            for (k, &m) in grid.mask_t.iter().enumerate() {
                if m != 0 {
                    f[k] = val;
                }
            }
            fields.push(f);
        }

        Self {
            names: names.iter().map(|s| (*s).to_string()).collect(),
            fields,
            tr_stage: vec![0.0; nt],
            tr_rhs: vec![0.0; nt],
            flux_u: vec![0.0; nu],
            flux_v: vec![0.0; nv],
        }
    }

    #[inline]
    pub fn n_species(&self) -> usize {
        self.fields.len()
    }

    #[inline]
    pub fn species(&self, idx: usize) -> &[f64] {
        &self.fields[idx]
    }

    #[inline]
    pub fn species_mut(&mut self, idx: usize) -> &mut [f64] {
        &mut self.fields[idx]
    }

    /// Overlay spatially varying initial arrays by case-insensitive species name.
    pub fn apply_custom_fields(&mut self, custom: &HashMap<String, Vec<f64>>, grid: &Grid) {
        let nt = grid.nt();
        for (idx, name) in self.names.iter().enumerate() {
            if let Some(vals) = custom
                .iter()
                .find(|(k, _)| k.eq_ignore_ascii_case(name))
                .map(|(_, v)| v)
            {
                if vals.len() == nt {
                    for (k, (&v, &m)) in vals.iter().zip(grid.mask_t.iter()).enumerate() {
                        if m != 0 && v.is_finite() {
                            self.fields[idx][k] = v;
                        }
                    }
                }
            }
        }
    }

    /// Apply conservative positive-inflow river water-quality loads (`wq_loads`) per named species.
    pub fn apply_river_mixing(
        &mut self,
        h: &[f64],
        grid: &Grid,
        discharges: &[RiverDischargeConfig],
        t_mid: f64,
        dt: f64,
    ) {
        if discharges.is_empty() || dt <= 0.0 {
            return;
        }
        let inv_area = 1.0 / (grid.dx * grid.dy);
        for d in discharges {
            let Some(ref loads) = d.wq_loads else {
                continue;
            };
            if d.ix >= grid.nx || d.iy >= grid.ny || loads.is_empty() {
                continue;
            }
            let cell_idx = grid.idx_t(d.iy, d.ix);
            if grid.mask_t[cell_idx] == 0 {
                continue;
            }
            let q = eval_discharge_flow_m3s(d, t_mid);
            if q <= 0.0 {
                continue;
            }
            let dh_in = q * dt * inv_area;
            let h_cell = h[cell_idx].max(1.0e-12);
            let alpha = (dh_in / h_cell).clamp(0.0, 1.0);

            for (sp_idx, name) in self.names.iter().enumerate() {
                if let Some(&c_load) = loads
                    .iter()
                    .find(|(k, _)| k.eq_ignore_ascii_case(name))
                    .map(|(_, v)| v)
                {
                    if c_load.is_finite() {
                        let curr = self.fields[sp_idx][cell_idx];
                        self.fields[sp_idx][cell_idx] = curr + alpha * (c_load - curr);
                    }
                }
            }
        }
    }

    /// Advect and diffuse all N species over `dt` sharing one scratch allocation.
    ///
    /// `open_sides = [west, east, south, north]`: closed walls strictly enforce zero-flux
    /// (exact closed-basin N/P conservation); open sides apply zero-gradient Neumann diffusion.
    #[allow(clippy::too_many_arguments)]
    pub fn step_transport(
        &mut self,
        h: &[f64],
        u: &[f64],
        v: &[f64],
        mt: &[u8],
        mu: &[u8],
        mv: &[u8],
        diffusivity: f64,
        advection_scheme: &str,
        open_sides: [bool; 4],
        dt: f64,
        grid: &Grid,
    ) {
        for sp in 0..self.fields.len() {
            compute_tracer_step_dt_bc(
                &mut self.fields[sp],
                &mut self.tr_stage,
                &mut self.tr_rhs,
                &mut self.flux_u,
                &mut self.flux_v,
                h,
                u,
                v,
                mt,
                mu,
                mv,
                diffusivity,
                advection_scheme,
                open_sides,
                true,
                dt,
                grid,
            );
        }
    }

    /// Exact depth-integrated species mass `sum(mask_t[k] * H[k] * C[k]) * dx * dy`.
    pub fn species_mass_integral(&self, idx: usize, h: &[f64], mask_t: &[u8], grid: &Grid) -> f64 {
        let cell_area = grid.dx * grid.dy;
        self.fields[idx]
            .iter()
            .zip(h.iter())
            .zip(mask_t.iter())
            .filter(|((_, _), &m)| m != 0)
            .map(|((&c, &hi), _)| hi.max(0.0) * c)
            .sum::<f64>()
            * cell_area
    }

    /// Approximate heap bytes owned by this multi-tracer state.
    pub fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        let fields_cap: usize = self.fields.iter().map(|v| v.capacity()).sum();
        let name_cap: usize = self.names.iter().map(|s| s.capacity()).sum();
        let scratch_cap = self.tr_stage.capacity()
            + self.tr_rhs.capacity()
            + self.flux_u.capacity()
            + self.flux_v.capacity();
        (fields_cap + scratch_cap) * size_of::<f64>()
            + self.fields.capacity() * size_of::<Vec<f64>>()
            + self.names.capacity() * size_of::<String>()
            + name_cap
    }
}
