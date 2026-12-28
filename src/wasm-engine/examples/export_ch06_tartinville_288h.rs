//! Export genuine compiled Rust `ShelEngine` Tartinville et al. (1998)
//! buoyant freshwater cylinder 288-hour Mode-4 vs. Mode-2 comparison for
//! Chapter 6 documentation.
//!
//! Usage:
//!   cargo run --release --example export_ch06_tartinville_288h -- [all|low_order]

use std::collections::HashMap;
use std::env;
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::thread;

use shel_wasm_engine::config::*;
use shel_wasm_engine::ShelEngine;

fn tartinville_config(adv_order: u8, cor_order: u8, n_steps: u64) -> ScenarioConfig {
    let nx = 38usize;
    let ny = 38usize;
    let dx = 1000.0;
    let dt = 60.0;

    let mut bathy_params = HashMap::new();
    bathy_params.insert("depth0".to_string(), 20.0);

    let closed = SideBoundaryConfig {
        kind: "closed_noslip".to_string(),
        tangential_radiation: false,
        sponge: SpongeConfig::default(),
        external_eta: ExternalEtaConfig::default(),
    };

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false;
    s2.horizontal_viscosity_nu = 0.0;
    s2.momentum_advection_3d = true;
    s2.advection_order_3d = adv_order;
    s2.coriolis_order_3d = cor_order;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: 20.0,
        layers: Vec::new(),
        nz: 20,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "constant".to_string(),
        nu_v0: 0.0,
        nu_v_max: 0.0,
        kv_bg: 0.0,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "tartinville_linear".to_string(),
        initial_3d_preset: "tartinville_cylinder".to_string(),
        initial_temp_c: 10.0,
        initial_salt_psu: 34.85,
        salt_strat_delta_psu: 1.1,
        vortex_radius_m: 3000.0,
        vortex_thickness_m: 10.0,
        horizontal_diffusivity_k: 0.0,
        advection_enabled: true,
        ..Baroclinic3DConfig::default()
    });

    ScenarioConfig {
        schema_version: "shel-scenario/v1".to_string(),
        id: format!("tartinville-288h-adv{adv_order}-cor{cor_order}"),
        name: format!("Tartinville 288h adv{adv_order} Cor{cor_order}"),
        description: String::new(),
        grid: GridConfig {
            nx,
            ny,
            dx,
            dy: dx,
            x_origin: 0.0,
            y_origin: 0.0,
        },
        time: TimeConfig {
            dt,
            num_steps: n_steps,
            asselin_nu: 0.1,
            integrator: "semi_implicit_adi".to_string(),
        },
        physics: PhysicsConfig {
            gravity: 9.81,
            rho0: 1025.858,
            coriolis: CoriolisConfig {
                enabled: true,
                mode: "f_plane".to_string(),
                f0: 1.15e-4,
                beta: 0.0,
                latitude_deg: Some(52.0),
            },
            viscosity: ViscosityConfig {
                enabled: false,
                nu: 0.0,
                scheme: "laplacian_matlab".to_string(),
                noslip_wall_stress: false,
            },
            advection: AdvectionConfig {
                enabled: false,
                scheme: "centered_flux_matlab".to_string(),
            },
            bottom_friction: BottomFrictionConfig {
                scheme: "none".to_string(),
                linear_drag_r: 0.0,
                roughness_lb: 0.01,
                karman: 0.4,
            },
            wind: WindConfig {
                enabled: false,
                scheme: "matlab_piecewise".to_string(),
                u_wind: 0.0,
                v_wind: 0.0,
                rho_air: 1.225,
            },
            boussinesq_dispersion: false,
        },
        boundary_conditions: BoundaryConditionsConfig {
            open_boundary_numerics: "matlab".to_string(),
            noslip_walls: true,
            sides: BoundarySidesConfig {
                north: closed.clone(),
                south: closed.clone(),
                east: closed.clone(),
                west: closed,
            },
        },
        wetting_drying: WettingDryingConfig {
            enabled: false,
            h_dry: 0.05,
            h_min: 1.0e-4,
            drag_ramp_depth: 0.25,
        },
        bathymetry: BathymetryConfig {
            preset: "flat".to_string(),
            params: bathy_params,
            custom_depth: None,
        },
        initial_elevation: InitialElevationConfig {
            preset: "flat".to_string(),
            params: HashMap::new(),
            custom_eta: None,
        },
        initial_velocity: InitialVelocityConfig {
            preset: "zero".to_string(),
            params: HashMap::new(),
        },
        tracer: TracerConfig {
            enabled: false,
            diffusivity_k: 0.0,
            init_preset: "cylinder".to_string(),
            params: HashMap::new(),
            custom_tracer: None,
            adaptive_dttr: false,
            advection_scheme: "tvd_mc".to_string(),
        },
        finite_volume: None,
        rhs_diagnostics: None,
        wind_pattern: None,
        background_inflow: None,
        bathymetry_meta: None,
        drifters: None,
        dye_emitters: Vec::new(),
        two_layer: None,
        epoch_start_iso: None,
        tidal_forcing: None,
        atmosphere_series: None,
        river_discharges: Vec::new(),
        flux_boxes: Vec::new(),
        mooring_probes: Vec::new(),
        water_quality: None,
        sediments: None,
        lagrangian: None,
        stage2: Some(s2),
        planetary: None,
    }
}

fn measure_surface(
    eng: &mut ShelEngine,
    nx: usize,
    ny: usize,
    s_amb: f64,
) -> (f64, f64, f64, Vec<f64>, Vec<f64>, Vec<f64>) {
    let ic = nx / 2;
    let jc = ny / 2;
    let mut salt = vec![0.0_f64; ny * nx];
    let mut u_surf = vec![0.0_f64; ny * nx];
    let mut v_surf = vec![0.0_f64; ny * nx];
    let mut s_min = f64::INFINITY;

    let mut m0 = 0.0_f64;
    let mut c2 = 0.0_f64;
    let mut s2 = 0.0_f64;
    let mut c4 = 0.0_f64;
    let mut s4 = 0.0_f64;

    for j in 0..ny {
        for i in 0..nx {
            let prof = eng.hydro3d_column_profile(j, i).unwrap();
            let k_top = prof.nz - 1;
            let s = prof.salt_psu[k_top];
            s_min = s_min.min(s);
            salt[j * nx + i] = s;
            u_surf[j * nx + i] = prof.u_ms[k_top];
            v_surf[j * nx + i] = prof.v_ms[k_top];

            let a = (s_amb - s).max(0.0);
            m0 += a;
            let rx = (i as f64) - (ic as f64);
            let ry = (j as f64) - (jc as f64);
            if rx != 0.0 || ry != 0.0 {
                let th = ry.atan2(rx);
                c2 += a * (2.0 * th).cos();
                s2 += a * (2.0 * th).sin();
                c4 += a * (4.0 * th).cos();
                s4 += a * (4.0 * th).sin();
            }
        }
    }
    let denom = m0.max(1e-30);
    let m2_rel = c2.hypot(s2) / denom;
    let m4_rel = c4.hypot(s4) / denom;
    (m2_rel, m4_rel, s_min, salt, u_surf, v_surf)
}

fn run_one(adv_order: u8, cor_order: u8) -> serde_json::Value {
    let nx = 38usize;
    let ny = 38usize;
    let steps_per_6h = 360usize;
    let total_blocks = 48usize; // 48 * 6h = 288h
    let total_steps = (steps_per_6h * total_blocks) as u64;
    let s_amb = 34.85;

    let cfg = tartinville_config(adv_order, cor_order, total_steps);
    let mut eng = ShelEngine::from_config(cfg);

    let mut times_hr = Vec::with_capacity(total_blocks + 1);
    let mut m2_series = Vec::with_capacity(total_blocks + 1);
    let mut m4_series = Vec::with_capacity(total_blocks + 1);
    let mut smin_series = Vec::with_capacity(total_blocks + 1);

    let (m2_0, m4_0, smin_0, _, _, _) = measure_surface(&mut eng, nx, ny, s_amb);
    times_hr.push(0.0_f64);
    m2_series.push(m2_0);
    m4_series.push(m4_0);
    smin_series.push(smin_0);

    let mut salt_144 = Vec::new();
    for b in 1..=total_blocks {
        eng.step_n(steps_per_6h as u32);
        let t_hr = (b * 6) as f64;
        let (m2, m4, smin, salt, _, _) = measure_surface(&mut eng, nx, ny, s_amb);
        times_hr.push(t_hr);
        m2_series.push(m2);
        m4_series.push(m4);
        smin_series.push(smin);
        if b == 24 {
            salt_144 = salt;
        }
    }

    let (m2_f, m4_f, smin_f, salt_288, u_288, v_288) = measure_surface(&mut eng, nx, ny, s_amb);
    println!(
        "  adv{adv_order} Cor{cor_order} @ 288h: m2={:.4}, m4={:.4}, m2/m4={:.2}x, S_min={:.3} psu",
        m2_f,
        m4_f,
        m2_f / m4_f.max(1e-12),
        smin_f
    );

    serde_json::json!({
        "adv_order": adv_order,
        "cor_order": cor_order,
        "nx": nx,
        "ny": ny,
        "dx_m": 1000.0,
        "s_amb_psu": s_amb,
        "t_final_hr": 288.0,
        "m2_final": m2_f,
        "m4_final": m4_f,
        "s_min_final": smin_f,
        "times_hr": times_hr,
        "m2_series": m2_series,
        "m4_series": m4_series,
        "smin_series": smin_series,
        "salt_144": salt_144,
        "salt_288": salt_288,
        "u_288": u_288,
        "v_288": v_288,
    })
}

fn main() {
    let mode = env::args().nth(1).unwrap_or_else(|| "all".to_string());
    let out_dir = Path::new("docs/scientific/v6.3.0/scripts/data");
    fs::create_dir_all(out_dir).expect("create data dir");
    let out_path = out_dir.join("ch06_tartinville_288h.json");

    let mut map: serde_json::Map<String, serde_json::Value> = if mode == "low_order" && out_path.exists() {
        let raw = fs::read_to_string(&out_path).expect("read existing json");
        serde_json::from_str(&raw).expect("parse existing json")
    } else {
        serde_json::Map::new()
    };

    if mode == "low_order" {
        println!("Running Tartinville (1998) 288h low-order runs (U1+Cor2, MC2+Cor2) in parallel...");
        let (u1, mc2) = thread::scope(|s| {
            let h1 = s.spawn(|| run_one(1, 2));
            let h2 = s.spawn(|| run_one(2, 2));
            (h1.join().unwrap(), h2.join().unwrap())
        });
        map.insert("u1_cor2".to_string(), u1);
        map.insert("mc2_cor2".to_string(), mc2);
    } else {
        println!("Running Tartinville (1998) 288h full suite (U1+Cor2, MC2+Cor2, U5+Cor2, U5+Cor4) in parallel...");
        let (u1, mc2, c2, c4) = thread::scope(|s| {
            let h1 = s.spawn(|| run_one(1, 2));
            let h2 = s.spawn(|| run_one(2, 2));
            let h3 = s.spawn(|| run_one(5, 2));
            let h4 = s.spawn(|| run_one(5, 4));
            (h1.join().unwrap(), h2.join().unwrap(), h3.join().unwrap(), h4.join().unwrap())
        });
        map.insert("u1_cor2".to_string(), u1);
        map.insert("mc2_cor2".to_string(), mc2);
        map.insert("cor2".to_string(), c2);
        map.insert("cor4".to_string(), c4);
    }

    let payload = serde_json::Value::Object(map);
    let mut f = File::create(&out_path).expect("create json");
    f.write_all(serde_json::to_string(&payload).unwrap().as_bytes())
        .expect("write json");
    println!("Wrote {}", out_path.display());
}
