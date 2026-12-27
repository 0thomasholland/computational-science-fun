use crate::{grid::Grid, materials::MaterialProperties, simulation::*};
use ndarray::Array2;

const VP: f64 = 3000.0;
const VS: f64 = 1732.0;
const RHO: f64 = 2700.0;
const SPACING: f64 = 10.0;

/// Square n x n model with one 20 Hz source, uniform or with a faster second half.
fn simulation(n: usize, source: (usize, usize), total_time: f64, layered: bool) -> Simulation {
    let property = |value: f64, fast: f64| {
        Array2::from_shape_fn((n, n), |(_, k)| if layered && k >= n / 2 { fast } else { value })
    };
    let vp_max: f64 = if layered { 5000.0 } else { VP };
    let dt = 0.5 * SPACING / (vp_max * 2.0_f64.sqrt());
    Simulation::new(
        Grid::new(n, n, SPACING, SPACING),
        MaterialProperties::new(property(VP, 5000.0), property(VS, 2887.0), property(RHO, 3000.0)),
        SimulationParams {
            dt,
            nt: (total_time / dt).ceil() as usize,
            report_period: 100,
            sources: vec![Source::new(source.0, source.1, 25.0, 20.0)],
            cfl_safety: 0.5,
        },
    )
}

#[test]
fn parallel_matches_serial() {
    let mut parallel = simulation(200, (100, 80), 0.8, true);
    let mut serial = simulation(200, (100, 80), 0.8, true);
    while !serial.is_finished() {
        parallel.step();
        serial.step_serial();
    }
    let (a, b) = (&parallel.wavefield_current, &serial.wavefield_current);
    assert!(a.vx == b.vx && a.vz == b.vz && a.sigma_xz == b.sigma_xz);
}

#[test]
fn energy_is_conserved_after_the_source_stops() {
    for layered in [false, true] {
        let mut sim = simulation(300, (150, 120), 3.0, layered);
        let mut energies = vec![];
        while !sim.is_finished() {
            // Velocities are half a step before the stresses, so average the potential
            // energy on either side of them
            let before = sim.compute_potential_energy();
            sim.step();
            let potential = 0.5 * (before + sim.compute_potential_energy());
            if sim.current_time() > 0.25 {
                energies.push(sim.compute_kinetic_energy() + potential);
            }
        }
        let min = energies.iter().cloned().fold(f64::INFINITY, f64::min);
        let max = energies.iter().cloned().fold(0.0, f64::max);
        let spread = 100.0 * (max - min) / min;
        println!("layered {layered}: energy varies by {spread:.2}%");
        assert!(spread < 0.5);
    }
}

#[test]
fn p_waves_travel_at_vp() {
    // Delay between two points 120 cells apart, from the best cross-correlation
    let mut sim = simulation(501, (250, 250), 0.8, false);
    let (mut near, mut far) = (vec![], vec![]);
    while !sim.is_finished() {
        sim.step();
        near.push(sim.wavefield_current.vx[[330, 250]]);
        far.push(sim.wavefield_current.vx[[450, 250]]);
    }
    let correlation =
        |lag: usize| -> f64 { near.iter().zip(&far[lag..]).map(|(a, b)| a * b).sum() };
    let lag = (0..far.len())
        .max_by(|&a, &b| correlation(a).total_cmp(&correlation(b)))
        .unwrap();
    let speed = 120.0 * SPACING / (lag as f64 * sim.params.dt);
    println!("P-wave speed {speed:.0} m/s, expected {VP}");
    assert!((speed / VP - 1.0).abs() < 0.02);
}

#[test]
fn all_edges_reflect_alike() {
    // With the source in the middle, the reflections must be mirror images
    let n = 201;
    let mut sim = simulation(n, (100, 100), 0.9, false);
    while !sim.is_finished() {
        sim.step();
    }
    let w = &sim.wavefield_current;
    let largest = w.vx.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    for i in 0..n - 1 {
        for k in 0..n {
            assert!((w.vx[[i, k]] + w.vx[[n - 2 - i, k]]).abs() < 1e-9 * largest);
            assert!((w.vz[[k, i]] + w.vz[[k, n - 2 - i]]).abs() < 1e-9 * largest);
            assert!((w.vx[[i, k]] - w.vz[[k, i]]).abs() < 1e-9 * largest);
        }
    }
}

#[test]
fn p_waves_have_no_curl() {
    // Stop before the waves reach an edge
    let mut sim = simulation(301, (150, 150), 0.45, false);
    while !sim.is_finished() {
        sim.step();
    }
    let largest = |a: Array2<f64>| a.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let curl = largest(sim.wavefield_current.compute_curl(SPACING, SPACING));
    let divergence = largest(sim.wavefield_current.compute_divergence(SPACING, SPACING));
    assert!(curl < 1e-9 * divergence);
}

/// Run with: cargo test --release speed -- --ignored --nocapture
#[test]
#[ignore]
fn speed() {
    println!("{} threads", rayon::current_num_threads());
    for (n, time) in [(300, 0.5), (1000, 0.1)] {
        let best = |step: fn(&mut Simulation)| {
            (0..3)
                .map(|_| {
                    let mut sim = simulation(n, (n / 2, n / 2), time, false);
                    let start = std::time::Instant::now();
                    while !sim.is_finished() {
                        step(&mut sim);
                    }
                    start.elapsed().as_secs_f64()
                })
                .fold(f64::INFINITY, f64::min)
        };
        let (serial, parallel) = (best(Simulation::step_serial), best(Simulation::step));
        println!("{n} x {n}: serial {serial:.3} s, parallel {parallel:.3} s, {:.1}x", serial / parallel);
    }
}
