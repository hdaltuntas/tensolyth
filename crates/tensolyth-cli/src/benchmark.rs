//! Built-in benchmarks: solves the examples and compares them with known results.

use std::time::Instant;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_fem::{run_model, strength_reduction, SolveResult, SrfOptions, StageResult};
use tensolyth_model::{ConstitutiveParams, InitialStressMode, Model};
use tensolyth_post::{discharge, gravity_equilibrium_budget, spr_stress};

/// A computed value and the one it should have.
struct Check {
    what: &'static str,
    got: f64,
    expected: f64,
    /// Largest relative difference.
    tolerance: f64,
}

impl Check {
    fn new(what: &'static str, got: f64, expected: f64, tolerance: f64) -> Self {
        Self { what, got, expected, tolerance }
    }

    fn holds(&self) -> bool {
        (self.got - self.expected).abs() <= self.tolerance * self.expected.abs()
    }
}

type Checks = fn(&Model, &SolveResult) -> Result<Vec<Check>>;

/// What to check about each example.
const CHECKS: [(&str, Checks); 12] = [
    ("surcharge_elastic", surcharge),
    ("plaxis_01a_footing", footing),
    ("plaxis_bishop_slope", slope),
    ("plaxis_dupuit_seepage", dupuit),
    ("rs2_intro_tunnel_trench", trench),
    ("rs2_b5_embedded_tieback", tieback),
    ("unilateral_contact", contact),
    ("lined_tunnel", lined_tunnel),
    ("hoek_brown_tunnel", hoek_brown),
    ("cam_clay_triaxial", cam_clay),
    ("layered_k0", layers),
    ("seismic_slope", slope),
];

fn nearest(model: &Model, at: [f64; 2]) -> usize {
    let off = |n: usize| {
        let c = model.mesh.coords[n];
        (c[0] - at[0]).hypot(c[1] - at[1])
    };
    (0..model.mesh.nn()).min_by(|&a, &b| off(a).total_cmp(&off(b))).unwrap_or(0)
}

fn last(result: &SolveResult) -> Result<&StageResult> {
    result.last().ok_or_else(|| TensoLythError::Model("no stage was solved".into()))
}

/// Compression of a layer that cannot spread.
fn surcharge(model: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let (e, nu) = (2e4, 0.3);
    let stiffness = e * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let top = last(result)?.u[nearest(model, [10.0, 10.0])][1];
    Ok(vec![Check::new("settlement [m]", -top, 100.0 * 10.0 / stiffness, 1e-4)])
}

fn footing(model: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let s = last(result)?;
    let center = s.u[nearest(model, [0.0, 4.0])][1];
    let up: f64 = s.reactions.iter().map(|r| r[1]).filter(|r| r.is_finite()).sum();
    // Per radian: ground of 5 m radius and 4 m height, and the load on 1 m radius.
    let weight = 17.0 * 4.0 * 12.5 + 100.0 * 0.5;
    Ok(vec![
        Check::new("reaction [kN/rad]", up, weight, 1e-3),
        Check::new("settlement, fine mesh [m]", -center, FOOTING_SETTLEMENT, 0.03),
    ])
}

/// Results of the same models with elements a quarter as large.
const FOOTING_SETTLEMENT: f64 = 0.01360;
const TRENCH_SETTLEMENT: f64 = 0.002734;
const TIEBACK_FORCE: f64 = 33.37;
const LINING_THRUST: f64 = 3722.0;

fn slope(model: &Model, _: &SolveResult) -> Result<Vec<Check>> {
    let kh = model.stages.iter().map(|s| s.seismic_kh.abs()).fold(0.0, f64::max);
    let srf = strength_reduction(model, &SrfOptions::default(), None)?;
    Ok(vec![Check::new("safety factor, Bishop", srf.factor, bishop([15.0, 20.0, 20.0], kh), 0.04)])
}

/// Smallest safety factor of circles through the slope of `plaxis_bishop_slope` by Bishop's
/// simplified method, with `ground` as cohesion, friction angle, and unit weight.
fn bishop([c, phi, gamma]: [f64; 3], kh: f64) -> f64 {
    let surface = |x: f64| (5.0 + 0.5 * (x - 10.0)).clamp(5.0, 15.0);
    let tan = phi.to_radians().tan();
    let factor = |[xc, yc, r]: [f64; 3]| -> Option<f64> {
        // Where the circle leaves the ground in front of the slope and behind it.
        let end = |y: f64, side: f64| {
            let d = r * r - (yc - y) * (yc - y);
            (d > 0.0).then(|| xc + side * d.sqrt())
        };
        let a = end(5.0, -1.0).filter(|&a| a < 10.0).or_else(|| {
            // On the face: x = xc - r cos t with y = surface(x).
            let (dx, dy) = (2.0 / 5.0_f64.sqrt(), 1.0 / 5.0_f64.sqrt());
            let (px, py) = (10.0 - xc, 5.0 - yc);
            let b = px * dx + py * dy;
            let d = b * b - (px * px + py * py - r * r);
            (d > 0.0).then(|| 10.0 + (-b - d.sqrt()) * dx).filter(|a| (10.0..30.0).contains(a))
        })?;
        let b = end(15.0, 1.0)?;
        if a < 0.0 || !(30.0..45.0).contains(&b) || yc - r < 0.0 || yc < 15.0 {
            return None;
        }
        let n = 60;
        let w = (b - a) / n as f64;
        let mut slices = Vec::with_capacity(n);
        let mut driving = 0.0;
        for i in 0..n {
            let x = a + (i as f64 + 0.5) * w;
            let sin = (x - xc) / r;
            let cos = (1.0 - sin * sin).sqrt();
            let base = yc - r * cos;
            let height = surface(x) - base;
            if height < 0.0 {
                return None;
            }
            let weight = gamma * height * w;
            driving += weight * (sin + kh * (yc - base - 0.5 * height) / r);
            slices.push((weight, sin, cos));
        }
        if driving <= 0.0 {
            return None;
        }
        let mut f = 1.0;
        for _ in 0..50 {
            let share = |&(weight, sin, cos): &(f64, f64, f64)| {
                (c * w + weight * tan) / (cos + sin * tan / f)
            };
            f = slices.iter().map(share).sum::<f64>() / driving;
        }
        Some(f)
    };
    let mut best = (f64::INFINITY, [20.0, 25.0, 20.0]);
    let mut step = 1.0;
    let mut reach = 14;
    for _ in 0..4 {
        let from = best.1;
        for i in -reach..=reach {
            for j in -reach..=reach {
                for k in -reach..=reach {
                    let shift = [i, j, k].map(|v| step * v as f64);
                    let circle = [from[0] + shift[0], from[1] + shift[1], from[2] + shift[2]];
                    if let Some(f) = factor(circle).filter(|f| *f < best.0) {
                        best = (f, circle);
                    }
                }
            }
        }
        (step, reach) = (step / 3.0, 4);
    }
    best.0
}

/// Charny proved Dupuit's discharge exact for a dam with vertical faces. Flow above the water table,
/// which he left out, adds 6 % here and next to nothing in coarser soil, which tells whether the
/// rest is right.
fn dupuit(model: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let through = |model: &Model, s: &StageResult| {
        discharge(model, 0, s, [[10.1, 0.0], [10.1, 10.0]]).unwrap_or(f64::NAN)
    };
    let expected = 1e-5 * (9.0_f64.powi(2) - 3.0_f64.powi(2)) / (2.0 * 20.0);
    let mut coarse = model.clone();
    for soil in coarse.materials.values_mut() {
        soil.vg = [4.0, 2.0, 1e-4];
    }
    let drained = run_model(&coarse)?;
    Ok(vec![
        Check::new("discharge [m3/s/m]", through(model, last(result)?), expected, 0.07),
        Check::new("same, coarse soil", through(&coarse, last(&drained)?), expected, 0.02),
    ])
}

fn trench(model: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let load: f64 = {
        let up = |s: &StageResult| s.reactions.iter().map(|r| r[1]).sum::<f64>();
        up(&result.stages[2]) - up(&result.stages[1])
    };
    let n = nearest(model, [9.0, 0.0]);
    let sinks = result.stages[1].u[n][1] - result.stages[2].u[n][1];
    Ok(vec![
        Check::new("reaction to surcharge [kN/m]", load, 6.0 * 50.0, 1e-2),
        Check::new("settlement, fine mesh [m]", sinks, TRENCH_SETTLEMENT, 0.03),
    ])
}

fn tieback(_: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let s = last(result)?;
    let first = |tag: &str| s.bars.get(tag).and_then(|b| b.first()).copied().unwrap_or(f64::NAN);
    Ok(vec![Check::new("tendon force, fine mesh [kN/m]", first("tendon"), TIEBACK_FORCE, 0.05)])
}

fn contact(_: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let traction = |stage: usize| {
        let points = &result.stages[stage].interfaces["contact_seam"];
        points.iter().map(|p| p.0[0]).sum::<f64>() / points.len() as f64
    };
    let (e, nu, kn) = (1e5, 0.25, 1e7);
    let block = e * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let pressure = 0.01 / (4.0 / block + 1.0 / kn);
    Ok(vec![
        Check::new("pressure when closed [kPa]", -traction(0), pressure, 1e-3),
        // Relative to the pressure before, as nothing is left to compare with.
        Check::new("1 + traction when open", 1.0 + traction(1) / pressure, 1.0, 1e-6),
    ])
}

fn lined_tunnel(_: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let forces = &last(result)?.beams["shotcrete"];
    let thrust = forces.iter().map(|f| 0.5 * (f[0][0] + f[1][0])).sum::<f64>();
    let mean = -thrust / forces.len() as f64;
    Ok(vec![Check::new("thrust, fine mesh [kN/m]", mean, LINING_THRUST, 0.05)])
}

/// The stress in the failed ring follows from equilibrium along the radius. Outside of it the rock
/// is elastic.
fn hoek_brown(model: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let [radius, far, support] = tensolyth_examples::HOEK_BROWN_TUNNEL;
    let ConstitutiveParams::HoekBrown { e, nu, sigci, gsi, mi, .. } =
        model.materials["rock"].params
    else {
        return Err(TensoLythError::Model("the rock follows another law".into()));
    };
    let m = mi * ((gsi - 100.0) / 28.0).exp();
    let s = ((gsi - 100.0) / 9.0).exp();
    let a = 0.5 + ((-gsi / 15.0).exp() - (-20.0_f64 / 3.0).exp()) / 6.0;
    let strength = |s3: f64| sigci * (m * s3 / sigci + s).powf(a);
    // d(sr)/d(ln r) = strength(sr), up to where the elastic ring begins: sr + st = 2 far.
    let step = 1e-5;
    let (mut sr, mut ln, mut at_point) = (support, 0.0_f64, f64::NAN);
    let point = 1.15 * radius;
    while 2.0 * sr + strength(sr) < 2.0 * far {
        let half = sr + 0.5 * step * strength(sr);
        sr += step * strength(half);
        ln += step;
        if ln.exp() * radius < point {
            at_point = sr;
        }
    }
    let plastic = radius * ln.exp();
    let stage = last(result)?;
    let stress = spr_stress(&model.mesh, stage);
    // The line through the crown has no node at `point`, so interpolate along it.
    let near = |r: f64| {
        let field: Vec<f64> = stress.iter().map(|s| -s[1]).collect();
        let line = [[0.0, r], [0.0, r + 1e-6]];
        let profile = tensolyth_post::polyline_profile(&model.mesh, stage, &field, &line, 2);
        profile.values[0]
    };
    // The edges of the model, 15 radii away, hold back about 3.5 %.
    let r = 2.5 * radius;
    let n = nearest(model, [r, 0.0]);
    let at = model.mesh.coords[n];
    let distance = at[0].hypot(at[1]);
    let inward = -(stage.u[n][0] * at[0] + stage.u[n][1] * at[1]) / distance;
    let shear = e / (2.0 * (1.0 + nu));
    let expected = (far - sr) * plastic * plastic / (2.0 * shear * distance);
    Ok(vec![
        Check::new("radial stress in failed rock [kPa]", near(point), at_point, 0.03),
        Check::new("closure at 2.5 radii [m]", inward, expected, 0.05),
    ])
}

/// Critical state: q = M p, with p = 100 + q / 3, and the volume lost on the way there.
fn cam_clay(model: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let ConstitutiveParams::ModifiedCamClay { m, lam, kappa, e0, .. } =
        model.materials["clay"].params
    else {
        return Err(TensoLythError::Model("the clay follows another law".into()));
    };
    let s = last(result)?;
    let points = &s.stress[0];
    let q = points.iter().map(|s| s[0] - s[1]).sum::<f64>() / points.len() as f64;
    let failure = 3.0 * m * 100.0 / (3.0 - m);
    let p = 100.0 + failure / 3.0;
    let lost = (lam * (p / 100.0).ln() + (lam - kappa) * 2.0_f64.ln()) / (1.0 + e0);
    let strain = &s.strain[0];
    let volume = -strain.iter().map(|e| e[0] + e[1] + e[2]).sum::<f64>() / strain.len() as f64;
    Ok(vec![
        Check::new("deviator stress [kPa]", q, failure, 0.02),
        Check::new("volume strain", volume, lost, 0.03),
    ])
}

fn layers(model: &Model, result: &SolveResult) -> Result<Vec<Check>> {
    let s = last(result)?;
    let stress = spr_stress(&model.mesh, s);
    let field = |k: usize| stress.iter().map(|s| -s[k]).collect::<Vec<f64>>();
    let at = |k: usize, y: f64| {
        let line = [[10.0, y], [10.0, y + 1e-6]];
        tensolyth_post::polyline_profile(&model.mesh, s, &field(k), &line, 2).values[0]
    };
    let water = tensolyth_core::GAMMA_W;
    let upper = 2.0 * 17.0 + (19.0 - water);
    let lower = 2.0 * 17.0 + 2.0 * (19.0 - water) + 3.0 * (20.0 - water);
    Ok(vec![
        Check::new("horizontal stress at 3 m [kPa]", at(0, 7.0), 0.5 * upper, 0.01),
        Check::new("horizontal stress at 7 m [kPa]", at(0, 3.0), 0.8 * lower, 0.01),
        Check::new("vertical stress at 7 m [kPa]", at(1, 3.0), lower, 0.01),
    ])
}

/// Largest share of the weight of the ground that the supports of the last stage do not carry.
/// Models with loads or pretension have none, and neither do those that leave out gravity.
fn imbalance(model: &Model, result: &SolveResult) -> Option<f64> {
    let i = result.stages.len().checked_sub(1)?;
    let own = [InitialStressMode::Gravity, InitialStressMode::K0Field];
    let loaded = !own.contains(&model.initial.mode)
        || !model.stages[i].loads.is_empty()
        || !model.stages[i].displacements.is_empty();
    let budget = gravity_equilibrium_budget(model, &result.stages[i], i).ok()?;
    let clear = !loaded && !budget.has_prior_pretension_or_curing && budget.total_weight > 0.0;
    clear.then_some(budget.relative_imbalance.abs())
}

/// Solve all examples, print how they compare, and fail if any is off.
pub fn run() -> Result<()> {
    println!(
        "{:<24} {:>8}  {:<36} {:>11} {:>11} {:>7}",
        "Benchmark", "Time [s]", "Check", "Result", "Expected", "Diff"
    );
    println!("{}", "-".repeat(110));
    let begin = Instant::now();
    let mut failed = 0;
    for example in tensolyth_examples::EXAMPLES {
        let start = Instant::now();
        let checks = (example.build)().and_then(|model| {
            let result = run_model(&model)?;
            let known = CHECKS.iter().find(|(id, _)| *id == example.id);
            let (_, check) = known
                .ok_or_else(|| TensoLythError::Model(format!("'{}' has no checks", example.id)))?;
            let mut checks = check(&model, &result)?;
            if let Some(off) = imbalance(&model, &result) {
                checks.push(Check::new("reaction / weight", 1.0 + off, 1.0, 1e-3));
            }
            Ok(checks)
        });
        let seconds = start.elapsed().as_secs_f64();
        let checks = match checks {
            Ok(checks) => checks,
            Err(e) => {
                failed += 1;
                println!("{:<24} {seconds:>8.2}  FAIL ({e})", example.id);
                continue;
            }
        };
        for (i, c) in checks.iter().enumerate() {
            let lead =
                if i == 0 { format!("{:<24} {seconds:>8.2}", example.id) } else { " ".repeat(33) };
            let diff = 100.0 * (c.got / c.expected - 1.0);
            let verdict = if c.holds() { "PASS" } else { "FAIL" };
            println!(
                "{lead}  {:<36} {:>11.4e} {:>11.4e} {diff:>6.1}% {verdict}",
                c.what, c.got, c.expected
            );
        }
        failed += usize::from(!checks.iter().all(Check::holds));
    }
    println!("{} benchmarks in {:.1} s", CHECKS.len(), begin.elapsed().as_secs_f64());
    if failed > 0 {
        return Err(TensoLythError::Convergence(format!("{failed} benchmark(s) failed")));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_example_has_checks() {
        for e in tensolyth_examples::EXAMPLES {
            assert!(CHECKS.iter().any(|(id, _)| *id == e.id), "{}", e.id);
        }
        assert_eq!(CHECKS.len(), tensolyth_examples::EXAMPLES.len());
    }

    #[test]
    fn checks_compare_relative_to_the_expected_value() {
        assert!(Check::new("", 1.02, 1.0, 0.03).holds());
        assert!(!Check::new("", 1.04, 1.0, 0.03).holds());
        assert!(Check::new("", -98.0, -100.0, 0.03).holds());
        assert!(!Check::new("", f64::NAN, 1.0, 0.03).holds());
    }

    #[test]
    fn bishop_falls_with_acceleration_and_strength() {
        let still = bishop([15.0, 20.0, 20.0], 0.0);
        assert!((1.4..1.8).contains(&still), "{still}");
        assert!(bishop([15.0, 20.0, 20.0], 0.1) < 0.9 * still);
        assert!(bishop([10.0, 20.0, 20.0], 0.0) < still);
    }
}
