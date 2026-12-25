//! Critical state of the strength reduction, accumulated strains, and their way through a file.

use tensolyth_fem::{run_model, strength_reduction, SrfOptions};
use tensolyth_io::{load_project_bundle, save_project_bundle, ProjectBundle};

fn reopened(name: &str, bundle: &ProjectBundle) -> tensolyth_core::Result<ProjectBundle> {
    let path = std::env::temp_dir().join(format!("tensolyth_{name}_{}.tlproj", std::process::id()));
    save_project_bundle(&path, bundle)?;
    let loaded = load_project_bundle(&path);
    let _ = std::fs::remove_file(&path);
    loaded
}

#[test]
fn excavated_results_reopen() {
    let model = tensolyth_examples::lined_tunnel().unwrap();
    let result = run_model(&model).unwrap();
    let gaps = result.last().unwrap().u.iter().filter(|u| u[0].is_nan()).count();
    assert!(gaps > 0, "the tunnel leaves nodes without displacement");
    let bundle = ProjectBundle { model: Some(model), result: Some(result), ..Default::default() };
    let loaded = reopened("excavated", &bundle).unwrap().result.unwrap();
    assert_eq!(loaded.last().unwrap().u.iter().filter(|u| u[0].is_nan()).count(), gaps);
}

#[test]
fn srf_result_reopens() {
    let model = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let opts = SrfOptions { tol: 0.2, ..Default::default() };
    let srf = strength_reduction(&model, &opts, None).unwrap();
    let bundle = ProjectBundle { model: Some(model), srf_result: Some(srf), ..Default::default() };
    assert!(reopened("srf", &bundle).unwrap().srf_result.is_some());
}

#[test]
fn critical_state_and_progress_match_the_accepted_factor() {
    use tensolyth_fem::{strength_reduction_with_progress, SrfProgress};
    let model = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let opts = SrfOptions::default();
    let (mut steps, mut reported) = (0, Vec::new());
    let srf = strength_reduction_with_progress(&model, &opts, None, |p| match p {
        SrfProgress::Step { number, factor, .. } => {
            assert_eq!(number, reported.len() + 1);
            assert!(factor > 0.0);
            steps += 1;
        }
        SrfProgress::Trial(t) => reported.push((t.factor, t.converged)),
    })
    .unwrap();
    assert!(steps > reported.len());
    let trials: Vec<_> = srf.trials.iter().map(|t| (t.factor, t.converged)).collect();
    assert_eq!(reported, trials);

    let critical = srf.critical.as_ref().unwrap().last().unwrap();
    let largest = critical.u.iter().map(|u| u[0].hypot(u[1])).fold(0.0, f64::max);
    let accepted = srf.trials.iter().find(|t| t.factor == srf.factor).unwrap();
    assert!(accepted.converged && accepted.max_disp == largest);
    // The slope moves more the closer it is to failure, though gravity comes before the reset.
    let mut stable: Vec<_> = srf.trials.iter().filter(|t| t.converged).collect();
    stable.sort_by(|a, b| a.factor.total_cmp(&b.factor));
    assert!(stable.len() > 2 && stable.windows(2).all(|t| t[0].max_disp < t[1].max_disp));
    assert!(largest > 5.0 * stable[0].max_disp);
    // In the shear band, strain is almost all plastic: eps_p = gamma / sqrt(3).
    let strains = critical.strain.iter().flatten().map(|e| (e[0] - e[1]).hypot(e[3]));
    let points = strains.zip(critical.eps_p.iter().flatten());
    let (gamma, eps_p) = points.max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
    assert!((eps_p / gamma * 3f64.sqrt() - 1.0).abs() < 0.05, "{gamma} {eps_p}");
}

#[test]
fn limits_bound_the_search() {
    let model = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let run = |opts: SrfOptions| strength_reduction(&model, &opts, None);
    let e = run(SrfOptions { f_max: 1.1, ..Default::default() }).unwrap_err().to_string();
    assert!(e.contains("still stable") && e.contains("1.100"), "{e}");
    let e = run(SrfOptions { f_first: 5.0, f_min: 4.0, ..Default::default() }).unwrap_err();
    assert!(e.to_string().contains("smallest SRF tried, 4.000"), "{e}");
    assert!(run(SrfOptions { f_min: 2.0, ..Default::default() }).is_err());
}

#[test]
fn strength_is_reduced_only_where_searched() {
    let mut model = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let base = SrfOptions { tol: 0.1, f_max: 6.0, ..Default::default() };
    let everywhere = strength_reduction(&model, &base, None).unwrap().factor;
    let area = |a, b| SrfOptions { search_area: Some([a, b]), ..base.clone() };

    // An area around the whole model changes nothing.
    let all = strength_reduction(&model, &area([-1.0, -1.0], [46.0, 16.0]), None).unwrap();
    assert_eq!(all.factor, everywhere);
    // Far from the slope the ground is level, so the slope no longer decides.
    let right = strength_reduction(&model, &area([40.0, 0.0], [45.0, 4.0]), None);
    assert!(right.map_or(true, |r| r.factor > 1.5 * everywhere));

    let nowhere = strength_reduction(&model, &area([100.0, 0.0], [110.0, 5.0]), None);
    assert!(nowhere.unwrap_err().to_string().contains("search area"));
    let mut without = base.clone();
    without.excluded_materials.insert("soil".into());
    assert!(strength_reduction(&model, &without, None).is_err());
    // Excluding a material that is not in the way changes nothing.
    let spare = model.materials["soil"].clone();
    model.materials.insert("spare".into(), spare);
    let mut spare = base;
    spare.excluded_materials.insert("spare".into());
    assert_eq!(strength_reduction(&model, &spare, None).unwrap().factor, everywhere);
}

#[test]
fn strains_match_confined_compression() {
    let model = tensolyth_examples::surcharge_elastic().unwrap();
    let result = run_model(&model).unwrap();
    let st = result.last().unwrap();
    // 100 kPa on E = 20 MPa, nu = 0.3 without lateral strain; gravity came before the reset.
    let eyy = -100.0 / (2e4 * 0.7 / (1.3 * 0.4));
    for e in st.strain.iter().flatten() {
        assert!((e[1] - eyy).abs() < 1e-3 * eyy.abs() && e[0].abs() < 1e-6 && e[3].abs() < 1e-6);
    }
    let gamma = tensolyth_post::ScalarField::GammaMax;
    for v in tensolyth_post::nodal_scalar_field(&model.mesh, st, gamma) {
        assert!((v - eyy.abs()).abs() < 1e-3 * eyy.abs());
    }
}

#[test]
fn total_stress_carries_the_weight_of_ground_and_water() {
    use tensolyth_core::Drainage;
    use tensolyth_model::WaterCondition;
    use tensolyth_post::{nodal_scalar_field, ScalarField};
    let mut model = tensolyth_examples::surcharge_elastic().unwrap();
    let water = WaterCondition::PiezoLine { polyline: vec![[0.0, 10.0], [20.0, 10.0]] };
    model.initial.water = water.clone();
    model.stages[0].water = water;
    // 100 kPa on 10 m of ground at 18 kN/m3, below water in all three cases.
    for drainage in [Drainage::Drained, Drainage::UndrainedA, Drainage::UndrainedC] {
        model.materials.get_mut("clay").unwrap().drainage = drainage;
        let result = run_model(&model).unwrap();
        let st = result.last().unwrap();
        let total = nodal_scalar_field(&model.mesh, st, ScalarField::SyyTotal);
        for (p, v) in model.mesh.coords.iter().zip(total) {
            assert!((v + 100.0 + 18.0 * (10.0 - p[1])).abs() < 0.5, "{drainage:?} {p:?} {v}");
        }
        let head = nodal_scalar_field(&model.mesh, st, ScalarField::StrengthFactor);
        assert!(head.iter().all(|v| v.is_nan()), "an elastic material has no strength");

        // Files from before this was kept do not show wrong values.
        let mut old = st.clone();
        old.total_stress_regions = None;
        let total = nodal_scalar_field(&model.mesh, &old, ScalarField::SyyTotal);
        assert!(total.iter().all(|v| v.is_nan()));
    }
}

#[test]
fn strength_factor_is_one_where_the_ground_yields() {
    use tensolyth_core::PlasticFlag;
    let model = tensolyth_examples::plaxis_bishop_slope().unwrap();
    let yielding = |st: &tensolyth_fem::StageResult| {
        let points = st.strength_factor.iter().flatten().zip(st.plastic.iter().flatten());
        let points: Vec<_> = points.collect();
        assert!(points.iter().all(|(f, _)| **f > 0.99));
        let on_yield = points.iter().filter(|(_, flag)| **flag != PlasticFlag::Elastic);
        let on_yield: Vec<f64> = on_yield.map(|(f, _)| **f).collect();
        assert!(on_yield.iter().all(|f| (f - 1.0).abs() < 0.01), "{on_yield:?}");
        points.iter().filter(|(f, _)| **f < 1.01).count()
    };
    let solved = run_model(&model).unwrap();
    let srf = strength_reduction(&model, &SrfOptions::default(), None).unwrap();
    // The critical state is measured against the reduced strength, so its shear band yields.
    let critical = srf.critical.unwrap();
    let (before, at_failure) = (yielding(&solved.stages[0]), yielding(&critical.stages[0]));
    assert!(at_failure > 2 * before.max(5), "{before} {at_failure}");

    let bundle = ProjectBundle { model: Some(model), result: Some(solved), ..Default::default() };
    let loaded = reopened("strength", &bundle).unwrap().result.unwrap();
    let saved = &bundle.result.unwrap().stages[0].strength_factor;
    let same = saved.iter().flatten().zip(loaded.stages[0].strength_factor.iter().flatten());
    assert!(same.clone().count() > 0 && same.clone().all(|(a, b)| (a - b).abs() < 1e-12));
}
