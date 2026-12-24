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
