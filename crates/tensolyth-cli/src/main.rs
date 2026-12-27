//! TensoLyth CLI — run geotechnical FEA models, SRF stability, validation benchmarks, and exports.

mod benchmark;

use clap::{Args, Parser, Subcommand};
use std::path::{Path, PathBuf};
use tensolyth_core::TensoLythError;
use tensolyth_fem::{
    run_model_with_callbacks, strength_reduction, SolveResult, SrfOptions, SrfResult, StageResult,
};
use tensolyth_io::{
    export_beams_csv, export_bolts_csv, export_contour_dxf, export_html_report, export_nodes_csv,
    export_pvd, export_svg, export_vtu, load_model_json, load_project_bundle, save_project_bundle,
    Figure, ProjectBundle,
};
use tensolyth_mesh::mesh_quality;
use tensolyth_model::Model;
use tensolyth_post::ScalarField;

#[derive(Parser)]
#[command(
    name = "tensolyth-cli",
    version,
    about = "TensoLyth — 2D Geotechnical Finite Element Analysis CLI"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

/// Which stages to write.
#[derive(Args)]
struct StageChoice {
    /// Stage to write, counted from 1; the last one if not given.
    #[arg(long, value_name = "N", conflicts_with = "all_stages")]
    stage: Option<usize>,
    /// Write all stages: `--vtu out.vtu` gives `out.pvd` with a file for each stage, and other
    /// files get the number of the stage in their name.
    #[arg(long)]
    all_stages: bool,
}

/// Files with the results of single stages.
#[derive(Args)]
struct StageFiles {
    /// ParaView file.
    #[arg(long)]
    vtu: Option<PathBuf>,
    /// Nodal results.
    #[arg(long)]
    csv: Option<PathBuf>,
    /// Liner forces.
    #[arg(long)]
    beams_csv: Option<PathBuf>,
    /// Forces along bolts and anchors.
    #[arg(long)]
    bolts_csv: Option<PathBuf>,
    /// Picture of the contour of `--field`.
    #[arg(long)]
    svg: Option<PathBuf>,
    /// Contour lines of `--field` for CAD.
    #[arg(long)]
    dxf: Option<PathBuf>,
    /// What `--svg` and `--dxf` show.
    #[arg(long, value_parser = field, default_value = "displacement")]
    field: ScalarField,
}

/// Names of the fields for `--field`.
const FIELDS: [(&str, ScalarField); 23] = [
    ("displacement", ScalarField::DispMag),
    ("ux", ScalarField::Ux),
    ("uy", ScalarField::Uy),
    ("sxx", ScalarField::Sxx),
    ("syy", ScalarField::Syy),
    ("szz", ScalarField::Szz),
    ("txy", ScalarField::Txy),
    ("s1", ScalarField::S1),
    ("s3", ScalarField::S3),
    ("von-mises", ScalarField::VonMises),
    ("sxx-total", ScalarField::SxxTotal),
    ("syy-total", ScalarField::SyyTotal),
    ("s1-total", ScalarField::S1Total),
    ("s3-total", ScalarField::S3Total),
    ("strength-factor", ScalarField::StrengthFactor),
    ("eps-p", ScalarField::EpsP),
    ("exx", ScalarField::Exx),
    ("eyy", ScalarField::Eyy),
    ("ev", ScalarField::Ev),
    ("gamma-max", ScalarField::GammaMax),
    ("pore", ScalarField::Pore),
    ("excess-pore", ScalarField::ExcessPore),
    ("head", ScalarField::Head),
];

fn field(name: &str) -> Result<ScalarField, String> {
    let known = FIELDS.iter().find(|(n, _)| *n == name).map(|(_, f)| *f);
    let names = || FIELDS.map(|(n, _)| n).join(", ");
    known.ok_or_else(|| format!("choose one of {}", names()))
}

impl StageChoice {
    /// Index of the only stage to write, or `None` for all of them.
    fn index(&self, stages: usize) -> tensolyth_core::Result<Option<usize>> {
        match self.stage {
            _ if self.all_stages => Ok(None),
            Some(n) if (1..=stages).contains(&n) => Ok(Some(n - 1)),
            Some(n) => Err(TensoLythError::Model(format!(
                "--stage {n}: the model has stages 1 to {stages}"
            ))),
            None => Ok(Some(stages.saturating_sub(1))),
        }
    }
}

/// `dir/name.ext` with the number of a stage: `dir/name_002.ext`.
fn numbered(path: &Path, stage: usize) -> PathBuf {
    let part = |p: Option<&std::ffi::OsStr>| p.unwrap_or_default().to_string_lossy().into_owned();
    let (stem, ext) = (part(path.file_stem()), part(path.extension()));
    let dot = if ext.is_empty() { "" } else { "." };
    path.with_file_name(format!("{stem}_{:03}{dot}{ext}", stage + 1))
}

impl StageFiles {
    fn write(
        &self,
        model: &Model,
        result: &SolveResult,
        only: Option<usize>,
    ) -> tensolyth_core::Result<()> {
        let mesh = &model.mesh;
        if let (Some(path), None) = (&self.vtu, only) {
            let files = export_pvd(path, mesh, result)?;
            println!("  Exported {} stage(s) -> {}", files.len() - 1, files[0].display());
        }
        for (i, stage) in result.stages.iter().enumerate() {
            if only.is_some_and(|n| n != i) {
                continue;
            }
            let figure = Figure::new("TensoLyth", self.field);
            type Export<'a> = &'a dyn Fn(&Path, &StageResult) -> tensolyth_core::Result<()>;
            let exports: [(&Option<PathBuf>, &str, Export); 6] = [
                (if only.is_some() { &self.vtu } else { &None }, "VTU", &|p, s| {
                    export_vtu(p, mesh, s)
                }),
                (&self.csv, "nodes CSV", &|p, s| export_nodes_csv(p, mesh, s)),
                (&self.beams_csv, "beams CSV", &|p, s| export_beams_csv(p, s)),
                (&self.bolts_csv, "bolts CSV", &|p, s| export_bolts_csv(p, model, s)),
                (&self.svg, "SVG", &|p, s| export_svg(p, model, s, &figure)),
                (&self.dxf, "DXF", &|p, s| export_contour_dxf(p, model, s, &figure)),
            ];
            for (path, name, export) in exports {
                if let Some(path) = path {
                    let path = if only.is_some() { path.clone() } else { numbered(path, i) };
                    export(&path, stage)?;
                    println!("  Exported {name} -> {}", path.display());
                }
            }
        }
        Ok(())
    }
}

#[derive(Subcommand)]
enum Commands {
    /// Solve a model (.json or .tlproj) and optionally export results.
    Run {
        input: PathBuf,
        #[arg(long)]
        save: Option<PathBuf>,
        /// Report on the whole analysis.
        #[arg(long)]
        html: Option<PathBuf>,
        #[command(flatten)]
        files: StageFiles,
        #[command(flatten)]
        choice: StageChoice,
    },
    /// Compute Strength Reduction Factor (SRF) stability of a model.
    Srf {
        input: PathBuf,
        #[arg(long, default_value_t = 1.0)]
        f_first: f64,
        #[arg(long, default_value_t = 1.5)]
        growth: f64,
        #[arg(long, default_value_t = 0.02)]
        tol: f64,
        /// Smallest and largest factor to try.
        #[arg(long, default_value_t = 0.01)]
        f_min: f64,
        #[arg(long, default_value_t = 100.0)]
        f_max: f64,
        /// Material that keeps its strength; can be given several times.
        #[arg(long)]
        exclude: Vec<String>,
        /// Save the project with the critical state.
        #[arg(long)]
        save: Option<PathBuf>,
        /// Report with the stages at full strength and the strength reduction.
        #[arg(long)]
        html: Option<PathBuf>,
        /// The files show the critical state, on the verge of failure.
        #[command(flatten)]
        files: StageFiles,
    },
    /// Validate a model and print mesh quality diagnostics.
    Check { input: PathBuf },
    /// List or run built-in validation examples.
    Example {
        #[arg(long)]
        list: bool,
        id: Option<String>,
        #[command(flatten)]
        files: StageFiles,
        #[command(flatten)]
        choice: StageChoice,
    },
    /// Solve the built-in examples and compare them with known results.
    Benchmark,
}

fn load_any_bundle(path: &Path) -> tensolyth_core::Result<(tensolyth_model::Model, ProjectBundle)> {
    if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("tlproj")) {
        let bundle = load_project_bundle(path)?;
        let model = bundle.model.clone().ok_or_else(|| {
            tensolyth_core::TensoLythError::Io("project archive does not contain a model".into())
        })?;
        Ok((model, bundle))
    } else {
        let model = load_model_json(path)?;
        let bundle = ProjectBundle { model: Some(model.clone()), ..Default::default() };
        Ok((model, bundle))
    }
}

fn load_any(path: &Path) -> tensolyth_core::Result<tensolyth_model::Model> {
    load_any_bundle(path).map(|(m, _)| m)
}

/// Write the report and the project of a strength reduction.
fn write_srf(
    model: Model,
    mut bundle: ProjectBundle,
    srf: SrfResult,
    html: Option<&Path>,
    save: Option<&Path>,
) -> tensolyth_core::Result<()> {
    if html.is_none() && save.is_none() {
        return Ok(());
    }
    // Only these need the stages at full strength. Below a factor of 1 they have no equilibrium,
    // and the strength reduction is all there is to write.
    let result = match run_model_with_callbacks(&model, None, |_| {}) {
        Ok(result) => Some(result),
        Err(e) => {
            eprintln!("  Written without the stages at full strength: {e}");
            None
        }
    };
    if let Some(p) = html {
        let none = SolveResult { stages: Vec::new() };
        export_html_report(p, &model, result.as_ref().unwrap_or(&none), Some(&srf))?;
        println!("  Exported HTML Report -> {}", p.display());
    }
    if let Some(p) = save {
        bundle.model = Some(model);
        bundle.result = result;
        bundle.srf_result = Some(srf);
        save_project_bundle(p, &bundle)?;
        println!("  Saved project -> {}", p.display());
    }
    Ok(())
}

fn main() {
    let cli = Cli::parse();
    let res = match cli.command {
        Commands::Run { input, save, html, files, choice } => (|| -> tensolyth_core::Result<()> {
            let (model, mut bundle) = load_any_bundle(&input)?;
            // A wrong number should not wait for the solver.
            let only = choice.index(model.stages.len())?;
            let result = run_model_with_callbacks(&model, None, |p| {
                eprintln!(
                    "  [stage {} '{}'] lam={:.3} iter={} rel={:.2e}",
                    p.stage_index, p.stage_name, p.lam, p.iter, p.rel_force
                );
            })?;
            println!("TensoLyth solved {} stage(s) successfully.", result.stages.len());
            if let Some(last) = result.last() {
                let max_u = last
                    .u
                    .iter()
                    .filter(|p| p[0].is_finite() && p[1].is_finite())
                    .map(|p| p[0].hypot(p[1]))
                    .fold(0.0_f64, f64::max);
                println!("  Final stage '{}': max |u| = {:.6e} m", last.name, max_u);
            }
            files.write(&model, &result, only)?;
            if let Some(p) = html {
                export_html_report(&p, &model, &result, None)?;
                println!("  Exported HTML Report -> {}", p.display());
            }
            if let Some(p) = save {
                bundle.model = Some(model);
                bundle.result = Some(result);
                save_project_bundle(&p, &bundle)?;
                println!("  Saved project -> {}", p.display());
            }
            Ok(())
        })(),
        Commands::Srf { input, f_first, growth, tol, f_min, f_max, exclude, save, html, files } => {
            (|| -> tensolyth_core::Result<()> {
                let (model, bundle) = load_any_bundle(&input)?;
                if let Some(name) = exclude.iter().find(|n| !model.materials.contains_key(*n)) {
                    return Err(tensolyth_core::TensoLythError::Model(format!(
                        "--exclude: there is no material '{name}'"
                    )));
                }
                let opts = SrfOptions {
                    f_first,
                    growth,
                    tol,
                    f_min,
                    f_max,
                    excluded_materials: exclude.into_iter().collect(),
                    ..SrfOptions::default()
                };
                let srf = strength_reduction(&model, &opts, None)?;
                println!(
                    "TensoLyth SRF = {:.4} (bracket [{:.4}, {:.4}], {} trials)",
                    srf.factor,
                    srf.bracket.0,
                    srf.bracket.1,
                    srf.trials.len()
                );
                if let Some(critical) = &srf.critical {
                    files.write(&model, critical, Some(0))?;
                }
                write_srf(model, bundle, srf, html.as_deref(), save.as_deref())
            })()
        }
        Commands::Check { input } => (|| -> tensolyth_core::Result<()> {
            let model = load_any(&input)?;
            model.validate()?;
            let q = mesh_quality(&model.mesh);
            println!("Model valid. Mesh quality: {q:#?}");
            Ok(())
        })(),
        Commands::Example { list, id, files, choice } => (|| -> tensolyth_core::Result<()> {
            if list || id.is_none() {
                for ex in tensolyth_examples::EXAMPLES {
                    println!("  {:24} — {} ({})", ex.id, ex.title, ex.description);
                }
                return Ok(());
            }
            let target = id.unwrap();
            let ex =
                tensolyth_examples::EXAMPLES.iter().find(|e| e.id == target).ok_or_else(|| {
                    tensolyth_core::TensoLythError::Model(format!("unknown example '{target}'"))
                })?;
            let model = (ex.build)()?;
            let only = choice.index(model.stages.len())?;
            let res = run_model_with_callbacks(&model, None, |_| {})?;
            println!("Solved example '{}' ({} stages).", ex.title, res.stages.len());
            files.write(&model, &res, only)
        })(),
        Commands::Benchmark => benchmark::run(),
    };

    if let Err(e) = res {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;

    #[test]
    fn stages_are_chosen_by_number() {
        let choice = |stage, all_stages| StageChoice { stage, all_stages };
        assert_eq!(choice(None, false).index(3).unwrap(), Some(2));
        assert_eq!(choice(Some(1), false).index(3).unwrap(), Some(0));
        assert_eq!(choice(None, true).index(3).unwrap(), None);
        assert!(choice(Some(0), false).index(3).is_err());
        assert!(choice(Some(4), false).index(3).is_err());
        assert!(
            Cli::try_parse_from(["x", "run", "a.json", "--stage", "1", "--all-stages"]).is_err()
        );
        assert_eq!(numbered(Path::new("out/run.csv"), 1), Path::new("out/run_002.csv"));
    }

    #[test]
    fn fields_have_names() {
        assert_eq!(field("gamma-max"), Ok(ScalarField::GammaMax));
        assert!(field("gamma").unwrap_err().contains("gamma-max"));
    }

    #[test]
    fn command_lines_are_understood() {
        Cli::command().debug_assert();
        let parsed =
            Cli::try_parse_from(["x", "srf", "a.tlproj", "--exclude", "rock", "--exclude", "fill"]);
        let Ok(Cli { command: Commands::Srf { exclude, tol, .. } }) = parsed else { panic!() };
        assert_eq!(exclude, ["rock", "fill"]);
        assert_eq!(tol, SrfOptions::default().tol);
        assert!(Cli::try_parse_from(["x", "run"]).is_err());
        assert!(Cli::try_parse_from(["x", "example", "a", "--field", "nothing"]).is_err());
    }

    #[test]
    fn a_slope_that_does_not_stand_still_gets_its_files() {
        let mut model = tensolyth_examples::plaxis_bishop_slope().unwrap();
        for soil in model.materials.values_mut() {
            *soil = soil.with_strength_factor(2.0);
        }
        let opts = SrfOptions { tol: 0.1, ..SrfOptions::default() };
        let srf = strength_reduction(&model, &opts, None).unwrap();
        assert!(srf.factor < 1.0);
        let file = |ending: &str| {
            std::env::temp_dir().join(format!("cli_srf_{}.{ending}", std::process::id()))
        };
        let (html, save) = (file("html"), file("tlproj"));
        let factor = srf.factor;
        write_srf(model, ProjectBundle::default(), srf, Some(&html), Some(&save)).unwrap();
        let text = std::fs::read_to_string(&html).unwrap();
        let back = tensolyth_io::load_project_bundle(&save).unwrap();
        [html, save].iter().for_each(|p| std::fs::remove_file(p).unwrap());
        assert!(text.contains("Strength reduction") && text.contains("Shear band"));
        assert!(back.result.is_none() && back.srf_result.unwrap().factor == factor);
    }

    #[test]
    fn models_are_read_by_their_extension() {
        let model = tensolyth_examples::layered_k0().unwrap();
        for extension in ["json", "tlproj"] {
            let name = format!("cli_{}.{extension}", std::process::id());
            let path = std::env::temp_dir().join(name);
            match extension {
                "json" => tensolyth_io::save_model_json(&path, &model).unwrap(),
                _ => tensolyth_io::save_project(&path, &model, None).unwrap(),
            }
            let back = load_any(&path).unwrap();
            std::fs::remove_file(&path).unwrap();
            assert_eq!(back.stages, model.stages);
            assert_eq!(back.mesh, model.mesh);
        }
        assert!(load_any(Path::new("missing.json")).is_err());
    }
}
