//! TensoLyth CLI — run geotechnical FEA models, SRF stability, validation benchmarks, and exports.

use clap::{Parser, Subcommand};
use std::path::PathBuf;
use tensolyth_fem::{run_model_with_callbacks, strength_reduction, SrfOptions};
use tensolyth_io::{
    export_beams_csv, export_html_report, export_nodes_csv, export_vtu, load_model_json,
    load_project, save_project,
};
use tensolyth_mesh::mesh_quality;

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

#[derive(Subcommand)]
enum Commands {
    /// Solve a model (.json or .tlproj) and optionally export results.
    Run {
        input: PathBuf,
        #[arg(long)]
        save: Option<PathBuf>,
        #[arg(long)]
        vtu: Option<PathBuf>,
        #[arg(long)]
        csv: Option<PathBuf>,
        #[arg(long)]
        beams_csv: Option<PathBuf>,
        #[arg(long)]
        html: Option<PathBuf>,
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
    },
    /// Validate a model and print mesh quality diagnostics.
    Check { input: PathBuf },
    /// List or run built-in validation examples.
    Example {
        #[arg(long)]
        list: bool,
        id: Option<String>,
        #[arg(long)]
        vtu: Option<PathBuf>,
    },
    /// Run all built-in geotechnical validation benchmarks and print a summary table.
    Benchmark,
}

fn load_any(path: &PathBuf) -> tensolyth_core::Result<tensolyth_model::Model> {
    if path.extension().and_then(|e| e.to_str()) == Some("tlproj") {
        let (m, _) = load_project(path)?;
        Ok(m)
    } else {
        load_model_json(path)
    }
}

fn main() {
    let cli = Cli::parse();
    let res = match cli.command {
        Commands::Run {
            input,
            save,
            vtu,
            csv,
            beams_csv,
            html,
        } => (|| -> tensolyth_core::Result<()> {
            let model = load_any(&input)?;
            let result = run_model_with_callbacks(&model, None, |p| {
                eprintln!(
                    "  [stage {} '{}'] lam={:.3} iter={} rel={:.2e}",
                    p.stage_index, p.stage_name, p.lam, p.iter, p.rel_force
                );
            })?;
            println!(
                "TensoLyth solved {} stage(s) successfully.",
                result.stages.len()
            );
            if let Some(last) = result.last() {
                let max_u = last
                    .u
                    .iter()
                    .filter(|p| p[0].is_finite() && p[1].is_finite())
                    .map(|p| p[0].hypot(p[1]))
                    .fold(0.0_f64, f64::max);
                println!("  Final stage '{}': max |u| = {:.6e} m", last.name, max_u);
                if let Some(p) = vtu {
                    export_vtu(&p, &model.mesh, last)?;
                    println!("  Exported VTU -> {}", p.display());
                }
                if let Some(p) = csv {
                    export_nodes_csv(&p, &model.mesh, last)?;
                    println!("  Exported Nodes CSV -> {}", p.display());
                }
                if let Some(p) = beams_csv {
                    export_beams_csv(&p, last)?;
                    println!("  Exported Beams CSV -> {}", p.display());
                }
            }
            if let Some(p) = html {
                export_html_report(&p, &model, &result)?;
                println!("  Exported HTML Report -> {}", p.display());
            }
            if let Some(p) = save {
                save_project(&p, &model, Some(&result))?;
                println!("  Saved project -> {}", p.display());
            }
            Ok(())
        })(),
        Commands::Srf {
            input,
            f_first,
            growth,
            tol,
            f_min,
            f_max,
            exclude,
        } => (|| -> tensolyth_core::Result<()> {
            let model = load_any(&input)?;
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
            Ok(())
        })(),
        Commands::Check { input } => (|| -> tensolyth_core::Result<()> {
            let model = load_any(&input)?;
            model.validate()?;
            let q = mesh_quality(&model.mesh);
            println!("Model valid. Mesh quality: {q:#?}");
            Ok(())
        })(),
        Commands::Example { list, id, vtu } => (|| -> tensolyth_core::Result<()> {
            if list || id.is_none() {
                for ex in tensolyth_examples::EXAMPLES {
                    println!("  {:24} — {} ({})", ex.id, ex.title, ex.description);
                }
                return Ok(());
            }
            let target = id.unwrap();
            let ex = tensolyth_examples::EXAMPLES
                .iter()
                .find(|e| e.id == target)
                .ok_or_else(|| {
                    tensolyth_core::TensoLythError::Model(format!("unknown example '{target}'"))
                })?;
            let model = (ex.build)()?;
            let res = run_model_with_callbacks(&model, None, |_| {})?;
            println!("Solved example '{}' ({} stages).", ex.title, res.stages.len());
            if let (Some(p), Some(last)) = (vtu, res.last()) {
                export_vtu(&p, &model.mesh, last)?;
                println!("Exported VTU -> {}", p.display());
            }
            Ok(())
        })(),
        Commands::Benchmark => (|| -> tensolyth_core::Result<()> {
            println!("{:<26} {:>7} {:>9} {:>12} {}", "Benchmark", "Stages", "Time(ms)", "Max|u|(m)", "Status");
            println!("{}", "-".repeat(68));
            let mut failed = 0usize;
            for ex in tensolyth_examples::EXAMPLES {
                let t0 = std::time::Instant::now();
                match (ex.build)().and_then(|m| run_model_with_callbacks(&m, None, |_| {})) {
                    Ok(res) => {
                        let ms = t0.elapsed().as_millis();
                        let max_u = res
                            .last()
                            .map(|st| {
                                st.u.iter()
                                    .filter(|p| p[0].is_finite() && p[1].is_finite())
                                    .map(|p| p[0].hypot(p[1]))
                                    .fold(0.0_f64, f64::max)
                            })
                            .unwrap_or(0.0);
                        println!(
                            "{:<26} {:>7} {:>9} {:>12.4e} PASS",
                            ex.id,
                            res.stages.len(),
                            ms,
                            max_u
                        );
                    }
                    Err(e) => {
                        failed += 1;
                        println!("{:<26} {:>7} {:>9} {:>12} FAIL ({e})", ex.id, "-", "-", "-");
                    }
                }
            }
            if failed > 0 {
                return Err(tensolyth_core::TensoLythError::Convergence(format!(
                    "{failed} benchmark(s) failed"
                )));
            }
            Ok(())
        })(),
    };

    if let Err(e) = res {
        eprintln!("Error: {e}");
        std::process::exit(1);
    }
}
