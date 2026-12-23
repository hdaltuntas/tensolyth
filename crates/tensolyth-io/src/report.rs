//! HTML analysis summary report generator for TensoLyth.

use std::fs;
use std::path::Path;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_fem::SolveResult;
use tensolyth_model::Model;

fn escape_html(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&#39;")
}

pub fn export_html_report(path: &Path, model: &Model, result: &SolveResult) -> Result<()> {
    let mut rows = String::new();
    for (idx, st) in result.stages.iter().enumerate() {
        let max_u = st
            .u
            .iter()
            .filter(|p| p[0].is_finite() && p[1].is_finite())
            .map(|p| p[0].hypot(p[1]))
            .fold(0.0_f64, f64::max);
        let max_ep = st
            .eps_p
            .iter()
            .flat_map(|b| b.iter().copied())
            .fold(0.0_f64, f64::max);
        rows.push_str(&format!(
            "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{:.4e}</td><td>{:.4e}</td></tr>\n",
            idx + 1,
            escape_html(&st.name),
            st.steps,
            st.iterations,
            max_u,
            max_ep
        ));
    }

    let html = format!(
        r#"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>TensoLyth Analysis Report</title>
<style>
body {{ font-family: system-ui, sans-serif; margin: 2rem; color: #1e293b; }}
h1 {{ color: #0f172a; }}
table {{ border-collapse: collapse; width: 100%; margin-top: 1rem; }}
th, td {{ border: 1px solid #cbd5e1; padding: 0.5rem 0.75rem; text-align: left; }}
th {{ background: #f1f5f9; }}
</style>
</head>
<body>
<h1>TensoLyth — Geotechnical FEA Report</h1>
<p><strong>Analysis:</strong> {:?} &nbsp;|&nbsp; <strong>Nodes:</strong> {} &nbsp;|&nbsp; <strong>Blocks:</strong> {}</p>
<h2>Stage Summary</h2>
<table>
<thead><tr><th>#</th><th>Stage</th><th>Steps</th><th>Iterations</th><th>Max |u| [m]</th><th>Max eps_p [-]</th></tr></thead>
<tbody>
{}
</tbody>
</table>
</body>
</html>
"#,
        model.analysis,
        model.mesh.nn(),
        model.mesh.blocks.len(),
        rows
    );

    fs::write(path, html).map_err(|e| TensoLythError::Io(format!("HTML write failed: {e}")))
}
