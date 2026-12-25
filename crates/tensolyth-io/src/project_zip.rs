//! Project JSON and `.tlproj` ZIP archive I/O (including parametric CAD `Drawing`, `Model`,
//! `SolveResult`, `SrfResult`, schema manifest, and result-dimension consistency checks).

use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::Path;
use tensolyth_cad::Drawing;
use tensolyth_core::{Result, TensoLythError};
use tensolyth_fem::{SolveResult, SrfResult};
use tensolyth_model::Model;
use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, ZipArchive, ZipWriter};

pub const TLPROJ_SCHEMA_VERSION: u32 = 1;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProjectManifest {
    pub app: String,
    pub schema_version: u32,
    #[serde(default)]
    pub mesh_outdated: bool,
    #[serde(default)]
    pub drawing_unrelated: bool,
}

impl Default for ProjectManifest {
    fn default() -> Self {
        Self {
            app: "TensoLyth".into(),
            schema_version: TLPROJ_SCHEMA_VERSION,
            mesh_outdated: false,
            drawing_unrelated: false,
        }
    }
}

/// Complete project workspace bundle stored in `.tlproj` archives.
#[derive(Debug, Clone, Default)]
pub struct ProjectBundle {
    pub schema_version: u32,
    pub drawing: Option<Drawing>,
    pub model: Option<Model>,
    pub result: Option<SolveResult>,
    pub srf_result: Option<SrfResult>,
    /// The drawing was edited after the model was meshed.
    pub mesh_outdated: bool,
    /// The drawing is not the geometry of the model, as with an example.
    pub drawing_unrelated: bool,
}

/// Validate that a deserialized `SolveResult` is dimensionally consistent with `model.mesh`.
pub fn validate_solve_result(model: &Model, result: &SolveResult) -> Result<()> {
    let nn = model.mesh.nn();
    let nblocks = model.mesh.blocks.len();
    for (si, st) in result.stages.iter().enumerate() {
        if st.u.len() != nn || st.reactions.len() != nn || st.rz.len() != nn {
            return Err(TensoLythError::Io(format!(
                "results.json stage {} nodal array length ({}) does not match mesh.nn() ({nn})",
                si + 1,
                st.u.len()
            )));
        }
        if st.stress.len() != nblocks
            || st.plastic.len() != nblocks
            || st.eps_p.len() != nblocks
            || st.pore.len() != nblocks
            || st.excess_pore.len() != nblocks
            || !(st.strain.is_empty() || st.strain.len() == nblocks)
            || !(st.strength_factor.is_empty() || st.strength_factor.len() == nblocks)
        {
            return Err(TensoLythError::Io(format!(
                "results.json stage {} block count ({}) does not match mesh.blocks ({nblocks})",
                si + 1,
                st.stress.len()
            )));
        }
        if let Some(ref h) = st.head {
            if h.len() != nn {
                return Err(TensoLythError::Io(format!(
                    "results.json stage {} head length ({}) != mesh.nn() ({nn})",
                    si + 1,
                    h.len()
                )));
            }
        }
    }
    Ok(())
}

/// Save a `Model` to pretty JSON.
pub fn save_model_json(path: &Path, model: &Model) -> Result<()> {
    let json = serde_json::to_string_pretty(model)
        .map_err(|e| TensoLythError::Io(format!("JSON serialize failed: {e}")))?;
    fs::write(path, json).map_err(|e| TensoLythError::Io(format!("write failed: {e}")))
}

/// Load and validate a `Model` from JSON.
pub fn load_model_json(path: &Path) -> Result<Model> {
    let text = fs::read_to_string(path)
        .map_err(|e| TensoLythError::Io(format!("read failed: {e}")))?;
    let model: Model = serde_json::from_str(&text)
        .map_err(|e| TensoLythError::Io(format!("JSON parse failed: {e}")))?;
    model.validate()?;
    Ok(model)
}

/// Save a full `ProjectBundle` (`manifest.json`, optional `drawing.json`, `model.json`,
/// `results.json`, and `srf.json`) atomically to a `.tlproj` archive.
pub fn save_project_bundle(path: &Path, bundle: &ProjectBundle) -> Result<()> {
    if bundle.drawing.is_none() && bundle.model.is_none() {
        return Err(TensoLythError::Io(
            "cannot save empty project bundle (neither CAD drawing nor FEM model present)".into(),
        ));
    }
    if let Some(ref m) = bundle.model {
        m.validate()?;
        if let Some(ref r) = bundle.result {
            validate_solve_result(m, r)?;
        }
    }

    let tmp_path = path.with_extension(format!("tlproj.tmp.{}", std::process::id()));

    let write_res = (|| -> Result<()> {
        let file = File::create(&tmp_path)
            .map_err(|e| TensoLythError::Io(format!("cannot create temp archive: {e}")))?;
        let mut zip = ZipWriter::new(file);
        let opts = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);

        let manifest = ProjectManifest {
            app: "TensoLyth".into(),
            schema_version: if bundle.schema_version == 0 {
                TLPROJ_SCHEMA_VERSION
            } else {
                bundle.schema_version
            },
            mesh_outdated: bundle.mesh_outdated,
            drawing_unrelated: bundle.drawing_unrelated,
        };
        zip.start_file("manifest.json", opts)
            .map_err(|e| TensoLythError::Io(format!("zip start manifest.json: {e}")))?;
        let man_bytes = serde_json::to_vec_pretty(&manifest)
            .map_err(|e| TensoLythError::Io(format!("serialize manifest: {e}")))?;
        zip.write_all(&man_bytes)
            .map_err(|e| TensoLythError::Io(format!("write manifest.json: {e}")))?;

        if let Some(ref drawing) = bundle.drawing {
            zip.start_file("drawing.json", opts)
                .map_err(|e| TensoLythError::Io(format!("zip start drawing.json: {e}")))?;
            let d_bytes = serde_json::to_vec_pretty(drawing)
                .map_err(|e| TensoLythError::Io(format!("serialize drawing: {e}")))?;
            zip.write_all(&d_bytes)
                .map_err(|e| TensoLythError::Io(format!("write drawing.json: {e}")))?;
        }

        if let Some(ref model) = bundle.model {
            zip.start_file("model.json", opts)
                .map_err(|e| TensoLythError::Io(format!("zip start model.json: {e}")))?;
            let m_bytes = serde_json::to_vec_pretty(model)
                .map_err(|e| TensoLythError::Io(format!("serialize model: {e}")))?;
            zip.write_all(&m_bytes)
                .map_err(|e| TensoLythError::Io(format!("write model.json: {e}")))?;
        }

        if let Some(ref res) = bundle.result {
            zip.start_file("results.json", opts)
                .map_err(|e| TensoLythError::Io(format!("zip start results.json: {e}")))?;
            let r_bytes = serde_json::to_vec(res)
                .map_err(|e| TensoLythError::Io(format!("serialize results: {e}")))?;
            zip.write_all(&r_bytes)
                .map_err(|e| TensoLythError::Io(format!("write results.json: {e}")))?;
        }

        if let Some(ref srf) = bundle.srf_result {
            zip.start_file("srf.json", opts)
                .map_err(|e| TensoLythError::Io(format!("zip start srf.json: {e}")))?;
            let s_bytes = serde_json::to_vec(srf)
                .map_err(|e| TensoLythError::Io(format!("serialize srf: {e}")))?;
            zip.write_all(&s_bytes)
                .map_err(|e| TensoLythError::Io(format!("write srf.json: {e}")))?;
        }

        zip.finish()
            .map_err(|e| TensoLythError::Io(format!("zip finish: {e}")))?;
        Ok(())
    })();

    if let Err(e) = write_res {
        let _ = fs::remove_file(&tmp_path);
        return Err(e);
    }

    if let Err(e) = fs::rename(&tmp_path, path) {
        let _ = fs::remove_file(&tmp_path);
        return Err(TensoLythError::Io(format!("atomic rename failed: {e}")));
    }
    Ok(())
}

/// Load and validate a full `ProjectBundle` from a `.tlproj` archive.
pub fn load_project_bundle(path: &Path) -> Result<ProjectBundle> {
    let file =
        File::open(path).map_err(|e| TensoLythError::Io(format!("cannot open archive: {e}")))?;
    let mut archive = ZipArchive::new(file)
        .map_err(|e| TensoLythError::Io(format!("invalid zip archive: {e}")))?;

    let mut seen = HashSet::new();
    for i in 0..archive.len() {
        let f = archive
            .by_index(i)
            .map_err(|e| TensoLythError::Io(format!("zip entry error: {e}")))?;
        if !seen.insert(f.name().to_string()) {
            return Err(TensoLythError::Io(format!(
                "duplicate zip member '{}' in project archive",
                f.name()
            )));
        }
    }

    let manifest = if seen.contains("manifest.json") {
        let mut f = archive
            .by_name("manifest.json")
            .map_err(|e| TensoLythError::Io(format!("open manifest.json: {e}")))?;
        let mut s = String::new();
        f.read_to_string(&mut s)
            .map_err(|e| TensoLythError::Io(format!("read manifest.json: {e}")))?;
        let m: ProjectManifest = serde_json::from_str(&s)
            .map_err(|e| TensoLythError::Io(format!("parse manifest.json: {e}")))?;
        m
    } else {
        ProjectManifest {
            schema_version: 1,
            ..Default::default()
        }
    };

    let drawing = if seen.contains("drawing.json") {
        let mut df = archive
            .by_name("drawing.json")
            .map_err(|e| TensoLythError::Io(format!("open drawing.json: {e}")))?;
        let mut s = String::new();
        df.read_to_string(&mut s)
            .map_err(|e| TensoLythError::Io(format!("read drawing.json: {e}")))?;
        let d: Drawing = serde_json::from_str(&s)
            .map_err(|e| TensoLythError::Io(format!("parse drawing.json: {e}")))?;
        Some(d)
    } else {
        None
    };

    let model = if seen.contains("model.json") {
        let mut mf = archive
            .by_name("model.json")
            .map_err(|e| TensoLythError::Io(format!("open model.json: {e}")))?;
        let mut s = String::new();
        mf.read_to_string(&mut s)
            .map_err(|e| TensoLythError::Io(format!("read model.json: {e}")))?;
        let m: Model = serde_json::from_str(&s)
            .map_err(|e| TensoLythError::Io(format!("parse model.json: {e}")))?;
        m.validate()?;
        Some(m)
    } else {
        None
    };

    let result = if seen.contains("results.json") {
        let mut rf = archive
            .by_name("results.json")
            .map_err(|e| TensoLythError::Io(format!("open results.json: {e}")))?;
        let mut s = String::new();
        rf.read_to_string(&mut s)
            .map_err(|e| TensoLythError::Io(format!("read results.json: {e}")))?;
        let res: SolveResult = serde_json::from_str(&s)
            .map_err(|e| TensoLythError::Io(format!("parse results.json: {e}")))?;
        if let Some(ref m) = model {
            validate_solve_result(m, &res)?;
        }
        Some(res)
    } else {
        None
    };

    let srf_result = if seen.contains("srf.json") {
        let mut sf = archive
            .by_name("srf.json")
            .map_err(|e| TensoLythError::Io(format!("open srf.json: {e}")))?;
        let mut s = String::new();
        sf.read_to_string(&mut s)
            .map_err(|e| TensoLythError::Io(format!("read srf.json: {e}")))?;
        let srf: SrfResult = serde_json::from_str(&s)
            .map_err(|e| TensoLythError::Io(format!("parse srf.json: {e}")))?;
        if let (Some(m), Some(critical)) = (&model, &srf.critical) {
            validate_solve_result(m, critical)?;
        }
        Some(srf)
    } else {
        None
    };

    Ok(ProjectBundle {
        schema_version: manifest.schema_version,
        drawing,
        model,
        result,
        srf_result,
        mesh_outdated: manifest.mesh_outdated,
        drawing_unrelated: manifest.drawing_unrelated,
    })
}

/// Save a TensoLyth project archive (`.tlproj`) containing `model.json` and optional `results.json`.
pub fn save_project(path: &Path, model: &Model, result: Option<&SolveResult>) -> Result<()> {
    save_project_bundle(
        path,
        &ProjectBundle {
            schema_version: TLPROJ_SCHEMA_VERSION,
            drawing: None,
            model: Some(model.clone()),
            result: result.cloned(),
            ..Default::default()
        },
    )
}

/// Load and validate a TensoLyth project archive (`.tlproj`) requiring `model.json`.
pub fn load_project(path: &Path) -> Result<(Model, Option<SolveResult>)> {
    let bundle = load_project_bundle(path)?;
    let model = bundle
        .model
        .ok_or_else(|| TensoLythError::Io("missing model.json in project archive".into()))?;
    Ok((model, bundle.result))
}
