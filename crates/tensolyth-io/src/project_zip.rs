//! Project JSON and `.tlproj` ZIP archive I/O (including parametric CAD `Drawing`, `Model`,
//! `SolveResult`, `SrfResult`, schema manifest, and result-dimension consistency checks).

use crate::result_blocks::{decode, encode, without_arrays};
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

/// Version 2 keeps the large arrays of results in binary members.
pub const TLPROJ_SCHEMA_VERSION: u32 = 2;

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
    let text =
        fs::read_to_string(path).map_err(|e| TensoLythError::Io(format!("read failed: {e}")))?;
    let model: Model = serde_json::from_str(&text)
        .map_err(|e| TensoLythError::Io(format!("JSON parse failed: {e}")))?;
    model.validate()?;
    Ok(model)
}

/// Save a full `ProjectBundle` (`manifest.json`, optional `drawing.json`, `model.json`,
/// `results.json`, and `srf.json`, the last two with a `.bin` for their arrays) atomically to a `.tlproj` archive.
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
            schema_version: TLPROJ_SCHEMA_VERSION,
            mesh_outdated: bundle.mesh_outdated,
            drawing_unrelated: bundle.drawing_unrelated,
        };
        let mut add = |name: &str, bytes: serde_json::Result<Vec<u8>>| -> Result<()> {
            let failed = |e: String| TensoLythError::Io(format!("write {name}: {e}"));
            let bytes = bytes.map_err(|e| failed(e.to_string()))?;
            zip.start_file(name, opts).map_err(|e| failed(e.to_string()))?;
            zip.write_all(&bytes).map_err(|e| failed(e.to_string()))
        };
        add("manifest.json", serde_json::to_vec_pretty(&manifest))?;
        if let Some(drawing) = &bundle.drawing {
            add("drawing.json", serde_json::to_vec_pretty(drawing))?;
        }
        if let Some(model) = &bundle.model {
            add("model.json", serde_json::to_vec_pretty(model))?;
        }
        if let Some(result) = &bundle.result {
            add("results.json", serde_json::to_vec(&without_arrays(result)))?;
            add("results.bin", Ok(encode(result)))?;
        }
        if let Some(srf) = &bundle.srf_result {
            let small = SrfResult {
                factor: srf.factor,
                bracket: srf.bracket,
                trials: srf.trials.clone(),
                critical: srf.critical.as_ref().map(without_arrays),
                options: srf.options.clone(),
            };
            add("srf.json", serde_json::to_vec(&small))?;
            if let Some(critical) = &srf.critical {
                add("srf.bin", Ok(encode(critical)))?;
            }
        }

        zip.finish().map_err(|e| TensoLythError::Io(format!("zip finish: {e}")))?;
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

fn parse<T: serde::de::DeserializeOwned>(name: &str, bytes: &[u8]) -> Result<T> {
    serde_json::from_slice(bytes).map_err(|e| TensoLythError::Io(format!("parse {name}: {e}")))
}

/// Load and validate a full `ProjectBundle` from a `.tlproj` archive.
pub fn load_project_bundle(path: &Path) -> Result<ProjectBundle> {
    let file =
        File::open(path).map_err(|e| TensoLythError::Io(format!("cannot open archive: {e}")))?;
    let mut archive = ZipArchive::new(file)
        .map_err(|e| TensoLythError::Io(format!("invalid zip archive: {e}")))?;

    let mut seen = HashSet::new();
    for i in 0..archive.len() {
        let f =
            archive.by_index(i).map_err(|e| TensoLythError::Io(format!("zip entry error: {e}")))?;
        if !seen.insert(f.name().to_string()) {
            return Err(TensoLythError::Io(format!(
                "duplicate zip member '{}' in project archive",
                f.name()
            )));
        }
    }

    let mut read = |name: &str| -> Result<Option<Vec<u8>>> {
        if !seen.contains(name) {
            return Ok(None);
        }
        let failed = |e: String| TensoLythError::Io(format!("read {name}: {e}"));
        let mut member = archive.by_name(name).map_err(|e| failed(e.to_string()))?;
        let mut bytes = Vec::new();
        member.read_to_end(&mut bytes).map_err(|e| failed(e.to_string()))?;
        Ok(Some(bytes))
    };

    let manifest: ProjectManifest = match read("manifest.json")? {
        Some(bytes) => parse("manifest.json", &bytes)?,
        None => ProjectManifest { schema_version: 1, ..Default::default() },
    };
    if manifest.schema_version > TLPROJ_SCHEMA_VERSION {
        return Err(TensoLythError::Io(format!(
            "the project was saved by a newer version of TensoLyth (file version {}, this version \
             reads up to {TLPROJ_SCHEMA_VERSION})",
            manifest.schema_version
        )));
    }

    let drawing: Option<Drawing> =
        read("drawing.json")?.map(|b| parse("drawing.json", &b)).transpose()?;
    let model: Option<Model> = read("model.json")?.map(|b| parse("model.json", &b)).transpose()?;
    if let Some(m) = &model {
        m.validate()?;
    }

    // Older files have everything in the JSON members.
    let mut result: Option<SolveResult> =
        read("results.json")?.map(|b| parse("results.json", &b)).transpose()?;
    if let (Some(r), Some(bytes)) = (&mut result, read("results.bin")?) {
        decode(&bytes, r)?;
    }
    if let (Some(m), Some(r)) = (&model, &result) {
        validate_solve_result(m, r)?;
    }
    let mut srf_result: Option<SrfResult> =
        read("srf.json")?.map(|b| parse("srf.json", &b)).transpose()?;
    let critical = srf_result.as_mut().and_then(|s| s.critical.as_mut());
    if let (Some(r), Some(bytes)) = (critical, read("srf.bin")?) {
        decode(&bytes, r)?;
    }
    let critical = srf_result.as_ref().and_then(|s| s.critical.as_ref());
    if let (Some(m), Some(r)) = (&model, critical) {
        validate_solve_result(m, r)?;
    }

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

/// Save a TensoLyth project archive (`.tlproj`) containing a model and optional results.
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

#[cfg(test)]
mod tests {
    use super::*;

    fn write(name: &str, members: &[(&str, &str)]) -> std::path::PathBuf {
        let path =
            std::env::temp_dir().join(format!("tlproj_{}_{name}.tlproj", std::process::id()));
        let mut zip = ZipWriter::new(File::create(&path).unwrap());
        for (name, text) in members {
            zip.start_file(*name, SimpleFileOptions::default()).unwrap();
            zip.write_all(text.as_bytes()).unwrap();
        }
        zip.finish().unwrap();
        path
    }

    fn load(name: &str, members: &[(&str, &str)]) -> Result<ProjectBundle> {
        let path = write(name, members);
        let bundle = load_project_bundle(&path);
        fs::remove_file(path).unwrap();
        bundle
    }

    const DRAWING: &str = r#"{"regions": [], "lines": [], "bolts": [], "refinement_zones": [],
        "material_assignments": {}, "disturbance_regions": [], "mesh_size": 1.5}"#;

    #[test]
    fn files_of_every_version_open() {
        // The first files had no manifest, and drawings lacked everything added since.
        let old = load("old", &[("drawing.json", DRAWING)]).unwrap();
        let drawing = old.drawing.unwrap();
        assert_eq!(drawing.mesh_size, 1.5);
        assert_eq!((drawing.radial_layers, drawing.straight_arcs), (0, false));
        assert!(!old.mesh_outdated);

        let manifest = |version: u32| {
            format!(r#"{{"app": "TensoLyth", "schema_version": {version}, "mesh_outdated": true}}"#)
        };
        let known = manifest(TLPROJ_SCHEMA_VERSION);
        let members = [("manifest.json", &known[..]), ("drawing.json", DRAWING)];
        assert!(load("known", &members).unwrap().mesh_outdated);
        let newer = manifest(TLPROJ_SCHEMA_VERSION + 1);
        let members = [("manifest.json", &newer[..]), ("drawing.json", DRAWING)];
        let error = load("newer", &members).unwrap_err().to_string();
        assert!(error.contains("newer version"), "{error}");
    }

    #[test]
    fn damaged_and_empty_projects_are_refused() {
        let error = load("damaged", &[("drawing.json", "{")]).unwrap_err().to_string();
        assert!(error.contains("drawing.json"), "{error}");
        let path = std::env::temp_dir().join("tlproj_never_written.tlproj");
        assert!(save_project_bundle(&path, &ProjectBundle::default()).is_err());
        assert!(!path.exists());
        assert!(load_project_bundle(&path).is_err());
    }
}
