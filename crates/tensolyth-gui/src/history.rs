//! Undo and redo for the drawing and the model together.
//!
//! Changes are found by comparing with the last recorded state, so every editor is covered. A
//! snapshot brings back the mesh too: point loads refer to its nodes and assignments to its regions.

use std::collections::BTreeMap;
use std::rc::Rc;
use tensolyth_cad::Drawing;
use tensolyth_core::Analysis;
use tensolyth_model::{
    BoltSpec, Displacement, Fixity, InitialStress, InterfaceSpec, LinerSpec, LinerStrength,
    MaterialSpec, Mesh, Model, SolverSettings, Stage,
};

const MAX_STEPS: usize = 100;

/// A model without its mesh, which snapshots share.
#[derive(Clone, PartialEq)]
struct Setup {
    analysis: Analysis,
    materials: BTreeMap<String, MaterialSpec>,
    region_material: BTreeMap<i32, String>,
    fixities: Vec<Fixity>,
    displacements: Vec<Displacement>,
    stages: Vec<Stage>,
    initial: InitialStress,
    settings: SolverSettings,
    liners: BTreeMap<String, LinerSpec>,
    bolts: BTreeMap<String, BoltSpec>,
    interfaces: BTreeMap<String, InterfaceSpec>,
}

impl Setup {
    fn of(m: &Model) -> Self {
        Self {
            analysis: m.analysis,
            materials: m.materials.clone(),
            region_material: m.region_material.clone(),
            fixities: m.fixities.clone(),
            displacements: m.displacements.clone(),
            stages: m.stages.clone(),
            initial: m.initial.clone(),
            settings: m.settings.clone(),
            liners: m.liners.clone(),
            bolts: m.bolts.clone(),
            interfaces: m.interfaces.clone(),
        }
    }

    fn matches(&self, m: &Model) -> bool {
        self.analysis == m.analysis
            && self.materials == m.materials
            && self.region_material == m.region_material
            && self.fixities == m.fixities
            && self.displacements == m.displacements
            && self.stages == m.stages
            && self.initial == m.initial
            && self.settings == m.settings
            && self.liners == m.liners
            && self.bolts == m.bolts
            && self.interfaces == m.interfaces
    }

    fn with_mesh(self, mesh: Mesh) -> Model {
        Model {
            analysis: self.analysis,
            mesh,
            materials: self.materials,
            region_material: self.region_material,
            fixities: self.fixities,
            displacements: self.displacements,
            stages: self.stages,
            initial: self.initial,
            settings: self.settings,
            liners: self.liners,
            bolts: self.bolts,
            interfaces: self.interfaces,
        }
    }
}

/// Whether results of one model also belong to the other: they only differ in the names of stages
/// and in strengths that the solver does not use.
pub fn share_results(a: &Model, b: &Model) -> bool {
    let plain = |m: &Model| {
        let mut setup = Setup::of(m);
        setup.stages.iter_mut().for_each(|s| s.name.clear());
        for liner in setup.liners.values_mut() {
            if liner.yields_at != Some(LinerStrength::Section) {
                liner.section = None;
            }
        }
        setup
    };
    plain(a) == plain(b) && a.mesh == b.mesh
}

/// Everything undo brings back.
#[derive(Clone, Default)]
pub struct Document {
    pub drawing: Drawing,
    pub model: Option<Model>,
    pub mesh_outdated: bool,
    pub mesh_from_drawing: bool,
}

#[derive(Clone)]
struct Snapshot {
    /// Different for every state, so that undoing back to a saved one can be noticed.
    revision: u64,
    drawing: Drawing,
    model: Option<(Setup, Rc<Mesh>)>,
    mesh_outdated: bool,
    mesh_from_drawing: bool,
}

impl Snapshot {
    fn document(&self) -> Document {
        Document {
            drawing: self.drawing.clone(),
            model: self
                .model
                .as_ref()
                .map(|(setup, mesh)| setup.clone().with_mesh((**mesh).clone())),
            mesh_outdated: self.mesh_outdated,
            mesh_from_drawing: self.mesh_from_drawing,
        }
    }
}

pub struct History {
    undo: Vec<Snapshot>,
    redo: Vec<Snapshot>,
    current: Snapshot,
    /// Highest revision given out.
    latest: u64,
}

impl History {
    /// Start with nothing to undo, as after opening a project.
    pub fn new(
        drawing: &Drawing,
        model: Option<&Model>,
        outdated: bool,
        from_drawing: bool,
    ) -> Self {
        Self {
            undo: Vec::new(),
            redo: Vec::new(),
            latest: 0,
            current: Snapshot {
                revision: 0,
                drawing: drawing.clone(),
                model: model.map(|m| (Setup::of(m), Rc::new(m.mesh.clone()))),
                mesh_outdated: outdated,
                mesh_from_drawing: from_drawing,
            },
        }
    }

    /// Record an undo step if the drawing or the model setup changed. Call when an edit is complete,
    /// so that dragging or typing makes one step.
    pub fn track(
        &mut self,
        drawing: &Drawing,
        model: Option<&Model>,
        outdated: bool,
        from_drawing: bool,
    ) {
        let same_model = match (&self.current.model, model) {
            (Some((setup, _)), Some(m)) => setup.matches(m),
            (None, None) => true,
            _ => false,
        };
        if same_model && self.current.drawing == *drawing {
            return;
        }
        self.latest += 1;
        let next = Snapshot {
            revision: self.latest,
            drawing: drawing.clone(),
            model: model.map(|m| {
                // Layers of liners come and go without a new mesh.
                let tags = |mesh: &Mesh| -> Vec<Option<String>> {
                    mesh.blocks.iter().map(|b| b.tag.clone()).collect()
                };
                let old = self.current.model.as_ref().map(|(_, mesh)| mesh);
                let same = old.filter(|old| tags(old.as_ref()) == tags(&m.mesh)).cloned();
                let mesh = same.unwrap_or_else(|| Rc::new(m.mesh.clone()));
                (Setup::of(m), mesh)
            }),
            mesh_outdated: outdated,
            mesh_from_drawing: from_drawing,
        };
        self.undo.push(std::mem::replace(&mut self.current, next));
        if self.undo.len() > MAX_STEPS {
            self.undo.remove(0);
        }
        self.redo.clear();
    }

    /// Take over a newly generated mesh and what it changed in the setup. Meshing is not a step of
    /// its own; the edits before it must have been tracked.
    pub fn meshed(&mut self, drawing: &Drawing, model: &Model) {
        self.current = Self::new(drawing, Some(model), false, true).current;
        self.latest += 1;
        self.current.revision = self.latest;
    }

    /// Number of the current state. Undo and redo bring the number back with the state.
    pub fn revision(&self) -> u64 {
        self.current.revision
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    pub fn undo(&mut self) -> Option<Document> {
        let previous = self.undo.pop()?;
        self.redo.push(std::mem::replace(&mut self.current, previous));
        Some(self.current.document())
    }

    pub fn redo(&mut self) -> Option<Document> {
        let next = self.redo.pop()?;
        self.undo.push(std::mem::replace(&mut self.current, next));
        Some(self.current.document())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tensolyth_cad::{transfer_model, CadLineKind};
    use tensolyth_core::ElemType;

    fn track(h: &mut History, d: &Document) {
        h.track(&d.drawing, d.model.as_ref(), d.mesh_outdated, d.mesh_from_drawing);
    }

    fn start() -> (History, Document) {
        let mut drawing = Drawing::new(2.0);
        drawing.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        let doc = Document {
            drawing,
            model: tensolyth_examples::surcharge_elastic().ok(),
            mesh_outdated: false,
            mesh_from_drawing: true,
        };
        let h = History::new(&doc.drawing, doc.model.as_ref(), false, true);
        (h, doc)
    }

    #[test]
    fn drawing_and_model_edits_share_one_order() {
        let (mut h, mut doc) = start();
        track(&mut h, &doc);
        assert!(!h.can_undo(), "nothing changed yet");

        doc.drawing.add_line("a", vec![[0.0, 5.0], [20.0, 5.0]], CadLineKind::Split);
        track(&mut h, &doc);
        doc.model.as_mut().unwrap().stages[0].name = "renamed".into();
        track(&mut h, &doc);

        let back = h.undo().unwrap();
        assert_eq!(back.drawing.lines.len(), 1);
        assert_ne!(back.model.unwrap().stages[0].name, "renamed");
        let back = h.undo().unwrap();
        assert!(back.drawing.lines.is_empty());
        assert!(!h.can_undo());
        h.redo().unwrap();
        let forth = h.redo().unwrap();
        assert_eq!(forth.drawing, doc.drawing);
        assert_eq!(forth.model, doc.model);
    }

    #[test]
    fn undo_across_meshing_restores_the_matching_mesh() {
        let (mut h, mut doc) = start();
        let original = doc.model.clone();
        doc.drawing.add_line("a", vec![[0.0, 5.0], [20.0, 5.0]], CadLineKind::Split);
        track(&mut h, &doc);
        let old = doc.model.take().unwrap();
        let mesh = doc.drawing.remesh(ElemType::T3, Some(&old.mesh)).unwrap();
        let meshed = transfer_model(&old, mesh);
        h.meshed(&doc.drawing, &meshed);
        doc.model = Some(meshed);
        track(&mut h, &doc);

        assert_eq!(h.undo().unwrap().model, original);
        assert!(!h.can_undo(), "meshing alone is not a step");
        assert_eq!(h.redo().unwrap().model, doc.model);
    }

    #[test]
    fn undo_takes_the_elements_of_a_layer_away() {
        let (mut h, mut doc) = start();
        let model = tensolyth_examples::lined_tunnel().unwrap();
        h.meshed(&doc.drawing, &model);
        doc.model = Some(model.clone());
        let tag = model.liners.keys().next().unwrap();
        crate::conditions::add_layer(doc.model.as_mut().unwrap(), tag).unwrap();
        track(&mut h, &doc);
        assert_eq!(h.undo().unwrap().model, Some(model));
        assert_eq!(h.redo().unwrap().model, doc.model);
    }

    #[test]
    fn a_new_edit_discards_redo() {
        let (mut h, mut doc) = start();
        doc.drawing.mesh_size = 1.0;
        track(&mut h, &doc);
        let mut doc = h.undo().unwrap();
        doc.drawing.mesh_size = 3.0;
        track(&mut h, &doc);
        assert!(h.can_undo() && !h.can_redo());
    }
}
