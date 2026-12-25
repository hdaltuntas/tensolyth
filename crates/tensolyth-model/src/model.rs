//! Top-level finite element Model definition and full cross-reference validation (L1).

use crate::boundary::{Displacement, Fixity, StageLoad, WaterCondition};
use crate::materials::{BoltSpec, InterfaceLaw, InterfaceSpec, LinerSpec, MaterialSpec};
use crate::mesh::Mesh;
use crate::stages::{InitialStress, InitialStressMode, NonlinearMethod, SolverSettings, Stage};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use tensolyth_core::{Analysis, Drainage, ElemType, Result, TensoLythError};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Model {
    pub analysis: Analysis,
    pub mesh: Mesh,
    pub materials: BTreeMap<String, MaterialSpec>,
    pub region_material: BTreeMap<i32, String>,
    #[serde(default)]
    pub fixities: Vec<Fixity>,
    #[serde(default)]
    pub displacements: Vec<Displacement>,
    #[serde(default)]
    pub stages: Vec<Stage>,
    #[serde(default)]
    pub initial: InitialStress,
    #[serde(default)]
    pub settings: SolverSettings,
    #[serde(default)]
    pub liners: BTreeMap<String, LinerSpec>,
    #[serde(default)]
    pub bolts: BTreeMap<String, BoltSpec>,
    #[serde(default)]
    pub interfaces: BTreeMap<String, InterfaceSpec>,
}

impl Model {
    /// Stiffness of the shotcrete in a lining in a stage [%], as the solver uses it.
    pub fn shotcrete_percent(&self, tag: &str, stage: usize) -> f64 {
        let Some(liner) = self.liners.get(tag) else { return 100.0 };
        let earlier = self.stages.iter().take(stage).any(|s| s.active_structures.contains(tag));
        let own = if earlier { 100.0 } else { liner.initial_capacity_percent };
        let set = self.stages.get(stage).and_then(|s| s.liner_capacity.get(tag));
        set.copied().unwrap_or(own)
    }

    /// Tags among the active structures that hold water back: liners and walls unless they are
    /// permeable, and impermeable joints.
    pub fn watertight(&self, active: &BTreeSet<String>) -> BTreeSet<String> {
        let holds = |tag: &&String| {
            self.liners.get(*tag).is_some_and(|l| !l.permeable)
                || self.interfaces.get(*tag).is_some_and(|i| i.impermeable)
        };
        active.iter().filter(holds).cloned().collect()
    }

    /// Material of a region in a stage, including the override of the stage.
    pub fn material_in_stage(&self, region: i32, stage: usize) -> Option<&MaterialSpec> {
        let changed = self.stages.get(stage).and_then(|s| s.material_override.get(&region));
        self.materials.get(changed.or_else(|| self.region_material.get(&region))?)
    }

    pub fn validate(&self) -> Result<()> {
        self.mesh.validate()?;
        self.initial.validate()?;
        self.settings.validate()?;

        for mat in self.materials.values() {
            mat.validate()?;
        }
        for liner in self.liners.values() {
            liner.validate()?;
        }
        for bolt in self.bolts.values() {
            bolt.validate()?;
        }
        for iface in self.interfaces.values() {
            iface.validate()?;
        }

        // Check every continuum region has a valid material.
        for r in self.mesh.regions() {
            let mname = self.region_material.get(&r).ok_or_else(|| {
                TensoLythError::Model(format!("region {r} has no assigned material"))
            })?;
            if !self.materials.contains_key(mname) {
                return Err(TensoLythError::Model(format!(
                    "region {r} references unknown material '{mname}'"
                )));
            }
        }

        // Check every structural/interface block in the mesh has a corresponding property definition.
        for (bi, b) in self.mesh.structural_blocks() {
            let Some(ref tag) = b.tag else {
                return Err(TensoLythError::Model(format!(
                    "structural block {bi} ({:?}) is missing a structure tag",
                    b.etype
                )));
            };
            match b.etype {
                ElemType::Beam2 => {
                    if !self.liners.contains_key(tag) {
                        return Err(TensoLythError::Model(format!(
                            "Beam2 block '{tag}' has no matching LinerSpec in model.liners"
                        )));
                    }
                }
                ElemType::Bar2 | ElemType::Bond4 | ElemType::Tendon3 => {
                    if !self.bolts.contains_key(tag) {
                        return Err(TensoLythError::Model(format!(
                            "{:?} block '{tag}' has no matching BoltSpec in model.bolts",
                            b.etype
                        )));
                    }
                }
                ElemType::Iface4 | ElemType::Iface6 => {
                    if !self.interfaces.contains_key(tag) {
                        return Err(TensoLythError::Model(format!(
                            "{:?} block '{tag}' has no matching InterfaceSpec in model.interfaces",
                            b.etype
                        )));
                    }
                }
                _ => {}
            }
        }

        let check_water_sets = |water: &WaterCondition, ctx_label: &str| -> Result<()> {
            if let WaterCondition::Seepage {
                head_bcs,
                flux_bcs,
                seepage_faces,
            } = water
            {
                for hbc in head_bcs {
                    if !self.mesh.node_sets.contains_key(&hbc.node_set) {
                        return Err(TensoLythError::Model(format!(
                            "{ctx_label} seepage HeadBC references unknown node_set '{}'",
                            hbc.node_set
                        )));
                    }
                }
                for fbc in flux_bcs {
                    if !self.mesh.edge_sets.contains_key(&fbc.edge_set) {
                        return Err(TensoLythError::Model(format!(
                            "{ctx_label} seepage FluxBC references unknown edge_set '{}'",
                            fbc.edge_set
                        )));
                    }
                }
                for sf in seepage_faces {
                    if !self.mesh.node_sets.contains_key(sf) {
                        return Err(TensoLythError::Model(format!(
                            "{ctx_label} seepage face references unknown node_set '{sf}'"
                        )));
                    }
                }
            }
            Ok(())
        };
        check_water_sets(&self.initial.water, "initial")?;
        let mut water_before = &self.initial.water;
        for stage in &self.stages {
            let transient = stage.time.as_ref().is_some_and(|t| t.transient_seepage);
            if transient && matches!(water_before, WaterCondition::None) {
                return Err(TensoLythError::Model(format!(
                    "stage '{}': transient seepage starts from the heads before it, but there is no \
                     water in the stage before",
                    stage.name
                )));
            }
            water_before = &stage.water;
            let drains = stage.drains.iter().map(|d| &d.node_set);
            if let Some(set) =
                drains.chain(&stage.sealed).find(|s| !self.mesh.node_sets.contains_key(*s))
            {
                return Err(TensoLythError::Model(format!(
                    "stage '{}': unknown node_set '{set}' for a drain or sealed surface",
                    stage.name
                )));
            }
        }

        // Check fixities and displacements reference existing node sets.
        for fx in &self.fixities {
            if !self.mesh.node_sets.contains_key(&fx.node_set) {
                return Err(TensoLythError::Model(format!(
                    "fixity references unknown node_set '{}'",
                    fx.node_set
                )));
            }
        }
        for d in &self.displacements {
            if !self.mesh.node_sets.contains_key(&d.node_set) {
                return Err(TensoLythError::Model(format!(
                    "displacement references unknown node_set '{}'",
                    d.node_set
                )));
            }
        }

        // Check scalar slip nodes are not targeted by PointLoad (audit finding #5).
        let scalar_mask = self.mesh.scalar_slip_nodes();
        let nn = self.mesh.nn();

        let has_unilateral = self
            .interfaces
            .values()
            .any(|i| i.law == InterfaceLaw::UnilateralNormal);
        if has_unilateral {
            if self.analysis != Analysis::PlaneStrain {
                return Err(TensoLythError::Model(
                    "unilateral_normal contact is only supported in plane_strain".into(),
                ));
            }
            if self.initial.mode != InitialStressMode::None {
                return Err(TensoLythError::Model(
                    "unilateral_normal contact requires initial.mode == none".into(),
                ));
            }
            if self.settings.method != NonlinearMethod::NewtonRaphson {
                return Err(TensoLythError::Model(
                    "unilateral_normal contact requires NR solver method".into(),
                ));
            }
            for mat in self.materials.values() {
                if mat.drainage != Drainage::Drained {
                    return Err(TensoLythError::Model(
                        "unilateral_normal contact requires drained materials".into(),
                    ));
                }
            }
        }

        for stage in &self.stages {
            stage.validate()?;
            check_water_sets(&stage.water, &format!("stage '{}'", stage.name))?;
            if has_unilateral && !matches!(stage.water, WaterCondition::None) {
                return Err(TensoLythError::Model(
                    "unilateral_normal contact requires dry stages".into(),
                ));
            }
            for mname in stage.material_override.values() {
                if !self.materials.contains_key(mname) {
                    return Err(TensoLythError::Model(format!(
                        "stage '{}' overrides to unknown material '{mname}'",
                        stage.name
                    )));
                }
            }
            for load in &stage.loads {
                match load {
                    StageLoad::Edge(el) => {
                        if !self.mesh.edge_sets.contains_key(&el.edge_set) {
                            return Err(TensoLythError::Model(format!(
                                "stage '{}' edge load references unknown edge_set '{}'",
                                stage.name, el.edge_set
                            )));
                        }
                    }
                    StageLoad::Point(pl) => {
                        if pl.node >= nn {
                            return Err(TensoLythError::Model(format!(
                                "stage '{}' point load node {} out of range (nn={nn})",
                                stage.name, pl.node
                            )));
                        }
                        if scalar_mask[pl.node] {
                            return Err(TensoLythError::Model(format!(
                                "stage '{}' point load cannot be placed on scalar slip node {}",
                                stage.name, pl.node
                            )));
                        }
                    }
                }
            }
            for d in &stage.displacements {
                if !self.mesh.node_sets.contains_key(&d.node_set) {
                    return Err(TensoLythError::Model(format!(
                        "stage '{}' displacement references unknown node_set '{}'",
                        stage.name, d.node_set
                    )));
                }
            }
        }
        Ok(())
    }
}
