//! Top-level finite element Model definition and full cross-reference validation (L1).

use crate::boundary::{Displacement, Fixity, PoreRule, SpringPlace, StageLoad, WaterCondition};
use crate::materials::{BoltSpec, InterfaceLaw, InterfaceSpec, LinerSpec, MaterialSpec};
use crate::mesh::{ElementBlock, Mesh};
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

/// Give each liner that is a layer of another one its own elements along the same line, unless it has
/// them already.
pub fn lay_liner_layers(mesh: &mut Mesh, liners: &BTreeMap<String, LinerSpec>) {
    for (tag, liner) in liners {
        let has =
            |t: &String, b: &&ElementBlock| b.etype == ElemType::Beam2 && b.tag.as_ref() == Some(t);
        let Some(base) = &liner.layer_of else { continue };
        if mesh.blocks.iter().any(|b| has(tag, &b)) {
            continue;
        }
        if let Some(block) = mesh.blocks.iter().find(|b| has(base, b)) {
            let block = ElementBlock { tag: Some(tag.clone()), ..block.clone() };
            mesh.blocks.push(block);
        }
    }
}

impl Model {
    /// Supports in a stage: those of the model that it does not release, and its own.
    pub fn supports<'a>(&'a self, stage: &'a Stage) -> impl Iterator<Item = &'a Fixity> {
        let kept = self.fixities.iter().filter(|f| !stage.released.contains(&f.node_set));
        kept.chain(&stage.fixities)
    }

    /// Stiffness of the shotcrete in a lining in a stage [%], as the solver uses it.
    pub fn shotcrete_percent(&self, tag: &str, stage: usize) -> f64 {
        let Some(liner) = self.liners.get(tag) else { return 100.0 };
        // A lining that was taken out and comes back is a new one.
        let before = stage.checked_sub(1).and_then(|i| self.stages.get(i));
        let stands = before.is_some_and(|s| s.active_structures.contains(tag));
        let own = if stands { 100.0 } else { liner.initial_capacity_percent };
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

        // Active regions and structures must exist, or the solver has nothing to look up.
        let meshed: BTreeSet<i32> = self.mesh.regions().into_iter().collect();
        let tags: BTreeSet<&String> =
            self.mesh.structural_blocks().filter_map(|(_, b)| b.tag.as_ref()).collect();
        let check_active = |regions: &Option<BTreeSet<i32>>,
                            structures: &BTreeSet<String>,
                            place: &str|
         -> Result<()> {
            let assigned = |r: &i32| {
                let name = self.region_material.get(r);
                name.is_some_and(|m| self.materials.contains_key(m))
            };
            let mut regions = regions.iter().flatten();
            if let Some(r) = regions.find(|r| !meshed.contains(r) && !assigned(r)) {
                return Err(TensoLythError::Model(format!(
                    "{place}: active region {r} is not in the mesh"
                )));
            }
            let known = |t: &String| {
                tags.contains(t)
                    || self.liners.contains_key(t)
                    || self.bolts.contains_key(t)
                    || self.interfaces.contains_key(t)
            };
            match structures.iter().find(|t| !known(t)) {
                Some(t) => Err(TensoLythError::Model(format!(
                    "{place}: active structure '{t}' does not exist"
                ))),
                None => Ok(()),
            }
        };
        let of_initial = self.initial.active_structures.clone().unwrap_or_default();
        check_active(&self.initial.active_regions, &of_initial, "initial")?;
        for s in &self.stages {
            check_active(&s.active_regions, &s.active_structures, &format!("stage '{}'", s.name))?;
        }

        if self.analysis == Analysis::Axisymmetric {
            // The hoop force of a ring takes from the strength that the axial force and the moment
            // leave, which the yield region does not know.
            if let Some(l) = self.liners.values().find(|l| l.yields_at.is_some()) {
                return Err(TensoLythError::Model(format!(
                    "liner '{}': liners that yield work in plane strain only",
                    l.name
                )));
            }
            for (mname, mat) in &self.materials {
                if matches!(
                    mat.params,
                    crate::materials::ConstitutiveParams::TransverselyIsotropic { angle, .. }
                        if angle.abs() > 1e-9
                ) {
                    return Err(TensoLythError::Model(format!(
                        "material '{mname}': dipping transversely isotropic layers (angle != 0) are not axisymmetric"
                    )));
                }
                if mat
                    .joint_sets
                    .iter()
                    .any(|j| j.angle.abs() > 1e-9 && (j.angle.abs() - 90.0).abs() > 1e-9)
                {
                    return Err(TensoLythError::Model(format!(
                        "material '{mname}': dipping ubiquitous joint sets are not axisymmetric"
                    )));
                }
            }
            if let Some(f) = (self.initial.mode == InitialStressMode::Field)
                .then(|| self.initial.field_stress())
                .flatten()
            {
                if (f[0] - f[2]).abs() > 1e-9 * f[0].abs().max(f[2].abs()).max(1.0)
                    || f[3].abs() > 1e-9
                {
                    return Err(TensoLythError::Model(
                        "axisymmetric Field initial stress requires sxx == szz and txy == 0".into(),
                    ));
                }
            }
            if self.initial.mode == InitialStressMode::K0Field {
                if let Some(k0_z) = self.initial.k0_z {
                    let k0_x = self.initial.k0.unwrap_or(k0_z);
                    if (k0_z - k0_x).abs() > 1e-9 * k0_x.abs().max(1.0) {
                        return Err(TensoLythError::Model(
                            "axisymmetric K0Field requires k0_z == k0".into(),
                        ));
                    }
                }
                if (self.initial.locked[0] - self.initial.locked[1]).abs()
                    > 1e-9 * self.initial.locked[0].abs().max(self.initial.locked[1].abs()).max(1.0)
                {
                    return Err(TensoLythError::Model(
                        "axisymmetric K0Field requires equal in-plane and hoop locked stress"
                            .into(),
                    ));
                }
            }
            if let Some(s) = self.stages.iter().find(|s| s.seismic_kh.abs() > 1e-12) {
                return Err(TensoLythError::Model(format!(
                    "stage '{}': horizontal seismic_kh is not axisymmetric",
                    s.name
                )));
            }
            if let Some((ni, c)) = self.mesh.coords.iter().enumerate().find(|(_, c)| c[0] < 0.0) {
                return Err(TensoLythError::Model(format!(
                    "axisymmetric mesh node {ni} has negative radius x = {:.4}",
                    c[0]
                )));
            }
        }

        // Check every structural/interface block in the mesh has a unique tag and matching spec.
        let mut seen_tags: std::collections::BTreeSet<&str> = std::collections::BTreeSet::new();
        for (bi, b) in self.mesh.structural_blocks() {
            if b.etype.is_continuum() {
                return Err(TensoLythError::Model(format!(
                    "continuum block {bi} ({:?}) is missing a region id",
                    b.etype
                )));
            }
            let Some(ref tag) = b.tag else {
                return Err(TensoLythError::Model(format!(
                    "structural block {bi} ({:?}) is missing a structure tag",
                    b.etype
                )));
            };
            if !seen_tags.insert(tag.as_str()) {
                return Err(TensoLythError::Model(format!(
                    "duplicate structural block tag '{tag}' (block {bi})"
                )));
            }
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
                ElemType::Iface4 | ElemType::Iface6 if !self.interfaces.contains_key(tag) => {
                    return Err(TensoLythError::Model(format!(
                        "{:?} block '{tag}' has no matching InterfaceSpec in model.interfaces",
                        b.etype
                    )));
                }
                _ => {}
            }
        }

        let check_water_sets = |water: &WaterCondition, ctx_label: &str| -> Result<()> {
            if let WaterCondition::Seepage { head_bcs, flux_bcs, seepage_faces } = water {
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
        self.fixities.iter().try_for_each(Fixity::validate)?;
        for liner in self.liners.values() {
            if let Some(base) = &liner.layer_of {
                if self.liners.get(base).is_none_or(|b| b.layer_of.is_some()) {
                    return Err(TensoLythError::Model(format!(
                        "liner '{}' is a layer of '{base}', which is not a liner of its own",
                        liner.name
                    )));
                }
            }
        }
        self.check_pore_rules(&self.initial.pore_rules, "initial")?;
        for stage in &self.stages {
            self.check_stage_places(stage)?;
        }
        let finite = |d: &Displacement| [d.ux, d.uy].into_iter().flatten().all(f64::is_finite);
        for d in &self.displacements {
            if !finite(d) {
                return Err(TensoLythError::Model(format!(
                    "the displacement of '{}' must be finite",
                    d.node_set
                )));
            }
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

        let has_unilateral =
            self.interfaces.values().any(|i| i.law == InterfaceLaw::UnilateralNormal);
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
                        el.validate()?;
                        if !self.mesh.edge_sets.contains_key(&el.edge_set) {
                            return Err(TensoLythError::Model(format!(
                                "stage '{}' edge load references unknown edge_set '{}'",
                                stage.name, el.edge_set
                            )));
                        }
                    }
                    StageLoad::Point(pl) => {
                        if !(pl.fx.is_finite() && pl.fy.is_finite()) {
                            return Err(TensoLythError::Model(format!(
                                "stage '{}': the point load at node {} must be finite",
                                stage.name, pl.node
                            )));
                        }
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
                if !finite(d) {
                    return Err(TensoLythError::Model(format!(
                        "stage '{}': the displacement of '{}' must be finite",
                        stage.name, d.node_set
                    )));
                }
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

    fn check_pore_rules(&self, rules: &BTreeMap<String, PoreRule>, place: &str) -> Result<()> {
        match rules.keys().find(|m| !self.materials.contains_key(*m)) {
            Some(material) => Err(TensoLythError::Model(format!(
                "{place}: pore pressure for unknown material '{material}'"
            ))),
            None => Ok(()),
        }
    }

    /// Check the sets and names that supports, springs, and moving boundaries of a stage refer to.
    fn check_stage_places(&self, stage: &Stage) -> Result<()> {
        let fail =
            |what: String| Err(TensoLythError::Model(format!("stage '{}': {what}", stage.name)));
        self.check_pore_rules(&stage.pore_rules, &format!("stage '{}'", stage.name))?;
        let mut nodes: Vec<&String> = stage.fixities.iter().map(|f| &f.node_set).collect();
        nodes.extend(&stage.released);
        let mut edges: Vec<&String> = Vec::new();
        let mut names = BTreeSet::new();
        for spring in &stage.springs {
            match &spring.place {
                SpringPlace::Nodes(set) => nodes.push(set),
                SpringPlace::Bed(set) => edges.push(set),
            }
            if !names.insert(&spring.name) {
                return fail(format!("two springs are called '{}'", spring.name));
            }
        }
        if let Some(dynamics) = &stage.dynamics {
            edges.extend(dynamics.open_edges());
            if self.analysis != Analysis::PlaneStrain {
                return fail("dynamic stages need plane strain".into());
            }
        }
        if let Some(set) = nodes.into_iter().find(|s| !self.mesh.node_sets.contains_key(*s)) {
            return fail(format!("unknown node_set '{set}'"));
        }
        if let Some(set) = edges.into_iter().find(|s| !self.mesh.edge_sets.contains_key(*s)) {
            return fail(format!("unknown edge_set '{set}'"));
        }
        let active = |r: &i32| stage.active_regions.as_ref().is_none_or(|a| a.contains(r));
        if let Some(r) = stage.core_support.keys().find(|r| active(r)) {
            return fail(format!("region {r} has a core support but is not excavated"));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Spring;

    fn square() -> Model {
        let coords = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let block = ElementBlock::new(ElemType::Q4, vec![0, 1, 2, 3], Some(1), None).unwrap();
        let nodes = BTreeMap::from([("bottom".to_string(), vec![0, 1])]);
        let edges = BTreeMap::from([("bottom".to_string(), vec![vec![0, 1]])]);
        Model {
            analysis: Analysis::PlaneStrain,
            mesh: Mesh::new(coords, vec![block], nodes, edges),
            materials: BTreeMap::from([(
                "ground".to_string(),
                MaterialSpec::elastic("ground", 1e4, 0.3, 18.0),
            )]),
            region_material: BTreeMap::from([(1, "ground".to_string())]),
            fixities: vec![Fixity::new("bottom", true, true)],
            displacements: Vec::new(),
            stages: vec![Stage::new("first")],
            initial: InitialStress::none(),
            settings: SolverSettings::default(),
            liners: BTreeMap::new(),
            bolts: BTreeMap::new(),
            interfaces: BTreeMap::new(),
        }
    }

    #[test]
    fn names_must_exist() {
        square().validate().unwrap();
        let broken: [(&str, fn(&mut Model)); 6] = [
            ("material", |m| {
                m.region_material.insert(1, "sand".into());
            }),
            ("support", |m| m.fixities[0].node_set = "top".into()),
            ("staged support", |m| m.stages[0].fixities.push(Fixity::new("top", true, true))),
            ("released", |m| m.stages[0].released.push("top".into())),
            ("spring", |m| {
                m.stages[0].springs.push(Spring {
                    name: "bed".into(),
                    place: SpringPlace::Bed("top".into()),
                    stiffness: [1e3, 0.0],
                    compression_only: false,
                })
            }),
            ("pore rule", |m| {
                m.stages[0].pore_rules.insert("sand".into(), PoreRule::Dry);
            }),
        ];
        for (what, change) in broken {
            let mut model = square();
            change(&mut model);
            assert!(model.validate().is_err(), "{what}");
        }
    }

    #[test]
    fn staged_supports_add_to_the_lasting_ones() {
        let mut model = square();
        model.stages[0].fixities.push(Fixity::new("bottom", true, false));
        let mut free = Stage::new("second");
        free.released.push("bottom".into());
        model.stages.push(free);
        assert_eq!(model.supports(&model.stages[0]).count(), 2);
        assert_eq!(model.supports(&model.stages[1]).count(), 0);
    }

    #[test]
    fn old_model_files_open() {
        let mut json = serde_json::to_value(square()).unwrap();
        let new = ["fixities", "released", "springs", "pore_rules", "core_support", "dynamics"];
        let stage = json["stages"][0].as_object_mut().unwrap();
        new.iter().for_each(|k| drop(stage.remove(*k)));
        let initial = json["initial"].as_object_mut().unwrap();
        ["principal", "k0_z", "locked", "pore_rules"].iter().for_each(|k| drop(initial.remove(*k)));
        let back: Model = serde_json::from_value(json).unwrap();
        assert_eq!(back.stages, square().stages);
        assert_eq!(back.initial, square().initial);
    }
}
