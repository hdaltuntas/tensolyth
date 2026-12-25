//! Remesh model transfer and automatic CAD structure/interface property wiring.

use crate::regions::covering_old_regions;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use tensolyth_core::ElemType;
use tensolyth_model::{
    lay_liner_layers, BoltSpec, BondSlipSpec, ConstitutiveParams, ElementBlock, Fixity,
    InterfaceLaw, InterfaceSpec, LinerSpec, Mesh, Model, PointLoad, SpringPlace, StageLoad,
    WaterCondition,
};

/// Starting properties for a bolt or, if `bonded`, for a grouted bar.
pub fn default_bolt_spec(tag: &str, bonded: bool) -> BoltSpec {
    BoltSpec {
        name: tag.to_string(),
        ea: 1e5,
        t_yield: 250.0,
        pretension: 0.0,
        spacing_out_of_plane: 1.5,
        bond: bonded.then(|| BondSlipSpec {
            name: format!("{tag}_grout"),
            stiffness: 5e4,
            strength: 120.0,
            friction: 0.0,
            perimeter: 0.0,
        }),
        tension_only: false,
    }
}

/// Starting properties for a geogrid, per metre out of the plane.
pub fn default_geogrid_spec(tag: &str) -> BoltSpec {
    BoltSpec {
        name: tag.to_string(),
        ea: 1000.0,
        t_yield: 50.0,
        pretension: 0.0,
        spacing_out_of_plane: 1.0,
        bond: None,
        tension_only: true,
    }
}

/// Ensure every structural or interface block in `model.mesh` has a valid `LinerSpec`, `BoltSpec`,
/// or `InterfaceSpec` in `model` and is activated in at least one stage (preventing orphaned CAD
/// piles, liners, bolt patterns, and split soil interfaces).
pub fn populate_missing_structure_specs(model: &mut Model) {
    let mut newly_added_tags: Vec<String> = Vec::new();

    for (_, b) in model.mesh.structural_blocks() {
        let Some(ref tag) = b.tag else { continue };
        match b.etype {
            ElemType::Beam2 => {
                if !model.liners.contains_key(tag) {
                    let t = 0.25_f64;
                    model.liners.insert(
                        tag.clone(),
                        LinerSpec {
                            name: tag.clone(),
                            e: 2.5e7,
                            nu: 0.2,
                            a: t,
                            i: t.powi(3) / 12.0,
                            a_s: (5.0 / 6.0) * t,
                            unit_weight: 24.0,
                            shotcrete_ea: 0.0,
                            shotcrete_ei: 0.0,
                            initial_capacity_percent: 100.0,
                            section: None,
                            permeable: false,
                            yields_at: None,
                            offset: 0.0,
                            layer_of: None,
                        },
                    );
                    newly_added_tags.push(tag.clone());
                }
            }
            ElemType::Bar2 | ElemType::Bond4 | ElemType::Tendon3 => {
                if !model.bolts.contains_key(tag) {
                    let spec = if model.mesh.edge_sets.contains_key(tag) {
                        default_geogrid_spec(tag)
                    } else {
                        default_bolt_spec(tag, b.etype == ElemType::Bond4)
                    };
                    model.bolts.insert(tag.clone(), spec);
                    newly_added_tags.push(tag.clone());
                }
            }
            ElemType::Iface4 | ElemType::Iface6 if !model.interfaces.contains_key(tag) => {
                let spec = default_interface_spec(model, b, tag);
                model.interfaces.insert(tag.clone(), spec);
                newly_added_tags.push(tag.clone());
            }
            _ => {}
        }
    }

    activate_new_structures(model, newly_added_tags);
}

/// Starting properties for an interface: 70 % of the strength of the weakest ground beside it.
fn default_interface_spec(model: &Model, block: &ElementBlock, tag: &str) -> InterfaceSpec {
    let half = block.nen() / 2;
    let faces: HashSet<(usize, usize)> =
        block.conn.chunks(half).map(|f| (f[0].min(f[1]), f[0].max(f[1]))).collect();
    let mut beside: BTreeSet<i32> = BTreeSet::new();
    for (_, b) in model.mesh.continuum_blocks() {
        let corners = match b.etype {
            ElemType::Q4 | ElemType::Q8 => 4,
            _ => 3,
        };
        let on_face = b.conn.chunks(b.nen()).any(|el| {
            (0..corners).any(|i| {
                let (n, m) = (el[i], el[(i + 1) % corners]);
                faces.contains(&(n.min(m), n.max(m)))
            })
        });
        if on_face {
            beside.extend(b.region);
        }
    }
    let specs = beside.iter().filter_map(|r| {
        let ground = model.materials.get(model.region_material.get(r)?)?;
        let has_strength = matches!(
            ground.params,
            ConstitutiveParams::MohrCoulomb { .. } | ConstitutiveParams::DruckerPrager { .. }
        );
        let mut spec = InterfaceSpec::from_soil(tag, ground, 0.7, 0.1, None).ok()?;
        if !has_strength {
            (spec.c, spec.phi) = (5.0, 25.0);
        }
        Some((has_strength, spec))
    });
    // Strengths compare at a normal stress of 100 kPa.
    let strength = |s: &InterfaceSpec| s.c + 100.0 * s.phi.to_radians().tan();
    specs
        .min_by(|(known_a, a), (known_b, b)| {
            known_b.cmp(known_a).then(strength(a).total_cmp(&strength(b)))
        })
        .map(|(_, spec)| spec)
        .unwrap_or_else(|| InterfaceSpec {
            name: tag.to_string(),
            kn: 1e6,
            ks: 1e5,
            c: 5.0,
            phi: 25.0,
            psi: 0.0,
            sig_t: 0.0,
            law: InterfaceLaw::Goodman,
            initial_gap: 0.0,
            impermeable: false,
            jrc: 0.0,
            jcs: 0.0,
            reduction: 1.0,
        })
}

/// Tag of the wall, lining, or anchor that an interface or grouted part belongs to.
fn parent_tag(tag: &str) -> Option<&str> {
    tag.strip_suffix("_ifL")
        .or_else(|| tag.strip_suffix("_ifR"))
        .or_else(|| tag.strip_suffix("_bond"))
}

/// Whether `tag` is the support `name` or a part of it.
pub(crate) fn supported_by(tag: &str, name: &str) -> bool {
    tag == name || parent_tag(tag) == Some(name)
}

/// Activate structures in the last stage, or with the wall or anchor they belong to, unless a stage
/// has them already. Joints are part of the ground, so they are there in every stage.
fn activate_new_structures(model: &mut Model, mut tags: Vec<String>) {
    // A parent's tag is a prefix of its parts' tags, so it comes first.
    tags.sort_unstable();
    for tag in tags {
        let already_referenced = model.stages.iter().any(|st| st.active_structures.contains(&tag));
        if already_referenced {
            continue;
        }
        let mut blocks = model.mesh.blocks.iter();
        let is_interface = blocks.any(|b| b.is_interface() && b.tag.as_ref() == Some(&tag));
        if is_interface && parent_tag(&tag).is_none() {
            for st in &mut model.stages {
                st.active_structures.insert(tag.clone());
            }
            continue;
        }
        let mut attached_to_parent = false;
        if let Some(p_tag) = parent_tag(&tag) {
            for st in &mut model.stages {
                if st.active_structures.contains(p_tag) {
                    st.active_structures.insert(tag.clone());
                    attached_to_parent = true;
                }
            }
        }
        if !attached_to_parent {
            if let Some(last) = model.stages.last_mut() {
                last.active_structures.insert(tag);
            }
        }
    }
}

/// Node closest to a position that can take a load.
pub fn nearest_node(mesh: &Mesh, p: [f64; 2]) -> Option<usize> {
    let slip = mesh.scalar_slip_nodes();
    let off = |n: usize| (mesh.coords[n][0] - p[0]).hypot(mesh.coords[n][1] - p[1]);
    let nodes = (0..mesh.nn()).filter(|&n| !slip[n]);
    nodes.min_by(|&a, &b| off(a).total_cmp(&off(b)))
}

fn filter_water_sets(water: &mut WaterCondition, mesh: &Mesh) {
    if let WaterCondition::Seepage { head_bcs, flux_bcs, seepage_faces } = water {
        head_bcs.retain(|h| mesh.node_sets.contains_key(&h.node_set));
        flux_bcs.retain(|f| mesh.edge_sets.contains_key(&f.edge_set));
        seepage_faces.retain(|s| mesh.node_sets.contains_key(s));
        if head_bcs.is_empty() && seepage_faces.is_empty() {
            *water = WaterCondition::None;
        }
    }
}

/// Transfer all non-mesh engineering definitions from `old_model` onto `new_mesh`.
///
/// A region ID present in both meshes keeps its assignments. A new region takes the material,
/// overrides, and active/excavated state of the old region it mostly lies in.
pub fn transfer_model(old_model: &Model, mut new_mesh: Mesh) -> Model {
    lay_liner_layers(&mut new_mesh, &old_model.liners);
    let default_mat = old_model.materials.keys().next().cloned().unwrap_or_else(|| "soil".into());

    let new_regions: BTreeSet<i32> = new_mesh.regions().into_iter().collect();
    let old_regions: BTreeSet<i32> = old_model.mesh.regions().into_iter().collect();

    let covering = covering_old_regions(&old_model.mesh, &new_mesh);
    let predecessor = |r: i32| -> Option<i32> {
        if old_regions.contains(&r) {
            Some(r)
        } else {
            covering.get(&r).copied()
        }
    };
    let transfer_active = |old_active: &BTreeSet<i32>| -> BTreeSet<i32> {
        new_regions
            .iter()
            .copied()
            .filter(|&r| predecessor(r).is_none_or(|p| old_active.contains(&p)))
            .collect()
    };

    let mut region_material = BTreeMap::new();
    for &r in &new_regions {
        let mname = predecessor(r)
            .and_then(|p| old_model.region_material.get(&p))
            .filter(|m| old_model.materials.contains_key(*m))
            .cloned()
            .unwrap_or_else(|| default_mat.clone());
        region_material.insert(r, mname);
    }

    let mut fixities: Vec<Fixity> = old_model
        .fixities
        .iter()
        .filter(|fx| new_mesh.node_sets.contains_key(&fx.node_set))
        .cloned()
        .collect();
    // Defaults replace restraints lost to new geometry, not ones the user removed.
    if fixities.is_empty() && !old_model.fixities.is_empty() {
        if new_mesh.node_sets.contains_key("bottom") {
            fixities.push(Fixity::new("bottom", true, true));
        }
        if new_mesh.node_sets.contains_key("left") {
            fixities.push(Fixity::new("left", true, false));
        }
        if new_mesh.node_sets.contains_key("right") {
            fixities.push(Fixity::new("right", true, false));
        }
    }

    let displacements = old_model
        .displacements
        .iter()
        .filter(|d| new_mesh.node_sets.contains_key(&d.node_set))
        .cloned()
        .collect();

    let remap_point_load = |pl: &PointLoad| -> Option<PointLoad> {
        let from = pl.at.or_else(|| old_model.mesh.coords.get(pl.node).copied())?;
        Some(PointLoad { node: nearest_node(&new_mesh, from)?, at: pl.at, fx: pl.fx, fy: pl.fy })
    };

    let valid_struct_tags: BTreeSet<String> =
        new_mesh.structural_blocks().filter_map(|(_, b)| b.tag.clone()).collect();

    let mut initial = old_model.initial.clone();
    filter_water_sets(&mut initial.water, &new_mesh);
    initial.active_regions = initial.active_regions.as_ref().map(transfer_active);
    if let Some(ref mut ast) = initial.active_structures {
        ast.retain(|t| valid_struct_tags.contains(t));
    }

    let mut stages = old_model.stages.clone();
    for st in &mut stages {
        let mut new_loads = Vec::with_capacity(st.loads.len());
        for ld in &st.loads {
            match ld {
                StageLoad::Edge(el) => {
                    if new_mesh.edge_sets.contains_key(&el.edge_set) {
                        new_loads.push(StageLoad::Edge(el.clone()));
                    }
                }
                StageLoad::Point(pl) => {
                    if let Some(remapped) = remap_point_load(pl) {
                        new_loads.push(StageLoad::Point(remapped));
                    }
                }
            }
        }
        st.loads = new_loads;
        st.displacements.retain(|d| new_mesh.node_sets.contains_key(&d.node_set));
        st.material_override = new_regions
            .iter()
            .filter_map(|&r| Some((r, st.material_override.get(&predecessor(r)?)?.clone())))
            .collect();
        st.liner_capacity.retain(|t, _| valid_struct_tags.contains(t));
        st.active_regions = st.active_regions.as_ref().map(transfer_active);
        st.active_structures.retain(|t| valid_struct_tags.contains(t));
        filter_water_sets(&mut st.water, &new_mesh);
        st.drains.retain(|d| new_mesh.node_sets.contains_key(&d.node_set));
        st.sealed.retain(|s| new_mesh.node_sets.contains_key(s));
        st.fixities.retain(|f| new_mesh.node_sets.contains_key(&f.node_set));
        st.released.retain(|s| new_mesh.node_sets.contains_key(s));
        st.springs.retain(|s| match &s.place {
            SpringPlace::Nodes(set) => new_mesh.node_sets.contains_key(set),
            SpringPlace::Bed(set) => new_mesh.edge_sets.contains_key(set),
        });
        for shares in [&mut st.core_support, &mut st.core_softening] {
            let of = |&r: &i32| Some((r, *shares.get(&predecessor(r)?)?));
            *shares = new_regions.iter().filter_map(of).collect();
        }
        if let Some(d) = &mut st.dynamics {
            let exists = |s: &String| new_mesh.edge_sets.contains_key(s);
            d.free_field.retain(exists);
            d.viscous.retain(exists);
            d.compliant_base = d.compliant_base.take().filter(exists);
        }
        if let Some(time) = &mut st.time {
            time.transient_seepage &= matches!(st.water, WaterCondition::Seepage { .. });
        }
    }

    let mut model = Model {
        analysis: old_model.analysis,
        mesh: new_mesh,
        materials: old_model.materials.clone(),
        region_material,
        fixities,
        displacements,
        stages,
        initial,
        settings: old_model.settings.clone(),
        liners: old_model.liners.clone(),
        bolts: old_model.bolts.clone(),
        interfaces: old_model.interfaces.clone(),
    };
    let old_tags: BTreeSet<&String> =
        old_model.mesh.structural_blocks().filter_map(|(_, b)| b.tag.as_ref()).collect();
    let new_tags = valid_struct_tags.iter().filter(|t| !old_tags.contains(t));
    activate_new_structures(&mut model, new_tags.cloned().collect());
    populate_missing_structure_specs(&mut model);
    model
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CadLineKind, Drawing};
    use tensolyth_model::{Dynamics, LinerSpec, Spring, Stage};

    #[test]
    fn stage_places_layers_and_geogrids_survive_a_new_mesh() {
        let mut d = Drawing::new(2.0);
        d.add_rectangle("soil", 1, 0.0, 0.0, 20.0, 10.0);
        d.add_line("bench", vec![[0.0, 6.0], [20.0, 6.0]], CadLineKind::Split);
        d.add_line("wall", vec![[8.0, 10.0], [8.0, 3.0]], CadLineKind::Pile);
        d.add_line("grid", vec![[10.0, 8.0], [18.0, 8.0]], CadLineKind::Geogrid);
        let base = tensolyth_examples::surcharge_elastic().unwrap();
        let mut model = transfer_model(&base, d.remesh(ElemType::T6, None).unwrap());
        assert!(model.bolts["grid"].tension_only && !model.bolts["grid"].name.is_empty());

        let coat = LinerSpec {
            layer_of: Some("wall".into()),
            offset: 0.2,
            ..model.liners["wall"].clone()
        };
        model.liners.insert("coat".into(), LinerSpec { name: "coat".into(), ..coat });
        let mut stage = Stage::new("last");
        stage.fixities = vec![Fixity::new("top", true, false), Fixity::new("gone", true, false)];
        stage.released = vec!["left".into(), "gone".into()];
        let bed = |set: &str| Spring {
            name: set.into(),
            place: SpringPlace::Bed(set.into()),
            stiffness: [1.0, 0.0],
            compression_only: false,
        };
        stage.springs = vec![bed("bottom"), bed("gone")];
        let upper = d.region_faces(Some(&model.mesh)).unwrap();
        let upper = upper.iter().find(|f| f.face.contains([3.0, 8.0])).unwrap().region;
        stage.core_softening.insert(upper, 40.0);
        stage.dynamics = Some(Dynamics {
            free_field: vec!["left".into(), "gone".into()],
            compliant_base: Some("gone".into()),
            ..Dynamics::new(1.0, 10)
        });
        stage.active_structures.insert("coat".into());
        model.stages.push(stage);

        d.mesh_size = 1.5;
        let model = transfer_model(&model, d.remesh(ElemType::T6, Some(&model.mesh)).unwrap());
        model.validate().unwrap();
        let stage = model.stages.last().unwrap();
        assert_eq!((stage.fixities.len(), stage.springs.len()), (1, 1));
        assert_eq!(stage.released, ["left"]);
        assert_eq!(stage.core_softening, BTreeMap::from([(upper, 40.0)]));
        let shaking = stage.dynamics.as_ref().unwrap();
        assert_eq!((shaking.free_field.len(), &shaking.compliant_base), (1, &None));
        assert!(stage.active_structures.contains("coat"));
        let of =
            |tag: &str| model.mesh.blocks.iter().find(|b| b.tag.as_deref() == Some(tag)).unwrap();
        assert_eq!(of("coat").conn, of("wall").conn);
    }
}
