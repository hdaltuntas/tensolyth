//! Values of the laws beyond Mohr-Coulomb: advanced soils, layered and jointed rock, residual
//! strength, and rough joints. Every function returns `true` if something changed.

use crate::editors::optional_value;
use egui::Ui;
use std::ops::RangeInclusive;
use tensolyth_model::{
    ConstitutiveParams, InterfaceLaw, InterfaceSpec, JointSet, MaterialSpec, Residual,
    ResidualStrength, SmallStrain,
};

const STIFFNESS: RangeInclusive<f64> = 1.0..=1e9;

fn drag(
    ui: &mut Ui,
    v: &mut f64,
    label: &str,
    speed: f64,
    range: RangeInclusive<f64>,
    tip: &str,
) -> bool {
    let drag = egui::DragValue::new(v).prefix(format!("{label}: ")).speed(speed).range(range);
    // Small numbers such as mu* would be rounded away.
    let drag = drag.max_decimals(6);
    let response = ui.add(drag);
    let changed = response.changed();
    if !tip.is_empty() {
        response.on_hover_text(tip);
    }
    changed
}

/// Rows of the values that Hardening Soil and Soft Soil have in common.
#[allow(clippy::too_many_arguments)]
fn show_soil_strength(
    ui: &mut Ui,
    c: &mut f64,
    phi: &mut f64,
    psi: &mut f64,
    sig_t: &mut f64,
    nu_ur: &mut f64,
    k0_nc: &mut Option<f64>,
    ocr: &mut f64,
) -> bool {
    let mut changed = false;
    ui.horizontal(|ui| {
        changed |= drag(ui, c, "c [kPa]", 0.5, 0.0..=1e5, "");
        changed |= drag(ui, phi, "phi [deg]", 0.5, 1.0..=59.0, "");
        *psi = psi.min(*phi);
        changed |= drag(ui, psi, "psi [deg]", 0.5, 0.0..=*phi, "");
        changed |= drag(ui, sig_t, "Tension [kPa]", 0.5, 0.0..=1e5, "Tensile strength");
    });
    ui.horizontal(|ui| {
        changed |= drag(ui, nu_ur, "nu_ur", 0.01, 0.0..=0.45, "Poisson's ratio in unloading");
        changed |= drag(ui, ocr, "OCR", 0.05, 1.0..=50.0, "Past over present vertical stress");
        let own = 1.0 - phi.to_radians().sin();
        changed |= optional_value(ui, "K0nc", k0_nc, own, 0.01, 0.2..=0.95);
        if k0_nc.is_none() {
            ui.weak(format!("{own:.3}"));
        }
    });
    changed
}

/// Layered rock, Hardening Soil, and Soft Soil.
pub fn show_advanced_law(ui: &mut Ui, params: &mut ConstitutiveParams) -> bool {
    let mut changed = false;
    match params {
        ConstitutiveParams::TransverselyIsotropic { e, e_n, nu, nu_n, g_n, angle } => {
            ui.horizontal(|ui| {
                changed |= drag(ui, e, "E along [kPa]", 1e4, STIFFNESS, "Along the layers");
                changed |= drag(ui, e_n, "E across [kPa]", 1e4, STIFFNESS, "Across the layers");
                changed |=
                    drag(ui, g_n, "G across [kPa]", 1e4, STIFFNESS, "For slip between layers");
            });
            ui.horizontal(|ui| {
                changed |=
                    drag(ui, nu, "nu along", 0.01, 0.0..=0.49, "From stress along the layers");
                changed |= drag(ui, nu_n, "nu across", 0.01, 0.0..=0.6, "From stress across them");
                let tip = "Direction of the layers, counterclockwise from the x axis";
                changed |= drag(ui, angle, "Angle [deg]", 1.0, -180.0..=180.0, tip);
            });
        }
        ConstitutiveParams::HardeningSoil {
            e50,
            eoed,
            eur,
            nu_ur,
            m,
            p_ref,
            c,
            phi,
            psi,
            rf,
            k0_nc,
            ocr,
            sig_t,
            small_strain,
        } => {
            ui.horizontal(|ui| {
                changed |=
                    drag(ui, e50, "E50 [kPa]", 200.0, STIFFNESS, "At half the triaxial strength");
                changed |=
                    drag(ui, eoed, "Eoed [kPa]", 200.0, STIFFNESS, "Oedometer, first loading");
                changed |= drag(ui, eur, "Eur [kPa]", 500.0, STIFFNESS, "Unloading and reloading");
            });
            ui.horizontal(|ui| {
                changed |=
                    drag(ui, m, "m", 0.01, 0.0..=1.0, "How fast stiffness grows with stress");
                changed |=
                    drag(ui, p_ref, "p_ref [kPa]", 1.0, 1.0..=1e4, "Stress of the stiffnesses");
                changed |= drag(ui, rf, "Rf", 0.01, 0.5..=0.99, "Strength over the asymptote");
            });
            changed |= show_soil_strength(ui, c, phi, psi, sig_t, nu_ur, k0_nc, ocr);
            ui.horizontal(|ui| {
                let mut on = small_strain.is_some();
                if ui.checkbox(&mut on, "Stiffer at small strains").changed() {
                    let g0 = 3.0 * *eur / (2.0 * (1.0 + *nu_ur));
                    *small_strain = on.then_some(SmallStrain { g0, gamma_07: 1.5e-4 });
                    changed = true;
                }
                if let Some(s) = small_strain {
                    changed |= drag(ui, &mut s.g0, "G0 [kPa]", 500.0, STIFFNESS, "At p_ref");
                    let tip = "Shear strain at which G has fallen to 72 % of G0";
                    changed |= drag(ui, &mut s.gamma_07, "gamma_0.7", 1e-5, 1e-6..=0.05, tip);
                }
            });
        }
        ConstitutiveParams::SoftSoil {
            lam_star,
            kappa_star,
            nu_ur,
            c,
            phi,
            psi,
            k0_nc,
            ocr,
            sig_t,
            mu_star,
        } => {
            ui.horizontal(|ui| {
                let tip = "Cc / (2.3 (1 + e))";
                changed |= drag(ui, lam_star, "lambda*", 0.001, 1e-4..=0.9, tip);
                let tip = "About 2 Cs / (2.3 (1 + e))";
                changed |= drag(ui, kappa_star, "kappa*", 0.001, 1e-5..=0.9, tip);
                let start = (*lam_star - *kappa_star) / 20.0;
                changed |= optional_value(ui, "Creep mu*", mu_star, start, 1e-4, 1e-6..=0.5);
            });
            if mu_star.is_some() {
                ui.weak(
                    "Creep needs time: only stages with a duration settle along first loading.",
                );
            }
            changed |= show_soil_strength(ui, c, phi, psi, sig_t, nu_ur, k0_nc, ocr);
        }
        _ => {}
    }
    changed
}

/// Residual strength and joint sets, for the laws that can have them, and what is wrong with the
/// material.
pub fn show_weakening(ui: &mut Ui, mat: &mut MaterialSpec) -> bool {
    let mut changed = false;
    let start = match mat.params {
        ConstitutiveParams::MohrCoulomb { c, phi, .. } => {
            Some(ResidualStrength::MohrCoulomb { c: 0.5 * c, phi: 0.8 * phi, psi: 0.0, sig_t: 0.0 })
        }
        ConstitutiveParams::HoekBrown { gsi, .. } => {
            Some(ResidualStrength::HoekBrown { gsi: (0.5 * gsi).max(1.0) })
        }
        _ => None,
    };
    if let Some(strength) = start {
        let mut on = mat.residual.is_some();
        if ui.checkbox(&mut on, "Loses strength after yielding").changed() {
            mat.residual = on.then_some(Residual { strength, strain: 0.0 });
            changed = true;
        }
        if let Some(r) = &mut mat.residual {
            ui.horizontal(|ui| {
                ui.label("Residual");
                match &mut r.strength {
                    ResidualStrength::MohrCoulomb { c, phi, psi, sig_t } => {
                        changed |= drag(ui, c, "c [kPa]", 1.0, 0.0..=1e6, "");
                        changed |= drag(ui, phi, "phi [deg]", 0.5, 0.0..=89.0, "");
                        *psi = psi.min(*phi);
                        changed |= drag(ui, psi, "psi [deg]", 0.5, 0.0..=*phi, "");
                        changed |= drag(ui, sig_t, "Tension [kPa]", 1.0, 0.0..=1e6, "");
                    }
                    ResidualStrength::HoekBrown { gsi } => {
                        changed |= drag(ui, gsi, "GSI", 0.5, 1.0..=100.0, "");
                    }
                }
                let tip = "Plastic strain at which only this strength is left. 0 is brittle.";
                changed |= drag(ui, &mut r.strain, "at strain", 0.001, 0.0..=1.0, tip);
            });
        }
    }

    let varies = matches!(
        mat.params,
        ConstitutiveParams::ModifiedCamClay { .. }
            | ConstitutiveParams::HardeningSoil { .. }
            | ConstitutiveParams::SoftSoil { .. }
    );
    if !varies {
        let mut gone = None;
        for (i, set) in mat.joint_sets.iter_mut().enumerate() {
            ui.horizontal(|ui| {
                ui.label(format!("Joint set {}", i + 1));
                let tip = "Direction of the joints, counterclockwise from the x axis";
                changed |= drag(ui, &mut set.angle, "Angle [deg]", 1.0, -180.0..=180.0, tip);
                changed |= drag(ui, &mut set.c, "c [kPa]", 1.0, 0.0..=1e6, "");
                changed |= drag(ui, &mut set.phi, "phi [deg]", 0.5, 0.0..=89.0, "");
                set.psi = set.psi.min(set.phi);
                changed |= drag(ui, &mut set.psi, "psi [deg]", 0.5, 0.0..=set.phi, "");
                changed |= drag(ui, &mut set.sig_t, "Tension [kPa]", 1.0, 0.0..=1e6, "");
                if ui.small_button("x").clicked() {
                    gone = Some(i);
                }
            });
        }
        if let Some(i) = gone {
            mat.joint_sets.remove(i);
            changed = true;
        }
        let tip = "Close parallel joints everywhere in this material (ubiquitous joints)";
        if ui.button("+ Joint set").on_hover_text(tip).clicked() {
            mat.joint_sets.push(JointSet { angle: 0.0, c: 10.0, phi: 25.0, psi: 0.0, sig_t: 0.0 });
            changed = true;
        }
    }
    if let Err(e) = tensolyth_fem::build_material(mat, 1e-6) {
        ui.colored_label(egui::Color32::LIGHT_RED, e.to_string());
    }
    changed
}

/// Law and strength of an interface.
pub fn show_interface_law(ui: &mut Ui, tag: &str, iface: &mut InterfaceSpec) -> bool {
    let mut changed = false;
    let before = iface.law;
    let name = |law| match law {
        InterfaceLaw::Goodman => "Coulomb",
        InterfaceLaw::BartonBandis => "Barton-Bandis",
        InterfaceLaw::UnilateralNormal => "Contact only",
    };
    if before == InterfaceLaw::UnilateralNormal {
        ui.label(name(before));
        return false;
    }
    egui::ComboBox::from_id_salt(("interface_law", tag))
        .width(105.0)
        .selected_text(name(before))
        .show_ui(ui, |ui| {
            for law in [InterfaceLaw::Goodman, InterfaceLaw::BartonBandis] {
                ui.selectable_value(&mut iface.law, law, name(law));
            }
        });
    if iface.law != before {
        changed = true;
        if iface.law == InterfaceLaw::BartonBandis {
            let ks = if iface.ks > 0.0 { iface.ks } else { iface.kn.max(1e5) * 0.1 };
            let rough = InterfaceSpec::barton_bandis(tag, iface.kn.max(1.0), ks, 8.0, 5e4, 28.0);
            *iface = InterfaceSpec { impermeable: iface.impermeable, ..rough };
        } else {
            (iface.jrc, iface.jcs) = (0.0, 0.0);
        }
    }
    changed |= drag(ui, &mut iface.kn, "kn", 1e4, STIFFNESS, "[kPa/m]");
    changed |= drag(ui, &mut iface.ks, "ks", 1e4, STIFFNESS, "[kPa/m]");
    if iface.law == InterfaceLaw::BartonBandis {
        changed |= drag(ui, &mut iface.jrc, "JRC", 0.1, 0.0..=20.0, "Joint roughness coefficient");
        changed |= drag(ui, &mut iface.jcs, "JCS", 500.0, 1.0..=1e6, "Strength of the walls [kPa]");
        changed |= drag(ui, &mut iface.phi, "phi_r", 0.5, 1.0..=69.0, "Residual friction [deg]");
        return changed;
    }
    changed |= drag(ui, &mut iface.c, "c", 1.0, 0.0..=1e6, "[kPa]");
    changed |= drag(ui, &mut iface.phi, "phi", 0.5, 0.0..=89.0, "[deg]");
    iface.psi = iface.psi.min(iface.phi);
    changed |= drag(ui, &mut iface.psi, "psi", 0.5, 0.0..=iface.phi, "[deg]");
    changed |= drag(ui, &mut iface.sig_t, "tension", 1.0, 0.0..=1e6, "[kPa]");
    changed
}
