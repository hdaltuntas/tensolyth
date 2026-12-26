//! Support capacity: the axial force, moment, and shear that a liner section can carry, and how
//! close the liner of a stage comes to it.
//!
//! Sections stay elastic up to failure. Concrete fails when the stress at an extreme fibre (M-N)
//! or a principal stress in the middle (V-N) reaches its compressive or tensile strength, as in
//! Carranza-Torres & Diederichs (2009). Steel fails at the von Mises stress of its yield strength.

use tensolyth_core::ElemType;
use tensolyth_fem::StageResult;
use tensolyth_model::{ConcreteSection, LinerSection, Model, SteelSection};

/// Safety factors that envelopes are drawn for.
pub const SAFETY_FACTORS: [f64; 4] = [1.0, 1.2, 1.5, 2.0];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SectionPart {
    /// Forces per metre of tunnel or wall.
    Concrete,
    /// Forces per rib, bar group, or pile.
    Steel,
}

/// A symmetric section of one material. Axial forces are positive in compression here.
#[derive(Debug, Clone)]
pub struct Strength {
    area: f64,
    /// Moment over the stress it causes at the extreme fibres.
    modulus: f64,
    /// Shear force over the largest shear stress it causes.
    shear_area: f64,
    compressive: f64,
    tensile: f64,
    steel: bool,
}

impl Strength {
    /// `cured` is the share of the final stiffness that shotcrete has reached. Its strengths follow
    /// from the usual relations E ~ sqrt(fc) and ft ~ sqrt(fc).
    pub fn concrete(c: &ConcreteSection, cured: f64) -> Self {
        Self {
            area: c.thickness,
            modulus: c.thickness * c.thickness / 6.0,
            // The largest shear stress in a rectangle is 1.5 times the mean.
            shear_area: c.thickness / 1.5,
            compressive: c.compressive * cured * cured,
            tensile: c.tensile * cured,
            steel: false,
        }
    }

    pub fn steel(s: &SteelSection) -> Self {
        Self {
            area: s.area,
            modulus: 2.0 * s.inertia / s.height,
            shear_area: s.shear_area,
            compressive: s.yield_strength,
            tensile: s.yield_strength,
            steel: true,
        }
    }

    pub fn carries_shear(&self) -> bool {
        self.shear_area > 0.0
    }

    /// Safety factor under axial force and moment.
    pub fn factor_mn(&self, n: f64, m: f64) -> f64 {
        let (axial, bending) = (n / self.area, m.abs() / self.modulus);
        self.factor(bending + axial, bending - axial)
    }

    /// Safety factor under axial force and shear.
    pub fn factor_vn(&self, n: f64, v: f64) -> f64 {
        let axial = n / self.area;
        let shear = if v == 0.0 { 0.0 } else { v / self.shear_area };
        if self.steel {
            return self.compressive / (axial * axial + 3.0 * shear * shear).sqrt();
        }
        let radius = (0.5 * axial).hypot(shear);
        self.factor(radius + 0.5 * axial, radius - 0.5 * axial)
    }

    /// Safety factor for the largest compressive and the largest tensile stress.
    fn factor(&self, compression: f64, tension: f64) -> f64 {
        let part = |strength: f64, stress: f64| {
            if stress > 0.0 {
                strength / stress
            } else {
                f64::INFINITY
            }
        };
        part(self.compressive, compression).min(part(self.tensile, tension))
    }

    /// Closed line of `[M, N]` with this safety factor.
    pub fn envelope_mn(&self, factor: f64) -> Vec<[f64; 2]> {
        let (fc, ft) = (self.compressive / factor, self.tensile / factor);
        let (n, m) = (0.5 * (fc - ft) * self.area, 0.5 * (fc + ft) * self.modulus);
        let (top, bottom) = ([0.0, fc * self.area], [0.0, -ft * self.area]);
        vec![top, [m, n], bottom, [-m, n], top]
    }

    /// Closed line of `[V, N]` with this safety factor.
    pub fn envelope_vn(&self, factor: f64) -> Vec<[f64; 2]> {
        const STEPS: usize = 60;
        let (fc, ft) = (self.compressive / factor, self.tensile / factor);
        let half: Vec<[f64; 2]> = (0..=STEPS)
            .map(|i| {
                // Closer together at both ends, where the line turns.
                let t = 0.5 - 0.5 * (std::f64::consts::PI * i as f64 / STEPS as f64).cos();
                let axial = fc - t * (fc + ft);
                let square = if self.steel {
                    (fc * fc - axial * axial) / 3.0
                } else {
                    (fc * (fc - axial)).min(ft * (ft + axial))
                };
                [square.max(0.0).sqrt() * self.shear_area, axial * self.area]
            })
            .collect();
        let back = half.iter().rev().map(|&[v, n]| [-v, n]);
        half.iter().copied().chain(back).collect()
    }
}

/// Forces of a section part at one end of a liner element, compression positive.
#[derive(Debug, Clone, Copy)]
pub struct CapacityPoint {
    pub node: usize,
    pub n: f64,
    pub v: f64,
    pub m: f64,
    pub factor_mn: f64,
    /// Axial force that goes with `v` in V-N. It differs from `n` where the steel is off the middle
    /// and the worse side for shear is not the one for bending.
    pub n_vn: f64,
    /// Infinite where the part carries no shear.
    pub factor_vn: f64,
}

#[derive(Debug, Clone)]
pub struct SupportCapacity {
    pub strength: Strength,
    pub points: Vec<CapacityPoint>,
}

impl SupportCapacity {
    /// Smallest safety factors, for M-N and for V-N.
    pub fn smallest(&self) -> [f64; 2] {
        let least =
            |f: fn(&CapacityPoint) -> f64| self.points.iter().map(f).fold(f64::INFINITY, f64::min);
        [least(|p| p.factor_mn), least(|p| p.factor_vn)]
    }
}

/// Share of the section forces `[n, v, m]` that goes to one part. Steel off the middle may be
/// closer to either face, which `side` (1 or -1) decides.
fn share(
    section: &LinerSection,
    part: SectionPart,
    cured: f64,
    side: f64,
    f: [f64; 3],
) -> [f64; 3] {
    let concrete = section.concrete.as_ref();
    let concrete =
        concrete.map_or([0.0; 2], |c| [c.thickness, c.inertia()].map(|v| c.e * cured * v));
    let steel = section.steel.as_ref();
    let bars = steel.map_or([0.0; 2], |s| [s.area, s.inertia].map(|v| s.e * v / s.spacing));
    let (offset, spacing) = steel.map_or((0.0, 1.0), |s| (side * s.offset, s.spacing));
    let ea = concrete[0] + bars[0];
    let ei = concrete[1] + bars[1] + concrete[0] * bars[0] / ea * offset * offset;
    let [n, v, m] = f;
    let (strain, curvature) = (n / ea, m / ei);
    let center = offset * bars[0] / ea;
    // Steel without a shear area leaves the shear to the concrete.
    let steel_shear = match steel {
        Some(s) if s.shear_area > 0.0 || section.concrete.is_none() => {
            bars[1] / (concrete[1] + bars[1])
        }
        _ => 0.0,
    };
    match part {
        SectionPart::Concrete => [
            concrete[0] * (strain - curvature * center),
            (1.0 - steel_shear) * v,
            concrete[1] * curvature,
        ],
        SectionPart::Steel => [
            spacing * bars[0] * (strain + curvature * (offset - center)),
            spacing * steel_shear * v,
            spacing * bars[1] * curvature,
        ],
    }
}

/// Compare the forces of a liner with the strength of a part of its section in the last of the
/// given stages, which come with their index in the model. Where shotcrete cures, each stage adds
/// its forces in the shares of that stage. `None` if the liner has no such part or no forces.
pub fn support_capacity(
    model: &Model,
    stages: &[(usize, &StageResult)],
    tag: &str,
    part: SectionPart,
) -> Option<SupportCapacity> {
    let liner = model.liners.get(tag)?;
    let section = liner.section.as_ref()?;
    let mut blocks = model.mesh.structural_blocks().map(|(_, b)| b);
    let block = blocks.find(|b| b.etype == ElemType::Beam2 && b.tag.as_deref() == Some(tag))?;
    let &(now, last) = stages.last()?;
    last.beams.get(tag)?;

    let cures = liner.shotcrete_ea > 0.0 || liner.shotcrete_ei > 0.0;
    let cured = |stage: usize| {
        if cures {
            model.shotcrete_percent(tag, stage) / 100.0
        } else {
            1.0
        }
    };
    let strength = match part {
        SectionPart::Concrete => Strength::concrete(section.concrete.as_ref()?, cured(now)),
        SectionPart::Steel => Strength::steel(section.steel.as_ref()?),
    };

    let has_hoop = model.analysis == tensolyth_core::Analysis::Axisymmetric
        && last.beam_hoop.contains_key(tag);
    let mut points = Vec::with_capacity(2 * block.ne());
    for e in 0..block.ne() {
        for end in 0..2 {
            let forces = |side: f64, hoop: bool| {
                let mut sum = [0.0; 3];
                let mut before = [0.0; 3];
                for &(stage, result) in stages {
                    let f = if hoop {
                        let Some(h) = result.beam_hoop.get(tag).and_then(|b| b.get(e)) else {
                            (sum, before) = ([0.0; 3], [0.0; 3]);
                            continue;
                        };
                        [-h[end][0], 0.0, h[end][1]]
                    } else {
                        let Some(f) = result.beams.get(tag).and_then(|b| b.get(e)) else {
                            // A lining that comes back later is a new one.
                            (sum, before) = ([0.0; 3], [0.0; 3]);
                            continue;
                        };
                        // The solver counts tension positive.
                        [-f[end][0], f[end][1], f[end][2]]
                    };
                    let step = [0, 1, 2].map(|k| f[k] - before[k]);
                    let added = share(section, part, cured(stage), side, step);
                    sum = [0, 1, 2].map(|k| sum[k] + added[k]);
                    before = f;
                }
                let [n, v, m] = sum;
                let shear = !hoop && strength.carries_shear();
                CapacityPoint {
                    node: block.elem(e)[end],
                    n,
                    v,
                    m,
                    factor_mn: strength.factor_mn(n, m),
                    n_vn: n,
                    factor_vn: if shear { strength.factor_vn(n, v) } else { f64::INFINITY },
                }
            };
            // The liner does not say which face the steel is closer to, so take the worse case, for
            // bending and for shear on their own.
            let (a, b) = (forces(1.0, false), forces(-1.0, false));
            let mut worst = if b.factor_mn < a.factor_mn { b } else { a };
            let shear = if b.factor_vn < a.factor_vn { b } else { a };
            (worst.n_vn, worst.factor_vn) = (shear.n_vn, shear.factor_vn);
            if has_hoop {
                let (ha, hb) = (forces(1.0, true), forces(-1.0, true));
                let h_worst = if hb.factor_mn < ha.factor_mn { hb } else { ha };
                if h_worst.factor_mn < worst.factor_mn {
                    worst.n = h_worst.n;
                    worst.m = h_worst.m;
                    worst.factor_mn = h_worst.factor_mn;
                }
            }
            points.push(worst);
        }
    }
    Some(SupportCapacity { strength, points })
}

#[cfg(test)]
mod tests {
    use super::*;
    use tensolyth_model::LinerSpec;

    fn section() -> LinerSection {
        LinerSection {
            concrete: Some(ConcreteSection {
                thickness: 0.3,
                e: 3e7,
                compressive: 30e3,
                tensile: 3e3,
            }),
            steel: Some(SteelSection {
                e: 2.1e8,
                area: 0.004,
                inertia: 1.5e-5,
                height: 0.14,
                shear_area: 0.0013,
                yield_strength: 275e3,
                spacing: 1.5,
                offset: 0.03,
            }),
        }
    }

    #[test]
    fn envelopes_are_where_the_safety_factor_is_reached() {
        let s = section();
        let concrete = Strength::concrete(s.concrete.as_ref().unwrap(), 1.0);
        for strength in [concrete.clone(), Strength::steel(s.steel.as_ref().unwrap())] {
            for f in SAFETY_FACTORS {
                for w in strength.envelope_mn(f).windows(2) {
                    let [m, n] = [0, 1].map(|k| 0.7 * w[0][k] + 0.3 * w[1][k]);
                    assert!((strength.factor_mn(n, m) / f - 1.0).abs() < 1e-9);
                }
                for [v, n] in strength.envelope_vn(f) {
                    assert!((strength.factor_vn(n, v) / f - 1.0).abs() < 1e-6, "{n} {v}");
                }
            }
        }
        // By hand: 30 MPa on 0.3 m, bending limited by tension, and shear of 1.5 V / A.
        assert!((concrete.envelope_mn(1.0)[0][1] - 9000.0).abs() < 1e-9);
        assert!((concrete.factor_mn(0.0, 3e3 * 0.09 / 6.0) - 1.0).abs() < 1e-12);
        assert!((concrete.factor_vn(0.0, 3e3 * 0.3 / 1.5) - 1.0).abs() < 1e-12);
    }

    /// The side that is worse for bending is not always the one that is worse for shear.
    #[test]
    fn bending_and_shear_each_take_their_worse_side() {
        let mut model = tensolyth_examples::lined_tunnel().unwrap();
        let tag = model.liners.keys().next().unwrap().clone();
        let block = model.mesh.blocks.iter().find(|b| b.tag.as_ref() == Some(&tag)).unwrap();
        let count = block.ne();
        let s = section();
        let liner = model.liners.get_mut(&tag).unwrap();
        liner.section = Some(s.clone());
        (liner.shotcrete_ea, liner.shotcrete_ei) = (0.0, 0.0);
        let mut stage = tensolyth_fem::run_model(&model).unwrap().stages.pop().unwrap();
        let mut differs = 0;
        for n in [-900.0, -200.0, -20.0, 20.0, 200.0] {
            for m in [-60.0, -10.0, 10.0, 60.0] {
                let f = [n, 80.0, m];
                stage.beams.insert(tag.clone(), vec![[f, f]; count]);
                let at = [(0, &stage)];
                for part in [SectionPart::Concrete, SectionPart::Steel] {
                    let got = support_capacity(&model, &at, &tag, part).unwrap();
                    let sides = [1.0, -1.0].map(|side| share(&s, part, 1.0, side, [-n, 80.0, m]));
                    let least = |f: &dyn Fn([f64; 3]) -> f64| f(sides[0]).min(f(sides[1]));
                    let bending = least(&|[n, _, m]| got.strength.factor_mn(n, m));
                    let shear = least(&|[n, v, _]| got.strength.factor_vn(n, v));
                    let p = got.points[0];
                    assert!((p.factor_mn / bending - 1.0).abs() < 1e-12);
                    assert!((p.factor_vn / shear - 1.0).abs() < 1e-12);
                    assert!((got.strength.factor_vn(p.n_vn, p.v) / shear - 1.0).abs() < 1e-12);
                    differs += usize::from(p.n != p.n_vn);
                }
            }
        }
        assert!(differs > 0);
    }

    #[test]
    fn parts_add_up_to_the_section() {
        let s = section();
        let f = [800.0, 60.0, 45.0];
        for side in [1.0, -1.0] {
            let c = share(&s, SectionPart::Concrete, 0.4, side, f);
            let ribs = share(&s, SectionPart::Steel, 0.4, side, f).map(|v| v / 1.5);
            assert!((c[0] + ribs[0] - f[0]).abs() < 1e-9);
            assert!((c[1] + ribs[1] - f[1]).abs() < 1e-9);
            // Moments about the common centroid.
            let ea = [3e7 * 0.4 * 0.3, 2.1e8 * 0.004 / 1.5];
            let center = side * 0.03 * ea[1] / (ea[0] + ea[1]);
            let total = c[2] + ribs[2] - c[0] * center + ribs[0] * (side * 0.03 - center);
            assert!((total - f[2]).abs() < 1e-9, "{total}");
        }
        let [ea, ei] = s.stiffness();
        assert!((ea - (9e6 + 5.6e5)).abs() < 1e-3);
        let expected = 3e7 * 0.027 / 12.0 + 2100.0 + 9e6 * 5.6e5 / ea * 9e-4;
        assert!((ei - expected).abs() < 1e-6);
    }

    #[test]
    fn plain_sections_keep_the_stiffness_of_the_liner() {
        for e in [2.1e8, 3e7] {
            let liner = LinerSpec {
                name: "wall".into(),
                e,
                nu: 0.3,
                a: 0.015,
                i: 2e-4,
                a_s: 0.006,
                unit_weight: 78.0,
                shotcrete_ea: 0.0,
                shotcrete_ei: 0.0,
                initial_capacity_percent: 100.0,
                section: None,
                permeable: false,
                yields_at: None,
                offset: 0.0,
                layer_of: None,
            };
            let s = LinerSection::plain(&liner);
            s.validate().unwrap();
            assert_eq!(s.steel.is_some(), e > 1e8);
            let [ea, ei] = s.stiffness();
            assert!((ea / (e * liner.a) - 1.0).abs() < 1e-9);
            assert!((ei / (e * liner.i) - 1.0).abs() < 1e-9);
        }
    }
}
