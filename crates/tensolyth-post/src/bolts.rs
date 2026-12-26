//! Forces along single bolts and anchors, put together from the elements that model them.

use crate::contact_audit::chains;
use std::collections::BTreeMap;
use tensolyth_core::ElemType;
use tensolyth_fem::StageResult;
use tensolyth_model::Model;

/// Part of a bolt between two mesh nodes. Forces are those of one bolt, not per metre of tunnel
/// or wall, so they compare directly with its capacity.
#[derive(Debug, Clone)]
pub struct BoltSegment {
    pub nodes: [usize; 2],
    /// Distance of its ends from the head.
    pub s: [f64; 2],
    /// Axial force (tension positive) and its limit [kN].
    pub axial: f64,
    pub axial_limit: f64,
    /// Force between bar and grout per length at both ends [kN/m], which adds to the axial force
    /// along `s`. `None` for free parts and in results from older files.
    pub bond: Option<[f64; 2]>,
    /// Largest `bond` at both ends, which grows with the ground pressure for friction bolts.
    pub bond_limit: Option<[f64; 2]>,
    pub grouted: bool,
}

/// How close to its limit something counts as yielding.
const AT_LIMIT: f64 = 1.0 - 1e-6;

impl BoltSegment {
    pub fn yields(&self) -> bool {
        self.axial.abs() >= AT_LIMIT * self.axial_limit
    }

    /// Whether the grout slips along part of the segment.
    pub fn slips(&self) -> bool {
        let (Some(q), Some(limit)) = (self.bond, self.bond_limit) else { return false };
        q.iter().zip(limit).any(|(q, limit)| limit > 0.0 && q.abs() >= AT_LIMIT * limit)
    }
}

/// One bolt or anchor from its head to its end.
#[derive(Debug, Clone)]
pub struct BoltProfile {
    /// Tag of the group, that of the free length for a tieback.
    pub tag: String,
    /// Number within the group, from 1.
    pub number: usize,
    pub segments: Vec<BoltSegment>,
}

impl BoltProfile {
    pub fn label(&self) -> String {
        format!("{} #{}", self.tag, self.number)
    }

    pub fn length(&self) -> f64 {
        self.segments.last().map_or(0.0, |s| s.s[1])
    }
}

/// An element with its nodes in the ground and, where it is grouted, on the bar.
struct Piece<'a> {
    tag: &'a str,
    etype: ElemType,
    element: usize,
    nodes: [usize; 2],
    slip: [usize; 2],
}

/// Every active bolt of a stage.
pub fn bolt_profiles(model: &Model, stage: &StageResult) -> Vec<BoltProfile> {
    let mut grout: Vec<Piece> = Vec::new();
    let mut free: Vec<Piece> = Vec::new();
    // Bars that follow each other, such as those of a geogrid, are one.
    let mut runs: Vec<Vec<Piece>> = Vec::new();
    for (_, b) in model.mesh.structural_blocks() {
        let Some(tag) = b.tag.as_deref().filter(|t| stage.bars.contains_key(*t)) else { continue };
        let mut bars: Vec<Option<Piece>> = Vec::new();
        for element in 0..b.ne() {
            let el = b.elem(element);
            let piece = |nodes, slip| Piece { tag, etype: b.etype, element, nodes, slip };
            match b.etype {
                ElemType::Bond4 => grout.push(piece([el[0], el[1]], [el[2], el[3]])),
                ElemType::Tendon3 => free.push(piece([el[0], el[1]], [usize::MAX, el[2]])),
                ElemType::Bar2 => bars.push(Some(piece([el[0], el[1]], [usize::MAX; 2]))),
                _ => {}
            }
        }
        let ends: Vec<[usize; 2]> = bars.iter().flatten().map(|p| p.nodes).collect();
        let run = |chain: Vec<usize>| chain.into_iter().filter_map(|i| bars[i].take()).collect();
        runs.extend(chains(&ends).into_iter().map(run));
    }

    // Slip nodes belong to one bolt each, so they tell which elements form a bolt.
    let ends: Vec<[usize; 2]> = grout.iter().map(|p| p.slip).collect();
    let mut bonds: Vec<Vec<usize>> = chains(&ends);
    let mut by_end: BTreeMap<usize, usize> = BTreeMap::new();
    for (i, chain) in bonds.iter().enumerate() {
        by_end.insert(ends[chain[0]][0], i);
        by_end.insert(ends[chain[chain.len() - 1]][1], i);
    }

    let mut bolts: Vec<Vec<(&Piece, bool)>> = Vec::new();
    for p in &free {
        let bond = by_end.get(&p.slip[1]).map(|&i| std::mem::take(&mut bonds[i]));
        let bond = bond.unwrap_or_default();
        // The grout is read away from the tendon.
        let reversed = bond.first().is_some_and(|&i| ends[i][0] != p.slip[1]);
        let mut parts: Vec<_> = bond.into_iter().map(|i| (&grout[i], reversed)).collect();
        if reversed {
            parts.reverse();
        }
        parts.insert(0, (p, false));
        bolts.push(parts);
    }
    bolts.extend(runs.iter().map(|run| run.iter().map(|p| (p, false)).collect()));
    let alone = bonds.into_iter().filter(|chain| !chain.is_empty());
    bolts.extend(alone.map(|chain| chain.into_iter().map(|i| (&grout[i], false)).collect()));

    let mut count: BTreeMap<&str, usize> = BTreeMap::new();
    let mut out = Vec::new();
    for parts in bolts {
        let tag = parts[0].0.tag;
        let mut s = 0.0;
        let mut add = |(p, reversed): (&Piece, bool)| {
            let part = segment(model, stage, p, reversed, s)?;
            s = part.s[1];
            Some(part)
        };
        let Some(segments) = parts.into_iter().map(&mut add).collect() else { continue };
        let number = count.entry(tag).or_insert(0);
        *number += 1;
        out.push(BoltProfile { tag: tag.into(), number: *number, segments });
    }
    out
}

fn segment(
    model: &Model,
    stage: &StageResult,
    p: &Piece,
    reversed: bool,
    start: f64,
) -> Option<BoltSegment> {
    let spec = model.bolts.get(p.tag)?;
    let spacing = spec.spacing_out_of_plane;
    let [a, b] = p.nodes.map(|n| model.mesh.coords[n]);
    let grouted = p.etype == ElemType::Bond4;
    let bond = stage.bonds.get(p.tag).filter(|_| grouted).and_then(|q| q.get(p.element));
    let mut bond = bond.map(|q| q.map(|v| v * spacing));
    // Older files have no limits of their own; those of plain grout are the same everywhere.
    let limit = stage.bond_limits.get(p.tag).and_then(|l| l.get(p.element));
    let limit = limit.map(|l| l.map(|v| v * spacing));
    let mut limit = limit.or(spec.bond.as_ref().map(|b| [b.strength; 2])).filter(|_| grouted);
    let mut nodes = p.nodes;
    if reversed {
        nodes.reverse();
        limit = limit.map(|[a, b]| [b, a]);
        // Read the other way, a force towards the start is one towards the end.
        bond = bond.map(|q| [-q[1], -q[0]]);
    }
    Some(BoltSegment {
        nodes,
        s: [start, start + (b[0] - a[0]).hypot(b[1] - a[1])],
        axial: stage.bars.get(p.tag)?.get(p.element)? * spacing,
        axial_limit: spec.t_yield,
        bond,
        bond_limit: limit,
        grouted,
    })
}
