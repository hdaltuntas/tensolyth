//! TensoLyth L0 core: units, enumerations, and error types.
//!
//! Conventions:
//! - Units: kN, m, kPa, s. Axisymmetric quantities are per radian (x = r, y = z).
//! - Core sign convention: tension positive, stress `[sxx, syy, szz, txy]`,
//!   engineering shear strain `[exx, eyy, ezz, gxy]`.

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Standard unit weight of water in kN/m^3.
pub const GAMMA_W: f64 = 9.81;

/// Standard gravitational acceleration in m/s^2.
pub const GRAVITY: f64 = 9.81;

/// Element type codes. Stable numeric discriminants for serialization.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[repr(u8)]
pub enum ElemType {
    T3 = 1,
    T6 = 2,
    Q4 = 3,
    Q8 = 4,
    Beam2 = 10,
    Bar2 = 20,
    Iface4 = 30,
    Iface6 = 31,
    Bond4 = 40,
    Tendon3 = 41,
}

impl ElemType {
    /// Number of nodes per element.
    pub const fn nen(self) -> usize {
        match self {
            ElemType::T3 => 3,
            ElemType::T6 => 6,
            ElemType::Q4 => 4,
            ElemType::Q8 => 8,
            ElemType::Beam2 => 2,
            ElemType::Bar2 => 2,
            ElemType::Iface4 => 4,
            ElemType::Iface6 => 6,
            ElemType::Bond4 => 4,
            ElemType::Tendon3 => 3,
        }
    }

    /// Number of nodes on a boundary edge for continuum elements.
    pub const fn nodes_per_edge(self) -> usize {
        match self {
            ElemType::T6 | ElemType::Q8 => 3,
            _ => 2,
        }
    }

    /// True for 2D continuum solid elements.
    pub const fn is_continuum(self) -> bool {
        matches!(self, ElemType::T3 | ElemType::T6 | ElemType::Q4 | ElemType::Q8)
    }

    /// True for zero-thickness interface elements.
    pub const fn is_interface(self) -> bool {
        matches!(self, ElemType::Iface4 | ElemType::Iface6)
    }

    /// True for quadratic continuum elements.
    pub const fn is_quadratic(self) -> bool {
        matches!(self, ElemType::T6 | ElemType::Q8)
    }

    /// VTK cell type ID for VTU export. The faces of an interface touch, so it is a line.
    pub const fn vtk_type(self) -> u8 {
        match self {
            ElemType::T3 => 5,
            ElemType::T6 => 22,
            ElemType::Q4 => 9,
            ElemType::Q8 => 23,
            ElemType::Beam2
            | ElemType::Bar2
            | ElemType::Bond4
            | ElemType::Tendon3
            | ElemType::Iface4 => 3,
            ElemType::Iface6 => 21,
        }
    }
}

/// 2D continuum formulation type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Analysis {
    PlaneStrain,
    Axisymmetric,
}

/// Drainage formulation for geotechnical materials.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum Drainage {
    #[serde(rename = "drained")]
    #[default]
    Drained,
    #[serde(rename = "A")]
    UndrainedA,
    #[serde(rename = "B")]
    UndrainedB,
    #[serde(rename = "C")]
    UndrainedC,
}

/// Gauss point plastic state flag.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
#[derive(Default)]
pub enum PlasticFlag {
    #[default]
    Elastic = 0,
    Shear = 1,
    Tension = 2,
    Apex = 3,
}

/// Unified error type for TensoLyth.
#[derive(Debug, Error)]
pub enum TensoLythError {
    #[error("model error: {0}")]
    Model(String),
    #[error("mesh error: {0}")]
    Mesh(String),
    #[error("material integration error: {0}")]
    MaterialIntegration(String),
    #[error("singular system error: {0}")]
    SingularSystem(String),
    #[error("convergence error: {0}")]
    Convergence(String),
    /// The heads found no solution, which says nothing about the strength of the ground.
    #[error("seepage error: {0}")]
    Seepage(String),
    #[error("solver cancelled")]
    Cancelled,
    #[error("I/O error: {0}")]
    Io(String),
    #[error("CAD error: {0}")]
    Cad(String),
    #[error("not supported: {0}")]
    NotSupported(String),
}

pub type Result<T> = std::result::Result<T, TensoLythError>;

/// 2D stress vector `[sxx, syy, szz, txy]` (tension positive).
pub type Stress4 = [f64; 4];

/// 2D strain vector `[exx, eyy, ezz, gxy]` (engineering shear strain).
pub type Strain4 = [f64; 4];

/// 4x4 constitutive tangent matrix (row-major).
pub type Tangent4 = [[f64; 4]; 4];

#[cfg(test)]
mod tests {
    use super::*;

    const ALL: [ElemType; 10] = [
        ElemType::T3,
        ElemType::T6,
        ElemType::Q4,
        ElemType::Q8,
        ElemType::Beam2,
        ElemType::Bar2,
        ElemType::Iface4,
        ElemType::Iface6,
        ElemType::Bond4,
        ElemType::Tendon3,
    ];

    #[test]
    fn element_kinds_agree_with_their_node_counts() {
        for e in ALL {
            assert!(!(e.is_continuum() && e.is_interface()));
            assert_eq!(e.is_quadratic(), e.is_continuum() && e.nodes_per_edge() == 3, "{e:?}");
            let corners = if e.is_quadratic() { e.nen() / 2 } else { e.nen() };
            assert!(!e.is_continuum() || matches!(corners, 3 | 4), "{e:?}");
        }
        assert_eq!(ALL.iter().filter(|e| e.is_interface()).count(), 2);
    }

    /// Names in project files must not change.
    #[test]
    fn names_in_files_are_stable() {
        let text = |v: serde_json::Result<String>| v.unwrap();
        assert_eq!(text(serde_json::to_string(&ALL[..2])), r#"["T3","T6"]"#);
        assert_eq!(text(serde_json::to_string(&Analysis::PlaneStrain)), r#""plane_strain""#);
        let drainage =
            [Drainage::Drained, Drainage::UndrainedA, Drainage::UndrainedB, Drainage::UndrainedC];
        assert_eq!(text(serde_json::to_string(&drainage)), r#"["drained","A","B","C"]"#);
        let back: [Drainage; 4] = serde_json::from_str(r#"["drained","A","B","C"]"#).unwrap();
        assert_eq!(back, drainage);
    }

    #[test]
    fn errors_name_their_source() {
        assert_eq!(TensoLythError::Mesh("flat".into()).to_string(), "mesh error: flat");
        assert_eq!(TensoLythError::Cancelled.to_string(), "solver cancelled");
    }
}
