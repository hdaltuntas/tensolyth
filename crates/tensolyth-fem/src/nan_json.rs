//! Reading numbers that JSON writes as `null` because they are not finite.
//!
//! Nodes without displacement or head hold `NaN`, which serde_json saves as `null` but does not
//! accept back.

use serde::{Deserialize, Deserializer};

fn number(v: Option<f64>) -> f64 {
    v.unwrap_or(f64::NAN)
}

pub fn value<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
    Option::<f64>::deserialize(d).map(number)
}

pub fn pairs<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<[f64; 2]>, D::Error> {
    let v = Vec::<[Option<f64>; 2]>::deserialize(d)?;
    Ok(v.into_iter().map(|p| p.map(number)).collect())
}

pub fn optional_list<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Vec<f64>>, D::Error> {
    let v = Option::<Vec<Option<f64>>>::deserialize(d)?;
    Ok(v.map(|v| v.into_iter().map(number).collect()))
}
