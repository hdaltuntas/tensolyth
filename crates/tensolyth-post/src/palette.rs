//! Colour scales for contours.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Palette {
    Turbo,
    Viridis,
    Coolwarm,
    Blues,
    Jet,
}

impl Palette {
    pub const ALL: [Self; 5] = [
        Self::Turbo,
        Self::Viridis,
        Self::Coolwarm,
        Self::Blues,
        Self::Jet,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Turbo => "Turbo",
            Self::Viridis => "Viridis",
            Self::Coolwarm => "Coolwarm",
            Self::Blues => "Blues",
            Self::Jet => "Jet (classic RS2)",
        }
    }

    /// Colour at `t` from 0 (lowest value) to 1.
    pub fn color(self, t: f64) -> [u8; 3] {
        let t = t.clamp(0.0, 1.0);
        let rgb = |c: [f64; 3]| {
            c.map(|v| (255.0 * v.clamp(0.0, 1.0)).round() as u8)
        };
        match self {
            // Polynomial fit published with the palette (Mikhailov, Google, 2019).
            Self::Turbo => rgb([
                [0.13572138, 4.6153926, -42.66032258, 132.13108234, -152.94239396, 59.28637943],
                [0.09140261, 2.19418839, 4.84296658, -14.18503333, 4.27729857, 2.82956604],
                [0.1066733, 12.64194608, -60.58204836, 110.36276771, -89.90310912, 27.34824973],
            ]
            .map(|c| c.iter().rev().fold(0.0, |sum, k| sum * t + k))),
            Self::Jet => rgb([3.0, 2.0, 1.0].map(|c| 1.5 - (4.0 * t - c).abs())),
            Self::Viridis => between(
                &[
                    0x440154, 0x482878, 0x3e4989, 0x31688e, 0x26828e, 0x1f9e89, 0x35b779, 0x6ece58,
                    0xb5de2b, 0xfde725,
                ],
                t,
            ),
            Self::Coolwarm => between(
                &[
                    0x3b4cc0, 0x5977e3, 0x7b9ff9, 0xaac7fd, 0xdddddd, 0xf7b799, 0xee8468, 0xd65244,
                    0xb40426,
                ],
                t,
            ),
            Self::Blues => between(
                &[
                    0xf7fbff, 0xdeebf7, 0xc6dbef, 0x9ecae1, 0x6baed6, 0x4292c6, 0x2171b5, 0x08519c,
                    0x08306b,
                ],
                t,
            ),
        }
    }
}

/// Colour between evenly spaced `0xRRGGBB` stops.
fn between(stops: &[u32], t: f64) -> [u8; 3] {
    let x = t * (stops.len() - 1) as f64;
    let i = (x as usize).min(stops.len() - 2);
    let mix = |shift: u32| {
        let c = |s: u32| f64::from((s >> shift) & 0xff);
        (c(stops[i]) + (x - i as f64) * (c(stops[i + 1]) - c(stops[i]))).round() as u8
    };
    [mix(16), mix(8), mix(0)]
}
