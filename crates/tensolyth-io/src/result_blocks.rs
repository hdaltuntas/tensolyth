//! The large number arrays of results as a binary member of a project archive.
//!
//! JSON takes long to read and write for them and more than twice the space. The rest of a result
//! stays in JSON, where these arrays are left empty. Layout, little endian:
//!
//! - `TLRB`, version (`u32`), number of stages (`u32`)
//! - for each stage, the number of arrays (`u32`) and the arrays
//! - for each array, its name (`u8` length, UTF-8), bytes per number (`u8`), numbers per entry
//!   (`u8`), number of lists (`u32`), entries in each list (`u64`), and the numbers
//!
//! The bytes of the numbers are sorted by their place in the number, all first bytes first, which
//! lets Deflate find what neighbouring values have in common.

use tensolyth_core::{PlasticFlag, Result, TensoLythError};
use tensolyth_fem::{SolveResult, StageResult};

const MAGIC: &[u8; 4] = b"TLRB";
const VERSION: u32 = 1;

fn broken(what: &str) -> TensoLythError {
    TensoLythError::Io(format!("binary results are damaged: {what}"))
}

/// The result without the arrays that `encode` writes.
pub fn without_arrays(result: &SolveResult) -> SolveResult {
    let stage = |s: &StageResult| StageResult {
        name: s.name.clone(),
        u: Vec::new(),
        rz: Vec::new(),
        reactions: Vec::new(),
        stress: Vec::new(),
        plastic: Vec::new(),
        eps_p: Vec::new(),
        pore: Vec::new(),
        excess_pore: Vec::new(),
        strain: Vec::new(),
        strength_factor: Vec::new(),
        total_stress_regions: s.total_stress_regions.clone(),
        head: None,
        beams: s.beams.clone(),
        beam_hoop: s.beam_hoop.clone(),
        bars: s.bars.clone(),
        interfaces: s.interfaces.clone(),
        bonds: s.bonds.clone(),
        interface_plastic: s.interface_plastic.clone(),
        active_regions: s.active_regions.clone(),
        active_structures: s.active_structures.clone(),
        steps: s.steps,
        iterations: s.iterations,
        time: s.time,
        time_steps: s.time_steps.clone(),
        springs: s.springs.clone(),
        beam_plastic: s.beam_plastic.clone(),
        bond_limits: s.bond_limits.clone(),
        dynamic: s.dynamic.clone(),
    };
    SolveResult { stages: result.stages.iter().map(stage).collect() }
}

#[derive(Default)]
struct Arrays {
    count: u32,
    bytes: Vec<u8>,
}

impl Arrays {
    fn header(
        &mut self,
        name: &str,
        size: u8,
        width: u8,
        lists: impl ExactSizeIterator<Item = usize>,
    ) {
        self.count += 1;
        self.bytes.push(name.len() as u8);
        self.bytes.extend(name.as_bytes());
        self.bytes.extend([size, width]);
        self.bytes.extend((lists.len() as u32).to_le_bytes());
        lists.for_each(|n| self.bytes.extend((n as u64).to_le_bytes()));
    }

    fn numbers<const N: usize>(&mut self, name: &str, lists: &[&[[f64; N]]]) {
        self.header(name, 8, N as u8, lists.iter().map(|l| l.len()));
        let start = self.bytes.len();
        let count: usize = lists.iter().map(|l| N * l.len()).sum();
        self.bytes.resize(start + 8 * count, 0);
        let out = &mut self.bytes[start..];
        for (i, v) in lists.iter().flat_map(|l| l.iter()).flatten().enumerate() {
            for (k, byte) in v.to_le_bytes().into_iter().enumerate() {
                out[k * count + i] = byte;
            }
        }
    }

    fn scalars(&mut self, name: &str, lists: &[Vec<f64>]) {
        let lists: Vec<&[[f64; 1]]> = lists.iter().map(|l| l.as_chunks().0).collect();
        self.numbers(name, &lists);
    }

    fn flags(&mut self, name: &str, lists: &[Vec<PlasticFlag>]) {
        self.header(name, 1, 1, lists.iter().map(Vec::len));
        self.bytes.extend(lists.iter().flatten().map(|&f| f as u8));
    }
}

fn slices<T>(lists: &[Vec<T>]) -> Vec<&[T]> {
    lists.iter().map(Vec::as_slice).collect()
}

pub fn encode(result: &SolveResult) -> Vec<u8> {
    let mut out = MAGIC.to_vec();
    out.extend(VERSION.to_le_bytes());
    out.extend((result.stages.len() as u32).to_le_bytes());
    for s in &result.stages {
        let mut a = Arrays::default();
        a.numbers("u", &[&s.u]);
        a.numbers("rz", &[s.rz.as_chunks::<1>().0]);
        a.numbers("reactions", &[&s.reactions]);
        a.numbers("stress", &slices(&s.stress));
        a.flags("plastic", &s.plastic);
        a.scalars("eps_p", &s.eps_p);
        a.scalars("pore", &s.pore);
        a.scalars("excess_pore", &s.excess_pore);
        a.numbers("strain", &slices(&s.strain));
        a.scalars("strength_factor", &s.strength_factor);
        if let Some(head) = &s.head {
            a.numbers("head", &[head.as_chunks::<1>().0]);
        }
        out.extend(a.count.to_le_bytes());
        out.extend(a.bytes);
    }
    out
}

struct Reader<'a>(&'a [u8]);

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let (part, rest) = self.0.split_at_checked(n).ok_or_else(|| broken("they end too soon"))?;
        self.0 = rest;
        Ok(part)
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        self.take(N)?.try_into().map_err(|_| broken("they end too soon"))
    }

    fn u32(&mut self) -> Result<usize> {
        Ok(u32::from_le_bytes(self.array()?) as usize)
    }
}

/// An array as it is in the file.
struct Stored<'a> {
    size: usize,
    width: usize,
    lists: Vec<usize>,
    bytes: &'a [u8],
}

impl Stored<'_> {
    fn numbers<const N: usize>(&self) -> Result<Vec<Vec<[f64; N]>>> {
        if (self.size, self.width) != (8, N) {
            return Err(broken("an array has another shape than expected"));
        }
        let count = self.bytes.len() / 8;
        let number =
            |i: usize| f64::from_le_bytes(std::array::from_fn(|k| self.bytes[k * count + i]));
        let mut at = 0;
        let list = |&n: &usize| {
            let list = (0..n).map(|e| std::array::from_fn(|c| number(at + e * N + c))).collect();
            at += n * N;
            list
        };
        Ok(self.lists.iter().map(list).collect())
    }

    fn one_list<const N: usize>(&self) -> Result<Vec<[f64; N]>> {
        let mut lists = self.numbers()?;
        match lists.len() {
            1 => Ok(lists.remove(0)),
            _ => Err(broken("an array has another shape than expected")),
        }
    }

    fn scalars(&self) -> Result<Vec<Vec<f64>>> {
        Ok(self.numbers::<1>()?.into_iter().map(|l| l.into_iter().flatten().collect()).collect())
    }

    fn flags(&self) -> Result<Vec<Vec<PlasticFlag>>> {
        if (self.size, self.width) != (1, 1) {
            return Err(broken("an array has another shape than expected"));
        }
        let flag = |b: &u8| match b {
            0 => Ok(PlasticFlag::Elastic),
            1 => Ok(PlasticFlag::Shear),
            2 => Ok(PlasticFlag::Tension),
            3 => Ok(PlasticFlag::Apex),
            _ => Err(broken("unknown plastic flag")),
        };
        let mut bytes = self.bytes;
        let list = |&n: &usize| {
            let (part, rest) = bytes.split_at(n);
            bytes = rest;
            part.iter().map(flag).collect()
        };
        self.lists.iter().map(list).collect()
    }
}

/// Put the arrays back into a result read from JSON.
pub fn decode(bytes: &[u8], result: &mut SolveResult) -> Result<()> {
    let mut r = Reader(bytes);
    if &r.array::<4>()? != MAGIC {
        return Err(broken("they do not start as they should"));
    }
    if r.u32()? as u32 > VERSION {
        return Err(TensoLythError::Io(
            "the results were saved by a newer version of TensoLyth".into(),
        ));
    }
    if r.u32()? != result.stages.len() {
        return Err(broken("the number of stages differs"));
    }
    for s in &mut result.stages {
        for _ in 0..r.u32()? {
            let [length] = r.array()?;
            let name = r.take(length as usize)?;
            let [size, width] = r.array()?.map(usize::from);
            let count = r.u32()?;
            let lengths = r.take(count.checked_mul(8).ok_or_else(|| broken("too many lists"))?)?;
            let lists: Vec<usize> = lengths
                .as_chunks()
                .0
                .iter()
                .map(|&b| {
                    usize::try_from(u64::from_le_bytes(b)).map_err(|_| broken("a list is too long"))
                })
                .collect::<Result<_>>()?;
            let entries = lists.iter().try_fold(0_usize, |sum, &n| sum.checked_add(n));
            let total = entries.and_then(|n| n.checked_mul(size * width));
            let bytes = r.take(total.ok_or_else(|| broken("a list is too long"))?)?;
            let a = Stored { size, width, lists, bytes };
            match name {
                b"u" => s.u = a.one_list()?,
                b"rz" => s.rz = a.one_list::<1>()?.into_iter().flatten().collect(),
                b"reactions" => s.reactions = a.one_list()?,
                b"stress" => s.stress = a.numbers()?,
                b"plastic" => s.plastic = a.flags()?,
                b"eps_p" => s.eps_p = a.scalars()?,
                b"pore" => s.pore = a.scalars()?,
                b"excess_pore" => s.excess_pore = a.scalars()?,
                b"strain" => s.strain = a.numbers()?,
                b"strength_factor" => s.strength_factor = a.scalars()?,
                b"head" => s.head = Some(a.one_list::<1>()?.into_iter().flatten().collect()),
                // From a version that keeps more.
                _ => {}
            }
        }
    }
    Ok(())
}
