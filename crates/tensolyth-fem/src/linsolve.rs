//! High-performance sparse direct linear solver powered by `faer` (COLAMD + supernodal/simplicial
//! parallel sparse LU) and `rayon`, with Ruiz two-sided diagonal equilibration, symbolic pattern
//! caching across Newton/Picard iterations, and Hager-Higham 1-norm singularity detection.

use faer::linalg::solvers::Solve;
use faer::sparse::linalg::solvers::{Lu, SymbolicLu};
use faer::sparse::{SparseColMatRef, SymbolicSparseColMatRef};
use faer::Mat;
use rayon::prelude::*;
use tensolyth_core::{Result, TensoLythError};

/// Reciprocal 1-norm condition threshold on the Ruiz-equilibrated matrix.
const RCOND_TOL: f64 = 1e-12;

/// Number of Ruiz two-sided infinity-norm equilibration sweeps.
const RUIZ_PASSES: usize = 3;

/// Triplet sparse matrix builder (0-indexed).
#[derive(Debug, Clone)]
pub struct SparseBuilder {
    pub n: usize,
    pub rows: Vec<usize>,
    pub cols: Vec<usize>,
    pub vals: Vec<f64>,
}

impl SparseBuilder {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            rows: Vec::new(),
            cols: Vec::new(),
            vals: Vec::new(),
        }
    }

    pub fn with_capacity(n: usize, cap: usize) -> Self {
        Self {
            n,
            rows: Vec::with_capacity(cap),
            cols: Vec::with_capacity(cap),
            vals: Vec::with_capacity(cap),
        }
    }

    #[inline]
    pub fn add(&mut self, r: usize, c: usize, v: f64) {
        if v != 0.0 {
            self.rows.push(r);
            self.cols.push(c);
            self.vals.push(v);
        }
    }

    /// Assemble into Compressed Sparse Column (CSC) format with sorted unique row indices.
    pub fn to_csc(&self) -> Result<CscMatrix> {
        let n = self.n;
        if n == 0 {
            return Ok(CscMatrix {
                n: 0,
                col_ptr: vec![0],
                row_idx: Vec::new(),
                values: Vec::new(),
            });
        }

        let all_finite = if self.vals.len() >= 4096 {
            self.vals.par_iter().all(|v| v.is_finite())
        } else {
            self.vals.iter().all(|v| v.is_finite())
        };
        if !all_finite {
            return Err(TensoLythError::SingularSystem(
                "matrix contains NaN or Inf entry".into(),
            ));
        }

        let mut col_entries: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for ((&r, &c), &v) in self.rows.iter().zip(&self.cols).zip(&self.vals) {
            if r < n && c < n {
                col_entries[c].push((r, v));
            }
        }

        let compress_col = |entries: &mut Vec<(usize, f64)>| {
            if entries.is_empty() {
                return;
            }
            entries.sort_unstable_by_key(|&(r, _)| r);
            let mut write = 0usize;
            let mut read = 0usize;
            while read < entries.len() {
                let r = entries[read].0;
                let mut sum = entries[read].1;
                read += 1;
                while read < entries.len() && entries[read].0 == r {
                    sum += entries[read].1;
                    read += 1;
                }
                if sum != 0.0 {
                    entries[write] = (r, sum);
                    write += 1;
                }
            }
            entries.truncate(write);
        };

        if n >= 256 {
            col_entries.par_iter_mut().for_each(compress_col);
        } else {
            col_entries.iter_mut().for_each(compress_col);
        }

        let total_nnz: usize = col_entries.iter().map(Vec::len).sum();
        let mut col_ptr = Vec::with_capacity(n + 1);
        let mut row_idx = Vec::with_capacity(total_nnz);
        let mut values = Vec::with_capacity(total_nnz);
        col_ptr.push(0);
        for entries in col_entries {
            for (r, v) in entries {
                row_idx.push(r);
                values.push(v);
            }
            col_ptr.push(row_idx.len());
        }

        Ok(CscMatrix {
            n,
            col_ptr,
            row_idx,
            values,
        })
    }
}

/// Compressed Sparse Column (CSC) matrix.
#[derive(Debug, Clone)]
pub struct CscMatrix {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
    pub values: Vec<f64>,
}

impl CscMatrix {
    /// Matrix-vector product `y = A * x`.
    pub fn mul_vec(&self, x: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.n];
        for c in 0..self.n {
            let xc = x[c];
            if xc == 0.0 {
                continue;
            }
            for p in self.col_ptr[c]..self.col_ptr[c + 1] {
                y[self.row_idx[p]] += self.values[p] * xc;
            }
        }
        y
    }
}

/// Reusable symbolic LU cache across iterations sharing the same CSC sparsity pattern.
#[derive(Debug, Clone, Default)]
pub struct SymbolicCache {
    n: usize,
    col_ptr: Vec<usize>,
    row_idx: Vec<usize>,
    symbolic: Option<SymbolicLu<usize>>,
}

impl SymbolicCache {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.symbolic = None;
        self.col_ptr.clear();
        self.row_idx.clear();
        self.n = 0;
    }

    fn get_or_build(&mut self, a: &CscMatrix) -> Result<SymbolicLu<usize>> {
        if let Some(ref sym) = self.symbolic {
            if self.n == a.n && self.col_ptr == a.col_ptr && self.row_idx == a.row_idx {
                return Ok(sym.clone());
            }
        }
        let sym_ref =
            SymbolicSparseColMatRef::new_checked(a.n, a.n, &a.col_ptr, None, &a.row_idx);
        let sym = SymbolicLu::try_new(sym_ref).map_err(|e| {
            TensoLythError::SingularSystem(format!("faer symbolic LU factorization failed: {e}"))
        })?;
        self.n = a.n;
        self.col_ptr.clone_from(&a.col_ptr);
        self.row_idx.clone_from(&a.row_idx);
        self.symbolic = Some(sym.clone());
        Ok(sym)
    }
}

/// Equilibrated `faer` sparse LU solver (`D_r * A * D_c = P^{-1} L U Q^{-1}`).
#[derive(Debug, Clone)]
pub struct SparseLU {
    n: usize,
    row_scale: Vec<f64>,
    col_scale: Vec<f64>,
    lu: Option<Lu<usize, f64>>,
}

impl SparseLU {
    /// Factorize `a` with Ruiz equilibration, `faer` parallel sparse LU, and condition verification.
    pub fn factorize(a: &CscMatrix) -> Result<Self> {
        let mut cache = SymbolicCache::default();
        Self::factorize_with_cache(a, &mut cache)
    }

    /// Factorize `a` while reusing a cached `SymbolicLu` when the sparsity pattern matches.
    pub fn factorize_with_cache(a: &CscMatrix, cache: &mut SymbolicCache) -> Result<Self> {
        let n = a.n;
        if n == 0 {
            return Ok(Self {
                n: 0,
                row_scale: Vec::new(),
                col_scale: Vec::new(),
                lu: None,
            });
        }

        // Validate non-empty columns/rows and finite values.
        let mut row_nnz = vec![0usize; n];
        for c in 0..n {
            if a.col_ptr[c] == a.col_ptr[c + 1] {
                return Err(TensoLythError::SingularSystem(format!(
                    "empty column {c} in linear system"
                )));
            }
            for p in a.col_ptr[c]..a.col_ptr[c + 1] {
                let v = a.values[p];
                if !v.is_finite() {
                    return Err(TensoLythError::SingularSystem(
                        "non-finite entry in linear system".into(),
                    ));
                }
                row_nnz[a.row_idx[p]] += 1;
            }
        }
        if let Some((r, _)) = row_nnz.iter().enumerate().find(|(_, &cnt)| cnt == 0) {
            return Err(TensoLythError::SingularSystem(format!(
                "empty row {r} in linear system"
            )));
        }

        // Two-sided Ruiz infinity-norm equilibration: A_tilde = D_r * A * D_c.
        let mut dr = vec![1.0_f64; n];
        let mut dc = vec![1.0_f64; n];
        let mut scaled_vals = a.values.clone();
        let mut r_max = vec![0.0_f64; n];
        let mut c_max = vec![0.0_f64; n];

        for _ in 0..RUIZ_PASSES {
            r_max.fill(0.0);
            c_max.fill(0.0);
            for c in 0..n {
                let mut cm = 0.0_f64;
                for p in a.col_ptr[c]..a.col_ptr[c + 1] {
                    let av = scaled_vals[p].abs();
                    let r = a.row_idx[p];
                    if av > r_max[r] {
                        r_max[r] = av;
                    }
                    if av > cm {
                        cm = av;
                    }
                }
                c_max[c] = cm;
            }

            for i in 0..n {
                if !r_max[i].is_finite() || r_max[i] <= 0.0 {
                    return Err(TensoLythError::SingularSystem(format!(
                        "zero row norm at row {i}"
                    )));
                }
                if !c_max[i].is_finite() || c_max[i] <= 0.0 {
                    return Err(TensoLythError::SingularSystem(format!(
                        "zero column norm at col {i}"
                    )));
                }
                r_max[i] = 1.0 / r_max[i].sqrt();
                c_max[i] = 1.0 / c_max[i].sqrt();
                dr[i] *= r_max[i];
                dc[i] *= c_max[i];
            }

            for c in 0..n {
                let sc = c_max[c];
                for p in a.col_ptr[c]..a.col_ptr[c + 1] {
                    scaled_vals[p] *= r_max[a.row_idx[p]] * sc;
                }
            }
        }

        // Compute ||A_tilde||_1 (max absolute column sum).
        let mut a_norm1 = 0.0_f64;
        for c in 0..n {
            let mut col_sum = 0.0_f64;
            for p in a.col_ptr[c]..a.col_ptr[c + 1] {
                col_sum += scaled_vals[p].abs();
            }
            a_norm1 = a_norm1.max(col_sum);
        }
        if !a_norm1.is_finite() || a_norm1 <= 0.0 {
            return Err(TensoLythError::SingularSystem(
                "zero equilibrated 1-norm in linear system".into(),
            ));
        }

        let symbolic = cache.get_or_build(a)?;
        let sym_ref = SymbolicSparseColMatRef::new_checked(n, n, &a.col_ptr, None, &a.row_idx);
        let mat_ref = SparseColMatRef::new(sym_ref, &scaled_vals);
        let lu = Lu::try_new_with_symbolic(symbolic, mat_ref).map_err(|e| {
            TensoLythError::SingularSystem(format!("faer numeric LU factorization failed: {e}"))
        })?;

        // Hager-Higham 1-norm inverse condition check on A_tilde to guard against numeric rank deficiency.
        verify_nonsingular_hager(&lu, n, a_norm1)?;

        Ok(Self {
            n,
            row_scale: dr,
            col_scale: dc,
            lu: Some(lu),
        })
    }

    /// Solve `A * x = b`.
    pub fn solve(&self, b: &[f64]) -> Result<Vec<f64>> {
        let n = self.n;
        if n == 0 {
            return Ok(Vec::new());
        }
        if b.len() != n {
            return Err(TensoLythError::SingularSystem(format!(
                "RHS length {} != matrix size {n}",
                b.len()
            )));
        }
        if !b.iter().all(|v| v.is_finite()) {
            return Err(TensoLythError::SingularSystem(
                "RHS contains non-finite values".into(),
            ));
        }

        let Some(ref lu) = self.lu else {
            return Err(TensoLythError::SingularSystem(
                "missing LU factors".into(),
            ));
        };

        let mut rhs = Mat::<f64>::from_fn(n, 1, |i, _| self.row_scale[i] * b[i]);
        lu.solve_in_place(rhs.as_mut());

        let mut x = Vec::with_capacity(n);
        for i in 0..n {
            let xi = self.col_scale[i] * rhs[(i, 0)];
            if !xi.is_finite() {
                return Err(TensoLythError::SingularSystem(
                    "non-finite value encountered during triangular solve".into(),
                ));
            }
            x.push(xi);
        }
        Ok(x)
    }
}

/// 3-step Hager-Higham 1-norm condition estimator on the equilibrated LU factors.
fn verify_nonsingular_hager(lu: &Lu<usize, f64>, n: usize, a_norm1: f64) -> Result<()> {
    let max_ainv_norm = 1.0 / (RCOND_TOL * a_norm1);

    // Non-uniform deterministic initial unit-L1 vector so symmetric/repeated-row nullspaces are excited immediately.
    let mut b = Vec::with_capacity(n);
    let mut b_l1 = 0.0_f64;
    for i in 0..n {
        let sgn = if i % 2 == 0 { 1.0 } else { -1.0 };
        let w = sgn * (1.0 + ((i + 1) as f64) / ((n + 1) as f64));
        b_l1 += w.abs();
        b.push(w);
    }
    for v in &mut b {
        *v /= b_l1;
    }

    let mut x = Mat::<f64>::zeros(n, 1);
    let mut z = Mat::<f64>::zeros(n, 1);

    for step in 0..3 {
        for i in 0..n {
            x[(i, 0)] = b[i];
        }
        lu.solve_in_place(x.as_mut());

        let mut gamma = 0.0_f64;
        for i in 0..n {
            let xv = x[(i, 0)];
            if !xv.is_finite() {
                return Err(TensoLythError::SingularSystem(
                    "singular system (non-finite inverse norm)".into(),
                ));
            }
            gamma += xv.abs();
            z[(i, 0)] = if xv >= 0.0 { 1.0 } else { -1.0 };
        }
        if gamma > max_ainv_norm {
            return Err(TensoLythError::SingularSystem(format!(
                "near-singular system (rcond_1 {:.3e} < {RCOND_TOL:.1e})",
                1.0 / (a_norm1 * gamma)
            )));
        }

        lu.solve_transpose_in_place(z.as_mut());

        let mut j_max = 0usize;
        let mut z_max = -1.0_f64;
        let mut z_dot_b = 0.0_f64;
        for i in 0..n {
            let zv = z[(i, 0)];
            if !zv.is_finite() {
                return Err(TensoLythError::SingularSystem(
                    "singular system (non-finite transpose inverse norm)".into(),
                ));
            }
            z_dot_b += zv * b[i];
            let az = zv.abs();
            if az > z_max {
                z_max = az;
                j_max = i;
            }
        }
        if z_max > max_ainv_norm {
            return Err(TensoLythError::SingularSystem(format!(
                "near-singular system (rcond_1 {:.3e} < {RCOND_TOL:.1e})",
                1.0 / (a_norm1 * z_max)
            )));
        }

        if step > 0 && z_max <= z_dot_b + 1e-12 * z_max {
            break;
        }
        b.fill(0.0);
        b[j_max] = 1.0;
    }

    Ok(())
}
