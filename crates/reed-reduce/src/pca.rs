//! PCA with the binom2 standardization, the convention shared by GCTA,
//! plink2 and flashpca:
//!
//! ```text
//! p_j  = mean dosage of SNP j / 2
//! W_ij = (x_ij - 2 p_j) / sqrt(2 p_j (1 - p_j))
//! A    = W W' / m          (the GRM / relationship matrix)
//! ```
//!
//! Missing genotypes are mean-imputed (set to 0 after centring), which is what
//! flashpca and plink2's `meanimpute` do. Pairwise-complete is a separate
//! missing-data policy and needs the per-pair counts (`grm_n`), see
//! `Grm::pairwise`.

use crate::backend::{Backend, sym_eig, sym_eig_top_k};
use reed_core::linalg::Mat;

// Standardization and the GRM now live in `reed-distance` (doc_v17): the
// distance matrices and PCA must share one implementation or their numbers
// diverge. These are re-exports so the v16 API keeps working.
pub use reed_distance::grm::{Grm, MissingPolicy};
pub use reed_distance::standard::{Stand, Standardized, standardize, standardize_binom2};

/// Result of a PCA run.
#[derive(Clone, Debug)]
pub struct Pca {
    /// Eigenvalues of the GRM, descending (i.e. lambda / m).
    pub values: Vec<f64>,
    /// Sample eigenvectors (unit norm), one column per PC.
    pub vectors: Mat,
    /// Proportion of variance explained per PC.
    pub pve: Vec<f64>,
    /// Eigenvalues of the full spectrum, ascending (empty for partial runs).
    pub all_values: Vec<f64>,
}

impl Pca {
    /// Sample coordinates: `U * sqrt(lambda)`.
    ///
    /// The eigenvectors of `A = W W' / m` already live in sample space, so the
    /// coordinates are just the eigenvectors scaled by the square root of
    /// their eigenvalue. (Multiplying by `W` again would project onto the SNP
    /// space, which is the loadings, not the scores.)
    pub fn scores(&self) -> Mat {
        let n = self.vectors.rows();
        let k = self.vectors.cols();
        let mut out = Mat::zeros(n, k);
        for c in 0..k {
            let scale = self.values[c].max(0.0).sqrt();
            for i in 0..n {
                out.set(i, c, self.vectors.get(i, c) * scale);
            }
        }
        out
    }

    /// SNP loadings: `V = W' U / sqrt(lambda)` (m x k).
    pub fn loadings(&self, w: &Mat) -> Mat {
        let m = w.cols();
        let k = self.vectors.cols();
        let mut out = Mat::zeros(m, k);
        for c in 0..k {
            let scale = if self.values[c] > 0.0 {
                1.0 / self.values[c].sqrt()
            } else {
                0.0
            };
            for j in 0..m {
                let mut acc = 0.0;
                for i in 0..w.rows() {
                    acc += w.get(i, j) * self.vectors.get(i, c);
                }
                out.set(j, c, acc * scale);
            }
        }
        out
    }
}

fn pack(eig: crate::backend::SymEigResult, k: Option<usize>) -> Pca {
    let n = eig.values.len();
    let k = k.unwrap_or(n).min(n);
    let (values, vectors) = eig.top_k(k);
    let total: f64 = eig.values.iter().sum();
    let pve = values
        .iter()
        .map(|v| if total != 0.0 { v / total } else { 0.0 })
        .collect();
    Pca {
        values,
        vectors,
        pve,
        all_values: eig.values,
    }
}

/// Dense PCA: build the GRM and do a full symmetric eigendecomposition.
pub fn pca_dense(x: &Mat, k: usize) -> Pca {
    pca_dense_with(x, k, Stand::Binom2)
}

/// Mean-imputed GRM `W Wᵀ / m`.
///
/// With the faer backend the product is the blocked GEMM
/// (`backend::gram_divide`, previously dead code); the dependency-free build
/// keeps the scalar path in `reed_distance::Grm` (doc_v23 V23-38).
/// Mean-imputed GRM with an explicit parallelism bound (doc_v26 V26-21).
fn mean_impute_grm_par(w: &Mat, par: crate::backend::Parallel) -> Mat {
    #[cfg(feature = "faer-backend")]
    {
        crate::backend::gram_divide(w, w.cols(), par).0
    }
    #[cfg(not(feature = "faer-backend"))]
    {
        let _ = par;
        Grm::mean_impute(w).a
    }
}

/// Dense PCA with an explicit standardization convention.
pub fn pca_dense_with(x: &Mat, k: usize, stand: Stand) -> Pca {
    pca_dense_with_par(x, k, stand, crate::backend::Parallel::Serial)
}

/// [`pca_dense_with`] with an explicit parallelism bound (doc_v26 V26-21).
///
/// The GRM GEMM and the eigensolver both take `par`; `reed pca` passes the
/// run's `--threads` budget so the solve cannot fan out past it.
pub fn pca_dense_with_par(x: &Mat, k: usize, stand: Stand, par: crate::backend::Parallel) -> Pca {
    let st = standardize(x, stand);
    let grm = mean_impute_grm_par(&st.w, par);
    pack(sym_eig(&grm, par), Some(k))
}

/// The eigendecomposition backend this build was **compiled** with:
/// `Backend::Faer` when the `faer-backend` feature is on, `Backend::Fallback`
/// otherwise. This is a compile-time constant, not a record of the last
/// call (doc_v23 V23-33); the per-call backend is the `_backend` value
/// [`sym_eig_top_k`] returns.
pub fn backend() -> Backend {
    crate::backend::COMPILED_BACKEND
}

/// PCA that only extracts the top-k eigenpairs.
pub fn pca_top_k(x: &Mat, k: usize) -> Pca {
    pca_top_k_with(x, k, Stand::Binom2)
}

/// Partial-spectrum PCA with an explicit standardization convention.
pub fn pca_top_k_with(x: &Mat, k: usize, stand: Stand) -> Pca {
    pca_top_k_with_par(x, k, stand, crate::backend::Parallel::Serial)
}

/// [`pca_top_k_with`] with an explicit parallelism bound (doc_v26 V26-21).
pub fn pca_top_k_with_par(x: &Mat, k: usize, stand: Stand, par: crate::backend::Parallel) -> Pca {
    let st = standardize(x, stand);
    let grm = mean_impute_grm_par(&st.w, par);
    let n = grm.rows();
    let (values, vectors, _backend) = sym_eig_top_k(&grm, k, par);
    let total: f64 = (0..n).map(|i| grm.get(i, i)).sum();
    let pve = values
        .iter()
        .map(|v| if total != 0.0 { v / total } else { 0.0 })
        .collect();
    Pca {
        values,
        vectors,
        pve,
        all_values: Vec::new(),
    }
}

/// Dense PCA with the pairwise-complete missing-data policy.
pub fn pca_dense_pairwise(x: &Mat, k: usize) -> Pca {
    pca_dense_pairwise_with(x, k, Stand::Binom2)
}

/// Pairwise-complete PCA with an explicit standardization convention.
pub fn pca_dense_pairwise_with(x: &Mat, k: usize, stand: Stand) -> Pca {
    pca_dense_pairwise_with_par(x, k, stand, crate::backend::Parallel::Serial)
}

/// [`pca_dense_pairwise_with`] with an explicit parallelism bound
/// (doc_v26 V26-21).
pub fn pca_dense_pairwise_with_par(
    x: &Mat,
    k: usize,
    stand: Stand,
    par: crate::backend::Parallel,
) -> Pca {
    let grm = Grm::pairwise_with(x, stand);
    pack(sym_eig(&grm.a, par), Some(k))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toy() -> Mat {
        // 6 samples, 4 SNPs, one missing call.
        Mat::from_fn(6, 4, |i, j| {
            let table = [
                [0.0, 1.0, 2.0, 0.0],
                [1.0, 2.0, 1.0, 0.0],
                [2.0, 2.0, 0.0, 1.0],
                [0.0, 0.0, 1.0, 2.0],
                [1.0, 1.0, 2.0, 2.0],
                [2.0, 1.0, f64::NAN, 1.0],
            ];
            table[i][j]
        })
    }

    #[test]
    fn standardized_columns_are_centred() {
        let st = standardize_binom2(&toy());
        for j in 0..st.w.cols() {
            let mean: f64 =
                (0..st.w.rows()).map(|i| st.w.get(i, j)).sum::<f64>() / st.w.rows() as f64;
            assert!(mean.abs() < 1e-12, "column {j} mean {mean}");
        }
    }

    #[test]
    fn eigenvalues_descending_and_pve_sums_to_one() {
        let p = pca_dense(&toy(), 3);
        for w in p.values.windows(2) {
            assert!(w[0] >= w[1] - 1e-12);
        }
        // pve is per-PC share of the total spectrum, so the first k shares sum
        // to at most 1 (exactly 1 only when k == n).
        let s: f64 = p.pve.iter().sum();
        assert!(s <= 1.0 + 1e-12 && s > 0.0, "pve sum {s}");
        let s_all: f64 = p
            .all_values
            .iter()
            .map(|v| v / p.all_values.iter().sum::<f64>())
            .sum();
        assert!((s_all - 1.0).abs() < 1e-9);
    }

    #[test]
    fn grm_diagonal_is_one_when_complete() {
        // doc_v20 R9: the old fixture `(i * 3 + j) % 3` was constant in
        // every column (3i mod 3 = 0), two of them fixed-ALT; its diagonal
        // 8/6 came entirely from the mean-fill bug writing 2 into those
        // columns (2 columns x 2^2). A fully constant matrix now centres to
        // a zero GRM, so vary the dosages per row to keep testing the
        // intended property: a complete, varying matrix has a diagonal
        // near m/m = 1. With n = 6 the period-3 pattern balances every
        // column to {0,1,2} x 2 (p = 0.5), so every row's w^2 sum is
        // exactly 8 and the diagonal 8/6 for all of them.
        let x = Mat::from_fn(6, 6, |i, j| ((i + j) % 3) as f64);
        let st = standardize_binom2(&x);
        let g = Grm::mean_impute(&st.w);
        for i in 0..6 {
            // Exact value, not a band: each row's w^2 sum is exactly 8 over
            // m = 6. The old 0.6 tolerance accepted both 8/6 and the
            // R9-inflated value, so it could not guard anything (doc_v20
            // review of R9).
            assert!((g.a.get(i, i) - 8.0 / 6.0).abs() < 1e-12);
        }
    }

    #[test]
    fn pairwise_counts_match_calls() {
        let x = toy();
        let g = Grm::pairwise(&x);
        let counts = g.n_pairs.unwrap();
        // Sample 5 has one missing call (SNP 2), so pair (5,5) sees 3 SNPs.
        assert_eq!(counts.get(5, 5), 3.0);
        assert_eq!(counts.get(0, 0), 4.0);
    }

    /// doc_v23 V23-38: the faer GEMM path and the scalar `Grm::mean_impute`
    /// must agree value by value (and the result stays symmetric).
    #[test]
    fn faer_gram_matches_the_scalar_mean_impute() {
        let st = standardize_binom2(&toy());
        let fast = mean_impute_grm_par(&st.w, crate::backend::Parallel::Serial);
        let slow = Grm::mean_impute(&st.w).a;
        assert_eq!(fast.rows(), slow.rows());
        for i in 0..fast.rows() {
            for j in 0..fast.cols() {
                let (a, b) = (fast.get(i, j), slow.get(i, j));
                assert!(
                    (a - b).abs() <= 1e-12 * b.abs().max(1.0),
                    "({i},{j}): faer {a} vs scalar {b}"
                );
                assert_eq!(a, fast.get(j, i), "asymmetric at ({i},{j})");
            }
        }
    }
}
