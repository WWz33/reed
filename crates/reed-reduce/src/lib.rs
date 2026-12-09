//! Dimension reduction for population-genetics work.
//!
//! PCA with the binom2 standardization (the convention shared by GCTA, plink2
//! and flashpca), plus PCoA, kernel PCA, Laplacian eigenmaps, diffusion maps,
//! Isomap, LLE, NMF, PPCA-EM, UMAP and t-SNE.
//!
//! LLE is dense: `O(n²)` memory and `O(n³)` time, documented at
//! [`LLE_MAX_SAMPLES`] (5,000). Use [`try_lle`] to handle an oversized input
//! as an error instead of the panicking [`lle`].
//!
//! # Iteration and convergence
//!
//! The iterative reductions (`tsne`/`tsne_from_sq_distances`,
//! `umap`/`umap_from_distances`, `nmf`, `ppca` and the `grm_*` wrappers) run
//! a fixed number of iterations and return their final state. They do not
//! carry a `converged` flag or residual, and reaching the iteration cap is
//! not an error: the result is the last iterate (0.7 decision D6, recorded
//! in `docs/spec/api-contract.md` §18). [`StreamEig`] is the one result type
//! that carries `cycles` and `max_residual`.
//!
//! The dense linear algebra goes through [`backend`], which selects between
//! `faer` (opt-in `faer-backend` feature) and a dependency-free fallback. Both
//! produce identical results; the fallback is the default so the minimal build
//! stays dependency-light, and it also exists so every number can be audited
//! against a from-scratch implementation.
//!
//! # Lint policy
//!
//! The algorithms here are array mathematics, so the loops are written as
//! `for i in 0..n { a[i] ... }` over several parallel arrays. Clippy's
//! `needless_range_loop` would rewrite those into zipped iterators, which is
//! strictly harder to read against the published formulas they implement
//! (tred2/tql2, the UMAP gradient, the Laplacian normalization). The lint is
//! therefore allowed for the crate, together with the arithmetic-cast lints
//! that fire on index-to-float conversions. `needless_return` and
//! `useless_vec` are allowed for the same reason: the `#[cfg]`-selected
//! backend branches need explicit returns to type-check identically in both
//! configurations.
//!
//! # Examples
//!
//! ```
//! assert_eq!(reed_reduce::LLE_MAX_SAMPLES, 5_000);
//! ```
//!
#![allow(clippy::needless_range_loop)]
#![allow(clippy::needless_return)]
#![allow(clippy::needless_borrow)]
#![allow(clippy::useless_vec)]
#![allow(clippy::cast_precision_loss)]
#![allow(clippy::cast_possible_truncation)]
#![allow(clippy::cast_sign_loss)]
#![allow(clippy::cast_lossless)]
#![allow(clippy::similar_names)]
#![allow(clippy::too_many_arguments)]
#![allow(clippy::many_single_char_names)]
#![allow(clippy::suboptimal_flops)]
#![allow(clippy::manual_memcpy)]
#![allow(clippy::excessive_precision)]
#![allow(clippy::if_same_then_else)]
// doc_v30 P2-2: the crate now inherits the workspace lints. These are
// style-only classes that the numeric code predates; `manual_midpoint` in
// particular would change rounding, so the arithmetic stays as written.
#![allow(clippy::manual_midpoint)]
#![allow(clippy::explicit_iter_loop)]
#![allow(clippy::if_not_else)]
#![allow(clippy::float_cmp)]
#![allow(clippy::unreadable_literal)]
#![allow(clippy::assert_is_empty)]
#![allow(clippy::bool_to_int_with_if)]

pub mod backend;
pub mod eig;
pub mod extra;
pub mod graph;
pub mod grm_reduce;

pub mod lanczos;
pub mod lda;
pub mod pca;
pub mod umap;
pub mod xval;

pub use backend::{
    Backend, COMPILED_BACKEND, Parallel, SymEigResult, gram_divide, sym_eig, sym_eig_top_k,
};
pub use eig::SymEig;
pub use extra::{
    LLE_MAX_SAMPLES, LleError, TsneConfig, TsneError, lle, lle_from_sq_distances, nmf, ppca,
    try_lle, try_lle_from_sq_distances, tsne, tsne_from_sq_distances,
};
pub use graph::{
    Embedding, Kernel, diffusion_map, isomap, kernel_pca, knn_graph, laplacian_eigenmaps,
    pairwise_distances, pcoa,
};
pub use grm_reduce::{
    grm_diffusion, grm_distances, grm_isomap, grm_kernel, grm_kernel_pca, grm_knn_weights,
    grm_laplacian, grm_lle, grm_pcoa, grm_similarity, grm_tsne, grm_umap,
};
pub use lanczos::{LanczosConfig, PartialEig, StreamConfig, StreamEig, lanczos_top_k};
pub use lda::{Lda, LdaError, LdaProjection, fit as fit_lda};
pub use pca::{
    Grm, Pca, Stand, Standardized, pca_dense, pca_dense_pairwise, pca_dense_pairwise_with,
    pca_dense_pairwise_with_par, pca_dense_with, pca_dense_with_par, pca_top_k, pca_top_k_with,
    pca_top_k_with_par, standardize, standardize_binom2,
};
pub use reed_core::linalg::Mat;
pub use umap::{
    UmapConfig, fuzzy_simplicial_set, fuzzy_simplicial_set_from_distances, umap,
    umap_from_distances,
};
pub use xval::{XvalConfig, XvalError, XvalReport, XvalResult, candidate_counts};
