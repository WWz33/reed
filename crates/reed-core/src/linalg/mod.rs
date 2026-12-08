//! Minimal dense linear algebra on `Vec<f64>` with no external crates.
//!
//! Everything here is deliberately small and explicit: the point is to have a
//! reference implementation that can be audited against LAPACK/faer results,
//! not to replace them.

/// A dense row-major matrix.
///
/// `Mat` owns the shape invariant `rows * cols == data.len()`. Build one with
/// [`Mat::zeros`], [`Mat::from_fn`] or the checked [`Mat::from_vec`], and read
/// or mutate the backing values through [`Mat::as_slice`] /
/// [`Mat::as_mut_slice`].
#[derive(Clone, Debug, PartialEq)]
pub struct Mat {
    rows: usize,
    cols: usize,
    data: Vec<f64>,
}

/// The shape of a [`Mat`] does not match its backing data.
///
/// Returned by [`Mat::from_vec`] when `rows * cols` differs from the length of
/// the supplied values (or when `rows * cols` overflows `usize`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct MatShapeError {
    rows: usize,
    cols: usize,
    len: usize,
}

impl MatShapeError {
    /// The requested row count.
    #[must_use]
    pub fn rows(&self) -> usize {
        self.rows
    }

    /// The requested column count.
    #[must_use]
    pub fn cols(&self) -> usize {
        self.cols
    }

    /// The length of the supplied data.
    #[must_use]
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the supplied data was empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

impl core::fmt::Display for MatShapeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(
            f,
            "matrix shape {}x{} does not match data length {}",
            self.rows, self.cols, self.len
        )
    }
}

impl std::error::Error for MatShapeError {}

impl Mat {
    /// A matrix of zeros.
    #[must_use]
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![0.0; rows * cols],
        }
    }

    /// Builds a matrix from a closure over `(row, col)`.
    #[must_use]
    pub fn from_fn(rows: usize, cols: usize, mut f: impl FnMut(usize, usize) -> f64) -> Self {
        let mut m = Self::zeros(rows, cols);
        for i in 0..rows {
            for j in 0..cols {
                m.data[i * cols + j] = f(i, j);
            }
        }
        m
    }

    /// Builds a matrix from a row-major vector, checking the shape invariant.
    ///
    /// # Errors
    ///
    /// Returns [`MatShapeError`] when `rows * cols` differs from `data.len()`,
    /// or when `rows * cols` overflows `usize`.
    pub fn from_vec(rows: usize, cols: usize, data: Vec<f64>) -> Result<Self, MatShapeError> {
        match rows.checked_mul(cols) {
            Some(expected) if expected == data.len() => Ok(Self { rows, cols, data }),
            _ => Err(MatShapeError {
                rows,
                cols,
                len: data.len(),
            }),
        }
    }

    /// Number of rows.
    #[must_use]
    pub fn rows(&self) -> usize {
        self.rows
    }

    /// Number of columns.
    #[must_use]
    pub fn cols(&self) -> usize {
        self.cols
    }

    /// The `rows * cols` values, row-major.
    #[must_use]
    pub fn data(&self) -> &[f64] {
        &self.data
    }

    /// The backing values as a slice.
    #[must_use]
    pub fn as_slice(&self) -> &[f64] {
        &self.data
    }

    /// The backing values as a mutable slice.
    #[must_use]
    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        &mut self.data
    }

    /// Reads the element at `(i, j)`.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.rows()` or `j >= self.cols()`.
    #[inline]
    #[must_use]
    #[track_caller]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.data[i * self.cols + j]
    }

    /// Writes the element at `(i, j)`.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.rows()` or `j >= self.cols()`.
    #[inline]
    #[track_caller]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.data[i * self.cols + j] = v;
    }

    /// The `i`-th row as a slice.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.rows()`.
    #[must_use]
    #[track_caller]
    pub fn row(&self, i: usize) -> &[f64] {
        &self.data[i * self.cols..(i + 1) * self.cols]
    }

    /// The `i`-th row as a mutable slice.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.rows()`.
    #[track_caller]
    pub fn row_mut(&mut self, i: usize) -> &mut [f64] {
        &mut self.data[i * self.cols..(i + 1) * self.cols]
    }

    /// `self * other` (row-major, blocked, single-threaded).
    ///
    /// # Panics
    ///
    /// Panics if `self.cols() != other.rows()`.
    #[must_use]
    #[track_caller]
    pub fn matmul(&self, other: &Mat) -> Mat {
        assert_eq!(self.cols, other.rows, "matmul shape mismatch");
        let mut out = Mat::zeros(self.rows, other.cols);
        const BLOCK: usize = 32;
        for ii in (0..self.rows).step_by(BLOCK) {
            let i_end = (ii + BLOCK).min(self.rows);
            for kk in (0..self.cols).step_by(BLOCK) {
                let k_end = (kk + BLOCK).min(self.cols);
                for jj in (0..other.cols).step_by(BLOCK) {
                    let j_end = (jj + BLOCK).min(other.cols);
                    for i in ii..i_end {
                        for k in kk..k_end {
                            let a = self.data[i * self.cols + k];
                            if a == 0.0 {
                                continue;
                            }
                            let dst = &mut out.data[i * other.cols + jj..i * other.cols + j_end];
                            let src = &other.data[k * other.cols + jj..k * other.cols + j_end];
                            for (d, s) in dst.iter_mut().zip(src) {
                                *d += a * s;
                            }
                        }
                    }
                }
            }
        }
        out
    }

    /// The transpose.
    #[must_use]
    pub fn transpose(&self) -> Mat {
        Mat::from_fn(self.cols, self.rows, |i, j| self.get(j, i))
    }

    /// `self * v` where `v` is a single column.
    ///
    /// # Panics
    ///
    /// Panics if `self.cols() != v.len()`.
    #[must_use]
    #[track_caller]
    pub fn matvec(&self, v: &[f64]) -> Vec<f64> {
        assert_eq!(self.cols, v.len(), "matvec shape mismatch");
        let mut out = vec![0.0; self.rows];
        for (i, o) in out.iter_mut().enumerate() {
            let row = self.row(i);
            let mut acc = 0.0;
            for (a, b) in row.iter().zip(v) {
                acc += a * b;
            }
            *o = acc;
        }
        out
    }

    /// `self' * v`.
    ///
    /// # Panics
    ///
    /// Panics if `self.rows() != v.len()`.
    #[must_use]
    #[track_caller]
    pub fn tmatvec(&self, v: &[f64]) -> Vec<f64> {
        assert_eq!(self.rows, v.len(), "tmatvec shape mismatch");
        let mut out = vec![0.0; self.cols];
        for (i, vi) in v.iter().enumerate() {
            if *vi == 0.0 {
                continue;
            }
            let row = self.row(i);
            for (o, a) in out.iter_mut().zip(row) {
                *o += a * vi;
            }
        }
        out
    }

    /// `self' * self`.
    #[must_use]
    pub fn gram(&self) -> Mat {
        let mut out = Mat::zeros(self.cols, self.cols);
        for i in 0..self.cols {
            for j in 0..=i {
                let mut acc = 0.0;
                for r in 0..self.rows {
                    acc += self.get(r, i) * self.get(r, j);
                }
                out.set(i, j, acc);
                out.set(j, i, acc);
            }
        }
        out
    }
}

/// The dot product.
#[must_use]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The Euclidean norm.
#[must_use]
pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// Squared Euclidean distance.
/// Squared Euclidean distance.
#[must_use]
pub fn dist2(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum()
}

/// In-place normalization to unit length; returns the original norm.
/// Normalizes `v` to unit length in place; returns the original norm.
#[must_use]
pub fn normalize(v: &mut [f64]) -> f64 {
    let n = norm(v);
    if n > 0.0 {
        for x in v.iter_mut() {
            *x /= n;
        }
    }
    n
}

/// Stable sort of indices by a key, ascending.
/// Indices sorting `v` ascending.
#[must_use]
pub fn argsort_by(v: &[f64]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap_or(std::cmp::Ordering::Equal));
    idx
}

/// Stable sort of indices by a key, descending.
/// Indices sorting `v` descending.
#[must_use]
pub fn argsort_desc(v: &[f64]) -> Vec<usize> {
    let mut idx = argsort_by(v);
    idx.reverse();
    idx
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matmul_matches_naive() {
        let a = Mat::from_fn(7, 5, |i, j| (i * 3 + j) as f64 * 0.5);
        let b = Mat::from_fn(5, 9, |i, j| (i + j * 2) as f64 * 0.25);
        let c = a.matmul(&b);
        for i in 0..7 {
            for j in 0..9 {
                let mut want = 0.0;
                for k in 0..5 {
                    want += a.get(i, k) * b.get(k, j);
                }
                assert!((c.get(i, j) - want).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn gram_is_symmetric() {
        let a = Mat::from_fn(11, 4, |i, j| ((i * 7 + j * 3) % 5) as f64);
        let g = a.gram();
        for i in 0..4 {
            for j in 0..4 {
                assert_eq!(g.get(i, j), g.get(j, i));
            }
        }
    }

    #[test]
    fn from_vec_accepts_matching_shape() {
        let m = Mat::from_vec(2, 3, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]).expect("shape matches");
        assert_eq!(m.rows(), 2);
        assert_eq!(m.cols(), 3);
        assert_eq!(m.data(), &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        assert_eq!(m.as_slice(), m.data());
        assert_eq!(m.get(1, 2), 6.0);
    }

    #[test]
    fn from_vec_rejects_length_mismatch() {
        let err = Mat::from_vec(2, 3, vec![1.0, 2.0, 3.0, 4.0, 5.0]).expect_err("len != rows*cols");
        assert_eq!(err.rows(), 2);
        assert_eq!(err.cols(), 3);
        assert_eq!(err.len(), 5);
        assert!(!err.is_empty());
        assert!(err.to_string().contains("2x3"));
        assert!(err.to_string().contains("length 5"));
    }

    #[test]
    fn from_vec_rejects_shape_overflow() {
        let err = Mat::from_vec(usize::MAX, 2, Vec::new()).expect_err("rows*cols overflows");
        assert_eq!(err.rows(), usize::MAX);
        assert_eq!(err.cols(), 2);
        assert_eq!(err.len(), 0);
        assert!(err.is_empty());
    }

    #[test]
    fn as_mut_slice_mutates_backing_store() {
        let mut m = Mat::zeros(2, 2);
        m.as_mut_slice()[3] = 9.0;
        assert_eq!(m.get(1, 1), 9.0);
        assert_eq!(m.as_slice(), &[0.0, 0.0, 0.0, 9.0]);
    }
}
