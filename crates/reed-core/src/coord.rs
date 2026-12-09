//! Coordinates (`docs/spec/architecture.md` §5.2).
//!
//! Internal computation uses 0-based half-open intervals ([`Pos0`],
//! [`Interval0`]); VCF text, user regions, error messages and TSV output use
//! 1-based closed coordinates ([`Pos1`], [`Interval1`]). All unit conversion
//! must go through the [`From`] impls in this module — bare `pos - 1`
//! arithmetic at call sites is a review reject.
//!
//! The newtypes own their value domains: positions are built through
//! [`Pos0::new`]/[`Pos1::new`], and interval constructors reject reversed
//! bounds. `Pos1::new(0)` remains legal because it is htslib's telomere
//! sentinel (`POS 0`, BCF `pos0 == -1`); it has no 0-based representation, so
//! callers that may see it use [`Pos1::to_pos0_checked`].

use std::fmt;

/// A 0-based position.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Pos0(u64);

/// A 1-based position (= VCF `POS`).
///
/// `Pos1::new(0)` is legal: htslib uses `POS 0` as the telomere sentinel
/// for a BCF record with `pos0 == -1` (the `MT:0` case). It is the one value
/// without a 0-based representation; use [`Self::to_pos0_checked`] when the
/// sentinel is possible.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Pos1(u64);

/// A 0-based half-open interval `[start, end)`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Interval0 {
    start: Pos0,
    end: Pos0,
}

/// A 1-based closed interval `[start, end]` (VCF/TSV convention).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Interval1 {
    start: Pos1,
    end: Pos1,
}

/// Why an interval constructor rejected its bounds.
///
/// Returned by [`Interval0::new`] and [`Interval1::new`] when `start > end`.
/// The payload is private: the error is meant to be displayed or propagated,
/// not destructured.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct IntervalError {
    start: u64,
    end: u64,
    convention: Convention,
}

/// Which coordinate convention the rejected interval used.
#[derive(Clone, Copy, Debug)]
enum Convention {
    ZeroBasedHalfOpen,
    OneBasedClosed,
}

impl IntervalError {
    const fn reversed0(start: u64, end: u64) -> Self {
        Self {
            start,
            end,
            convention: Convention::ZeroBasedHalfOpen,
        }
    }

    const fn reversed1(start: u64, end: u64) -> Self {
        Self {
            start,
            end,
            convention: Convention::OneBasedClosed,
        }
    }
}

impl fmt::Display for IntervalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let convention = match self.convention {
            Convention::ZeroBasedHalfOpen => "0-based half-open",
            Convention::OneBasedClosed => "1-based closed",
        };
        write!(
            f,
            "reversed {convention} interval: start {} is after end {}",
            self.start, self.end
        )
    }
}

impl std::error::Error for IntervalError {}

impl Pos0 {
    /// Builds a 0-based position.
    #[must_use]
    pub const fn new(value: u64) -> Self {
        Self(value)
    }

    /// The raw 0-based value.
    #[must_use]
    pub const fn value(self) -> u64 {
        self.0
    }

    /// Converts to the 1-based VCF convention.
    ///
    /// # Panics
    ///
    /// Panics when `self` is `u64::MAX`, which has no 1-based representation
    /// in `u64`.
    #[track_caller]
    #[must_use]
    #[allow(clippy::panic)] // Documented conversion panic (`# Panics`), not input validation.
    pub const fn to_pos1(self) -> Pos1 {
        match self.0.checked_add(1) {
            Some(value) => Pos1::new(value),
            None => panic!("cannot convert u64::MAX to a 1-based position"),
        }
    }
}

impl Pos1 {
    /// Builds a 1-based position.
    ///
    /// `value == 0` is legal and denotes the htslib telomere sentinel
    /// (`POS 0`, encoded as BCF `pos0 == -1`); every other value is an
    /// ordinary 1-based coordinate.
    #[must_use]
    pub const fn new(value: u64) -> Self {
        Self(value)
    }

    /// The raw 1-based value.
    #[must_use]
    pub const fn value(self) -> u64 {
        self.0
    }

    /// Converts to the 0-based internal convention.
    ///
    /// # Panics
    ///
    /// Panics for the telomere sentinel `Pos1::new(0)`, which has no
    /// 0-based representation. Use [`Self::to_pos0_checked`] when the
    /// sentinel is possible.
    #[track_caller]
    #[must_use]
    #[allow(clippy::panic)] // Documented conversion panic (`# Panics`), not input validation.
    pub const fn to_pos0(self) -> Pos0 {
        match self.0.checked_sub(1) {
            Some(value) => Pos0(value),
            None => panic!("cannot convert the POS 0 telomere sentinel to 0-based"),
        }
    }

    /// Converts to the 0-based internal convention, or `None` for the
    /// telomere sentinel `Pos1::new(0)`.
    #[must_use]
    pub const fn to_pos0_checked(self) -> Option<Pos0> {
        match self.0.checked_sub(1) {
            Some(value) => Some(Pos0(value)),
            None => None,
        }
    }
}

/// Converts a 1-based position to the 0-based convention.
///
/// # Panics
///
/// Panics for the telomere sentinel `Pos1::new(0)`; use
/// [`Pos1::to_pos0_checked`] when the sentinel is possible.
impl From<Pos1> for Pos0 {
    #[track_caller]
    fn from(pos1: Pos1) -> Self {
        pos1.to_pos0()
    }
}

/// Converts a 0-based position to the 1-based convention.
///
/// # Panics
///
/// Panics when the position is `u64::MAX`, which has no 1-based
/// representation in `u64`; see [`Pos0::to_pos1`].
impl From<Pos0> for Pos1 {
    #[track_caller]
    fn from(pos0: Pos0) -> Self {
        pos0.to_pos1()
    }
}

impl Interval0 {
    /// Builds an interval, rejecting reversed bounds (`start > end`).
    ///
    /// Empty intervals (`start == end`) are legal at this layer; consumers
    /// that require a non-empty span (for example
    /// [`crate::grid::RegionSet`]) reject them separately.
    ///
    /// # Errors
    ///
    /// [`IntervalError`] when `start > end`.
    pub const fn new(start: Pos0, end: Pos0) -> Result<Self, IntervalError> {
        if start.value() > end.value() {
            return Err(IntervalError::reversed0(start.value(), end.value()));
        }
        Ok(Self { start, end })
    }

    /// First position in the interval (0-based).
    #[must_use]
    pub const fn start(&self) -> Pos0 {
        self.start
    }

    /// Position one past the interval end (0-based).
    #[must_use]
    pub const fn end(&self) -> Pos0 {
        self.end
    }

    /// Span in base pairs (`end - start`).
    #[must_use]
    pub const fn span_bp(&self) -> u64 {
        self.end.value().saturating_sub(self.start.value())
    }

    /// Whether the interval contains the position.
    #[must_use]
    pub const fn contains(&self, pos: Pos0) -> bool {
        pos.value() >= self.start.value() && pos.value() < self.end.value()
    }

    /// Converts to the 1-based closed convention.
    ///
    /// # Panics
    ///
    /// Panics for an empty interval (`start == end`), which has no 1-based
    /// closed representation (it would need `start + 1 > end`).
    #[track_caller]
    #[must_use]
    #[allow(clippy::panic)] // Documented conversion panic (`# Panics`), not input validation.
    pub const fn to_interval1(&self) -> Interval1 {
        match Interval1::new(self.start.to_pos1(), Pos1::new(self.end.value())) {
            Ok(interval) => interval,
            Err(_) => panic!("cannot convert an empty 0-based interval to 1-based"),
        }
    }
}

impl Interval1 {
    /// Builds an interval, rejecting reversed bounds (`start > end`).
    ///
    /// # Errors
    ///
    /// [`IntervalError`] when `start > end`.
    pub const fn new(start: Pos1, end: Pos1) -> Result<Self, IntervalError> {
        if start.value() > end.value() {
            return Err(IntervalError::reversed1(start.value(), end.value()));
        }
        Ok(Self { start, end })
    }

    /// First position in the interval (1-based).
    #[must_use]
    pub const fn start(&self) -> Pos1 {
        self.start
    }

    /// Last position in the interval (1-based).
    #[must_use]
    pub const fn end(&self) -> Pos1 {
        self.end
    }

    /// Converts to the 0-based half-open convention.
    ///
    /// # Panics
    ///
    /// Panics when `start` is the telomere sentinel `Pos1::new(0)`, which
    /// has no 0-based representation.
    #[track_caller]
    #[must_use]
    #[allow(clippy::panic)] // Documented conversion panic (`# Panics`), not input validation.
    pub const fn to_interval0(&self) -> Interval0 {
        match self.start.to_pos0_checked() {
            Some(start) => Interval0 {
                start,
                end: Pos0::new(self.end.value()),
            },
            None => panic!("cannot convert the POS 0 telomere sentinel to 0-based"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pos_roundtrip() {
        assert_eq!(Pos1::new(42).to_pos0(), Pos0::new(41));
        assert_eq!(Pos0::new(41).to_pos1(), Pos1::new(42));
        assert_eq!(Pos0::from(Pos1::new(42)), Pos0::new(41));
        assert_eq!(Pos1::from(Pos0::new(41)), Pos1::new(42));
        assert_eq!(Pos0::new(7).value(), 7);
        assert_eq!(Pos1::new(7).value(), 7);
    }

    /// htslib's telomere sentinel: `POS 0` is a legal 1-based value, but it
    /// has no 0-based representation.
    #[test]
    fn pos1_zero_is_the_telomere_sentinel() {
        let telomere = Pos1::new(0);
        assert_eq!(telomere.value(), 0);
        assert_eq!(telomere.to_pos0_checked(), None);
        assert_eq!(Pos1::new(1).to_pos0_checked(), Some(Pos0::new(0)));
    }

    /// The panicking track keeps the historical API but points at the caller.
    #[test]
    #[should_panic(expected = "cannot convert the POS 0 telomere sentinel to 0-based")]
    fn pos1_zero_to_pos0_panics() {
        let _ = Pos1::new(0).to_pos0();
    }

    /// F-02: the mirrored `From<Pos0>` conversion now routes through the
    /// checked `to_pos1`, so its overflow panic carries the same
    /// `#[track_caller]` and `# Panics` contract as the `From<Pos1>` direction.
    #[test]
    #[should_panic(expected = "cannot convert u64::MAX to a 1-based position")]
    fn pos0_max_to_pos1_panics_through_from() {
        let _ = Pos1::from(Pos0::new(u64::MAX));
    }

    #[test]
    fn interval_conventions() {
        // 1-based closed [10, 20] == 0-based half-open [9, 20).
        let i1 = Interval1::new(Pos1::new(10), Pos1::new(20)).expect("invariant: ordered");
        let i0 = i1.to_interval0();
        assert_eq!(i0.start(), Pos0::new(9));
        assert_eq!(i0.end(), Pos0::new(20));
        assert_eq!(i0.span_bp(), 11);
        assert!(i0.contains(Pos0::new(9)));
        assert!(!i0.contains(Pos0::new(20)));
        assert_eq!(i0.to_interval1(), i1);
    }

    #[test]
    fn reversed_intervals_are_rejected() {
        let err = Interval0::new(Pos0::new(5), Pos0::new(4)).expect_err("reversed 0-based");
        assert!(
            err.to_string()
                .contains("reversed 0-based half-open interval"),
            "{err}"
        );
        assert!(
            Interval1::new(Pos1::new(5), Pos1::new(4)).is_err(),
            "reversed 1-based interval"
        );
        // Equal bounds are a legal empty interval at this layer.
        let empty = Interval0::new(Pos0::new(5), Pos0::new(5)).expect("empty interval");
        assert_eq!(empty.start(), Pos0::new(5));
        assert_eq!(empty.end(), Pos0::new(5));
    }
}
