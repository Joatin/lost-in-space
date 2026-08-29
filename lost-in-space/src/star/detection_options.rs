//! How much effort to spend measuring each star.

/// Which profile model each detection is fitted with.
///
/// # On accuracy, and what is not known
///
/// The full chain costs about five times what a circular Gaussian does, and it
/// is tempting to assume the extra effort buys proportionate accuracy. Measured
/// against three real frames it does not obviously buy any:
///
/// | frame  | circular | full  | circular | full  |
/// |        | (index A)|       | (index B)|       |
/// |--------|----------|-------|----------|-------|
/// | test01 | 0.370"   | 0.363"| 0.315"   | 0.256"|
/// | test02 | 0.281"   | 0.444"| 0.282"   | 0.466"|
/// | test03 | 0.318"   | 0.357"| 1.120"   | 0.396"|
///
/// Two indexes over the same catalogue depth, and the ordering reverses: on one
/// the circular fit looks clearly better, on the other it is four times worse on
/// the same frame. The residual is measured over whichever stars happened to
/// match and survive clipping, and that set shifts with the index, so at this
/// sample size it cannot separate the models.
///
/// So the default stays [`Full`], which is what the test suite was validated
/// against. [`Circular`] is offered for throughput rather than sold as equally
/// accurate: five times faster detection is worth having when solving many
/// frames, and nothing here shows it to be worse in general -- only that it is
/// not shown to be as good.
///
/// [`Full`] is also the only setting that measures elongation and position
/// angle, which is what tells you the mount was drifting.
///
/// [`Circular`]: ProfileFit::Circular
/// [`Full`]: ProfileFit::Full
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ProfileFit {
    /// Flux-weighted moments only. Fast, and about four times less accurate.
    Moments,
    /// A circular Gaussian fitted to the green pixels. Around five times faster
    /// than [`ProfileFit::Full`], with accuracy that has not been shown to
    /// match it.
    Circular,
    /// Elliptical Moffat across all three colours, with clipped cores kept as
    /// bounds. Measures star shape as well as position. The default.
    #[default]
    Full,
}

/// How to detect and measure stars.
#[derive(Debug, Clone, Copy, Default)]
pub struct DetectionOptions {
    /// How much effort to spend measuring each star's shape and position.
    pub profile: ProfileFit,
}

impl DetectionOptions {
    /// The fastest useful setting: positions from moments alone.
    pub fn fast() -> Self {
        Self {
            profile: ProfileFit::Moments,
        }
    }

    /// Measures star shape as well as position.
    pub fn detailed() -> Self {
        Self {
            profile: ProfileFit::Full,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_default_is_the_full_fit() {
        assert_eq!(DetectionOptions::default().profile, ProfileFit::Full);
        assert_eq!(DetectionOptions::fast().profile, ProfileFit::Moments);
        assert_eq!(DetectionOptions::detailed().profile, ProfileFit::Full);
    }
}
