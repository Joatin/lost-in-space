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
    /// Measure this many of the frame's brightest detections with
    /// [`ProfileFit::Full`] whatever `profile` says, and the rest with
    /// `profile`.
    ///
    /// [`ProfileFit::Full`] is the only fit that measures elongation and
    /// position angle, and it costs about five times what [`Circular`] does --
    /// but a frame's *shape* is one number over the whole field, and a few
    /// hundred bright stars determine it as well as ten thousand do. This is
    /// the setting that buys the throughput of the cheap fit without going
    /// blind to a drifting mount: the brightest stars keep the full profile,
    /// which is also the set an index or a quad builder selects from.
    ///
    /// `None` -- the default -- fits every star with `profile`. A value at or
    /// above the number of detections is the same as asking for
    /// [`ProfileFit::Full`] outright.
    ///
    /// The brightest are chosen by aperture flux, which every detection gets
    /// from a moments measurement before any profile is fitted.
    ///
    /// [`Circular`]: ProfileFit::Circular
    pub shape_sample: Option<usize>,
}

impl DetectionOptions {
    /// Moments only: the fastest measurement, and the least accurate.
    pub fn fast() -> Self {
        Self {
            profile: ProfileFit::Moments,
            shape_sample: None,
        }
    }

    /// The full profile on every star. The default.
    pub fn detailed() -> Self {
        Self {
            profile: ProfileFit::Full,
            shape_sample: None,
        }
    }

    /// What a plate solve needs, and no more.
    ///
    /// The brightest hundred stars get the full elliptical fit, so the
    /// frame's shape is measured and its clipped cores are placed properly;
    /// the rest a circular Gaussian, which places an unclipped star as well
    /// as the full fit does at a fifth of the cost. On the frames measured
    /// this brings detection from over a second to under a fifth of one, at
    /// the same astrometric residual to within a few hundredths of an
    /// arcsecond.
    ///
    /// A hundred rather than more because the brightest stars are the dear
    /// ones to fit -- large, and clipped, so the fit works from bounds -- and
    /// a frame's shape is one number. On three frames a hundred stars put the
    /// elongation within 0.02 to 0.05 of what three hundred measured, and the
    /// position angle within about ten degrees, which is the scatter of the
    /// measurement itself across the saturated stars that dominate either
    /// sample. Raise it with [`with_shape_sample`] for a steadier angle.
    ///
    /// [`with_shape_sample`]: DetectionOptions::with_shape_sample
    ///
    /// A faint tail measured by moments alone was tried too and dropped: it
    /// saved a further forty milliseconds and cost a factor of three in the
    /// residual, because the final fit has no way to weight those stars down.
    pub fn for_solving() -> Self {
        Self {
            profile: ProfileFit::Circular,
            shape_sample: Some(100),
        }
    }

    /// The full fit for the brightest `stars` and this profile for the rest.
    /// See [`DetectionOptions::shape_sample`].
    pub fn with_shape_sample(self, stars: usize) -> Self {
        Self {
            shape_sample: Some(stars),
            ..self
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
        assert_eq!(DetectionOptions::default().shape_sample, None);
        assert_eq!(
            DetectionOptions::default()
                .with_shape_sample(200)
                .shape_sample,
            Some(200)
        );

        let solving = DetectionOptions::for_solving();
        assert_eq!(solving.profile, ProfileFit::Circular);
        assert_eq!(solving.shape_sample, Some(100));
    }
}
