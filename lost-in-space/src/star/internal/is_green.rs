use fits_io::header::BayerPattern;

pub trait IsGreen {
    fn is_green(&self, x: u32, y: u32) -> bool;
}

impl IsGreen for BayerPattern {
    #[inline]
    fn is_green(&self, x: u32, y: u32) -> bool {
        match self {
            BayerPattern::RGGB | BayerPattern::BGGR => (x + y) % 2 == 1,
            BayerPattern::GRBG | BayerPattern::GBRG => (x + y) % 2 == 0,
        }
    }
}
