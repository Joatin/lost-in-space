#[derive(Clone, Copy)]
pub struct BackgroundTile {
    pub bg: f64,
    pub sigma: f64,
}

impl BackgroundTile {
    pub const ZERO: BackgroundTile = BackgroundTile {
        bg: 0.0,
        sigma: 0.0,
    };
}
