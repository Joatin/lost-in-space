use crate::primitives::Centroid;

#[derive(Debug, Clone, PartialEq)]
pub struct QuadSignature {
    pub x1: f64,
    pub y1: f64,
    pub x2: f64,
    pub y2: f64,
}

impl QuadSignature {
    const NAN: QuadSignature = QuadSignature {
        x1: f64::NAN,
        y1: f64::NAN,
        x2: f64::NAN,
        y2: f64::NAN,
    };

    pub fn from(
        star_1: &Centroid,
        star_2: &Centroid,
        star_3: &Centroid,
        star_4: &Centroid,
    ) -> Self {
        let pts = vec![
            star_1.position,
            star_2.position,
            star_3.position,
            star_4.position,
        ];

        // ------------------------------------------------------------
        // 1. Choose longest baseline
        // ------------------------------------------------------------
        let mut max_d2 = 0.0;
        let mut ia = 0;
        let mut ib = 1;

        for i in 0..4 {
            for j in i + 1..4 {
                let dx = pts[j].x - pts[i].x;
                let dy = pts[j].y - pts[i].y;
                let d2 = dx * dx + dy * dy;

                if d2 > max_d2 {
                    max_d2 = d2;
                    ia = i;
                    ib = j;
                }
            }
        }

        let a = pts[ia];
        let b = pts[ib];
        let len = max_d2.sqrt();

        if len <= 0.0 {
            return Self::NAN;
        }

        // ------------------------------------------------------------
        // 2. Enforce consistent baseline direction (left → right)
        // ------------------------------------------------------------
        let (a, b) = if b.x < a.x { (b, a) } else { (a, b) };

        let dx = b.x - a.x;
        let dy = b.y - a.y;

        let inv_len = 1.0 / len;
        let cos_t = dx * inv_len;
        let sin_t = dy * inv_len;

        // ------------------------------------------------------------
        // 3. Normalize remaining two points
        // ------------------------------------------------------------
        let mut norm = Vec::with_capacity(2);

        for (i, p) in pts.iter().enumerate() {
            if i == ia || i == ib {
                continue;
            }

            let x = p.x - a.x;
            let y = p.y - a.y;

            let xn = (x * cos_t + y * sin_t) * inv_len;
            let yn = (-x * sin_t + y * cos_t) * inv_len;

            norm.push((xn, yn));
        }

        if norm.len() != 2 {
            return Self::NAN;
        }

        // ------------------------------------------------------------
        // 4. Canonical ordering of C and D
        // ------------------------------------------------------------
        if norm[1].0 < norm[0].0 {
            norm.swap(0, 1);
        }

        Self {
            x1: norm[0].0,
            y1: norm[0].1,
            x2: norm[1].0,
            y2: norm[1].1,
        }
    }
}

impl From<QuadSignature> for [f64; 4] {
    fn from(value: QuadSignature) -> Self {
        [value.x1, value.y1, value.x2, value.y2]
    }
}

impl From<&QuadSignature> for [f64; 4] {
    fn from(value: &QuadSignature) -> Self {
        [value.x1, value.y1, value.x2, value.y2]
    }
}
