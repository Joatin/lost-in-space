use crate::star::internal::detection::Detection;

pub fn suppress_close_detections(detections: &mut Vec<Detection>, min_sep: u32) {
    detections.sort_by(|a, b| b.snr.partial_cmp(&a.snr).unwrap());

    let mut kept: Vec<Detection> = Vec::new();

    'outer: for d in detections.iter() {
        for k in kept.iter() {
            let dx = d.x.abs_diff(k.x);
            let dy = d.y.abs_diff(k.y);
            if dx * dx + dy * dy < min_sep * min_sep {
                continue 'outer;
            }
        }
        kept.push(d.clone());
    }

    *detections = kept;
}
