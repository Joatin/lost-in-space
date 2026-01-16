use crate::primitives::Centroid;

pub struct CentroidMatch<'a> {
    pub centroid_a: &'a Centroid,
    pub centroid_b: &'a Centroid,
}
