/// The C++'s values, read in order, and how many of the port's are the same to the bit; the first that is not.
pub struct Check {
    pub reference: Vec<f64>,
    pub at: usize,
    pub same: usize,
    pub first: Option<(String, f64, f64)>,
}

impl Check {
    pub fn put(&mut self, ours: f64, what: impl Fn() -> String) {
        let theirs = self.reference[self.at];
        if ours.to_bits() == theirs.to_bits() {
            self.same += 1;
        } else if self.first.is_none() {
            self.first = Some((what(), ours, theirs));
        }
        self.at += 1;
    }
}
