/*! States of the actual opening on the measured section. Record only changes. A front contact
can coexist with an airway behind it. A section's harmonic mean does not give the jet's exit. */
use super::{super::masses::Geometry, Trace, MIN_AREA_CM2};
use serde::Serialize;

#[derive(Default, Serialize)]
pub(super) struct Openings {
    steps: usize,
    #[serde(skip)]
    previous: f64,
    changes: Vec<Change>,
    #[serde(skip)]
    seal: Option<(usize, usize)>,
    advances: Vec<Advance>,
}

#[derive(Serialize)]
struct Change {
    step: usize,
    apart: bool,
    narrowing: bool,
    wider: bool,
}

/** A contact can spread after the first passage shuts. For a face to
advance, the adjacent open section has to seal, with the old face still
shut. Sound from the new face cannot cross the old one. */
#[derive(Serialize)]
struct Advance {
    step: usize,
    section: usize,
    lips: bool,
}

impl Openings {
    pub(super) fn passage(&mut self, closed: Option<(usize, usize)>) {
        let was = std::mem::replace(&mut self.seal, closed);
        let (Some((rear, tip)), Some((back, front)), Some(step)) = (was, closed, self.steps.checked_sub(1)) else {
            return;
        };
        let branch = super::tube::FIRST_MOUTH_SECTION;
        if front == tip + 1 && back <= tip {
            self.advances.push(Advance { step, section: front, lips: true });
            if front < branch {
                self.advances.push(Advance { step, section: front, lips: false });
            }
        }
        if back + 1 == rear && rear <= front && back >= branch {
            self.advances.push(Advance { step, section: back, lips: false });
        }
    }

    fn record(&mut self, g: &Geometry) {
        let least = g.least.max(MIN_AREA_CM2);
        let apart = g.apart();
        let narrowing = self.steps > 0 && least <= self.previous;
        let wider = g.openings[1].max(MIN_AREA_CM2) > least;
        if !self
            .changes
            .last()
            .is_some_and(|e| (e.apart, e.narrowing, e.wider) == (apart, narrowing, wider))
        {
            self.changes.push(Change {
                step: self.steps,
                apart,
                narrowing,
                wider,
            });
        }
        self.previous = least;
        self.steps += 1;
    }
}

impl Trace {
    /// Also record changes in the two margins and in the jet's actual least opening.
    pub fn follow_openings(&mut self) {
        self.1 = Some(Box::default());
    }

    #[inline]
    pub(in crate::v24) fn note_openings(&mut self, geometry: &Geometry) {
        if let Some(kept) = &mut self.1 {
            kept.record(geometry);
        }
    }

    /// One record for one utterance, its time in trace steps from zero.
    pub fn write_openings(&self, path: &str) -> Result<(), String> {
        let motion = self
            .1
            .as_ref()
            .filter(|m| m.steps > 0)
            .ok_or("no fold positions, use masses=exact with trace=")?;
        let out = std::fs::File::create_new(path).map_err(|e| format!("{path}: {e}"))?;
        let mut writer = std::io::BufWriter::new(out);
        serde_json::to_writer(&mut writer, motion).map_err(|e| format!("{path}: {e}"))?;
        std::io::Write::flush(&mut writer).map_err(|e| format!("{path}: {e}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_contact_spreads_only_when_the_next_open_section_also_shuts() {
        let mouth = super::super::tube::FIRST_MOUTH_SECTION;
        let mut kept = Openings::default();
        let a = mouth + 2;
        let mut record = |closed| {
            kept.steps += 1;
            kept.passage(closed);
        };
        record(Some((a, a)));
        record(Some((a, a)));
        record(Some((a, a + 1)));
        record(Some((a - 1, a + 1)));
        record(Some((a, a)));
        record(Some((a + 1, a + 1)));
        record(None);
        record(Some((a + 2, a + 2)));
        record(None);
        record(Some((mouth - 2, mouth - 2)));
        record(Some((mouth - 2, mouth - 1)));
        let actual = kept.advances.iter().map(|e| (e.step, e.section, e.lips)).collect::<Vec<_>>();
        assert_eq!(actual, [
            (2, a + 1, true),
            (3, a - 1, false),
            (10, mouth - 1, true),
            (10, mouth - 1, false),
        ]);
    }

    #[test]
    fn a_contact_is_not_a_seal_and_the_exit_can_be_wider_than_an_interior_minimum() {
        let mut g = Geometry {
            lengths: [1.0; 2],
            openings: [1.0; 2],
            least: 1.0,
            ..Geometry::default()
        };
        g.parts.open_length = [1.0; 2];
        g.parts.contact_length = [1.0; 2];
        assert!(g.contact_area() > 0.0);
        let mut kept = Openings::default();
        kept.record(&g);
        g.least = 0.5;
        kept.record(&g);
        kept.record(&g);
        assert_eq!(kept.changes.len(), 2);
        let e = &kept.changes[1];
        assert!(e.apart && e.narrowing && e.wider);
        g.parts.open_length[0] = 0.0;
        kept.record(&g);
        let e = kept.changes.last().unwrap();
        assert!(!e.apart);
        assert_eq!(e.step, 3);
        assert_eq!(kept.steps, 4);
    }
}
