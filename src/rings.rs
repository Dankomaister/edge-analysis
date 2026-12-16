//! Confirm both formation and disappearance on the selected trajectory (see Rings.lean).
use crate::Frame;
use std::collections::{BTreeMap, BTreeSet};
use std::num::NonZeroUsize;

/// Unique rings on all candidate rims in one frame. An empty set also
/// represents a selected frame in which no interface could be resolved.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct InterfaceRings(BTreeSet<Vec<u64>>);

impl InterfaceRings {
    pub(crate) fn insert(&mut self, frame: &Frame, rows: &[usize]) {
        let mut ids: Vec<_> = rows.iter().map(|&row| frame.atom_id(row)).collect();
        ids.sort_unstable();
        self.0.insert(ids);
    }

    /// The sorted atom IDs of each ring, in lexicographic order.
    pub fn atom_ids(&self) -> impl ExactSizeIterator<Item = &[u64]> {
        self.0.iter().map(Vec::as_slice)
    }
}

/// A retained frame on the continuous [trajectory](crate::Timeline).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RingTime {
    /// Zero-based global frame number before range selection.
    pub frame: usize,
    /// Continuous simulation step, including any restart offsets.
    pub timestep: i128,
}

/// One closed period of an interface ring, including any brief gaps.
/// [RingTracker::finish] returns all periods for an uncensored ID and
/// none for a censored ID. The ring's lifespan runs from its first
/// closure to its last opening, including intervening time open.
#[derive(Debug, PartialEq, Eq)]
pub struct RingLifetime {
    /// One-based identity, assigned on first detection and reused on reappearance.
    pub id: usize,
    /// Sorted atom IDs, or one-based input rows for frames without IDs.
    pub atom_ids: Vec<u64>,
    /// First sighting in the streak that confirmed closure.
    pub start: RingTime,
    /// Last actual sighting in this period, even if a short gap follows.
    pub last_seen: RingTime,
    /// First absence of a confirmed disappearance. Always present in reports.
    pub disappeared: Option<RingTime>,
    /// Last selected frame of the trajectory.
    pub selection_end: RingTime,
    /// Number of actual sightings in this period, excluding bridged absences.
    pub samples: usize,
}

impl RingLifetime {
    /// Number of atoms in this ring.
    pub fn size(&self) -> usize {
        self.atom_ids.len()
    }

    /// Exclusive end of a closed period. The duration is the difference
    /// between this timestep and the start timestep.
    ///
    /// # Panics
    ///
    /// Panics if a caller constructs an incomplete record with no opening.
    /// [RingTracker::finish] always supplies an opening.
    pub fn end(&self) -> RingTime {
        self.disappeared
            .expect("a completed closed period has a confirmed opening")
    }
}

// A maximal streak of raw detections. Use the ordinal among selected frames
// to count gaps, since neither the frame stride nor the clock need be one.
struct Streak {
    first: usize,
    count: usize,
    start: RingTime,
    last_seen: RingTime,
    first_absence: Option<RingTime>,
}

/// Accumulate consecutive sightings in trajectory order. Store one record
/// per streak and ring, so earlier frames can be discarded.
///
/// ```
/// use edge_analysis::{Analyzer, Frames, RingTime, RingTracker};
/// use std::num::NonZeroUsize;
///
/// let input = include_bytes!("../tests/fixtures/rims.xyz");
/// let mut frames = Frames::new(input.as_slice());
/// let mut analyzer = Analyzer::default();
/// let mut tracker = RingTracker::default();
/// while let Some(frame) = frames.next() {
///     let (_, rings) = analyzer.analyze_with_rings(&frame?, 1.85)?;
///     let clock = frames.timeline();
///     tracker.observe(RingTime {
///         frame: clock.next_index() - 1,
///         timestep: clock.last().unwrap(),
///     }, rings);
/// }
/// let runs = tracker.finish(NonZeroUsize::MIN);
/// let pentagon = runs.iter().find(|r| r.size() == 5).unwrap();
/// assert_eq!(pentagon.atom_ids, [2, 3, 9, 51, 52]);
/// assert_eq!(pentagon.start.frame, 1);
/// assert_eq!(pentagon.end().timestep, 120);
/// assert_eq!(pentagon.end().timestep - pentagon.start.timestep, 10);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Default)]
pub struct RingTracker {
    // Zero-based slot in histories, assigned on first detection.
    ids: BTreeMap<Vec<u64>, usize>,
    histories: Vec<Vec<Streak>>,
    active: Vec<usize>,
    selected: usize,
    last: Option<RingTime>,
}

impl RingTracker {
    /// Supply every selected frame once, in increasing order. An empty set
    /// counts as one absence for each ring. Unselected frames have no effect.
    pub fn observe(&mut self, time: RingTime, rings: InterfaceRings) {
        for atom_ids in rings.0 {
            let slot = *self.ids.entry(atom_ids).or_insert_with(|| {
                self.histories.push(Vec::new());
                self.histories.len() - 1
            });
            let history = &mut self.histories[slot];
            if let Some(run) = history.last_mut().filter(|r| r.first_absence.is_none()) {
                run.last_seen = time;
                run.count += 1;
            } else {
                history.push(Streak {
                    first: self.selected,
                    count: 1,
                    start: time,
                    last_seen: time,
                    first_absence: None,
                });
                self.active.push(slot);
            }
        }
        // Capture the first miss while its timestamp is available. Only
        // rings seen on the current or preceding selection need a visit.
        self.active.retain(|&slot| {
            let run = self.histories[slot].last_mut().unwrap();
            if run.last_seen == time {
                return true;
            }
            run.first_absence = Some(time);
            false
        });
        self.selected += 1;
        self.last = Some(time);
    }

    /// Require `min_samples` consecutive sightings to enter the closed state
    /// and as many consecutive absences to leave it. Date each change to
    /// the first sample in its confirming streak. Omit every period of an
    /// ID if its filtered state is closed at the first or last selected
    /// frame. Sort the remaining periods by size, start and ID.
    pub fn finish(self, min_samples: NonZeroUsize) -> Vec<RingLifetime> {
        let mut periods = Vec::new();
        let Some(selection_end) = self.last else {
            return periods;
        };
        let k = min_samples.get();
        for (atom_ids, slot) in self.ids {
            let history = &self.histories[slot];
            // Only a confirmed initial closure makes the ID left-censored.
            let initial = &history[0];
            if initial.first == 0 && initial.count >= k {
                continue;
            }
            let first_row = periods.len();
            let mut closed_since = None;
            let mut samples = 0;
            for (i, run) in history.iter().enumerate() {
                // Short sightings cannot initiate a closure. Once closed,
                // even one sighting resets a pending disappearance.
                if closed_since.is_none() && run.count < k {
                    continue;
                }
                let start = *closed_since.get_or_insert(run.start);
                samples += run.count;
                let gap_end = history.get(i + 1).map_or(self.selected, |r| r.first);
                let missed = gap_end - (run.first + run.count);
                if missed < k {
                    continue;
                }
                periods.push(RingLifetime {
                    id: slot + 1,
                    atom_ids: atom_ids.clone(),
                    start,
                    last_seen: run.last_seen,
                    disappeared: run.first_absence,
                    selection_end,
                    samples,
                });
                closed_since = None;
                samples = 0;
            }
            // Until sorting, this ID's rows form a contiguous suffix. An
            // unconfirmed final opening invalidates all of them.
            if closed_since.is_some() {
                periods.truncate(first_row);
            }
        }
        periods.sort_unstable_by_key(|run| (run.size(), run.start.frame, run.id));
        periods
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn run_filter_matches_sliding_windows_for_all_ten_frame_histories() {
        for mask in 0..1 << 10 {
            let seen = (0..10).map(|i| mask & (1 << i) != 0).collect::<Vec<_>>();
            for k in 1..=11 {
                // A homogeneous window sets the state, dated to its first
                // observation. Mixed windows preserve the previous state.
                let mut expected = Vec::new();
                let mut start = None;
                let mut left_censored = false;
                for (i, window) in seen.windows(k).enumerate() {
                    if window.iter().all(|&x| x) {
                        left_censored |= i == 0;
                        start.get_or_insert(i);
                    } else if window.iter().all(|&x| !x)
                        && let Some(s) = start.take()
                    {
                        let samples = seen[s..i].iter().filter(|&&b| b).count();
                        // Rings.Complete.evidence places the last actual
                        // sighting immediately before the confirming gap.
                        expected.push((s, i - 1, i, samples));
                    }
                }
                if left_censored || start.is_some() {
                    expected.clear();
                }

                let mut tracker = RingTracker::default();
                for (frame, &detected) in seen.iter().enumerate() {
                    let mut rings = InterfaceRings::default();
                    if detected {
                        rings.0.insert(vec![1, 2, 3, 4, 5]);
                    }
                    tracker.observe(
                        RingTime {
                            frame,
                            timestep: frame as i128,
                        },
                        rings,
                    );
                }
                let actual = tracker.finish(NonZeroUsize::new(k).unwrap());
                let intervals: Vec<_> = actual
                    .iter()
                    .map(|r| (r.start.frame, r.last_seen.frame, r.end().frame, r.samples))
                    .collect();
                assert_eq!(intervals, expected, "history={seen:?}, k={k}");
            }
        }
    }
}
