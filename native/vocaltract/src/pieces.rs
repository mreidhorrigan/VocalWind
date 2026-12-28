/*!
    Long work on a voice cut into pieces -- its returns' sayings (parting.rs), the chart's (chart.rs) --, so many at once and each
    kept as it is done, so that work that comes to its time, or is stopped, goes on from there by the same command. */
use musebots_registry::units::SECONDS_PER_MINUTE;
use serde::{de::DeserializeOwned, Serialize};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

/// A scheduled voice job can use fewer workers than the machine or command permits.
pub(crate) fn workers(requested: usize) -> usize {
    bounded(requested, std::env::var("MUSEBOTS_FIT_THREADS").ok().as_deref())
}

fn bounded(requested: usize, budget: Option<&str>) -> usize {
    budget.and_then(|s| s.parse::<std::num::NonZeroUsize>().ok()).map_or(requested, |n| requested.min(n.get()))
}

/// How work is done: on so many threads; each piece kept in a folder where one is given; and until when, where it is not to run on.
#[derive(Clone, Debug, Default)]
pub struct Work {
    pub workers: usize,
    pub kept: Option<PathBuf>,
    pub until: Option<Instant>,
}

/// What work that came to its `Work::until` says.
pub const MORE_TO_DO: &str = "more is to be done";

/// What a program ends with that came to its time and is to go on by the same command.
pub const GOES_ON: i32 = 1;

/// Where the piece `at` of `what` is kept in a folder.
pub fn kept(folder: &Path, what: &str, at: usize) -> PathBuf {
    folder.join(format!("{what}-{at}.json"))
}

/// A piece kept, none where it is not there or not whole.
pub fn read<S: DeserializeOwned>(file: &Path) -> Option<S> {
    serde_json::from_slice(&std::fs::read(file).ok()?).ok()
}

impl Work {
    /// The work `args` ask for: `threads=` (half the machine's where none is said), `minutes=` at most, and `kept=` its folder, made where it is not there.
    pub fn asked(args: &[String]) -> Result<Work, String> {
        let told = |name: &str| crate::v24::voice::asked(args, name);
        let number = |name: &str| told(name).map(|_| crate::v24::voice::number(args, name)).transpose();
        let kept = told("kept").map(PathBuf::from);
        if let Some(folder) = &kept {
            std::fs::create_dir_all(folder).map_err(|e| format!("{}: {e}", folder.display()))?;
        }
        let half = || std::thread::available_parallelism().map_or(1, |n| n.get().div_ceil(musebots_registry::arithmetic::PAIR));
        Ok(Work { workers: workers(number("threads")?.map_or_else(half, |n| n as usize)), until: number("minutes")?.map(|m| Instant::now() + Duration::from_secs_f64(m * SECONDS_PER_MINUTE)), kept })
    }

    /// What `make` makes of each asked, in the order asked; the first refusal, where one is. `what` they are, and which of them, is what they are kept by.
    pub fn each<A: Sync, S: Send + Serialize + DeserializeOwned>(&self, what: &str, asked: &[A], make: impl Fn(&A) -> Result<S, String> + Sync) -> Result<Vec<S>, String> {
        let numbered: Vec<(usize, &A)> = asked.iter().enumerate().collect();
        self.some(what, &numbered, |a| make(a))
    }

    /// The same of some of a longer row, each with its place in that.
    pub fn some<A: Sync, S: Send + Serialize + DeserializeOwned>(&self, what: &str, asked: &[(usize, A)], make: impl Fn(&A) -> Result<S, String> + Sync) -> Result<Vec<S>, String> {
        let next = AtomicUsize::new(0);
        let once = |(at, one): &(usize, A)| -> Result<S, String> {
            let file = self.kept.as_ref().map(|folder| kept(folder, what, *at));
            if let Some(made) = file.as_deref().and_then(read) {
                return Ok(made);
            }
            if self.until.is_some_and(|until| Instant::now() > until) {
                return Err(MORE_TO_DO.into());
            }
            let made = make(one)?;
            if let Some(file) = file {
                let part = file.with_extension("part");
                let text = serde_json::to_vec(&made).map_err(|e| e.to_string())?;
                std::fs::write(&part, text).and_then(|()| std::fs::rename(&part, &file)).map_err(|e| format!("{}: {e}", file.display()))?;
            }
            Ok(made)
        };
        let one = || {
            let at = next.fetch_add(1, Ordering::Relaxed);
            asked.get(at).map(|a| (at, once(a)))
        };
        let mut made: Vec<(usize, Result<S, String>)> = std::thread::scope(|scope| {
            let some: Vec<_> = (0..workers(self.workers.max(1))).map(|_| scope.spawn(|| std::iter::from_fn(one).collect::<Vec<_>>())).collect();
            some.into_iter().flat_map(|w| w.join().unwrap_or_default()).collect()
        });
        made.sort_by_key(|(at, _)| *at);
        if made.len() != asked.len() {
            return Err(format!("{what}: not every piece was done"));
        }
        made.into_iter().map(|(_, s)| s).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_scheduler_can_limit_the_inner_workers_without_creating_extra_work() {
        assert_eq!(bounded(4, Some("1")), 1);
        assert_eq!(bounded(1, Some("4")), 1);
        assert_eq!(bounded(0, Some("1")), 0);
        for budget in [None, Some("0"), Some("invalid")] {
            assert_eq!(bounded(3, budget), 3);
        }
    }

    #[test]
    fn work_that_came_to_its_time_goes_on_from_what_it_kept() {
        let folder = Path::new(env!("OUT_DIR")).join(format!("pieces-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let work = Work { workers: 2, kept: Some(folder.clone()), until: None };
        let made = AtomicUsize::new(0);
        let double = |x: &f64| {
            made.fetch_add(1, Ordering::Relaxed);
            Ok(x + x)
        };
        assert_eq!(work.some("doubles", &[(1, 2.0)], double), Ok(vec![4.0]));
        let over = Work { until: Some(Instant::now() - Duration::from_secs_f64(1.0)), ..work.clone() };
        assert_eq!(over.each("doubles", &[1.0, 2.0], double), Err(MORE_TO_DO.into()));
        assert_eq!(work.each("doubles", &[1.0, 2.0, 3.0], double), Ok(vec![2.0, 4.0, 6.0]));
        assert_eq!(made.load(Ordering::Relaxed), 3, "a piece kept was made again");
        [0, 1, 2].iter().for_each(|at| std::fs::remove_file(kept(&folder, "doubles", *at)).unwrap());
        std::fs::remove_dir(&folder).unwrap();
    }
}
