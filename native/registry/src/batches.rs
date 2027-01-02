/*! Independent construction only. One queue feeds the launcher and its remaining
workers. A slow kick or pair of hats never holds the next group at a barrier.
Each job writes its own slot so worker timing cannot change summation order. */
use std::{sync::Mutex, thread};

pub type Build<'a> = Box<dyn FnOnce() + Send + 'a>;

/** Independent bodies made in score order, even if the low notes take longer. */
pub fn prepare<T: Send>(many: usize, ceiling: usize, make: impl Fn(usize) -> T + Sync) -> Vec<T> {
    prepare_with(many, ceiling, |_| (), |_, i| make(i))
}

/** Reuse a driver, transform plan or scratch buffer across all jobs
taken by one worker. No job allocation or dynamic call per item. */
pub fn prepare_with<S, T: Send>(
    many: usize, ceiling: usize, start: impl Fn(usize) -> S + Sync, make: impl Fn(&mut S, usize) -> T + Sync,
) -> Vec<T> {
    let mut made: Vec<_> = (0..many).map(|_| None).collect();
    distribute(made.iter_mut().enumerate(), ceiling, start, |state, (i, slot)| *slot = Some(make(state, i)));
    made.into_iter().map(Option::unwrap).collect()
}

thread_local! {
    static BUDGET: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/** A chart worker can itself make a rank of pipes or a kit of drums.
Divide the same allowance between nested builders. No process-wide
environment changes are needed while notes are being measured. */
pub fn allowance() -> usize {
    if let Some(limit) = BUDGET.get() { return limit; }
    let available = thread::available_parallelism().map_or(1, |n| n.get());
    let limit = std::env::var("MUSEBOTS_FIT_THREADS")
        .ok()
        .and_then(|v| v.parse::<std::num::NonZeroUsize>().ok())
        .map_or(available, |n| n.get());
    limit.min(available)
}

fn within<R>(limit: usize, run: impl FnOnce() -> R) -> R {
    struct Restore(Option<usize>);
    impl Drop for Restore {
        fn drop(&mut self) { BUDGET.set(self.0); }
    }
    let _reset = Restore(BUDGET.replace(Some(limit)));
    run()
}

pub fn build(jobs: Vec<Build<'_>>, ceiling: usize) {
    distribute(jobs.into_iter(), ceiling, |_| (), |_, job| job());
}

fn distribute<I: ExactSizeIterator + Send, S>(
    jobs: I, ceiling: usize, start: impl Fn(usize) -> S + Sync, run: impl Fn(&mut S, I::Item) + Sync,
) {
    if jobs.len() == 0 { return; }
    let budget = allowance();
    let workers = budget.min(jobs.len()).min(ceiling);
    if workers <= 1 {
        let mut state = start(0);
        for job in jobs { run(&mut state, job); }
        return;
    }
    let queue = Mutex::new(jobs);
    let work = |index| within(budget / workers, || {
        let mut state = None;
        loop {
            let next = queue.lock().unwrap().next();
            let Some(job) = next else { break };
            run(state.get_or_insert_with(|| start(index)), job);
        }
    });
    thread::scope(|scope| {
        let work = &work;
        for i in 1..workers {
            if thread::Builder::new().spawn_scoped(scope, move || work(i)).is_err() { break; }
        }
        work(0);
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nested_builders_share_the_original_budget() {
        let before = allowance();
        within(2, || {
            assert_eq!(prepare(4, 2, |_| allowance()), [1; 4]);
            assert_eq!(allowance(), 2);
            assert_eq!(prepare(1, 1, |_| allowance()), [2]);
        });
        assert_eq!(allowance(), before);
    }

    #[test]
    fn one_state_per_participating_worker() {
        use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
        let starts = AtomicUsize::new(0);
        let start = |worker| { starts.fetch_add(1, Relaxed); (worker, 0) };
        let run = |s: &mut (usize, usize), i| { s.1 += 1; (i, s.0, s.1) };
        assert!(prepare_with(0, 2, start, run).is_empty());
        assert_eq!(starts.load(Relaxed), 0);
        let mut calls = [0; 2];
        for (n, (i, worker, sequence)) in prepare_with(37, 2, start, run).into_iter().enumerate() {
            calls[worker] += 1;
            assert_eq!(n, i);
            assert_eq!(calls[worker], sequence);
        }
        assert_eq!(starts.load(Relaxed), calls.iter().filter(|&&v| v > 0).count());
    }

    #[test]
    fn empty_serial_and_parallel_jobs_keep_order() {
        assert!(prepare(0, 1, |_| unreachable!()).is_empty());
        let caller = thread::current().id();
        let ids = prepare(5, 1, |_| thread::current().id());
        assert!(ids.into_iter().all(|id| id == caller));
        assert_eq!(prepare(7, 2, |i| 2 * i), [0, 2, 4, 6, 8, 10, 12]);
    }
}
