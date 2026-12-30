/*! Large solver arrays share a process allowance. A buffer owns
both its storage and the claim for its payload. Dropping the buffer
returns the bytes, including on early return and unwinding. */
use crate::arithmetic::{ONE, ZERO};
use std::ops::{Deref, DerefMut};
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Arc, OnceLock,
};

const EMPTY: usize = ZERO as usize;
const ROW: usize = ONE as usize;

struct Pool {
    total: usize,
    reserved: usize,
    used: AtomicUsize,
}

/** Clones and references share the same counter across worker threads. */
#[derive(Clone)]
pub struct Budget(Arc<Pool>);

struct Claim {
    budget: Budget,
    bytes: usize,
}

impl Drop for Claim {
    fn drop(&mut self) {
        self.budget.0.used.fetch_sub(self.bytes, Ordering::Release);
    }
}

/** The elements are dropped first. Only expose the fixed-length slice. */
pub struct Workspace<T> {
    elements: Vec<T>,
    _claim: Claim,
}

impl<T> Deref for Workspace<T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        &self.elements
    }
}

impl<T> DerefMut for Workspace<T> {
    fn deref_mut(&mut self) -> &mut [T] {
        &mut self.elements
    }
}

impl Budget {
    pub fn new(bytes: usize) -> Self {
        Self::with_reservation(bytes, bytes)
    }

    fn with_reservation(total: usize, reserved: usize) -> Self {
        Self(Arc::new(Pool { total, reserved: reserved.min(total), used: AtomicUsize::new(EMPTY) }))
    }

    /** The launcher sets a process budget before starting the engine.
    Standalone programs still check dimensions and allocation errors. */
    pub fn process() -> Result<&'static Self, String> {
        static BUDGET: OnceLock<Result<Budget, String>> = OnceLock::new();
        BUDGET
            .get_or_init(|| {
                let read = |name: &str| match std::env::var(name) {
                    Ok(s) => s.parse().ok().filter(|n| *n > EMPTY).ok_or_else(|| format!("invalid {name}")),
                    Err(std::env::VarError::NotPresent) => Ok(usize::MAX),
                    Err(e) => Err(e.to_string()),
                };
                Ok(Self::with_reservation(read("MUSEBOTS_FIT_MEMORY_BYTES")?, read("MUSEBOTS_FIT_RESERVED_BYTES")?))
            })
            .as_ref()
            .map_err(Clone::clone)
    }

    pub fn available(&self) -> usize {
        self.0.total - self.0.used.load(Ordering::Acquire)
    }

    fn claim(&self, bytes: usize, limit: usize) -> Result<Claim, String> {
        self.0
            .used
            .fetch_update(Ordering::AcqRel, Ordering::Acquire, |used| used.checked_add(bytes).filter(|&n| n <= limit))
            .map_err(|used| format!("solver workspace needs {bytes} bytes, {} of {limit} available", limit.saturating_sub(used)))?;
        Ok(Claim { budget: self.clone(), bytes })
    }

    /** The two dimensions and their byte count are checked before
    reserving storage. An allocator error releases the claim as well. */
    pub fn matrix<T: Copy>(&self, rows: usize, columns: usize, initial: T) -> Result<Workspace<T>, String> {
        let length = rows.checked_mul(columns).ok_or("solver dimensions overflow")?;
        self.allocate(length, initial, self.0.total)
    }

    /** Optional caches use only reserved space and leave the requested
    number of bytes available for the next mandatory calculation. */
    pub fn cache<T: Copy>(&self, length: usize, initial: T, leave: usize) -> Option<Workspace<T>> {
        self.allocate(length, initial, self.0.reserved.checked_sub(leave)?).ok()
    }

    fn allocate<T: Copy>(&self, length: usize, initial: T, limit: usize) -> Result<Workspace<T>, String> {
        let bytes = length.checked_mul(std::mem::size_of::<T>()).ok_or("solver byte count overflow")?;
        let claim = self.claim(bytes, limit)?;
        let mut elements = Vec::new();
        elements.try_reserve_exact(length).map_err(|e| format!("cannot reserve {bytes} solver bytes: {e}"))?;
        elements.resize(length, initial);
        Ok(Workspace { elements, _claim: claim })
    }

    pub fn vector<T: Copy>(&self, length: usize, initial: T) -> Result<Workspace<T>, String> {
        self.matrix(ROW, length, initial)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overflow_and_reservation_failure_return_the_entire_allowance() {
        let all = Budget::new(usize::MAX);
        assert!(all.matrix(usize::MAX, 2, 0u8).is_err());
        assert!(all.vector(usize::MAX, 0u16).is_err());
        assert!(all.vector(usize::MAX, 0u8).is_err());
        assert_eq!(all.available(), usize::MAX);
    }

    #[test]
    fn a_cache_does_not_borrow_or_crowd_out_the_calculation() {
        let budget = Budget::with_reservation(128, 64);
        assert!(budget.cache(9, 0u32, 32).is_none());
        let _cache = budget.cache(8, 0u32, 32).unwrap();
        let _calculation = budget.vector(12, 0f64).unwrap();
        assert_eq!(budget.available(), 0);
        assert!(budget.cache(1, 0u8, 0).is_none());
    }

    #[test]
    fn sibling_workers_share_a_single_claim_limit() {
        let budget = Budget::new(64);
        {
            let mut array = budget.matrix(2, 3, 0f64).unwrap();
            array[5] = 42.;
            assert_eq!(budget.available(), 16);
            let other = budget.clone();
            std::thread::spawn(move || {
                assert!(other.vector(3, 0u64).is_err());
                let _last = other.vector(2, 0u64).unwrap();
                assert_eq!(other.available(), 0);
            })
            .join()
            .unwrap();
            assert_eq!(array[5], 42.);
            assert_eq!(budget.available(), 16);
        }
        assert_eq!(budget.available(), 64);
    }
}
