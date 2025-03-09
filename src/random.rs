use std::cell::Cell;
use std::thread_local;
use std::time::{SystemTime, UNIX_EPOCH};

// 64-bit Linear congruential generator parameters
const A: u64 = 6364136223846793005;
const C: u64 = 1442695040888963407;

fn get_timestamp_seed() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("Time must not go backwards")
        .as_nanos() as u64
}

thread_local! {
    static RNG_STATE: Cell<u64> = Cell::new(get_timestamp_seed());
}

pub fn random() -> u64 {
    RNG_STATE.with(|rng_state| {
        let current = rng_state.get();
        let next = current.wrapping_mul(A).wrapping_add(C);
        rng_state.set(next);
        next
    })
}
