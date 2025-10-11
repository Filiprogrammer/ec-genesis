use crate::bigint::u256::U256;
use std::cell::Cell;
use std::collections::hash_map::RandomState;
use std::hash::{BuildHasher, Hasher};
use std::thread_local;

// 64-bit Linear congruential generator parameters
const A: u64 = 6364136223846793005;
const C: u64 = 1442695040888963407;

fn generate_pseudo_random_seed() -> u64 {
    RandomState::new().build_hasher().finish()
}

thread_local! {
    static RNG_STATE: Cell<u64> = Cell::new(generate_pseudo_random_seed());
}

pub fn random_u64() -> u64 {
    RNG_STATE.with(|rng_state| {
        let current = rng_state.get();
        let next = current.wrapping_mul(A).wrapping_add(C);
        rng_state.set(next);
        next
    })
}

pub fn random_u128() -> u128 {
    random_u64() as u128 | ((random_u64() as u128) << 64)
}

pub fn random_u256() -> U256 {
    (random_u128(), random_u128()).into()
}
