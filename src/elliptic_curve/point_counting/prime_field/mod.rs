use crate::bigint::i512::I512;
use crate::bigint::u256::U256;
use crate::bigint::u512::{NonZeroU512, NonZeroU512WithInfinity, U512};
use crate::elliptic_curve::{EllipticCurveOrder, ShortWeierstrassEllipticCurve};
use crate::field::prime_field::PrimeField;
use crate::field::FieldValue;

mod cornacchia;
mod naive;
mod schoof;

/// Minimum field characteristic at which Cornacchia's algorithm starts being used
const CORNACCHIA_THRESHOLD: u128 = 50;

/// Minimum field characteristic at which the Schoof algorithm starts being used for point counting
const SCHOOF_THRESHOLD: u128 = 170000;

impl<const P: U256> EllipticCurveOrder for ShortWeierstrassEllipticCurve<PrimeField<P>> {
    fn order(&self) -> NonZeroU512WithInfinity {
        let order = if P > CORNACCHIA_THRESHOLD
            && (self.a().is_additive_identity() || self.b().is_additive_identity())
        {
            // Use Cornacchia's algorithm when either a=0 (j=0) or b=0 (j=1728).
            let trace = cornacchia::frobenius_trace(self);
            U512::from(P + 1u64) - I512::from(trace)
        } else if P < SCHOOF_THRESHOLD {
            // Use the naive approach on small order curves.
            naive::count_points_naive(self).into()
        } else {
            // Use the Schoof algorithm on large order curves.
            let trace = schoof::frobenius_trace(self);
            U512::from(P + 1u64) - I512::from(trace)
        };

        NonZeroU512WithInfinity::Finite(NonZeroU512::new(order).expect("EC order must be positive"))
    }
}
