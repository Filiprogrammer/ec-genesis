use crate::bigint::u256::U256;
use crate::elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::field::prime_field::PrimeField;
use crate::field::{Field, FieldValue};

// Naive point counting approach
// The return value is only 128 bits wide, since this is unsuited for large order curves anyway.
pub fn count_points_naive<const P: U256>(
    curve: &ShortWeierstrassEllipticCurve<PrimeField<P>>,
) -> u128 {
    let mut order = 1; // Start at 1, since this includes the point at infinity
    for x in 0..u128::try_from(P).unwrap() {
        let x = curve.field().value(x);
        let ysquare = &x * &x * &x + curve.a() * x + curve.b();

        if ysquare.is_additive_identity() {
            order += 1;
        } else if ysquare.is_square() {
            order += 2;
        }
    }

    order
}
