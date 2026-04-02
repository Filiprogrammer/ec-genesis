use crate::bigint::i256::I256;
use crate::bigint::u256::U256;
use crate::elliptic_curve::point::{
    AffineCoordinates, AffineEllipticCurvePoint, EllipticCurvePointOps,
};
use crate::elliptic_curve::{EllipticCurve, ShortWeierstrassEllipticCurve};
use crate::field::prime_field::PrimeField;
use crate::field::{Field, FieldValue, SqrtResult};
use crate::modular_arithmetic::modular_sqrt;
use std::marker::PhantomData;

pub fn frobenius_trace<const P: U256>(
    curve: &ShortWeierstrassEllipticCurve<PrimeField<P>>,
) -> I256 {
    let d: u64 = if curve.a().is_additive_identity() {
        if P % 3u32 == 2 {
            // The curve is supersingular
            return 0.into();
        }

        3
    } else {
        assert!(curve.b().is_additive_identity());

        if P & 3 == 3 {
            // The curve is supersingular
            return 0.into();
        }

        1
    };

    let u = modular_sqrt::<P>(P - d)
        .expect("sqrt(-d) (mod p) must exist for non-supersingular elliptic curves");

    let limit = P.isqrt();
    let mut r0 = P;
    let mut r1 = u;

    while r1 > limit {
        let r_new = r0 % &r1;
        r0 = r1;
        r1 = r_new;
    }

    let x = r1;
    let y = U256::from(((P - &x * &x) / d).isqrt());
    let t1 = (&x << 1).cast_signed();

    let mut trace_candidates = if curve.a().is_additive_identity() {
        let t2 = (&x + &y * 3u64).cast_signed();
        let t3 = x.wrapping_sub(&(y * 3u64)).cast_signed();
        vec![t1.clone(), -t1, t2.clone(), -t2, t3.clone(), -t3]
    } else {
        let t2 = (y << 1).cast_signed();
        vec![t1.clone(), -t1, t2.clone(), -t2]
    };

    loop {
        let x = curve.field().random_value();
        let SqrtResult::Two(y, _) = curve.get_y(&x) else {
            continue;
        };

        // Find the trace t that satisfies: (P + 1) * point = t * point
        let point = AffineEllipticCurvePoint::Finite(AffineCoordinates::new(x, y), PhantomData);
        let lhs = point.mul(&(P + 1u64), curve);

        let mut i = 0;
        while i < trace_candidates.len() && trace_candidates.len() > 1 {
            let t = &trace_candidates[i];

            let rhs = if t.is_negative() {
                -point.mul(&(-t.clone()).cast_unsigned(), curve)
            } else {
                point.mul(&t.clone().cast_unsigned(), curve)
            };

            if lhs == rhs {
                i += 1;
            } else {
                trace_candidates.swap_remove(i);
            }
        }

        if trace_candidates.len() == 1 {
            break trace_candidates[0].clone();
        }
    }
}
