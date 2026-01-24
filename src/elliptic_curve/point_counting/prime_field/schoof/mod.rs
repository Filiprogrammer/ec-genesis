use crate::bigint::i256::I256;
use crate::bigint::u256::U256;
use crate::elliptic_curve::point::EllipticCurvePointOps;
use crate::elliptic_curve::point::{AffineCoordinates, AffineEllipticCurvePoint};
use crate::elliptic_curve::{EllipticCurve, ShortWeierstrassEllipticCurve};
use crate::field::prime_field::{PrimeField, PrimeFieldValue};
use crate::field::{Field, FieldValue, SqrtResult};
use crate::modular_arithmetic::ChineseRemainderTheorem;
use crate::polynomial::univariate::{UnivariatePolynomialQuotientRing, UnivariatePolynomialRing};
use crate::primes::next_prime;
use std::marker::PhantomData;

mod division_polynomial;
use division_polynomial::nth_division_polynomial;

mod symbolic_point;
use symbolic_point::ProjectiveSymbolicEllipticCurvePoint;

mod pollard_kangaroo;
use pollard_kangaroo::pollard_kangaroo;

// Tunes the crossover point between Schoof's algorithm and Pollard's Kangaroo.
// Higher Value: Prefers Schoof longer. Keeps Kangaroo search space smaller.
// Lower Value: Switches to Kangaroo earlier. Allows larger Kangaroo search space.
const SCHOOF_VS_KANGAROO_COST_FACTOR: u128 = 200;

pub fn frobenius_trace<const P: U256>(
    curve: &ShortWeierstrassEllipticCurve<PrimeField<P>>,
) -> I256 {
    let field = curve.field();

    if P <= 3 {
        unimplemented!("This Schoof's algorithm implementation expects field characteristic > 3");
    }

    let poly_ring = UnivariatePolynomialRing::new(field);
    let y_squared = poly_ring.polynomial(vec![
        curve.b().clone(),
        curve.a().clone(),
        PrimeFieldValue::<P>::ADDITIVE_IDENTITY,
        PrimeFieldValue::<P>::MULTIPLICATIVE_IDENTITY,
    ]);
    let x = poly_ring.polynomial(vec![field.value(0), field.value(1)]);

    // deg(gcd(y^2, x^p - x)) gives the number of roots of y^2. (i.e. affine points where y = 0)
    // * If there are 0 roots:
    //   No point (x, 0) exists. All affine points come in pairs (x, +-y), making their count even.
    //   Adding the point at infinity makes the total point count (and the Frobenius trace) odd.
    //   Therefore: t \equiv 1 (mod 2)
    // * If there are 1 or 3 roots: (2 is impossible for non-singular elliptic curves)
    //   An odd number of points (x, 0) exists. They are their own additive inverses.
    //   The remaining affine points come in pairs. This makes the total count of affine points odd.
    //   Adding the point at infinity makes the total point count (and the Frobenius trace) even.
    //   Therefore: t \equiv 0 (mod 2)
    // Summary: If y^2 has root(s), t2 = 0. If not, t2 = 1.
    let t2 = (y_squared.gcd(&(x.powmod(&P, &y_squared) - &x)).degree() == 0).into();

    // Overflow-free computation of 4 * sqrt(p) rounded down to the next integer
    let psqrt = P.isqrt();
    let l_product_limit =
        (U256::from(psqrt) << 2) + ((P - U256::from(psqrt.widening_mul(psqrt))) << 1) / psqrt;

    let mut l = 2;
    let mut congruences = ChineseRemainderTheorem::new(t2, l);

    while congruences.mod_product() <= &l_product_limit {
        l = next_prime(l); // TODO: This might break with p = 5. l must not equal p (But for some reason it works regardless)

        if l_product_limit > 10000 {
            // Switch to Kangaroo if the remaining search is cheaper than the next Schoof step.
            let schoof_cost = (l as u128).pow(5); // O(l^5)
            let remaining_width = &l_product_limit / congruences.mod_product();
            let kangaroo_cost = remaining_width.isqrt(); // O(sqrt(width))

            if kangaroo_cost < schoof_cost / SCHOOF_VS_KANGAROO_COST_FACTOR {
                break;
            }
        }

        // Compute the l-division polynomial \psi_l over F_p
        let div_poly = nth_division_polynomial(l, curve);

        // p_l = p mod l
        let p_l = P % l;

        // All following polynomials will be in the quotient ring F[x]/(\psi_l)
        let quotient_ring = UnivariatePolynomialQuotientRing::new(poly_ring, div_poly)
            .expect("This division polynomial is guaranteed to be non-zero");

        let x = quotient_ring.residue(x.coefficients().to_vec());
        let x_pow_p = x.pow(&P);
        let x_pow_p_squared = x_pow_p.pow(&P);

        // Calculate y^p / y
        // y^p / y = y^(p - 1) = (y^2)^((p - 1) / 2) = (x^3 + ax + b)^((p - 1) / 2)
        // This gives us an x-only polynomial describing the factor of y.
        let y_squared = quotient_ring.residue(y_squared.coefficients().to_vec());
        let y_pow_p_minus_1 = y_squared.pow(&(P >> 1)); // x-only part of y^p

        // y^(p^2) / y = (y^(p - 1))^(p + 1)
        let y_pow_p_squared_minus_1 = y_pow_p_minus_1.pow(&(P + 1u32)); // x-only part of y^(p^2)

        // Frobenius image \pi(P) = (x^p, y^p)
        let pi_point = ProjectiveSymbolicEllipticCurvePoint::new(
            x_pow_p,
            y_pow_p_minus_1,
            quotient_ring.multiplicative_identity(),
        );

        // \pi^2(P) = (x^(p^2), y^(p^2))
        let pi_squared_point = ProjectiveSymbolicEllipticCurvePoint::new(
            x_pow_p_squared,
            y_pow_p_squared_minus_1,
            quotient_ring.multiplicative_identity(),
        );

        // \pi^2(P) + p_l * P
        let p_l_times_point = ProjectiveSymbolicEllipticCurvePoint::new(
            x,
            quotient_ring.multiplicative_identity(),
            quotient_ring.multiplicative_identity(),
        )
        .mul(p_l, curve);
        let lhs = pi_squared_point.add(&p_l_times_point, curve);

        let mut trace_remainder_candidate = 0;
        let mut rhs = ProjectiveSymbolicEllipticCurvePoint::point_at_infinity(&quotient_ring);
        // Check all trace remainders except the last, which can be implied by process of elimination.
        while trace_remainder_candidate < (l - 1) {
            // Check if the following equation holds:
            // \pi^2(P) + p_l * P = trace_remainder_candidate * \pi(P)
            if lhs == rhs {
                // Trace remainder found
                break;
            }

            trace_remainder_candidate += 1;
            rhs = rhs.add(&pi_point, curve);
        }

        congruences.add_congruence(trace_remainder_candidate, l);
    }

    let l_product = congruences.mod_product().clone();
    let t0_unsigned = congruences.solve();

    // If the CRT modulus exceeds the Hasse interval length, the trace is uniquely determined.
    if l_product > l_product_limit {
        // Map the unsigned CRT-result into the interval [-2*sqrt(p), 2*sqrt(p)].
        let trace = if t0_unsigned > (&l_product >> 1) {
            (t0_unsigned.clone().wrapping_sub(&l_product)).cast_signed()
        } else {
            t0_unsigned.clone().cast_signed()
        };

        return trace;
    }

    // Schoof's algorithm has determined the trace modulo l_product. Meaning:
    // trace = t0 + k * l_product.
    // The remaining search space for k is small enough that solving the Discrete Logarithm Problem
    // using Pollard's Kangaroo is faster than continuing with Schoof.
    // To simplify calculations, avoid potentially negative k by defining k' = k + offset
    let width = &l_product_limit / &l_product;
    let offset = &width >> 1;
    let k_prime_max = width;

    let k_prime = loop {
        // Generate a random point on the elliptic curve
        let x = field.random_value();
        let SqrtResult::Two(y, _) = curve.get_y(&x) else {
            continue;
        };
        let point = AffineEllipticCurvePoint::Finite(AffineCoordinates::new(x, y), PhantomData);

        // Solve for k in the equation: (P + 1 - t0) * point = k * (l_product * point)
        // This boils down to the ECDLP:        target_point = k * base_point
        let base_point = point.mul(&l_product, curve);
        let target_point = point.mul(&(P + 1u64 - &t0_unsigned), curve);

        // Shift both sides by offset, since we are working with k' = k + offset
        // target_point + offset * base_point = (k + offset) * base_point
        let target_point_prime = target_point.add(&base_point.mul(&offset, curve), curve);

        // Now solve the ECDLP for k': target_point' = k' * base_point
        if let Ok(k_prime) =
            pollard_kangaroo(curve, &base_point, target_point_prime, &0.into(), &k_prime_max)
        {
            break k_prime;
        }
        // Failed to find k', try again with a different random point.
    };

    // Recover trace = t0 + (k' - offset) * l_product
    t0_unsigned
        .wrapping_add(&(k_prime * &l_product))
        .wrapping_sub(&(offset * l_product))
        .cast_signed()
}

#[cfg(test)]
mod tests {
    use super::{ShortWeierstrassEllipticCurve, frobenius_trace};
    use crate::field::Field;
    use crate::field::prime_field::PrimeField;

    #[test]
    fn test_frobenius_trace() {
        let field = PrimeField::<{ 7.into() }>::new().unwrap();
        let a = field.value(1);
        let b = field.value(0);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 0);

        let field = PrimeField::<{ 7.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 2);

        let field = PrimeField::<{ 43.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, -2);

        let field = PrimeField::<{ 47.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 0);

        let field = PrimeField::<{ 83.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(5);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, -1);

        let field = PrimeField::<{ 103.into() }>::new().unwrap();
        let a = field.value(0);
        let b = field.value(7);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, -7);

        let field = PrimeField::<{ 2399.into() }>::new().unwrap();
        let a = field.value(0);
        let b = field.value(7);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 0);

        let field = PrimeField::<{ 32771.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 20);

        let field = PrimeField::<{ 65539.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 372);

        let field = PrimeField::<{ 1048583.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 458);

        let field = PrimeField::<{ 16777259.into() }>::new().unwrap();
        let a = field.value(1);
        let b = field.value(2);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, 2628);

        let field = PrimeField::<{ 268435459.into() }>::new().unwrap();
        let a = field.value(1);
        let b = field.value(2);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, -20240);

        let field = PrimeField::<{ 4294967311.into() }>::new().unwrap();
        let a = field.value(1);
        let b = field.value(2);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let trace = frobenius_trace(&ec);
        assert_eq!(trace, -5240);
    }
}
