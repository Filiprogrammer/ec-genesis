use crate::bigint::i256::I256;
use crate::bigint::u256::U256;
use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::field::{Field, FieldValue};
use crate::modular_arithmetic::ChineseRemainderTheorem;
use crate::polynomial::univariate_polynomial::UnivariatePolynomialRing;
use crate::polynomial::univariate_polynomial_quotient_ring::UnivariatePolynomialQuotientRing;
use crate::primes::next_prime;

mod division_polynomial;
use division_polynomial::nth_division_polynomial;

mod symbolic_point;
use symbolic_point::ProjectiveSymbolicEllipticCurvePoint;

pub fn frobenius_trace<F: Field>(curve: &ShortWeierstrassEllipticCurve<F>) -> I256 {
    let field = curve.field();
    let p = F::characteristic();

    if p <= 3 {
        unimplemented!("This Schoof's algorithm implementation expects field characteristic > 3");
    }

    let poly_ring = UnivariatePolynomialRing::new(field);
    let y_squared = poly_ring.polynomial(vec![
        curve.b().clone(),
        curve.a().clone(),
        F::Value::additive_identity(),
        F::Value::multiplicative_identity(),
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
    let t2 = (y_squared.gcd(&(x.powmod(&p, &y_squared) - &x)).degree() == 0).into();

    // Overflow-free computation of 4 * sqrt(p) rounded down to the next integer
    let psqrt = p.isqrt();
    let l_product_limit =
        (U256::from(psqrt) << 2) + ((&p - U256::from(psqrt.widening_mul(psqrt))) << 1) / psqrt;

    let mut l = 2;
    let mut congruences = ChineseRemainderTheorem::new(t2, l);

    while congruences.mod_product() <= &l_product_limit {
        l = next_prime(l); // TODO: This might break with p = 5. l must not equal p (But for some reason it works regardless)

        // Compute the l-division polynomial \psi_l over F_p
        let div_poly = nth_division_polynomial(l, curve);

        // p_l = p mod l
        let p_l = &p % l;

        // All following polynomials will be in the quotient ring F[x]/(\psi_l)
        let ring = UnivariatePolynomialRing::new(field);
        let quotient_ring = UnivariatePolynomialQuotientRing::new(ring, div_poly)
            .expect("This division polynomial is guaranteed to be non-zero");

        let x = quotient_ring.residue(x.coefficients().clone());
        let x_pow_p = x.pow(&p);
        let x_pow_p_squared = x_pow_p.pow(&p);

        // Calculate y^p / y
        // y^p / y = y^(p - 1) = (y^2)^((p - 1) / 2) = (x^3 + ax + b)^((p - 1) / 2)
        // This gives us an x-only polynomial describing the factor of y.
        let y_squared = quotient_ring.residue(y_squared.coefficients().clone());
        let y_pow_p_minus_1 = y_squared.pow(&(&p >> 1)); // x-only part of y^p

        // y^(p^2) / y = (y^(p - 1))^(p + 1)
        let y_pow_p_squared_minus_1 = y_pow_p_minus_1.pow(&(&p + 1u32)); // x-only part of y^(p^2)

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
    let trace_unsigned = congruences.solve();

    // Map the unsigned CRT-result into the interval [-2*sqrt(p), 2*sqrt(p)].
    if trace_unsigned > (&l_product >> 1) {
        (trace_unsigned.wrapping_sub(&l_product)).cast_signed()
    } else {
        trace_unsigned.cast_signed()
    }
}

#[cfg(test)]
mod tests {
    use super::frobenius_trace;
    use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
    use crate::field::prime_field::PrimeField;
    use crate::field::Field;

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
