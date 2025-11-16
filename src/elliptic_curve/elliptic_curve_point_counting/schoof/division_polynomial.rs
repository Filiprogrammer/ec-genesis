use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::field::{Field, FieldValue};
use crate::polynomial::univariate_polynomial::{UnivariatePolynomial, UnivariatePolynomialRing};

// Calculate the nth division polynomial of the provided elliptic curve.
// When n is even, the 2y-factor is omitted.
// TODO: Maybe move this to EllipticCurve and make it public but then it might have to return a BivariatePolynomial to make it work generally also for general Weierstrass curves.
pub fn nth_division_polynomial<F: Field>(
    n: u32,
    curve: &ShortWeierstrassEllipticCurve<F>,
) -> UnivariatePolynomial<F> {
    let field = curve.field();
    let poly_ring = UnivariatePolynomialRing::new(field);
    let y_squared = poly_ring.polynomial(vec![
        curve.b().clone(),
        curve.a().clone(),
        field.value(0),
        field.value(1),
    ]);

    if n == 0 {
        // \psi_0 = 0
        poly_ring.additive_identity()
    } else if n == 1 {
        // \psi_1 = 1
        poly_ring.polynomial(vec![field.value(1)])
    } else if n == 2 {
        // \psi_2 = 2y
        poly_ring.polynomial(vec![field.value(1)])
    } else if n == 3 {
        // \psi_3 = 3x^4 + 6ax^2 + 12bx - a^2
        poly_ring.polynomial(vec![
            -F::Value::mul(curve.a(), curve.a()),
            field.value(12) * curve.b(),
            field.value(6) * curve.a(),
            field.value(0),
            field.value(3),
        ])
    } else if n == 4 {
        // \psi_4 = 2y * (2x^6 + 10ax^4 + 40bx^3 - 10a^2x^2 - 8abx - 16b^2 - 2a^3)
        poly_ring.polynomial(vec![
            -field.value(16) * curve.b() * curve.b()
                - field.value(2) * curve.a() * curve.a() * curve.a(),
            -field.value(8) * curve.a() * curve.b(),
            -field.value(10) * curve.a() * curve.a(),
            field.value(40) * curve.b(),
            field.value(10) * curve.a(),
            field.value(0),
            field.value(2),
        ])
    } else {
        let m = n / 2;
        let psi_m_minus_1 = nth_division_polynomial(m - 1, curve);
        let psi_m = nth_division_polynomial(m, curve);
        let psi_m_plus_1 = nth_division_polynomial(m + 1, curve);
        let psi_m_plus_2 = nth_division_polynomial(m + 2, curve);

        if (n % 2) == 1 {
            // n is odd
            // \psi_{2m+1} = \psi_{m+2} * \psi_m^3 - \psi_{m-1} * \psi_{m+1}^3
            let lhs = psi_m_plus_2 * &psi_m * &psi_m * &psi_m;
            let rhs = psi_m_minus_1 * &psi_m_plus_1 * &psi_m_plus_1 * &psi_m_plus_1;
            let y_factor = y_squared.mul_constant(&field.value(16)) * y_squared;
            if m.is_multiple_of(2) {
                // m is even
                y_factor * lhs - rhs
            } else {
                // m is odd
                lhs - y_factor * rhs
            }
        } else {
            // n is even
            // \psi_{2m} = (\psi_m / 2y) * (\psi_{m+2} * \psi_{m-1}^2 - \psi_{m-2} * \psi_{m+1}^2)
            let psi_m_minus_2 = nth_division_polynomial(m - 2, curve);
            psi_m
                * (psi_m_plus_2 * &psi_m_minus_1 * &psi_m_minus_1
                    - psi_m_minus_2 * &psi_m_plus_1 * &psi_m_plus_1)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::nth_division_polynomial;
    use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
    use crate::field::prime_field::PrimeField;
    use crate::field::Field;

    #[test]
    fn test_prime_field_nth_division_polynomial() {
        let field = PrimeField::<{ 11.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(5);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();

        // \psi_1 = 1
        // \psi_2 = 2y
        // \psi_3 = 3x^4 + x^2 + 5x - 4
        // \psi_4 = y(2x^6 + 9x^4 + 2x^3 + 4x^2 + 8x + 2)

        let div_poly = nth_division_polynomial(5, &ec);
        // ```sage
        // E = EllipticCurve(GF(11), [2, 5])
        // print(E.division_polynomial(5))
        // ```
        // \psi_5 = \psi_4 * \psi_2^3 - \psi_1 * \psi_3^3
        // \psi_5 = 5x^12 + 3x^10 + 8x^9 + 9x^8 + 2x^7 + 4x^6 + 6x^5 + 10x^4 + 3x^3 + 8x^2 + 3x + 6
        let expected = vec![6, 3, 8, 3, 10, 6, 4, 2, 9, 8, 3, 0, 5];
        let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();
        assert!(div_poly.coefficients() == &expected);

        let div_poly = nth_division_polynomial(6, &ec);
        // ```sage
        // E = EllipticCurve(GF(11), [2, 5])
        // print(E.division_polynomial(6, two_torsion_multiplicity=0))
        // ```
        // \psi_6 = (\psi_3 / (2y)) * (\psi_5 * \psi_2^2 - \psi_1 * \psi_4^2)
        // \psi_6 = y(3x^16 + x^14 + 5x^13 + 7x^12 + 2x^10 + 6x^8 + 9x^7 + 8x^6 + 2x^5 + 6x^4 + 8x^3 + 2x^2 + 5x + 3)
        let expected = vec![3, 5, 2, 8, 6, 2, 8, 9, 6, 0, 2, 0, 7, 5, 1, 0, 3];
        let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();
        assert!(div_poly.coefficients() == &expected);

        let div_poly = nth_division_polynomial(7, &ec);
        // ```sage
        // E = EllipticCurve(GF(11), [2, 5])
        // print(E.division_polynomial(7))
        // ```
        // \psi_7 = \psi_5 * \psi_3^3 - \psi_2 * \psi_4^3
        // \psi_7 = 7x^24 + 8x^21 + 9x^20 + 2x^19 + 3x^18 + 6x^17 + 8x^16 + 10x^15 + 8x^14 + 3x^13 + 4x^12 + 9x^11 + 8x^9 + 3x^7 + 2x^6 + 4x^5 + 4x^3 + x^2 + 9x + 2
        let expected = vec![
            2, 9, 1, 4, 0, 4, 2, 3, 0, 8, 0, 9, 4, 3, 8, 10, 8, 6, 3, 2, 9, 8, 0, 0, 7,
        ];
        let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();
        assert!(div_poly.coefficients() == &expected);

        let div_poly = nth_division_polynomial(8, &ec);
        // ```sage
        // E = EllipticCurve(GF(11), [2, 5])
        // print(E.division_polynomial(8, two_torsion_multiplicity=0))
        // ```
        // \psi_8 = (\psi_4 / (2y)) * (\psi_6 * \psi_3^2 - \psi_2 * \psi_5^2)
        // \psi_8 = y(4x^30 + x^28 + 4x^27 + 3x^26 + 10x^25 + 9x^24 + 9x^23 + 5x^22 + 10x^21 + 3x^20 + x^19 + 2x^17 + 8x^16 + 10x^15 + 10x^14 + 7x^13 + 3x^12 + 10x^9 + x^8 + 6x^7 + 6x^6 + 6x^5 + 5x^3 + 8x^2 + 10x + 2)
        let expected = vec![
            2, 10, 8, 5, 0, 6, 6, 6, 1, 10, 0, 0, 3, 7, 10, 10, 8, 2, 0, 1, 3, 10, 5, 9, 9, 10, 3,
            4, 1, 0, 4,
        ];
        let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();
        assert!(div_poly.coefficients() == &expected);

        let div_poly = nth_division_polynomial(9, &ec);
        // ```sage
        // E = EllipticCurve(GF(11), [2, 5])
        // print(E.division_polynomial(9))
        // ```
        // \psi_9 = \psi_6 * \psi_4^2 - \psi_3 * \psi_5^3
        // \psi_9 = 9x^40 + 9x^38 + 6x^37 + x^36 + 7x^35 + 8x^34 + x^33 + x^32 + 10x^31 + 3x^30 + 7x^29 + 4x^28 + 3x^27 + 9x^26 + 6x^25 + x^24 + 3x^23 + 2x^22 + 10x^21 + 6x^20 + 3x^19 + 3x^18 + 7x^17 + 2x^16 + 6x^14 + 4x^13 + 4x^12 + 5x^11 + 2x^10 + 6x^8 + 10x^7 + 9x^6 + 3x^5 + 3x^4 + 6x^3 + 3x^2 + x + 3
        let expected = vec![
            3, 1, 3, 6, 3, 3, 9, 10, 6, 0, 2, 5, 4, 4, 6, 0, 2, 7, 3, 3, 6, 10, 2, 3, 1, 6, 9, 3,
            4, 7, 3, 10, 1, 1, 8, 7, 1, 6, 9, 0, 9,
        ];
        let expected: Vec<_> = expected.into_iter().map(|x| field.value(x)).collect();
        assert!(div_poly.coefficients() == &expected);
    }
}
