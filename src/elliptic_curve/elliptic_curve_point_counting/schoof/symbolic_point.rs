use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
use crate::field::{Field, FieldValue};
use crate::polynomial::univariate_polynomial_quotient_ring::{
    UnivariatePolynomialQuotientRing, UnivariatePolynomialResidue,
};

#[derive(Clone)]
pub struct ProjectiveSymbolicEllipticCurvePoint<F: Field> {
    x: UnivariatePolynomialResidue<F>,
    y_x_only: UnivariatePolynomialResidue<F>,
    z: UnivariatePolynomialResidue<F>,
}

impl<F: Field> ProjectiveSymbolicEllipticCurvePoint<F> {
    pub fn new(
        x: UnivariatePolynomialResidue<F>,
        y_x_only: UnivariatePolynomialResidue<F>,
        z: UnivariatePolynomialResidue<F>,
    ) -> Self {
        Self { x, y_x_only, z }
    }

    pub fn point_at_infinity(quotient_ring: &UnivariatePolynomialQuotientRing<F>) -> Self {
        Self {
            x: quotient_ring.additive_identity(),
            y_x_only: quotient_ring.residue(vec![F::Value::multiplicative_identity()]),
            z: quotient_ring.additive_identity(),
        }
    }

    pub fn x(&self) -> &UnivariatePolynomialResidue<F> {
        &self.x
    }

    pub fn y_x_only(&self) -> &UnivariatePolynomialResidue<F> {
        &self.y_x_only
    }

    pub fn z(&self) -> &UnivariatePolynomialResidue<F> {
        &self.z
    }

    pub fn is_point_at_infinity(&self) -> bool {
        self.z.is_additive_identity()
    }

    // EC Projective symbolic point doubling based on the "dbl-2007-bl" formulas
    pub fn double(&self, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        let quotient_ring = self.x.quotient_ring();

        if self.y_x_only.is_additive_identity() || self.z.is_additive_identity() {
            return Self::point_at_infinity(quotient_ring);
        }

        let y_squared = quotient_ring.residue(vec![
            curve.b().clone(),
            curve.a().clone(),
            F::Value::additive_identity(),
            F::Value::multiplicative_identity(),
        ]);
        let y_pow_4 = &y_squared * &y_squared;

        let px_squared = &self.x * &self.x;
        let pz_squared = &self.z * &self.z;
        let w =
            pz_squared.mul_constant(curve.a()) + px_squared.mul_constant(&curve.field().value(3));
        let py_times_pz = &self.y_x_only * &self.z;
        let s_x_only = &py_times_pz + &py_times_pz;
        let s_x_only_cubed = &s_x_only * &s_x_only * &s_x_only;
        let s_x_only_times_y_squared = &y_squared * &s_x_only;
        let r = &s_x_only_times_y_squared * &self.y_x_only;
        let r_squared = &r * &r;
        let px_plus_r = &self.x + r;
        let b = &px_plus_r * &px_plus_r - &px_squared - &r_squared;
        let h = (&w * &w) - (&b + &b);

        let rx = &h * &s_x_only_times_y_squared;
        let ry_x_only = &w * (b - h) - (&r_squared + &r_squared);
        let rz = &y_pow_4 * s_x_only_cubed;

        Self {
            x: rx,
            y_x_only: ry_x_only,
            z: rz,
        }
    }

    // EC Projective symbolic point addition based on the "add-1998-cmo-2" formulas
    pub fn add(&self, other: &Self, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        if self.z.is_additive_identity() {
            return other.clone();
        }

        if other.z.is_additive_identity() {
            return self.clone();
        }

        let qx_times_pz = &other.x * &self.z;
        let px_times_qz = &self.x * &other.z;
        let v = qx_times_pz - &px_times_qz;

        let qy_x_only_times_pz = &other.y_x_only * &self.z;
        let py_x_only_times_qz = &self.y_x_only * &other.z;
        let u_x_only = qy_x_only_times_pz - &py_x_only_times_qz;

        let quotient_ring = self.x.quotient_ring();

        if v.is_additive_identity() {
            if u_x_only.is_additive_identity() {
                // If points are equal, double instead
                return self.double(curve);
            } else {
                // If only x-coordinates are same, return the point at infinity
                return Self::point_at_infinity(quotient_ring);
            }
        }

        let y_squared = quotient_ring.residue(vec![
            curve.b().clone(),
            curve.a().clone(),
            F::Value::additive_identity(),
            F::Value::multiplicative_identity(),
        ]);

        let u_x_only_squared = &u_x_only * &u_x_only;
        let v_squared = &v * &v;
        let v_cubed = &v_squared * &v;
        let pz_times_qz = &self.z * &other.z;
        let r = &v_squared * &px_times_qz;
        let a = y_squared * u_x_only_squared * &pz_times_qz - &v_cubed - &r - &r;

        let rx = &v * &a;
        let ry_x_only = &u_x_only * (r - a) - &v_cubed * py_x_only_times_qz;
        let rz = v_cubed * pz_times_qz;

        Self {
            x: rx,
            y_x_only: ry_x_only,
            z: rz,
        }
    }

    pub fn mul(&self, factor: u32, curve: &ShortWeierstrassEllipticCurve<F>) -> Self {
        if let Some(factor_msb) = factor.checked_ilog2() {
            let mut r = self.clone();

            for i in (0..factor_msb).rev() {
                // Double
                r = r.double(curve);

                if (factor & (1 << i)) != 0 {
                    // Add
                    r = r.add(self, curve);
                }
            }

            r
        } else {
            Self::point_at_infinity(self.x.quotient_ring())
        }
    }
}

impl<F: Field> PartialEq for ProjectiveSymbolicEllipticCurvePoint<F> {
    fn eq(&self, other: &Self) -> bool {
        (&self.x * &other.y_x_only - &other.x * &self.y_x_only).is_additive_identity()
            && (&self.x * &other.z - &other.x * &self.z).is_additive_identity()
            && (&self.y_x_only * &other.z - &other.y_x_only * &self.z).is_additive_identity()
    }
}

impl<F: Field> Eq for ProjectiveSymbolicEllipticCurvePoint<F> {}

#[cfg(test)]
mod tests {
    use super::ProjectiveSymbolicEllipticCurvePoint;
    use crate::elliptic_curve::short_weierstrass_elliptic_curve::ShortWeierstrassEllipticCurve;
    use crate::field::prime_field::PrimeField;
    use crate::field::Field;
    use crate::polynomial::univariate_polynomial::UnivariatePolynomialRing;
    use crate::polynomial::univariate_polynomial_quotient_ring::UnivariatePolynomialQuotientRing;

    #[test]
    fn test_poly_ec_point_projective_double_mod() {
        let field = PrimeField::<{ 7.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let ring = UnivariatePolynomialRing::new(field);
        let modulus = ring.polynomial(vec![field.value(0), field.value(1), field.value(1)]);
        let quotient_ring = UnivariatePolynomialQuotientRing::new(ring, modulus).unwrap();

        // P = (x, 0, 1)
        // 2P mod (x^2 + x) = O
        let px = quotient_ring.residue(vec![field.value(0), field.value(1)]);
        let py = quotient_ring.residue(vec![field.value(0)]);
        let pz = quotient_ring.residue(vec![field.value(1)]);
        let point = ProjectiveSymbolicEllipticCurvePoint::new(px, py, pz);

        let point_double = point.double(&ec);

        let expected = ProjectiveSymbolicEllipticCurvePoint::point_at_infinity(&quotient_ring);
        assert!(point_double == expected);

        // P = (x, y, 2)
        // 2P mod (x^2 + x)
        let px = quotient_ring.residue(vec![field.value(0), field.value(1)]);
        let py = quotient_ring.residue(vec![field.value(1)]);
        let pz = quotient_ring.residue(vec![field.value(2)]);
        let point = ProjectiveSymbolicEllipticCurvePoint::new(px, py, pz);

        let point_double = point.double(&ec);

        // ```sage
        // F = GF(7)
        // a = F(2)
        // b = F(3)
        //
        // # Define the polynomial quotient ring F[x,y]/(x^2 + x, y^2 - x^3 - ax - b)
        // R.<x,y> = PolynomialRing(F)
        // I = R.ideal([x^2 + x, y^2 - x^3 - a*x - b])
        // Q.<x,y> = R.quotient(I)
        //
        // # Point P = (x, y, 2)
        // X1 = x
        // Y1 = y
        // Z1 = Q(2)
        //
        // # dbl-2007-bl formulas
        // w = a * Z1^2 + 3 * X1^2
        // s = 2 * Y1 * Z1
        // r = Y1 * s
        // B = (X1 + r)^2 - X1^2 - r^2
        // h = w^2 - 2 * B
        // X3 = h * s
        // Y3 = w * (B - h) - 2 * r^2
        // Z3 = s^3
        //
        // # Eliminate y from X3 and Z3
        // X3 *= y
        // Y3 *= y
        // Z3 *= y
        //
        // print(f"2P = ({X3}, {Y3}, {Z3})")
        // ```
        let expected = ProjectiveSymbolicEllipticCurvePoint::new(
            quotient_ring.residue(vec![field.value(5), field.value(5)]),
            quotient_ring.residue(vec![field.value(5), field.value(6)]),
            quotient_ring.residue(vec![field.value(2), field.value(2)]),
        );
        assert!(point_double == expected);
    }

    #[test]
    fn test_poly_ec_point_projective_add_mod() {
        let field = PrimeField::<{ 7.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let ring = UnivariatePolynomialRing::new(field);
        let modulus = ring.polynomial(vec![field.value(0), field.value(1), field.value(1)]);
        let quotient_ring = UnivariatePolynomialQuotientRing::new(ring, modulus).unwrap();

        // P = (x, y, 2)
        let px = quotient_ring.residue(vec![field.value(0), field.value(1)]);
        let py = quotient_ring.residue(vec![field.value(1)]);
        let pz = quotient_ring.residue(vec![field.value(2)]);
        let p = ProjectiveSymbolicEllipticCurvePoint::new(px, py, pz);

        // Q = (x, y, 1)
        let qx = quotient_ring.residue(vec![field.value(0), field.value(1)]);
        let qy = quotient_ring.residue(vec![field.value(1)]);
        let qz = quotient_ring.residue(vec![field.value(1)]);
        let q = ProjectiveSymbolicEllipticCurvePoint::new(qx, qy, qz);

        // (P + Q) mod (x^2 + x)
        let r = p.add(&q, &ec);

        // ```sage
        // F = GF(7)
        // a = F(2)
        // b = F(3)
        //
        // # Define the polynomial quotient ring F[x,y]/(x^2 + x, y^2 - x^3 - ax - b)
        // R.<x,y> = PolynomialRing(F)
        // I = R.ideal([x^2 + x, y^2 - x^3 - a*x - b])
        // S.<x,y> = R.quotient(I)
        //
        // # Point P = (x, y, 2)
        // X1 = x
        // Y1 = y
        // Z1 = S(2)
        //
        // # Point Q = (x, y, 1)
        // X2 = x
        // Y2 = y
        // Z2 = S(1)
        //
        // # add-1998-cmo-2 formulas
        // u = Y2 * Z1 - Y1 * Z2
        // v = X2 * Z1 - X1 * Z2
        // r = v^2 * X1 * Z2
        // A = u^2 * Z1 * Z2 - v^3 - 2 * r
        // X3 = v * A
        // Y3 = u * (r - A) - v^3 * Y1 * Z2
        // Z3 = v^3 * Z1 * Z2
        //
        // # Output the result
        // print(f"P + Q = ({X3}, {Y3}, {Z3})")
        // ```
        let expected = ProjectiveSymbolicEllipticCurvePoint::new(
            quotient_ring.residue(vec![field.value(0), field.value(3)]),
            quotient_ring.residue(vec![field.value(1), field.value(4)]),
            quotient_ring.residue(vec![field.value(0), field.value(2)]),
        );
        assert!(r == expected);

        // P = (x, y, 1)
        let px = quotient_ring.residue(vec![field.value(0), field.value(1)]);
        let py = quotient_ring.residue(vec![field.value(1)]);
        let pz = quotient_ring.residue(vec![field.value(1)]);
        let p = ProjectiveSymbolicEllipticCurvePoint::new(px, py, pz);

        // Q = O
        let q = ProjectiveSymbolicEllipticCurvePoint::point_at_infinity(&quotient_ring);

        // (P + Q) mod (x^2 + x)
        let r = p.add(&q, &ec);

        assert!(r == p);
    }

    #[test]
    fn test_poly_ec_point_projective_mul_mod() {
        let field = PrimeField::<{ 7.into() }>::new().unwrap();
        let a = field.value(2);
        let b = field.value(3);
        let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
        let ring = UnivariatePolynomialRing::new(field);
        let modulus = ring.polynomial(vec![field.value(0), field.value(1), field.value(1)]);
        let quotient_ring = UnivariatePolynomialQuotientRing::new(ring, modulus).unwrap();

        // P = (x, y, 1)
        let px = quotient_ring.residue(vec![field.value(0), field.value(1)]);
        let py = quotient_ring.residue(vec![field.value(1)]);
        let pz = quotient_ring.residue(vec![field.value(2)]);
        let point = ProjectiveSymbolicEllipticCurvePoint::new(px, py, pz);

        // 6P mod (x^2 + x)
        let scaled_point = point.mul(6, &ec);

        let expected = ProjectiveSymbolicEllipticCurvePoint::new(
            quotient_ring.additive_identity(),
            quotient_ring.residue(vec![field.value(1), field.value(1)]),
            quotient_ring.residue(vec![field.value(2), field.value(2)]),
        );
        assert!(scaled_point == expected);
    }
}
