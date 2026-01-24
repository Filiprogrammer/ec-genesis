use super::super::{UnivariatePolynomial, UnivariatePolynomialRing};
use super::FindRoots;
use crate::bigint::u256::U256;
use crate::field::FieldValue;
use crate::field::prime_field::{PrimeField, PrimeFieldValue};

impl<const P: U256> FindRoots<PrimeField<P>> for UnivariatePolynomial<PrimeField<P>> {
    fn roots(&self) -> Vec<PrimeFieldValue<P>> {
        let field = const { PrimeField::<P>::new().ok().unwrap() };
        let poly_ring = UnivariatePolynomialRing::new(field);

        match self.degree() {
            0 => {
                if self.is_additive_identity() {
                    vec![PrimeFieldValue::<P>::ADDITIVE_IDENTITY]
                } else {
                    vec![]
                }
            }
            1 => vec![
                -(&self.coefficients()[0] / &self.coefficients()[1])
                    .expect("leading coefficient of polynomial must not be zero"),
            ],
            _ => {
                // Check whether the polynomial is square-free (i.e. has repeated factors).
                let derivative = self.derivative();
                let f = if derivative.is_additive_identity() {
                    let mut f = Vec::with_capacity(1 + self.degree() / usize::try_from(P).unwrap());
                    for coeff in self.coefficients().iter().step_by(P.try_into().unwrap()) {
                        f.push(coeff.clone());
                    }
                    &poly_ring.polynomial(f)
                } else {
                    self
                };
                let g = self.gcd(&f.derivative());
                let f = if g.degree() > 0 {
                    // The polynomial is not square-free.
                    // Make it square-free, so it can be used by the Cantor-Zassenhaus algorithm.
                    &(f / g)
                } else {
                    // The polynomial is already square-free.
                    f
                };

                // The Cantor-Zassenhaus algorithm can now be used on the square-free polynomial.
                cantor_zassenhaus(&poly_ring, f)
            }
        }
    }
}

fn cantor_zassenhaus<const P: U256>(
    poly_ring: &UnivariatePolynomialRing<PrimeField<P>>,
    f: &UnivariatePolynomial<PrimeField<P>>,
) -> Vec<PrimeFieldValue<P>> {
    let mut roots = vec![];

    if P == 2 {
        for x in [
            PrimeFieldValue::<P>::ADDITIVE_IDENTITY,
            PrimeFieldValue::<P>::MULTIPLICATIVE_IDENTITY,
        ] {
            if f.evaluate(&x).is_additive_identity() {
                roots.push(x);
            }
        }
        return roots;
    }

    let x = poly_ring.polynomial(vec![
        PrimeFieldValue::<P>::ADDITIVE_IDENTITY,
        PrimeFieldValue::<P>::MULTIPLICATIVE_IDENTITY,
    ]);
    let g = f.gcd(&(x.powmod(&P, f) - x));

    if g.degree() == 0 {
        return vec![];
    }

    fn find_roots<const P: U256>(
        poly_ring: &UnivariatePolynomialRing<PrimeField<P>>,
        g: &UnivariatePolynomial<PrimeField<P>>,
        roots: &mut Vec<PrimeFieldValue<P>>,
    ) {
        if g.degree() == 1 {
            roots.push(
                -(&g.coefficients()[0] / &g.coefficients()[1])
                    .expect("leading coefficient of polynomial must not be zero"),
            );
            return;
        }

        // Split the polynomial into two smaller ones
        let (g1, g2) = loop {
            let rnd_poly = poly_ring.random_polynomial(1, g.degree() - 1);
            let r = rnd_poly.powmod(&((P - 1u32) >> 1), g) - poly_ring.multiplicative_identity();
            let s = r.gcd(g);

            if s.degree() > 0 && s.degree() < g.degree() {
                // Found a non-trivial factor
                break (g / &s, s);
            }
        };

        find_roots(poly_ring, &g1, roots);
        find_roots(poly_ring, &g2, roots);
    }

    find_roots(poly_ring, &g, &mut roots);
    roots
}
