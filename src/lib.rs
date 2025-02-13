pub mod elliptic_curve;
pub mod field;
pub mod finite_integer_field;
pub mod real_field;

#[cfg(test)]
mod tests {
    use crate::field::Field;
    use crate::elliptic_curve::{Coordinates, EllipticCurve, EllipticCurvePoint};
    use crate::field::FieldValue;
    use crate::finite_integer_field::{IntegerField, IntegerFieldValue};
    use crate::real_field::{RealField, RealFieldValue};
    use std::rc::Rc;

    #[test]
    fn test_stuff() {
        let real_field = Rc::new(RealField::new());
        let a = RealFieldValue::new(7.0);
        let b = RealFieldValue::new(0.0);
        let ec = EllipticCurve::new(real_field, a, b).unwrap();
        ec.get_y(&RealFieldValue::new(4.0)).unwrap();
    }

    #[test]
    fn test_int_field() {
        let int_field = Rc::new(IntegerField::<11>::new().unwrap());
        let a = IntegerFieldValue::new(7);
        let b = IntegerFieldValue::new(0);
        let ec = EllipticCurve::new(int_field, a, b).unwrap();
        ec.get_y(&IntegerFieldValue::new(4)).unwrap();
    }

    #[test]
    fn test_int_field_compilation_error() {
        let int11_field = Rc::new(IntegerField::<11>::new().unwrap());
        let int7_field = Rc::new(IntegerField::<7>::new().unwrap());
        let a = IntegerFieldValue::new(3);
        let b = IntegerFieldValue::new(1);
        let ec11 = EllipticCurve::new(Rc::clone(&int11_field), a, b).unwrap();
        let yval11 = ec11.get_y(&IntegerFieldValue::new(4)).unwrap().0;
        int11_field.add(&yval11, &yval11); // compiles
        //int7_field.add(&yval11, &yval11); // does not compile
        //int11_field.add(&yval11, &IntegerFieldValue::<7>::new(2)); // does not compile
        //int7_field.add(&yval11, &IntegerFieldValue::<7>::new(3)); // does not compile
    }

    /*fn real_field_ec_add(
        a: f64,
        b: f64,
        p: (f64, f64),
        q: (f64, f64),
        expected: Option<(f64, f64)>,
    ) {
        let field = Rc::new(RealField);
        let a = RealFieldValue::new(a);
        let b = RealFieldValue::new(b);
        let ec = Rc::new(EllipticCurve::new(field, a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(RealFieldValue::new(p.0), RealFieldValue::new(p.1))),
        );
        let q = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(RealFieldValue::new(q.0), RealFieldValue::new(q.1))),
        );
        let r = ec.add(&p, &q);

        match expected {
            Some(expected) => {
                assert_eq!(r.is_point_at_infinity(), false);
                let coords = r.coords().unwrap();
                assert!(coords.x().equals(&RealFieldValue::new(expected.0)));
                assert!(coords.y().equals(&RealFieldValue::new(expected.1)));
            }
            None => assert_eq!(r.is_point_at_infinity(), true),
        };
    }

    #[test]
    fn test_real_field_ec_add() {
        real_field_ec_add(
            0.0,
            7.0,
            (-1.9128525000651, 0.0293893049243),
            (0.5485734737553, -2.6767674127551),
            Some((2.5730174535644705, 4.9024945862694995)),
        );
        real_field_ec_add(-7.0, 10.0, (1.0, 2.0), (3.0, 4.0), Some((-3.0, 2.0)));
        real_field_ec_add(1.0, 7.0, (1.0, 3.0), (1.0, -3.0), None);
        real_field_ec_add(
            -1.0,
            2.0,
            (-1.0, std::f64::consts::SQRT_2),
            (-1.0, std::f64::consts::SQRT_2),
            Some((2.5, -3.8890872965260108)),
        );
    }

    fn real_field_ec_mul(a: f64, b: f64, factor: u64, p: (f64, f64), expected: Option<(f64, f64)>) {
        let field = Rc::new(RealField);
        let a = RealFieldValue::new(a);
        let b = RealFieldValue::new(b);
        let ec = Rc::new(EllipticCurve::new(field, a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(RealFieldValue::new(p.0), RealFieldValue::new(p.1))),
        );
        let r = ec.mul(factor, &p);

        match expected {
            Some(expected) => {
                assert_eq!(r.is_point_at_infinity(), false);
                let coords = r.coords().unwrap();
                assert!(coords.x().equals(&RealFieldValue::new(expected.0)));
                assert!(coords.y().equals(&RealFieldValue::new(expected.1)));
            }
            None => assert_eq!(r.is_point_at_infinity(), true),
        };
    }

    #[test]
    fn test_real_field_ec_mul() {
        real_field_ec_mul(
            0.0,
            7.0,
            100,
            (0.5485734737553, -2.6767674127551),
            Some((25.313856020111334, 127.38877059767279)),
        );
        real_field_ec_mul(-7.0, 10.0, 3, (1.0, 2.0), Some((9.0, -26.0)));
    }

    fn integer_field_ec_add(
        modulus: u64,
        a: u64,
        b: u64,
        p: (u64, u64),
        q: (u64, u64),
        expected: Option<(u64, u64)>,
    ) {
        let field = Rc::new(IntegerField::new(modulus).unwrap());
        let a = IntegerFieldValue::new(a, Rc::clone(&field));
        let b = IntegerFieldValue::new(b, Rc::clone(&field));
        let ec = Rc::new(EllipticCurve::new(Rc::clone(&field), a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(p.0, Rc::clone(&field)),
                IntegerFieldValue::new(p.1, Rc::clone(&field)),
            )),
        );
        let q = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(q.0, Rc::clone(&field)),
                IntegerFieldValue::new(q.1, Rc::clone(&field)),
            )),
        );
        let r = ec.add(&p, &q);

        match expected {
            Some(expected) => {
                assert_eq!(r.is_point_at_infinity(), false);
                let coords = r.coords().unwrap();
                assert!(coords
                    .x()
                    .equals(&IntegerFieldValue::new(expected.0, Rc::clone(&field))));
                assert!(coords
                    .y()
                    .equals(&IntegerFieldValue::new(expected.1, Rc::clone(&field))));
            }
            None => assert_eq!(r.is_point_at_infinity(), true),
        };
    }

    #[test]
    fn test_integer_field_ec_add() {
        integer_field_ec_add(11, 0, 1, (2, 3), (2, 8), None);
        integer_field_ec_add(11, 0, 1, (2, 3), (5, 7), Some((7, 5)));
        integer_field_ec_add(11, 0, 7, (3, 1), (7, 3), Some((4, 4)));
    }

    fn integer_field_ec_mul(
        modulus: u64,
        a: u64,
        b: u64,
        factor: u64,
        p: (u64, u64),
        expected: Option<(u64, u64)>,
    ) {
        let field = Rc::new(IntegerField::new(modulus).unwrap());
        let a = IntegerFieldValue::new(a, Rc::clone(&field));
        let b = IntegerFieldValue::new(b, Rc::clone(&field));
        let ec = Rc::new(EllipticCurve::new(Rc::clone(&field), a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(p.0, Rc::clone(&field)),
                IntegerFieldValue::new(p.1, Rc::clone(&field)),
            )),
        );
        let r = ec.mul(factor, &p);

        match expected {
            Some(expected) => {
                assert_eq!(r.is_point_at_infinity(), false);
                let coords = r.coords().unwrap();
                assert!(coords
                    .x()
                    .equals(&IntegerFieldValue::new(expected.0, Rc::clone(&field))));
                assert!(coords
                    .y()
                    .equals(&IntegerFieldValue::new(expected.1, Rc::clone(&field))));
            }
            None => assert_eq!(r.is_point_at_infinity(), true),
        };
    }

    #[test]
    fn test_integer_field_ec_mul() {
        integer_field_ec_mul(11, 0, 7, 99, (3, 1), None);
        integer_field_ec_mul(11, 0, 7, 99, (7, 8), Some((2, 2)));
        integer_field_ec_mul(19, 3, 1, 104, (15, 18), Some((11, 4)));

        // moduli of 21 or higher would cause an overflow in the Fermat primality test without modular exponentiation
        integer_field_ec_mul(31, 2, 3, 7777777, (12, 22), Some((12, 22)));
        integer_field_ec_mul(83, 2, 3, 1787461, (4, 18), Some((71, 49)));
    }

    #[test]
    fn test_integer_field_non_prime_p() {
        assert!(IntegerField::new(100).is_err());
    }

    fn real_field_ec_get_y(a: f64, b: f64, x: f64, expected_y: Option<(f64, f64)>) {
        let field = Rc::new(RealField);
        let a = RealFieldValue::new(a);
        let b = RealFieldValue::new(b);
        let ec = Rc::new(EllipticCurve::new(field, a, b).unwrap());
        let y = ec.get_y(&RealFieldValue::new(x));

        match expected_y {
            Some(expected_y) => {
                let y = y.unwrap();
                assert!(y.0.equals(&RealFieldValue::new(expected_y.0)));
                assert!(y.1.equals(&RealFieldValue::new(expected_y.1)));
            }
            None => assert!(y.is_none()),
        };
    }

    #[test]
    fn test_real_field_ec_get_y() {
        real_field_ec_get_y(1.0, 7.0, 1.0, Some((3.0, -3.0)));
    }*/
}
