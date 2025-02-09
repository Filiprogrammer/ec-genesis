mod elliptic_curve;
mod field;
mod real_field;
mod finite_integer_field;

#[cfg(test)]
mod tests {
    use crate::real_field::{RealField, RealFieldValue};
    use crate::finite_integer_field::{IntegerField, IntegerFieldValue};
    use crate::elliptic_curve::{Coordinates, EllipticCurve, EllipticCurvePoint};
    use crate::field::FieldValue;
    use std::rc::Rc;

    // TODO: Merge test cases into one test with parameters

    #[test]
    fn real_field_ec_add() {
        let field = Rc::new(RealField);
        let a = RealFieldValue::new(0.0);
        let b = RealFieldValue::new(7.0);
        let ec = Rc::new(EllipticCurve::new(field, a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                RealFieldValue::new(-1.9128525000651),
                RealFieldValue::new(0.0293893049243),
            ))
        );
        let q = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                RealFieldValue::new(0.5485734737553),
                RealFieldValue::new(-2.6767674127551),
            )),
        );
        let r = ec.add(&p, &q);
        assert_eq!(r.is_point_at_infinity(), false);
        let coords = r.coords().unwrap();
        assert!(coords.x().equals(&RealFieldValue::new(2.5730174535644705)));
        assert!(coords.y().equals(&RealFieldValue::new(4.9024945862694995)));
    }

    #[test]
    fn real_field_ec_mul() {
        let field = Rc::new(RealField);
        let a = RealFieldValue::new(0.0);
        let b = RealFieldValue::new(7.0);
        let ec = Rc::new(EllipticCurve::new(field, a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                RealFieldValue::new(0.5485734737553),
                RealFieldValue::new(-2.6767674127551),
            ))
        );
        let r = ec.mul(100, &p);
        assert_eq!(r.is_point_at_infinity(), false);
        let coords = r.coords().unwrap();
        assert!(coords.x().equals(&RealFieldValue::new(25.313856020111334)));
        assert!(coords.y().equals(&RealFieldValue::new(127.38877059767279)));
    }

    #[test]
    fn integer_field_ec_add_same_x() {
        let field = Rc::new(IntegerField::new(11).unwrap());
        let a = IntegerFieldValue::new(0, Rc::clone(&field));
        let b = IntegerFieldValue::new(1, Rc::clone(&field));
        let ec = Rc::new(EllipticCurve::new(Rc::clone(&field), a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(2, Rc::clone(&field)),
                IntegerFieldValue::new(3, Rc::clone(&field)),
            ))
        );
        let q = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(2, Rc::clone(&field)),
                IntegerFieldValue::new(8, Rc::clone(&field)),
            )),
        );
        let r = ec.add(&p, &q);
        assert_eq!(r.is_point_at_infinity(), true);
    }

    #[test]
    fn integer_field_ec_add_debugging() {
        let field = Rc::new(IntegerField::new(11).unwrap());
        let a = IntegerFieldValue::new(0, Rc::clone(&field));
        let b = IntegerFieldValue::new(1, Rc::clone(&field));
        let ec = Rc::new(EllipticCurve::new(Rc::clone(&field), a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(2, Rc::clone(&field)),
                IntegerFieldValue::new(3, Rc::clone(&field)),
            ))
        );
        let q = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(5, Rc::clone(&field)),
                IntegerFieldValue::new(7, Rc::clone(&field)),
            )),
        );
        let r = ec.add(&p, &q);
        assert_eq!(r.is_point_at_infinity(), false);
        let coords = r.coords().unwrap();
        assert!(coords.x().equals(&IntegerFieldValue::new(7, Rc::clone(&field))));
        assert!(coords.y().equals(&IntegerFieldValue::new(5, Rc::clone(&field))));
    }

    #[test]
    fn integer_field_ec_add() {
        let field = Rc::new(IntegerField::new(11).unwrap());
        let a = IntegerFieldValue::new(0, Rc::clone(&field));
        let b = IntegerFieldValue::new(7, Rc::clone(&field));
        let ec = Rc::new(EllipticCurve::new(Rc::clone(&field), a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(3, Rc::clone(&field)),
                IntegerFieldValue::new(1, Rc::clone(&field)),
            ))
        );
        let q = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(7, Rc::clone(&field)),
                IntegerFieldValue::new(3, Rc::clone(&field)),
            )),
        );
        let r = ec.add(&p, &q);
        assert_eq!(r.is_point_at_infinity(), false);
        let coords = r.coords().unwrap();
        assert!(coords.x().equals(&IntegerFieldValue::new(4, Rc::clone(&field))));
        assert!(coords.y().equals(&IntegerFieldValue::new(4, Rc::clone(&field))));
    }

    #[test]
    fn integer_field_ec_mul_inf() {
        let field = Rc::new(IntegerField::new(11).unwrap());
        let a = IntegerFieldValue::new(0, Rc::clone(&field));
        let b = IntegerFieldValue::new(7, Rc::clone(&field));
        let ec = Rc::new(EllipticCurve::new(Rc::clone(&field), a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(3, Rc::clone(&field)),
                IntegerFieldValue::new(1, Rc::clone(&field)),
            ))
        );
        let r = ec.mul(99, &p);
        assert_eq!(r.is_point_at_infinity(), true);
    }

    #[test]
    fn integer_field_ec_mul() {
        let field = Rc::new(IntegerField::new(11).unwrap());
        let a = IntegerFieldValue::new(0, Rc::clone(&field));
        let b = IntegerFieldValue::new(7, Rc::clone(&field));
        let ec = Rc::new(EllipticCurve::new(Rc::clone(&field), a, b).unwrap());
        let p = EllipticCurvePoint::new(
            Rc::clone(&ec),
            Some(Coordinates::new(
                IntegerFieldValue::new(7, Rc::clone(&field)),
                IntegerFieldValue::new(8, Rc::clone(&field)),
            ))
        );
        let r = ec.mul(99, &p);
        assert_eq!(r.is_point_at_infinity(), false);
        let coords = r.coords().unwrap();
        assert!(coords.x().equals(&IntegerFieldValue::new(2, Rc::clone(&field))));
        assert!(coords.y().equals(&IntegerFieldValue::new(2, Rc::clone(&field))));
    }
}
