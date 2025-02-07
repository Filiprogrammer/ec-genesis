mod elliptic_curve;
mod field;
mod real_field;
mod finite_integer_field;
//use elliptic_curve::EllipticCurve;
//use real_field::RealField;
//use finite_integer_field::IntegerField;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn it_works() {
        let field = IntegerField::new(17).unwrap();
        //let field = RealField::new();
        //let ec = EllipticCurve::new(field, a, b);
        //assert_eq!(result, 4);
    }
}
