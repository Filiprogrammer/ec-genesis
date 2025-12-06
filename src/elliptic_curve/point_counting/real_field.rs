use super::super::{
    EllipticCurveOrder, MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve,
    WeierstrassEllipticCurve,
};
use crate::bigint::u512::NonZeroU512WithInfinity;
use crate::field::real_field::RealField;

impl EllipticCurveOrder for ShortWeierstrassEllipticCurve<RealField> {
    fn order(&self) -> NonZeroU512WithInfinity {
        NonZeroU512WithInfinity::Infinity
    }
}

impl EllipticCurveOrder for MontgomeryEllipticCurve<RealField> {
    fn order(&self) -> NonZeroU512WithInfinity {
        NonZeroU512WithInfinity::Infinity
    }
}

impl EllipticCurveOrder for WeierstrassEllipticCurve<RealField> {
    fn order(&self) -> NonZeroU512WithInfinity {
        NonZeroU512WithInfinity::Infinity
    }
}
