use crate::field::{Field, SqrtResult};

pub trait EllipticCurve<F: Field> {
    fn get_y(&self, x: &F::Value) -> SqrtResult<F>;
    fn discriminant(&self) -> F::Value;
    fn j_invariant(&self) -> F::Value;
}

mod montgomery;
pub use montgomery::{
    MontgomeryEllipticCurve, MontgomeryEllipticCurveConstructError,
    MontgomeryEllipticCurveFromWeierstrassError,
};

mod short_weierstrass;
pub use short_weierstrass::{
    ShortWeierstrassEllipticCurve, ShortWeierstrassEllipticCurveConstructError,
};

mod weierstrass;
pub use weierstrass::WeierstrassEllipticCurve;

pub mod point;

mod point_counting;
pub use point_counting::EllipticCurveOrder;
