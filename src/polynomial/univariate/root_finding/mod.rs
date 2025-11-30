use crate::field::Field;

pub trait FindRoots<F: Field> {
    fn roots(&self) -> Vec<F::Value>;
}

mod prime_field;
mod real_field;
