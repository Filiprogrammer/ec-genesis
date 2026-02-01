#![feature(adt_const_params, const_convert, const_trait_impl)]

use ec_genesis::bigint::u256::U256;
use ec_genesis::bigint::u512::{NonZeroU512WithInfinity, U512};
use ec_genesis::elliptic_curve::point::EllipticCurvePointOps;
use ec_genesis::elliptic_curve::point::{
    JacobianEllipticCurvePoint, ProjectiveEllipticCurvePoint, ProjectiveXZEllipticCurvePoint,
};
use ec_genesis::elliptic_curve::{
    EllipticCurve, EllipticCurveOrder, MontgomeryEllipticCurve, ShortWeierstrassEllipticCurve,
};
use ec_genesis::field::prime_field::PrimeField;
use ec_genesis::field::{Field, FieldValue, SqrtResult};
mod helper;
use helper::elliptic_curve_point_prime::{
    assert_eq_affine_point, assert_eq_projectivexz_point, create_affine_point,
    create_projectivexz_point,
};

fn prime_field_ec_short_weierstrass_add<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    p: Option<(impl Into<U256>, impl Into<U256>)>,
    q: Option<(impl Into<U256>, impl Into<U256>)>,
    expected: Option<(impl Into<U256>, impl Into<U256>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let p_affine = create_affine_point(&field, p);
    let q_affine = create_affine_point(&field, q);

    let r_affine = p_affine.add(&q_affine, &ec);

    assert_eq_affine_point(&field, &r_affine, expected);

    let p_projective = ProjectiveEllipticCurvePoint::from(p_affine);
    let q_projective = ProjectiveEllipticCurvePoint::from(q_affine);

    let r_projective = p_projective.add(&q_projective, &ec);

    assert!(
        !(r_projective.x().is_additive_identity()
            && r_projective.y().is_additive_identity()
            && r_projective.z().is_additive_identity())
    );
    assert_eq!(r_projective, r_affine.into());

    let p_jacobian = JacobianEllipticCurvePoint::from(p_projective);
    let q_jacobian = JacobianEllipticCurvePoint::from(q_projective);

    let r_jacobian = p_jacobian.add(&q_jacobian, &ec);

    assert!(
        !(r_jacobian.x().is_additive_identity()
            && r_jacobian.y().is_additive_identity()
            && r_jacobian.z().is_additive_identity())
    );
    assert_eq!(r_jacobian, r_projective.into());
}

#[test]
fn test_prime_field_ec_short_weierstrass_add() {
    prime_field_ec_short_weierstrass_add::<{ 11.into() }>(
        0,
        1,
        Some((2, 3)),
        Some((2, 8)),
        None::<(u128, u128)>,
    );
    prime_field_ec_short_weierstrass_add::<{ 11.into() }>(
        0,
        1,
        Some((2, 3)),
        Some((5, 7)),
        Some((7, 5)),
    );
    prime_field_ec_short_weierstrass_add::<{ 11.into() }>(
        0,
        7,
        Some((3, 1)),
        Some((7, 3)),
        Some((4, 4)),
    );
    prime_field_ec_short_weierstrass_add::<{ 19.into() }>(
        3,
        1,
        None::<(u128, u128)>,
        Some((6, 8)),
        Some((6, 8)),
    );
    prime_field_ec_short_weierstrass_add::<{ 19.into() }>(
        3,
        1,
        None::<(u128, u128)>,
        None::<(u128, u128)>,
        None::<(u128, u128)>,
    );
    prime_field_ec_short_weierstrass_add::<{ 97.into() }>(
        2,
        3,
        Some((73, 14)),
        Some((73, 14)),
        Some((80, 87)),
    );
    prime_field_ec_short_weierstrass_add::<{ 11927.into() }>(
        2,
        3,
        Some((6385, 18)),
        Some((23, 17)),
        Some((5581, 5955)),
    );
    prime_field_ec_short_weierstrass_add::<{ 65539.into() }>(
        2,
        3,
        Some((7334, 23266)),
        Some((36867, 59261)),
        Some((47427, 8611)),
    );
    prime_field_ec_short_weierstrass_add::<{ 15606866381837752733.into() }>(
        0,
        7,
        Some((81, 10610543030212357959)),
        Some((36, 10960468487018306914)),
        Some((1896791686473837064, 10335480667974400190)),
    );
    prime_field_ec_short_weierstrass_add::<{ 1000000000039.into() }>(
        0,
        7,
        Some((8719487, 594924942526)),
        Some((4367582, 657388833729)),
        Some((830316131434, 422574033067)),
    );

    // secp112r1
    prime_field_ec_short_weierstrass_add::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>(
        0xDB7C2ABF62E35E668076BEAD2088,
        0x659EF8BA043916EEDE8911702B22,
        Some((0x09487239995A5EE76B55F9C2F098, 0xA89CE5AF8724C0A23E0E0FF77500)),
        Some((1, 0x39B2913C706FDD91CB5B47041051)),
        Some((0xBE86C7AB0B9F2BF429B97242EE6B, 0x3CD32723668801DF9BDDFE5133F7)),
    );

    // secp160r1
    prime_field_ec_short_weierstrass_add::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() },
    >(
        (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF),
        (0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC),
        Some((
            (0x8ef573284664698968c38bb913cbfc82, 0x4a96b568),
            (0x3168947d59dcc912042351377ac5fb32, 0x23a62855),
        )),
        Some((
            (0xB2FFBA272423E9D4636F80FD03A771E7, 0x68B7B494),
            (0x2D3BEEB3720CCDAE8C55CED15172BBB2, 0x6D52F670),
        )),
        Some((
            (0x5365043F1A4A5D6DF63594BBCBB476AA, 0x4BD0C2EB),
            (0xB14FB2C48B47506938C498A33E0C8D48, 0xC2D92874),
        )),
    );
}

fn prime_field_ec_short_weierstrass_mul<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    factor: impl Into<U256>,
    p: Option<(impl Into<U256>, impl Into<U256>)>,
    expected: Option<(impl Into<U256>, impl Into<U256>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let factor = factor.into();
    let p_affine = create_affine_point(&field, p);

    let r_affine = p_affine.mul(&factor, &ec);

    assert_eq_affine_point(&field, &r_affine, expected);

    let p_projective = ProjectiveEllipticCurvePoint::from(p_affine);

    let r_projective = p_projective.mul(&factor, &ec);

    assert!(
        !(r_projective.x().is_additive_identity()
            && r_projective.y().is_additive_identity()
            && r_projective.z().is_additive_identity())
    );
    assert_eq!(r_projective, r_affine.into());

    let p_jacobian = JacobianEllipticCurvePoint::from(p_projective);

    let r_jacobian = p_jacobian.mul(&factor, &ec);

    assert!(
        !(r_jacobian.x().is_additive_identity()
            && r_jacobian.y().is_additive_identity()
            && r_jacobian.z().is_additive_identity())
    );
    assert_eq!(r_jacobian, r_projective.into());
}

#[test]
fn test_prime_field_ec_short_weierstrass_mul() {
    prime_field_ec_short_weierstrass_mul::<{ 11.into() }>(
        0,
        7,
        99,
        Some((3, 1)),
        None::<(u128, u128)>,
    );
    prime_field_ec_short_weierstrass_mul::<{ 11.into() }>(0, 7, 99, Some((7, 8)), Some((2, 2)));
    prime_field_ec_short_weierstrass_mul::<{ 19.into() }>(3, 1, 104, Some((15, 18)), Some((11, 4)));
    prime_field_ec_short_weierstrass_mul::<{ 31.into() }>(
        2,
        3,
        7777777,
        Some((12, 22)),
        Some((12, 22)),
    );
    prime_field_ec_short_weierstrass_mul::<{ 83.into() }>(
        2,
        3,
        1787461,
        Some((4, 18)),
        Some((71, 49)),
    );
    prime_field_ec_short_weierstrass_mul::<{ 11927.into() }>(
        2,
        3,
        7675,
        Some((23, 17)),
        Some((99, 3578)),
    );
    prime_field_ec_short_weierstrass_mul::<{ 65539.into() }>(
        2,
        3,
        15956,
        Some((37013, 161)),
        Some((46762, 36947)),
    );
    prime_field_ec_short_weierstrass_mul::<{ 4294967291.into() }>(
        0,
        7,
        3935292802,
        Some((2778988650, 3039179689)),
        Some((4111548049, 3863700411)),
    );
    prime_field_ec_short_weierstrass_mul::<{ 15606866381837752733.into() }>(
        0,
        7,
        11179818173389321856,
        Some((10232412865062192859, 13196661785484551053)),
        Some((4132504093825990612, 6815072995315072537)),
    );

    // secp112r1 parameters obtained from OpenSSL:
    // `openssl ecparam -name secp112r1 -text -param_enc explicit -noout`
    // Prime:           DB7C2ABF62E35E668076BEAD208B
    // a:               DB7C2ABF62E35E668076BEAD2088
    // b:               659EF8BA043916EEDE8911702B22
    // Generator:    04 09487239995A5EE76B55F9C2F098 A89CE5AF8724C0A23E0E0FF77500
    //
    // key-pair generated by OpenSSL:
    // `openssl ecparam -genkey -name secp112r1 | openssl ec -text -noout`
    // Private key:     47C627276B8CFF85245F0F306456
    // Public key:   04 61DFC5298E68DBCBA8BFC8D32F79 75D416860E82C4AB2B3E1C658F0A
    prime_field_ec_short_weierstrass_mul::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>(
        0xDB7C2ABF62E35E668076BEAD2088,
        0x659EF8BA043916EEDE8911702B22,
        0x47C627276B8CFF85245F0F306456, // Private key
        Some((0x09487239995A5EE76B55F9C2F098, 0xA89CE5AF8724C0A23E0E0FF77500)), // Generator
        Some((0x61DFC5298E68DBCBA8BFC8D32F79, 0x75D416860E82C4AB2B3E1C658F0A)), // Public key
    );

    // secp160r1 parameters obtained from OpenSSL:
    // `openssl ecparam -name secp160r1 -text -param_enc explicit -noout`
    // Prime:           FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF
    // a:               FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC
    // b:               1C97BEFC54BD7A8B65ACF89F81D4D4ADC565FA45
    // Generator:    04 4A96B5688EF573284664698968C38BB913CBFC82 23A628553168947D59DCC912042351377AC5FB32
    //
    // key-pair generated by OpenSSL:
    // `openssl ecparam -genkey -name secp160r1 | openssl ec -text -noout`
    // Private key:     E8F94238D0EE68361B411D651C44B483FC6D86B7
    // Public key:   04 4E0F167FF76E355CEC5208DB988AB45E76006BB0 90BBBFA403B30BB0B64E873EDF8AB8F623ED993F
    prime_field_ec_short_weierstrass_mul::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() },
    >(
        (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF),
        (0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC),
        (0xD0EE68361B411D651C44B483FC6D86B7, 0xE8F94238), // Private key
        Some((
            (0x8EF573284664698968C38BB913CBFC82, 0x4A96B568),
            (0x3168947D59DCC912042351377AC5FB32, 0x23A62855),
        )), // Generator
        Some((
            (0xF76E355CEC5208DB988AB45E76006BB0, 0x4E0F167F),
            (0x03B30BB0B64E873EDF8AB8F623ED993F, 0x90BBBFA4),
        )), // Public key
    );
}

fn prime_field_ec_montgomery_mul<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    factor: impl Into<U256>,
    p: (impl Into<U256>, impl Into<U256>),
    expected: (impl Into<U256>, impl Into<U256>),
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = create_projectivexz_point(&field, p);
    let r = p.mul(&factor.into(), &ec);

    assert_eq_projectivexz_point(&field, &r, expected);
}

#[test]
fn test_prime_field_ec_montgomery_mul() {
    // Curve25519 specified in RFC 7748:
    // Prime:           2^255 - 19
    // a:               486662
    // b:               1
    // Generator:   x = 9
    //
    // key-pair generated by OpenSSL and translated to big-endian format:
    // `openssl genpkey -algorithm x25519 | openssl ec -text -noout`
    // Private key:     5091B5AC3E5646822AA7A6D8F11BDA29F51EE547FB59880AB86F6590FDC731E8
    // Public key:  x = 3F25F8A0BB26DA5BEDD1CDDCF241E908E0F046929F9FED4E2A06FB52CEF46494
    prime_field_ec_montgomery_mul::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFED, 0x7FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF).into() },
    >(
        486662,
        1,
        (0xF51EE547FB59880AB86F6590FDC731E8, 0x5091B5AC3E5646822AA7A6D8F11BDA29), // Private key
        (9, 1),                                                                   // Generator
        ((0xE0F046929F9FED4E2A06FB52CEF46494, 0x3F25F8A0BB26DA5BEDD1CDDCF241E908), 1), // Public key
    );
}

fn prime_field_ec_short_weierstrass_get_y<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    x: impl Into<U256>,
    expected_y: Option<(impl Into<U256>, impl Into<U256>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let y = ec.get_y(&field.value(x));

    match (expected_y, y) {
        (Some(expected_y), SqrtResult::Two(y1, y2)) => {
            let expected_y = [field.value(expected_y.0), field.value(expected_y.1)];
            assert!(expected_y.contains(&y1));
            assert!(expected_y.contains(&y2));
        }
        (None, SqrtResult::None) => {}
        _ => panic!("Got unexpected y value"),
    };
}

#[test]
fn test_prime_field_ec_short_weierstrass_get_y() {
    prime_field_ec_short_weierstrass_get_y::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>(
        0xDB7C2ABF62E35E668076BEAD2088,
        0x659EF8BA043916EEDE8911702B22,
        0x09487239995A5EE76B55F9C2F098,
        Some((0xA89CE5AF8724C0A23E0E0FF77500, 0x32DF450FDBBE9DC44268AEB5AB8B)),
    );
}

fn prime_field_ec_short_weierstrass_order<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    expected_order: impl Into<U512>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();

    let order = ec.order();

    match order {
        NonZeroU512WithInfinity::Infinity => {
            panic!("Order of elliptic curve cannot be infinite on a finite field")
        }
        NonZeroU512WithInfinity::Finite(order) => assert_eq!(order.get(), expected_order.into()),
    }
}

#[test]
#[ignore = "long execution time"]
fn test_prime_field_ec_short_weierstrass_order() {
    prime_field_ec_short_weierstrass_order::<{ 43.into() }>(2, 3, 46);
    prime_field_ec_short_weierstrass_order::<{ 379.into() }>(9, 1, 348);
    prime_field_ec_short_weierstrass_order::<{ 1223.into() }>(2, 3, 1230);
    prime_field_ec_short_weierstrass_order::<{ 2399.into() }>(0, 7, 2400);
    prime_field_ec_short_weierstrass_order::<{ 32771.into() }>(2, 3, 32752);
    prime_field_ec_short_weierstrass_order::<{ 65539.into() }>(2, 3, 65168);
    prime_field_ec_short_weierstrass_order::<{ 1048583.into() }>(2, 3, 1048126);
    prime_field_ec_short_weierstrass_order::<{ 16777259.into() }>(1, 2, 16774632);
    prime_field_ec_short_weierstrass_order::<{ 1180591620717411280603.into() }>(
        2,
        3,
        1180591620702690831592,
    );
    prime_field_ec_short_weierstrass_order::<{ 1237927368122529767435869243.into() }>(
        2,
        3,
        1237927368122466106098749394,
    );

    // secp112r1
    prime_field_ec_short_weierstrass_order::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>(
        0xDB7C2ABF62E35E668076BEAD2088,
        0x659EF8BA043916EEDE8911702B22,
        0xdb7c2abf62e35e7628dfac6561c5,
    );

    // secp112r2
    prime_field_ec_short_weierstrass_order::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>(
        0x6127c24c05f38a0aaaf65c0ef02c,
        0x51def1815db5ed74fcc34c85d709,
        0xDB7C2ABF62E35D65F2841483412C,
    );

    // secp128r2
    prime_field_ec_short_weierstrass_order::<{ 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() }>(
        0xd6031998d1b3bbfebf59cc9bbff9aee1,
        0x5eeefca380d02919dc2c6558bb6d8a5d,
        0xFFFFFFFDFFFFFFFEF80091C8184ED68C,
    );

    // secp160r1
    prime_field_ec_short_weierstrass_order::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() },
    >(
        (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF),
        (0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC),
        (0x000000000001f4c8f927aed3ca752257, 0x0100000000),
    );

    // secp256k1
    prime_field_ec_short_weierstrass_order::<
        { (0xfffffffffffffffffffffffefffffc2f, 0xffffffffffffffffffffffffffffffff).into() },
    >(0, 7, (0xbaaedce6af48a03bbfd25e8cd0364141, 0xfffffffffffffffffffffffffffffffe));
}

fn prime_field_ec_short_weierstrass_discriminant<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    expected: impl Into<U256>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let expected = field.value(expected);
    assert_eq!(ec.discriminant(), expected);
}

#[test]
fn test_prime_field_ec_short_weierstrass_discriminant() {
    // secp112r1
    prime_field_ec_short_weierstrass_discriminant::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>(
        0xDB7C2ABF62E35E668076BEAD2088,
        0x659EF8BA043916EEDE8911702B22,
        431641039663814096123514803737201,
    );

    // secp160r1
    prime_field_ec_short_weierstrass_discriminant::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() },
    >(
        (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF),
        (0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC),
        (0x57E883B7398B07A254ECC8DC76B11A41, 0xB3F035CC),
    );
}

fn prime_field_ec_montgomery_discriminant<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    expected: impl Into<U256>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let expected = field.value(expected);
    assert_eq!(ec.discriminant(), expected);
}

#[test]
fn test_prime_field_ec_montgomery_discriminant() {
    prime_field_ec_montgomery_discriminant::<{ 419.into() }>(158, 1, 53);
    prime_field_ec_montgomery_discriminant::<{ 419.into() }>(413, 1, 93);

    // secp128r2
    prime_field_ec_montgomery_discriminant::<{ 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() }>(
        0xBE5BB569B67DB95875BB326ABC96194D,
        1,
        0xDF6B3306AE4CC03C1F29A2CC012F3597,
    );

    // Curve25519
    prime_field_ec_montgomery_discriminant::<
        { (0xffffffffffffffffffffffffffffffed, 0x7fffffffffffffffffffffffffffffff).into() },
    >(486662, 1, 3789438435840);
}

fn prime_field_ec_short_weierstrass_j_invariant<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    expected: impl Into<U256>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let expected = field.value(expected);
    assert_eq!(ec.j_invariant(), expected);
}

#[test]
fn test_prime_field_ec_short_weierstrass_j_invariant() {
    // secp112r1
    prime_field_ec_short_weierstrass_j_invariant::<{ 0xDB7C2ABF62E35E668076BEAD208B.into() }>(
        0xDB7C2ABF62E35E668076BEAD2088,
        0x659EF8BA043916EEDE8911702B22,
        3522606870331875081851146801233610,
    );

    // secp160r1
    prime_field_ec_short_weierstrass_j_invariant::<
        { (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFF, 0xFFFFFFFF).into() },
    >(
        (0xFFFFFFFFFFFFFFFFFFFFFFFF7FFFFFFC, 0xFFFFFFFF),
        (0x54BD7A8B65ACF89F81D4D4ADC565FA45, 0x1C97BEFC),
        (0x45BFAE104FF7852383D66F97BA3DEC5E, 0xFCE63F37),
    );
}

fn prime_field_ec_montgomery_j_invariant<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    expected: impl Into<U256>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let expected = field.value(expected);
    assert_eq!(ec.j_invariant(), expected);
}

#[test]
fn test_prime_field_ec_montgomery_j_invariant() {
    prime_field_ec_montgomery_j_invariant::<{ 419.into() }>(158, 1, 356);
    prime_field_ec_montgomery_j_invariant::<{ 419.into() }>(413, 1, 62);

    // secp128r2
    prime_field_ec_montgomery_j_invariant::<{ 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() }>(
        0xBE5BB569B67DB95875BB326ABC96194D,
        1,
        0x92A06B59BE064918B6FDD808C5363C53,
    );

    // Curve25519
    prime_field_ec_montgomery_j_invariant::<
        { (0xffffffffffffffffffffffffffffffed, 0x7fffffffffffffffffffffffffffffff).into() },
    >(
        486662,
        1,
        (0x4321F1A7C4591336F27D7903CB215317, 0x56C143FBFBA334948229E71BACC4801F),
    );
}

fn prime_field_ec_montgomery_short_weierstrass_isomorphism<const MODULUS: U256>(
    short_weierstrass_params: (impl Into<U256>, impl Into<U256>),
    expected_montgomery_params: Vec<(impl Into<U256>, impl Into<U256>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(short_weierstrass_params.0);
    let b = field.value(short_weierstrass_params.1);
    let ec_short_weierstrass = ShortWeierstrassEllipticCurve::new(field, a, b).unwrap();
    let ec_short_weierstrass_j_invariant = ec_short_weierstrass.j_invariant();

    let ec_montgomery = MontgomeryEllipticCurve::try_from(ec_short_weierstrass.clone());

    let ec_montgomery = if let Ok(ec_montgomery) = ec_montgomery {
        assert!(!expected_montgomery_params.is_empty(), "Unexpectedly managed to convert curve");
        ec_montgomery
    } else {
        assert!(expected_montgomery_params.is_empty(), "Unexpectedly failed to convert curve");
        return;
    };

    // Isomorphic (equivalent) elliptic curves have the same j-invariant
    assert_eq!(ec_short_weierstrass_j_invariant, ec_montgomery.j_invariant());

    for (expected_a, expected_b) in expected_montgomery_params {
        if ec_montgomery.a() != &field.value(expected_a) {
            continue;
        }

        // This check is not strictly necessary since B can be chosen arbitrarily as long as it's not 0.
        // It's more important to test whether the point arithmetics work out correctly.
        assert_eq!(ec_montgomery.b(), &field.value(expected_b));

        let ec_short_weierstrass_recovered = ShortWeierstrassEllipticCurve::from(ec_montgomery);

        assert_eq!(ec_short_weierstrass.a(), ec_short_weierstrass_recovered.a());
        assert_eq!(ec_short_weierstrass.b(), ec_short_weierstrass_recovered.b());

        return;
    }

    panic!("Unexpected curve parameters");
}

#[test]
#[ignore = "long execution time"]
fn test_prime_field_ec_montgomery_short_weierstrass_isomorphism() {
    // TODO: Confirm whether this is actually correct
    prime_field_ec_montgomery_short_weierstrass_isomorphism::<{ 59.into() }>(
        (58, 1),
        Vec::<(u128, u128)>::new(),
    );

    // TODO: Confirm whether this is actually correct. So far I have only confirmed with ChatGPT.
    prime_field_ec_montgomery_short_weierstrass_isomorphism::<{ 19.into() }>(
        (2, 16),
        vec![(13, 17), (6, 2)],
    );

    // When multiple affine 2-torsion points exist, there can be multiple correct conversions,
    // but they are isomorphic and represent the same elliptic curve,
    // just written in different coordinates.
    // This conversion might need multiple attempts internally,
    // since not all roots satisfy the 3x^2 + a being a quadratic residue condition.
    prime_field_ec_montgomery_short_weierstrass_isomorphism::<{ 11.into() }>(
        (1, 9),
        vec![(4, 5), (7, 6), (3, 3), (8, 8)],
    );

    prime_field_ec_montgomery_short_weierstrass_isomorphism::<{ 65519.into() }>(
        (2, 3),
        vec![(49264, 27258), (16255, 38261), (64745, 46233), (774, 19286)],
    );

    // secp112r2 - cross-checked with https://eprint.iacr.org/2009/213.pdf
    prime_field_ec_montgomery_short_weierstrass_isomorphism::<
        { 0xDB7C2ABF62E35E668076BEAD208B.into() },
    >(
        (0x6127C24C05F38A0AAAF65C0EF02C, 0x51DEF1815DB5ED74FCC34C85D709),
        vec![
            (0x5F005424B1B6737504CEA1E087D1, 1),
            (0x7C7BD69AB12CEAF17BA81CCC98BA, 0xDB7C2ABF62E35E668076BEAD208A),
        ],
    );

    // secp128r2 - cross-checked with https://eprint.iacr.org/2009/213.pdf
    prime_field_ec_montgomery_short_weierstrass_isomorphism::<
        { 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() },
    >(
        (0xD6031998D1B3BBFEBF59CC9BBFF9AEE1, 0x5EEEFCA380D02919DC2C6558BB6D8A5D),
        vec![
            (0xBE5BB569B67DB95875BB326ABC96194D, 1),
            (0x41A44A94498246A78A44CD954369E6B2, 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFE),
        ],
    );
}

fn prime_field_ec_montgomery_double<const MODULUS: U256>(
    a: impl Into<U256>,
    b: impl Into<U256>,
    p: (impl Into<U256>, impl Into<U256>),
    expected: (impl Into<U256>, impl Into<U256>),
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let a = field.value(a);
    let b = field.value(b);
    let ec = MontgomeryEllipticCurve::new(field, a, b).unwrap();
    let p = create_projectivexz_point(&field, p);
    let r = p.add(&p, &ec);

    assert_eq_projectivexz_point(&field, &r, expected);
}

#[test]
fn test_prime_field_ec_montgomery_double() {
    // Doubling the point at infinity should result in the point at infinity
    prime_field_ec_montgomery_double::<{ 11.into() }>(4, 5, (1, 0), (1, 0));

    // Doubling the point at x = 0 should result in the point at infinity
    prime_field_ec_montgomery_double::<{ 11.into() }>(3, 1, (0, 1), (1, 0));

    // Short Weierstrass curve: y^2 = x^3 + 2x + 16
    // (13, 4) doubled gives (17, 17)
    // Montgomery curve equivalent: 17y^2 = x^3 + 13x^2 + x
    //
    // Isomorphism from short Weierstrass to Montgomery:
    // alpha = A / 3B = 13 / (3 * 17) = 13 / 13 = 1
    // X = B * (x - alpha) = 17 * (13 - 1) = 17 * 12 = 14
    // Y = B * y = 17 * 4 = 11
    // Montgomery curve point equivalent: (14, 11, 1)
    //
    // Converting (17, 17) from Weierstrass to Montgomery:
    // X = B * (x - alpha) = 17 * (17 - 1) = 6
    // Y = B * y = 17 * 17 = 4
    prime_field_ec_montgomery_double::<{ 19.into() }>(13, 17, (14, 1), (6, 1));

    // Short Weierstrass curve: y^2 = x^3 + 2x + 3
    // (3, 6) doubled gives (55054, 3452)
    // Montgomery curve equivalent: 27258y^2 = x^3 + 49264x^2 + x
    // (43513, 32510, 1) doubled gives (42014, 9332, 1)
    prime_field_ec_montgomery_double::<{ 65519.into() }>(49264, 27258, (43513, 1), (42014, 1));
}

fn prime_field_ec_short_weierstrass_and_montgomery_double_match<const MODULUS: U256>(
    short_weierstrass_params: (impl Into<U256>, impl Into<U256>),
    short_weierstrass_point: Option<(impl Into<U256>, impl Into<U256>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let sw_a = field.value(short_weierstrass_params.0);
    let sw_b = field.value(short_weierstrass_params.1);
    let sw_curve = ShortWeierstrassEllipticCurve::new(field, sw_a, sw_b).unwrap();
    let sw_point = create_affine_point(&field, short_weierstrass_point);

    let mont_curve = MontgomeryEllipticCurve::try_from(sw_curve.clone()).unwrap();
    assert_eq!(sw_curve.j_invariant(), mont_curve.j_invariant());
    let mont_point = ProjectiveXZEllipticCurvePoint::from((sw_point.clone(), &mont_curve));

    let doubled_sw_point = sw_point.add(&sw_point, &sw_curve);
    let doubled_mont_point = mont_point.add(&mont_point, &mont_curve);

    let doubled_sw_point_converted_to_mont =
        ProjectiveXZEllipticCurvePoint::from((doubled_sw_point, &mont_curve));

    assert_eq!(doubled_mont_point, doubled_sw_point_converted_to_mont);
}

#[test]
#[ignore = "long execution time"]
fn test_prime_field_ec_short_weierstrass_and_montgomery_double_match() {
    prime_field_ec_short_weierstrass_and_montgomery_double_match::<{ 19.into() }>(
        (2, 16),
        Some((13, 4)),
    );
    prime_field_ec_short_weierstrass_and_montgomery_double_match::<{ 65519.into() }>(
        (2, 3),
        Some((3, 6)),
    );

    // secp112r2
    prime_field_ec_short_weierstrass_and_montgomery_double_match::<
        { 0xDB7C2ABF62E35E668076BEAD208B.into() },
    >(
        (0x6127C24C05F38A0AAAF65C0EF02C, 0x51DEF1815DB5ED74FCC34C85D709),
        Some((0x4BA30AB5E892B4E1649DD0928643, 0xADCD46F5882E3747DEF36E956E97)),
    );

    // secp128r2
    prime_field_ec_short_weierstrass_and_montgomery_double_match::<
        { 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() },
    >(
        (0xD6031998D1B3BBFEBF59CC9BBFF9AEE1, 0x5EEEFCA380D02919DC2C6558BB6D8A5D),
        Some((0x7B6AA5D85E572983E6FB32A7CDEBC140, 0x27B6916A894D3AEE7106FE805FC34B44)),
    );
}

fn prime_field_ec_short_weierstrass_and_montgomery_mul_match<const MODULUS: U256>(
    short_weierstrass_params: (impl Into<U256>, impl Into<U256>),
    factor: impl Into<U256>,
    short_weierstrass_point: Option<(impl Into<U256>, impl Into<U256>)>,
) {
    let field = PrimeField::<MODULUS>::new().unwrap();
    let sw_a = field.value(short_weierstrass_params.0);
    let sw_b = field.value(short_weierstrass_params.1);
    let sw_curve = ShortWeierstrassEllipticCurve::new(field, sw_a, sw_b).unwrap();
    let sw_point = create_affine_point(&field, short_weierstrass_point);

    let mont_curve = MontgomeryEllipticCurve::try_from(sw_curve.clone()).unwrap();
    assert_eq!(sw_curve.j_invariant(), mont_curve.j_invariant());
    let mont_point = ProjectiveXZEllipticCurvePoint::from((sw_point.clone(), &mont_curve));

    let factor = factor.into();
    let multiplied_sw_point = sw_point.mul(&factor, &sw_curve);
    let multiplied_mont_point = mont_point.mul(&factor, &mont_curve);

    let multiplied_sw_point_converted_to_mont =
        ProjectiveXZEllipticCurvePoint::from((multiplied_sw_point, &mont_curve));

    assert_eq!(multiplied_mont_point, multiplied_sw_point_converted_to_mont);
}

#[test]
#[ignore = "long execution time"]
fn test_prime_field_ec_short_weierstrass_and_montgomery_mul_match() {
    prime_field_ec_short_weierstrass_and_montgomery_mul_match::<{ 19.into() }>(
        (2, 16),
        5,
        None::<(u128, u128)>,
    );
    for i in 0..20 {
        prime_field_ec_short_weierstrass_and_montgomery_mul_match::<{ 19.into() }>(
            (2, 16),
            i,
            Some((13, 4)),
        );
    }

    // secp112r2
    prime_field_ec_short_weierstrass_and_montgomery_mul_match::<
        { 0xDB7C2ABF62E35E668076BEAD208B.into() },
    >(
        (0x6127C24C05F38A0AAAF65C0EF02C, 0x51DEF1815DB5ED74FCC34C85D709),
        0x1C8FAEC7728E74FA3193788D78C4,
        Some((0x4BA30AB5E892B4E1649DD0928643, 0xADCD46F5882E3747DEF36E956E97)),
    );

    // secp128r2
    prime_field_ec_short_weierstrass_and_montgomery_mul_match::<
        { 0xFFFFFFFDFFFFFFFFFFFFFFFFFFFFFFFF.into() },
    >(
        (0xD6031998D1B3BBFEBF59CC9BBFF9AEE1, 0x5EEEFCA380D02919DC2C6558BB6D8A5D),
        0x128F826422EFD3BFB26F2E6EEA85BFEC,
        Some((0x7B6AA5D85E572983E6FB32A7CDEBC140, 0x27B6916A894D3AEE7106FE805FC34B44)),
    );
}
