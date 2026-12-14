use fft_2n::Complex;
use std::f32::consts::{FRAC_PI_2, PI};

#[test]
fn arithmetic() {
    let a = Complex::new(3.0, 4.0);
    let b = Complex::new(2.0, -1.0);
    assert_eq!(a + b, Complex::new(5.0, 3.0));
    assert_eq!(a - b, Complex::new(1.0, 5.0));
    assert_eq!(a * b, Complex::new(10.0, 5.0));
    assert_eq!(a / b, Complex::new(0.4, 2.2));
    assert_eq!(a.conj(), Complex::new(3.0, -4.0));

    let mut product = a * b;
    product += b;
    assert_eq!(product, Complex::new(12.0, 4.0));
    product -= b;
    product *= b;
    assert_eq!(product, Complex::from(25.0));
    product /= 5.0;
    assert_eq!(product, Complex::from(5.0));
    let mut square = a;
    square *= square;
    assert_eq!(square, Complex::new(-7.0, 24.0));
}

#[test]
fn magnitude_and_phase() {
    let x = Complex::from(1.0);
    let y = Complex::new(0.0, 1.0);
    assert_eq!(Complex::new(3.0, 4.0).abs(), 5.0);
    assert!((y.arg_deg() - 90.0).abs() < 1e-5);
    assert!((y.arg_rad() - FRAC_PI_2).abs() < 1e-5);
    assert!((x.arg_diff_deg(y) + 90.0).abs() < 1e-5);
    assert!((y.arg_diff_rad(x) - FRAC_PI_2).abs() < 1e-5);
    assert!((Complex::expi_deg(-90.0) + y).abs() < 1e-5);
    assert!((Complex::expi_rad(PI) + x).abs() < 1e-5);
}

#[test]
fn real_input_clears_imaginary_parts() {
    let samples = [-0.5, 0.0, 1.0];
    let mut buffer = [Complex::new(1.0, 2.0); 3];
    Complex::convert_from_float(&samples, &mut buffer);
    assert_eq!(buffer, samples.map(Complex::from));
}
