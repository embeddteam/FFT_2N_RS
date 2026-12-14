use fft_2n::{scratch_len, transform, Complex, TransformError};
use std::f64::consts::TAU;

// Independent double-precision DFT with the same inputs and tolerance as the C++ tests.
fn dft(input: &[Complex], k: usize, inverse: bool) -> (f64, f64) {
    let n = input.len() as f64;
    let angle = (if inverse { TAU } else { -TAU }) * k as f64 / n;
    let (mut re, mut im) = (0.0, 0.0);
    for (j, x) in input.iter().enumerate() {
        let (sin, cos) = (angle * j as f64).sin_cos();
        re += x.re as f64 * cos - x.im as f64 * sin;
        im += x.re as f64 * sin + x.im as f64 * cos;
    }
    if inverse {
        (re / n, im / n)
    } else {
        (re, im)
    }
}

fn signal(n: usize) -> Vec<Complex> {
    (0..n)
        .map(|j| {
            Complex::new(
                (((7 * j + 1) % 17) as f32 - 8.0) / 8.0,
                (((5 * j + 3) % 13) as f32 - 6.0) / 8.0,
            )
        })
        .collect()
}

#[test]
fn both_directions_match_dft() {
    for n in [2, 4, 6, 8, 10, 12, 18, 32, 60, 128, 192, 512, 1024] {
        let input = signal(n);
        let mut scratch = vec![Complex::from(f32::NAN); scratch_len(n)];
        for inverse in [false, true] {
            let mut data = input.clone();
            transform(&mut data, inverse, &mut scratch).unwrap();
            for (k, actual) in data.iter().enumerate() {
                let (re, im) = dft(&input, k, inverse);
                let error = (actual.re as f64 - re).hypot(actual.im as f64 - im);
                assert!(
                    error <= 1e-5 * (1.0 + re.hypot(im)),
                    "n={n}, k={k}, inverse={inverse}: {actual:?}, expected ({re}, {im})"
                );
            }
        }
    }
}

#[test]
fn round_trip_reuses_scratch() {
    for n in (2..=128).step_by(2).chain([256, 512, 768, 1024, 4096]) {
        let input = signal(n);
        let mut data = input.clone();
        let mut scratch = vec![Complex::default(); scratch_len(n)];
        transform(&mut data, false, &mut scratch).unwrap();
        transform(&mut data, true, &mut scratch).unwrap();
        for (x, y) in data.iter().zip(input) {
            assert!(
                (*x - y).abs() <= 1e-5 * (1.0 + y.abs()),
                "n={n}: {x:?} vs {y:?}"
            );
        }
    }
}

#[test]
fn impulse_needs_no_scratch_for_power_of_two() {
    let mut impulse = [Complex::default(); 8];
    impulse[0] = 1.0.into();
    transform(&mut impulse, false, &mut []).unwrap();
    assert_eq!(impulse, [Complex::from(1.0); 8]);
}

#[test]
fn errors_leave_input_unchanged() {
    for n in [0, 1, 3, 9] {
        let mut input = signal(n);
        assert_eq!(
            transform(&mut input, false, &mut []),
            Err(TransformError::InvalidLength(n))
        );
        assert_eq!(input, signal(n));
    }
    let mut input = signal(6);
    let mut scratch = [Complex::default(); 5];
    assert_eq!(
        transform(&mut input, true, &mut scratch),
        Err(TransformError::ScratchTooSmall {
            required: 6,
            provided: 5
        })
    );
    assert_eq!(input, signal(6));
}
