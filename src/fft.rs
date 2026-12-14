// Based on the even-length FFT by Miroslav Voinarovsky (2004).
use crate::Complex;
use core::{f32::consts::TAU, fmt};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TransformError {
    InvalidLength(usize),
    ScratchTooSmall { required: usize, provided: usize },
}

impl fmt::Display for TransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLength(n) => write!(f, "expected an even length >= 2, got {n}"),
            Self::ScratchTooSmall { required, provided } => {
                write!(
                    f,
                    "expected at least {required} scratch elements, got {provided}"
                )
            }
        }
    }
}

impl core::error::Error for TransformError {}

/// Размер рабочего буфера в элементах [Complex] для допустимой длины сигнала.
pub const fn scratch_len(n: usize) -> usize {
    if n.is_power_of_two() {
        0
    } else {
        n
    }
}

/// Выполняет БПФ на месте. При `inverse = true` результат делится на длину сигнала.
/// Рабочий буфер можно использовать повторно без обнуления.
///
/// # Errors
/// При нечётной длине, длине меньше двух или недостаточном размере рабочего
/// буфера возвращает ошибку до изменения данных.
pub fn transform(
    data: &mut [Complex],
    inverse: bool,
    scratch: &mut [Complex],
) -> Result<(), TransformError> {
    let n = data.len();
    if n < 2 || n & 1 != 0 {
        return Err(TransformError::InvalidLength(n));
    }
    let required = scratch_len(n);
    if scratch.len() < required {
        return Err(TransformError::ScratchTooSmall {
            required,
            provided: scratch.len(),
        });
    }

    // N = L * M. Process M interleaved FFTs of length L = 2^bits together.
    let bits = n.trailing_zeros();
    let m = n >> bits;
    radix2(data, bits, m, inverse);
    if m > 1 {
        combine(data, m, inverse, &mut scratch[..n]);
    }
    if inverse {
        let scale = 1.0 / n as f32;
        for value in data {
            value.re *= scale;
            value.im *= scale;
        }
    }
    Ok(())
}

// Generate the first half of the roots of unity without a heap or a large
// lookup table. Restart the recurrence periodically to limit f32 drift.
fn roots(n: usize, inverse: bool) -> impl Iterator<Item = Complex> {
    let angle = (if inverse { TAU } else { -TAU }) / n as f32;
    // Compute exp(iθ) - 1 without subtracting nearly equal values for small θ.
    let half_sin = libm::sinf(angle * 0.5);
    let delta = Complex::new(-2.0 * half_sin * half_sin, libm::sinf(angle));
    let mut root = Complex::from(1.0);
    (0..n / 2).map(move |k| {
        if k * 4 == n {
            root = Complex::new(0.0, if inverse { 1.0 } else { -1.0 });
        } else if k % 16 == 0 {
            root = Complex::expi_rad(angle * k as f32);
        } else {
            root += root * delta;
        }
        root
    })
}

fn radix2(data: &mut [Complex], bits: u32, m: usize, inverse: bool) {
    for i in 0..1usize << bits {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if i < j {
            let (left, right) = data.split_at_mut(j * m);
            left[i * m..][..m].swap_with_slice(&mut right[..m]);
        }
    }

    for stage in 1..=bits {
        let width = 1usize << stage;
        let block = width * m;
        for (k, root) in roots(width, inverse).enumerate() {
            for group in data.chunks_exact_mut(block) {
                let (a, b) = group.split_at_mut(block / 2);
                for i in k * m..(k + 1) * m {
                    let t = root * b[i];
                    b[i] = a[i] - t;
                    a[i] += t;
                }
            }
        }
    }
}

fn combine(data: &mut [Complex], m: usize, inverse: bool, scratch: &mut [Complex]) {
    let n = data.len();
    let l = n / m;
    // W[k + N/2] = -W[k]. The other half of scratch fits one row (M <= N/2).
    let (table, row) = scratch.split_at_mut(n / 2);
    for (entry, root) in table.iter_mut().zip(roots(n, inverse)) {
        *entry = root;
    }
    let row = &mut row[..m];
    for (r, group) in data.chunks_exact_mut(m).enumerate() {
        row.copy_from_slice(group);
        for (s, output) in group.iter_mut().enumerate() {
            let k = r + s * l;
            let mut phase = k;
            let mut sum = row[0];
            for &value in &row[1..] {
                if phase < n / 2 {
                    sum += table[phase] * value;
                } else {
                    sum -= table[phase - n / 2] * value;
                }
                phase += k;
                if phase >= n {
                    phase -= n;
                }
            }
            *output = sum;
        }
    }

    // Reuse the table storage to transpose (r, s) into frequency order.
    for (r, group) in data.chunks_exact(m).enumerate() {
        for (s, &value) in group.iter().enumerate() {
            scratch[r + s * l] = value;
        }
    }
    data.copy_from_slice(scratch);
}
