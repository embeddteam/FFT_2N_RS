use core::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Sub, SubAssign};

/// Комплексное число с одинарной точностью.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex {
    pub re: f32,
    pub im: f32,
}

impl Complex {
    pub const fn new(re: f32, im: f32) -> Self {
        Self { re, im }
    }

    /// Записывает действительные отсчёты в готовый буфер, обнуляя мнимые части.
    ///
    /// # Panics
    /// Если длины срезов различаются.
    pub fn convert_from_float(input: &[f32], output: &mut [Self]) {
        assert_eq!(input.len(), output.len());
        for (&sample, value) in input.iter().zip(output) {
            *value = sample.into();
        }
    }

    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }

    pub fn abs(self) -> f32 {
        libm::hypotf(self.re, self.im)
    }

    pub fn arg_rad(self) -> f32 {
        libm::atan2f(self.im, self.re)
    }

    pub fn arg_deg(self) -> f32 {
        self.arg_rad().to_degrees()
    }

    /// Аргумент произведения `self * conj(other)` в радианах.
    pub fn arg_diff_rad(self, other: Self) -> f32 {
        (self * other.conj()).arg_rad()
    }

    pub fn arg_diff_deg(self, other: Self) -> f32 {
        self.arg_diff_rad(other).to_degrees()
    }

    /// Значение exp(iθ) для угла в радианах.
    pub fn expi_rad(angle: f32) -> Self {
        let (sin, cos) = libm::sincosf(angle);
        Self::new(cos, sin)
    }

    pub fn expi_deg(angle: f32) -> Self {
        Self::expi_rad(angle.to_radians())
    }
}

impl From<f32> for Complex {
    fn from(re: f32) -> Self {
        Self::new(re, 0.0)
    }
}

impl Add for Complex {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for Complex {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for Complex {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for Complex {
    type Output = Self;

    fn div(self, rhs: Self) -> Self {
        let norm = rhs.re * rhs.re + rhs.im * rhs.im;
        (self * rhs.conj()) / norm
    }
}

impl Div<f32> for Complex {
    type Output = Self;

    fn div(self, rhs: f32) -> Self {
        Self::new(self.re / rhs, self.im / rhs)
    }
}

impl AddAssign for Complex {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl SubAssign for Complex {
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl MulAssign for Complex {
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl DivAssign<f32> for Complex {
    fn div_assign(&mut self, rhs: f32) {
        *self = *self / rhs;
    }
}
