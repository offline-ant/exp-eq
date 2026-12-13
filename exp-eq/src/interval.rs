use num_bigint::BigInt as Z;

/// Endpoints in units of 2^-bits. All arithmetic rounds outwards.
#[derive(Clone, Debug)]
pub struct Interval {
    lo: Z,
    hi: Z,
    bits: usize,
}

impl Interval {
    pub fn integer(n: &Z, bits: usize) -> Self {
        let lo = n << bits;
        Self {
            hi: lo.clone(),
            lo,
            bits,
        }
    }

    /// Integer endpoints before multiplying by 2^-bits.
    pub fn endpoints(&self) -> (&Z, &Z) {
        (&self.lo, &self.hi)
    }

    pub fn excludes_zero(&self) -> bool {
        self.lo > Z::ZERO || self.hi < Z::ZERO
    }

    pub fn negative(&self) -> bool {
        self.hi < Z::ZERO
    }

    pub fn add(mut self, rhs: &Self) -> Self {
        self.lo += &rhs.lo;
        self.hi += &rhs.hi;
        self
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let products = [
            &self.lo * &rhs.lo,
            &self.lo * &rhs.hi,
            &self.hi * &rhs.lo,
            &self.hi * &rhs.hi,
        ];
        let bits = self.bits;
        Self {
            lo: products.iter().min().unwrap() >> bits,
            hi: -((-products.iter().max().unwrap()) >> bits),
            bits,
        }
    }

    fn reciprocal(&self) -> Self {
        assert!(self.excludes_zero());
        let bits = self.bits;
        let scale = Z::from(1) << (2 * bits);
        // BigInt division truncates toward zero.
        Self {
            lo: &scale / &self.hi - i32::from(self.negative()),
            hi: &scale / &self.lo + i32::from(!self.negative()),
            bits,
        }
    }

    pub fn div(&self, rhs: &Self) -> Option<Self> {
        rhs.excludes_zero().then(|| self.mul(&rhs.reciprocal()))
    }

    pub fn exp(&self) -> Option<Self> {
        let bits = self.bits;
        let one = Z::from(1) << bits;
        // Defer huge outputs until a later round. n = 2^(bits/2).
        if self.hi > &one * bits * bits {
            return None;
        }
        let bound = |x: &Z| {
            if x < &-(&one * bits * bits) {
                // e^(-bits^2) < 2^-bits
                return Self {
                    lo: Z::ZERO,
                    hi: 1.into(),
                    bits,
                };
            }
            let negative = x < &Z::ZERO;
            let x = if negative { -x } else { x.clone() };
            // For 0 <= t = x/n < 1, 1+t <= exp(t) <= 1/(1-t).
            let mut y = Self {
                lo: &one + (&x >> (bits / 2)),
                hi: (&one * &one) / (&one + (-x >> (bits / 2))) + 1,
                bits,
            };
            for _ in 0..bits / 2 {
                y = y.mul(&y);
            }
            if negative { y.reciprocal() } else { y }
        };
        Some(Self {
            lo: bound(&self.lo).lo,
            hi: bound(&self.hi).hi,
            bits,
        })
    }

    pub fn ln(&self) -> Self {
        assert!(self.lo > Z::ZERO);
        let bits = self.bits;
        let one = Z::from(1) << bits;
        // For 1 <= a/b <= 2, log(a/b) = sum (1-b/a)^j / j.
        // After `bits` terms the tail is at most one unit.
        let series = |a: &Z, b: &Z| {
            let lo = ((a - b) << bits) / a;
            let t = Self {
                hi: &lo + 1,
                lo,
                bits,
            };
            let mut power = t.clone();
            let mut sum = Self {
                lo: Z::ZERO,
                hi: 1.into(),
                bits,
            };
            for j in 1..=bits {
                sum.lo += &power.lo / j;
                sum.hi += &power.hi / j + 1;
                power = power.mul(&t);
            }
            sum
        };
        let ln2 = series(&(&one << 1), &one);
        let bound = |a: &Z| {
            let k = a.bits() as usize - 1;
            let exponent = Z::from(k) - bits;
            series(a, &(Z::from(1) << k)).add(&Self::integer(&exponent, bits).mul(&ln2))
        };
        Self {
            lo: bound(&self.lo).lo,
            hi: bound(&self.hi).hi,
            bits,
        }
    }
}
