//! ln P as the unknown of the arclength path (#235): a wrapper family whose unknowns are y_j = ln z_j at the listed indices
//! (the P unknowns of the star layout) and z_j elsewhere. F'(y, p) = F(z(y), p); the Jacobian's column j is scaled by z_j,
//! dF/dp is unchanged.
use multidouble::dd::DD;
use multidouble::precision::Double;
use multishoot::multisolver::Family;

const LN2: DD = DD { hi: 0.693_147_180_559_945_3, lo: 2.319_046_813_846_299_6e-17 };

pub fn dd_exp(x: DD) -> DD {
    let k = (x.hi / LN2.hi).round();
    let r = x - LN2 * DD::from_f64(k);
    let m = 8;
    let r = r * DD::from_f64(1.0 / 256.0);
    let mut term = DD::ONE;
    let mut sum = DD::ONE;
    for n in 1..=14 {
        term = term * r / DD::from_f64(n as f64);
        sum = sum + term;
    }
    for _ in 0..m {
        sum = sum * sum;
    }
    // times 2^k, exact
    let s = 2f64.powi(k as i32);
    if s.is_finite() && s != 0.0 {
        DD::new(sum.hi * s, sum.lo * s)
    } else {
        let h = 2f64.powi((k / 2.0) as i32);
        let h2 = 2f64.powi(k as i32 - (k / 2.0) as i32);
        DD::new(sum.hi * h * h2, sum.lo * h * h2)
    }
}

pub fn dd_ln(p: DD) -> DD {
    let mut y = DD::from_f64(p.hi.ln());
    for _ in 0..2 {
        let e = dd_exp(y);
        y = y + DD::from_f64(2.0) * (p - e) / (p + e);
    }
    y
}

pub struct LogP<'a, Fa: Family<Double> + ?Sized> {
    pub fam: &'a Fa,
    pub idx: Vec<usize>,
}

impl<Fa: Family<Double> + ?Sized> LogP<'_, Fa> {
    /// z from y (part arrays), the P entries by exp
    pub fn z_of_y(&self, y: &[&[f64]]) -> Vec<Vec<f64>> {
        let mut z: Vec<Vec<f64>> = y.iter().map(|q| q.to_vec()).collect();
        for &j in &self.idx {
            let e = dd_exp(DD::new(y[0][j], y[1][j]));
            z[0][j] = e.hi;
            z[1][j] = e.lo;
        }
        z
    }

    /// y from z
    pub fn y_of_z(&self, z: &[&[f64]]) -> Vec<Vec<f64>> {
        let mut y: Vec<Vec<f64>> = z.iter().map(|q| q.to_vec()).collect();
        for &j in &self.idx {
            let l = dd_ln(DD::new(z[0][j], z[1][j]));
            y[0][j] = l.hi;
            y[1][j] = l.lo;
        }
        y
    }
}

impl<Fa: Family<Double> + ?Sized> Family<Double> for LogP<'_, Fa> {
    fn len(&self) -> usize {
        self.fam.len()
    }
    fn residual_at(&self, y: &[&[f64]], p: DD, par: bool) -> Result<Vec<DD>, String> {
        let z = self.z_of_y(y);
        self.fam.residual_at(&[&z[0], &z[1]], p, par)
    }
    fn jacobian_at(&self, y: &[&[f64]], p: DD, par: bool) -> Result<(Vec<Vec<f64>>, usize), String> {
        let z = self.z_of_y(y);
        let (mut c, ld) = self.fam.jacobian_at(&[&z[0], &z[1]], p, par)?;
        let n = self.fam.len();
        for &j in &self.idx {
            let s = DD::new(z[0][j], z[1][j]);
            for i in 0..n {
                let v = DD::new(c[0][j * ld + i], c[1][j * ld + i]) * s;
                c[0][j * ld + i] = v.hi;
                c[1][j * ld + i] = v.lo;
            }
        }
        Ok((c, ld))
    }
    fn dp_at(&self, y: &[&[f64]], p: DD, par: bool) -> Result<Vec<DD>, String> {
        let z = self.z_of_y(y);
        self.fam.dp_at(&[&z[0], &z[1]], p, par)
    }
}
