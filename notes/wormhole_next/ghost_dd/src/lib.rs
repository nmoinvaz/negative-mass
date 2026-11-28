//! The test field of choptuik-large-d's hp/modecount_cx with an angular momentum l (issue #350): `CSolver.test_det`,
//! `test_matrix`, `block_apply` on the layout of hp's `Ctx`. A copy of hp/modecount_cx/src/lib.rs at 794247c8 reduced to the
//! test field (the engine's mode matrix, `mode_det` and the pivots stay in CLD's own module, which is built beside this
//! one for the l = 0 control); `test_field.rs` holds the changes. At l = 0 with `qy = false` the matrix is CLD's bit for bit.
use hpk::dd::DD;
use hpk::dv::DV;
use hpk::field::{DMat, Fl};
use hpk::linalg::{clu_logdet, ld_for};
use hpk::model::{self as hm, Ctx};
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::sync::Arc;

mod test_field;

use test_field::{block_apply_c, psi_index, test_matrix_c, Cx, TEST_MUT, TEST_ON};

// ---------------------------------------------------------------------------------------------------------------
// Python bindings
// ---------------------------------------------------------------------------------------------------------------
type CMat = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, usize);

/// the angular momentum, the unknowns' form and the breakage of one evaluation (`Cx`)
#[derive(Clone, Copy)]
struct Opt {
    test: u8,
    ell: usize,
    qy: bool,
    mutate: u8,
}

type Rows = Vec<[Vec<f64>; 4]>;

trait CApi: Send + Sync {
    fn len(&self) -> usize;
    fn set_segs(&mut self, segs: Vec<Vec<f64>>) -> Result<(), String>;
    fn test_matrix_c(&self, zh: &[f64], zl: &[f64], lr: DD, li: DD, o: Opt, par: bool) -> Result<CMat, String>;
    fn block_apply(&self, zh: &[f64], zl: &[f64], lr: DD, li: DD, o: Opt, b: usize, tin: &[[Vec<f64>; 4]]) -> Result<Rows, String>;
    fn psi_index(&self) -> (Vec<usize>, Vec<usize>);
    fn nblocks(&self) -> usize;
}

impl<const B: usize> CApi for Ctx<B> {
    fn len(&self) -> usize {
        Ctx::<B>::len(self)
    }
    fn set_segs(&mut self, segs: Vec<Vec<f64>>) -> Result<(), String> {
        if segs.len() + 1 != self.k() {
            return Err(format!("need {} segments, got {}", self.k() - 1, segs.len()));
        }
        for (b, s) in segs.iter().enumerate() {
            let (from, to) = if self.seg_inward(b + 1) { (b + 1, b) } else { (b, b + 1) };
            if s.len() < 2 || s[0] != self.nodes[from] || *s.last().unwrap() != self.nodes[to] {
                return Err(format!("segment {} must run from node {} to node {}", b + 1, self.nodes[from], self.nodes[to]));
            }
        }
        self.segs = segs;
        Ok(())
    }
    fn test_matrix_c(&self, zh: &[f64], zl: &[f64], lr: DD, li: DD, o: Opt, par: bool) -> Result<CMat, String> {
        test_matrix_c(&Cx { ctx: self, lr, li, test: o.test, ell: o.ell, qy: o.qy, mutate: o.mutate }, zh, zl, par)
    }
    fn block_apply(&self, zh: &[f64], zl: &[f64], lr: DD, li: DD, o: Opt, b: usize, tin: &[[Vec<f64>; 4]]) -> Result<Rows, String> {
        block_apply_c(&Cx { ctx: self, lr, li, test: o.test, ell: o.ell, qy: o.qy, mutate: o.mutate }, zh, zl, b, tin)
    }
    fn nblocks(&self) -> usize {
        self.k() + 1
    }
    fn psi_index(&self) -> (Vec<usize>, Vec<usize>) {
        psi_index(self)
    }
}

/// (Pi_low, Pi_high) from plow, which must be the projector onto the odd harmonics k <= kfreeze (model::check_freeze,
/// as hpkernel's Solver): the engine's frozen rows take only that cutoff and form their own exact projector, and the
/// test field's rows use this pair
fn freeze_pair<const B: usize>(p: &Option<(Vec<f64>, Vec<f64>)>) -> PyResult<Option<(DMat<B>, DMat<B>)>> {
    let pair = p.as_ref().map(|(h, l)| {
        let m = 8 * B;
        let lo = DMat::<B>::from_rows(h, l);
        let mut hh = vec![0.0; m * m];
        let mut hl = vec![0.0; m * m];
        for i in 0..m {
            for j in 0..m {
                let v = DD::from_f64(if i == j { 1.0 } else { 0.0 }) - DD { hi: h[i * m + j], lo: l[i * m + j] };
                hh[i * m + j] = v.hi;
                hl[i * m + j] = v.lo;
            }
        }
        (lo, DMat::<B>::from_rows(&hh, &hl))
    });
    if let Some((lo, _)) = &pair {
        hm::check_freeze(lo).map_err(PyValueError::new_err)?;
    }
    Ok(pair)
}

macro_rules! make_ctx {
    ($b:expr, $n:expr, $dh:expr, $dl:expr, $ph:expr, $pl:expr, $nodes:expr, $kt:expr, $kc:expr, $ks:expr, $plow:expr, $mn:expr, [$($bb:literal),*]) => {
        match $b {
            $( $bb => Box::new(Ctx::<$bb> {
                n: $n,
                d: DMat::<$bb>::from_rows($dh, $dl),
                phase: Fl::<DV, $bb>::load($ph, $pl),
                nodes: $nodes,
                segs: vec![],
                kt: $kt,
                kc: $kc,
                ks: $ks,
                freeze: freeze_pair::<$bb>(&$plow)?,
                match_node: $mn,
                lam: DD::ZERO,
                mutate: 0,
                f64_dd: 0,
                horizon_alpha: 0,
                series_split: 0,
                exact_recip: 0,
                recip_planted: 0,
            }) as Box<dyn CApi>, )*
            _ => return Err(PyValueError::new_err("M must be one of 16, 32, 40, 48, 64, 80")),
        }
    };
}

fn slice<'a>(a: &'a PyReadonlyArray1<f64>, name: &str) -> PyResult<&'a [f64]> {
    a.as_slice().map_err(|_| PyValueError::new_err(format!("{name} must be contiguous")))
}

fn test_mode(mode: u8) -> PyResult<u8> {
    if mode == TEST_ON || mode == TEST_MUT {
        Ok(mode)
    } else {
        Err(PyValueError::new_err(format!("mode must be 1 (the test field) or 2 (its control), not {mode}")))
    }
}

/// (n, n) arrays (row index first) from a column-major matrix with leading dimension ld
fn to2(v: &[f64], n: usize, ld: usize) -> Array2<f64> {
    let mut a = Array2::<f64>::zeros((n, n));
    for c in 0..n {
        for r in 0..n {
            a[[r, c]] = v[c * ld + r];
        }
    }
    a
}

/// Same constructor as hpkernel.Solver; segs must be given (take them from hpkernel's Solver.get_segs()). The layout
/// is the default one (Ctx::horizon_alpha 0, no deliberate breakage).
#[pyclass]
struct CSolver {
    api: Box<dyn CApi>,
    pool: Arc<rayon::ThreadPool>,
}

#[pymethods]
impl CSolver {
    #[new]
    #[pyo3(signature = (m, n_hi, n_lo, dmat_hi, dmat_lo, phase_hi, phase_lo, nodes, segs, kt, kc, ks, threads=1, plow_hi=None, plow_lo=None, match_node=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        m: usize,
        n_hi: f64,
        n_lo: f64,
        dmat_hi: PyReadonlyArray2<f64>,
        dmat_lo: PyReadonlyArray2<f64>,
        phase_hi: PyReadonlyArray1<f64>,
        phase_lo: PyReadonlyArray1<f64>,
        nodes: Vec<f64>,
        segs: Vec<Vec<f64>>,
        kt: usize,
        kc: usize,
        ks: usize,
        threads: usize,
        plow_hi: Option<PyReadonlyArray2<f64>>,
        plow_lo: Option<PyReadonlyArray2<f64>>,
        match_node: Option<usize>,
    ) -> PyResult<Self> {
        let dh = dmat_hi.as_slice().map_err(|_| PyValueError::new_err("dmat_hi must be C-contiguous"))?;
        let dl = dmat_lo.as_slice().map_err(|_| PyValueError::new_err("dmat_lo must be C-contiguous"))?;
        if m % 8 != 0 || dh.len() != m * m || dl.len() != m * m {
            return Err(PyValueError::new_err("dmat must be (M, M), M a multiple of 8"));
        }
        let ph = slice(&phase_hi, "phase_hi")?;
        let pl = slice(&phase_lo, "phase_lo")?;
        let n = DD::new(n_hi, n_lo);
        let plow: Option<(Vec<f64>, Vec<f64>)> = match (plow_hi, plow_lo) {
            (Some(a), Some(b)) => Some((
                a.as_slice().map_err(|_| PyValueError::new_err("plow"))?.to_vec(),
                b.as_slice().map_err(|_| PyValueError::new_err("plow"))?.to_vec(),
            )),
            _ => None,
        };
        let mn = match_node.unwrap_or(nodes.len() - 1).min(nodes.len() - 1);
        let mut api: Box<dyn CApi> = make_ctx!(m / 8, n, dh, dl, ph, pl, nodes.clone(), kt, kc, ks, plow, mn, [2, 4, 5, 6, 8, 10]);
        api.set_segs(segs).map_err(PyValueError::new_err)?;
        let t = if threads == 0 { std::thread::available_parallelism().map(|v| v.get()).unwrap_or(1) } else { threads };
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(t).build().unwrap());
        Ok(CSolver { api, pool })
    }

    #[getter]
    fn size(&self) -> usize {
        self.api.len()
    }

    /// The test field's det M_psi(lam) (mode 1; 2 CLD's control, a's tangent kept; l = 0 only): (ln|det|, arg det, min |u_kk|,
    /// max |u_kk|). ell is the angular momentum; qy (default: ell > 0) takes (q, y) as the unknowns, otherwise (p, m) as CLD's
    /// (then ell must be 0); mutate a deliberate breakage (test_field.rs, MUT_*).
    #[pyo3(signature = (zh, zl, lr_hi, li_hi, lr_lo=0.0, li_lo=0.0, mode=1, ell=0, qy=None, mutate=0))]
    #[allow(clippy::too_many_arguments)]
    fn test_det(&self, py: Python<'_>, zh: PyReadonlyArray1<'_, f64>, zl: PyReadonlyArray1<'_, f64>, lr_hi: f64, li_hi: f64, lr_lo: f64, li_lo: f64, mode: u8, ell: usize, qy: Option<bool>, mutate: u8) -> PyResult<(f64, f64, f64, f64)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let o = opt(mode, ell, qy, mutate)?;
        let (api, pool) = (&self.api, &self.pool);
        let (lr, li) = (DD::new(lr_hi, lr_lo), DD::new(li_hi, li_lo));
        py.detach(|| {
            pool.install(|| -> Result<_, String> {
                let (rh, rl, ih, il, ld) = api.test_matrix_c(h, l, lr, li, o, true)?;
                let n = rh.len() / ld;
                clu_logdet(n, ld, rh, rl, ih, il, true)
            })
        })
        .map_err(PyValueError::new_err)
    }

    /// The test field's mode matrix M_psi(lam) as four (N, N) arrays (re_hi, re_lo, im_hi, im_lo), N = 2M(K+1).
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    #[pyo3(signature = (zh, zl, lr, li, mode=1, ell=0, qy=None, mutate=0))]
    fn test_matrix<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        lr: f64,
        li: f64,
        mode: u8,
        ell: usize,
        qy: Option<bool>,
        mutate: u8,
    ) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let o = opt(mode, ell, qy, mutate)?;
        let (api, pool) = (&self.api, &self.pool);
        let (rh, rl, ih, il, ld) = py
            .detach(|| pool.install(|| api.test_matrix_c(h, l, DD::from_f64(lr), DD::from_f64(li), o, true)))
            .map_err(PyValueError::new_err)?;
        let n = rh.len() / ld;
        Ok((to2(&rh, n, ld).into_pyarray(py), to2(&rl, n, ld).into_pyarray(py), to2(&ih, n, ld).into_pyarray(py), to2(&il, n, ld).into_pyarray(py)))
    }

    /// One block's response to a given tangent (checks). `tin` is a list of the block's test-field unknowns, each a tuple
    /// (re_hi, re_lo, im_hi, im_lo) of arrays of length M (block 0 and the last block: one; the others: two). Returns the
    /// first two rows of the block's output, each as (re_hi, re_lo, im_hi, im_lo): (p, m), or with qy (q, y).
    #[allow(clippy::type_complexity, clippy::too_many_arguments)]
    #[pyo3(signature = (zh, zl, lr, li, block, tin, mode=1, ell=0, qy=None, mutate=0))]
    fn block_apply<'py>(
        &self,
        py: Python<'py>,
        zh: PyReadonlyArray1<'py, f64>,
        zl: PyReadonlyArray1<'py, f64>,
        lr: f64,
        li: f64,
        block: usize,
        tin: Vec<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)>,
        mode: u8,
        ell: usize,
        qy: Option<bool>,
        mutate: u8,
    ) -> PyResult<Vec<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)>> {
        let (h, l) = (slice(&zh, "zh")?, slice(&zl, "zl")?);
        let o = opt(mode, ell, qy, mutate)?;
        let (api, pool) = (&self.api, &self.pool);
        if block >= api.nblocks() {
            return Err(PyValueError::new_err(format!("block must be below {}", api.nblocks())));
        }
        let tin: Vec<[Vec<f64>; 4]> = tin.into_iter().map(|(a, b, c, d)| [a, b, c, d]).collect();
        let rows = py
            .detach(|| pool.install(|| api.block_apply(h, l, DD::from_f64(lr), DD::from_f64(li), o, block, &tin)))
            .map_err(PyValueError::new_err)?;
        Ok(rows.into_iter().map(|[a, b, c, d]| (a.into_pyarray(py), b.into_pyarray(py), c.into_pyarray(py), d.into_pyarray(py))).collect())
    }

    /// (rows, cols): the psi rows and columns of the mode matrix (indices into its L-1 rows and columns)
    fn psi_index(&self) -> (Vec<usize>, Vec<usize>) {
        self.api.psi_index()
    }
}

fn opt(mode: u8, ell: usize, qy: Option<bool>, mutate: u8) -> PyResult<Opt> {
    let test = test_mode(mode)?;
    let qy = qy.unwrap_or(ell > 0);
    if !qy && ell > 0 {
        return Err(PyValueError::new_err("ell > 0 needs the (q, y) unknowns (qy)"));
    }
    if qy && test != TEST_ON {
        return Err(PyValueError::new_err("the (q, y) unknowns need mode 1"));
    }
    Ok(Opt { test, ell, qy, mutate })
}

/// ln|det| and arg det of a complex matrix given as four (n, n) double-double arrays (row index first): a test of
/// the complex LU against numpy / mpmath.
#[pyfunction]
#[pyo3(signature = (rh, rl, ih, il, par=true))]
#[allow(clippy::type_complexity)]
fn cdet<'py>(py: Python<'py>, rh: PyReadonlyArray2<'py, f64>, rl: PyReadonlyArray2<'py, f64>, ih: PyReadonlyArray2<'py, f64>, il: PyReadonlyArray2<'py, f64>, par: bool) -> PyResult<(f64, f64, f64, f64)> {
    let a = rh.as_array();
    let n = a.shape()[0];
    let ld = ld_for(n);
    let mut v = [vec![0.0; ld * n], vec![0.0; ld * n], vec![0.0; ld * n], vec![0.0; ld * n]];
    for (q, src) in [rh.as_array(), rl.as_array(), ih.as_array(), il.as_array()].iter().enumerate() {
        for c in 0..n {
            for r in 0..n {
                v[q][c * ld + r] = src[[r, c]];
            }
        }
    }
    let [a0, a1, a2, a3] = v;
    py.detach(|| clu_logdet(n, ld, a0, a1, a2, a3, par)).map_err(PyValueError::new_err)
}

#[pymodule]
fn ghostdd(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<CSolver>()?;
    m.add_function(wrap_pyfunction!(cdet, m)?)?;
    Ok(())
}
