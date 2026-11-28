# One number trait for f64, DD, QD and OD in multidouble, taken by multishoot and multisolver (issue #215)

Status words as in AGENTS.md. Every number here is **numerical evidence** from test runs; the digest tables are
[scalar_trait_output.txt](scalar_trait_output.txt), which `python3 notes/library/scalar_trait_tables.py` writes from the
logs of the raw folder (negative-mass-raw `I215-mac`, with its README). `--mutate` changes one digest of each table and
the script then exits 1. Machine: the coordinator's Mac (Apple M5, aarch64, NEON), 2 compile jobs, 2 test threads,
nice 10, load about 10 from other processes.

## Answer

Three pull requests, none merged, none released:

| library | pull request | what it does |
|---|---|---|
| multidouble | [#208](https://github.com/nmoinvaz/multidouble/pull/208) | `real::Real`, one trait for `f64`, `DD`, `QD` and `OD`, with `DdAcc` and `DD::EPS` |
| multishoot | [#82](https://github.com/nmoinvaz/multishoot/pull/82) | `plane::Real`, `implicit::Scalar` and `implicit::Real` keep their names and take the four types from it |
| multisolver | [#30](https://github.com/nmoinvaz/multisolver/pull/30) | `locate::Real` the same way |

No digest moves. The pinned digests of multishoot's `tests/implicit.rs` (dd `92ec461781147d77`, f64 `b124d44e9758f1a1`,
qd `75902b0bf76ced2a`, od `10f1b89a823ad3c3`, and the `full` ones), 30 printed digests in all with those of
`tests/plane.rs` and `plane_complex.rs`, are the same before and after on the default and the `portable` backends;
multisolver's `locate` output is the same line for line (fingerprint `0x0f1c7236bd56966f`). multishoot and multisolver
use multidouble#208's branch through `[patch.crates-io]` until a release has `real::Real`. The three crates' `fmt`,
`clippy` and tests pass on aarch64; the x86 and emulated targets are left to each pull request's CI.

## The trait

`multidouble::real::Real` is in a module of its own, apart from `Precision`, whose scalar has only `+`, `-`, `*` and
`-x` and which `precision.rs` expects outside implementations of. It has the methods the copies shared, each
delegating to the type's own method:

| item | replaces |
|---|---|
| `NAME`, `PARTS`, `ZERO`, `ONE` | `Num::NAME`, `Num::zero`, `Num::one`, `plane::Real::zero`, `one`, `implicit::Scalar::zero`, `one` |
| `from_f64`, `to_f64`, `from_dd`, `to_dd`, `mul_f`, `is_finite` | the same names in the five traits, `implicit::Scalar::mulf` |
| `recip`, `sqrt`, `exp`, `ln` | `plane::Real`, `locate::Real` and `Num` |
| `recip_int`, `from_ratio` | multidouble's inherent `recip.rs` methods (#193's last step), and f64's through `ratio_parts` |
| `Acc`, `acc_zero`, `acc_add_prod`, `acc_finish`, `cauchy` | `implicit::Scalar::cauchy` and the lanes' `acc` loops in the copies and in `W<P>` |
| `parse`, `to_sci` | `Num::parse`, `Num::sci` |
| `ROUNDOFF`, `UNIT`, `EPSILON` | `EPS` of the three `Real`/`Num` traits, `locate::Real::UNIT`, `QD::EPS`, `OD::EPS` |

`DdAcc` is new: `QdAcc` and `OdAcc` were the scalar twins of the lanes' accumulators, and double-double had none, so
`cauchy` for `DD` formed the lanes' sum through `DV`. `DdAcc` is bitwise lane 0 of `DDotAcc` on the random sums of
`tests/real.rs`, which is why the digests do not move. For `f64` the accumulator is the plain sum started at -0, which
is bit for bit multishoot's `plain_cauchy`, signed zeros included (a start of +0 fails the check on negative zeros).

### Roundoff constants

Values and names are kept; the trait adds one name per convention.

| trait constant | f64 | DD | QD | OD | carried today as |
|---|---|---|---|---|---|
| `ROUNDOFF` | 2^-53 | 2^-106 | 1.504632769052528e-64 | 2.3e-128 | `EPS` in `plane::Real`, `implicit::Real`, negative-mass's three `Num` |
| `UNIT` | 2^-52 | 2^-104 | 2^-208 | 2^-416 | `locate::Real::UNIT`, 2^(-52 n) |
| `EPSILON` | 2^-52 | 2^-104 | 2^-209 | 2^-418 | `f64::EPSILON`, `DD::EPS` (new), `QD::EPS`, `OD::EPS` |

**Disagrees with the issue.** The issue counts four conventions and lists three groups of values. The three above are
all I find in the code. A fourth is in multidouble's README, not in code: the error bounds are in units of u^n with u =
2^-53, that is 2^-106, 2^-212 and 2^-424 for DD, QD and OD. `ROUNDOFF` of QD and OD are not those: 2^-212 is
1.5193e-64 and 2^-424 is 2.3082e-128, against the carried 1.504632769052528e-64 and 2.3e-128 (1.0 % and 0.4 % lower).
I kept the carried values, as the acceptance says; where they came from is not recorded in the code I read.

## How multishoot and multisolver take it

The traits are **blanket impls over `real::Real`, not supertraits of it**:
- `plane::Real` is implemented by `Complex<R>`, which has no `exp`, `parse` or `from_ratio`, and `implicit::Scalar` by
  `Fl<T, 1>`, a foreign type, to which multishoot cannot add a `real::Real` impl; a blanket `Scalar` impl over
  `real::Real` would overlap with the `Fl` impl, so `Scalar` keeps explicit impls that delegate, and `implicit::Real`
  is the blanket impl over `Scalar + real::Real`;
- `tests/implicit.rs` and `tests/plane.rs` define their own traits over these with `NAME`, `PARTS`, `exp` and `sqrt`,
  which a second supertrait with the same names makes ambiguous (error E0034 on `T::NAME`), so the tests stay unedited;
- a downstream type that implements `plane::Real`, `implicit::Scalar`, `implicit::Real` or `locate::Real` by hand,
  as conical's `W<P>` does, still compiles.

The cost is that the names stay: a consumer that wants to call `T::from_ratio` bounds `T: multidouble::real::Real`.

## Digests before and after

[scalar_trait_output.txt](scalar_trait_output.txt) has every digest. Summary, from that file:

| suite | backend | tests passed before / after | digests (30) or fingerprint | result |
|---|---|---|---|---|
| multishoot `implicit`, `plane`, `plane_complex` | default | 58 / 58 | all 30 equal | unchanged |
| multishoot the same | portable | 58 / 58 | all 30 equal | unchanged |
| multisolver `locate` | default | 9 / 9 (4 ignored) | `0x0f1c7236bd56966f` both | unchanged |
| multisolver `locate` | portable | 9 / 9 (4 ignored) | `0x0f1c7236bd56966f` both | unchanged |

The full suites on the final multidouble commit (5c97880, multidouble#208) pass: multishoot 344 tests on default and on
`portable`, 414 with `mutate`, run at 88f30f2; the last multishoot commit (009f4be, a test-only change of the digests'
decomposition) reran `implicit`, `plane` and `plane_complex` (the digest logs above) and `implicit` and `plane` with
`mutate`; multisolver 139 on both backends; multidouble 330 on both backends (raw `after_*_full.log`). The nocapture
output of multishoot's three suites differed between before and after in six lines on the first after-run, all of them
the thread ids and source line numbers of two expected panics (`diff_multishoot_*.txt`).

## Controls

| check | control | fires? |
|---|---|---|
| constants (`ROUNDOFF`, `UNIT`, `EPSILON` against pinned bits) | each pin one ulp off | yes, each alone |
| every method against the inherent one | `real::mutate::FROM_F64`: `from_f64` one unit up | yes, in all four types |
| `cauchy` against the lanes' accumulators | `PLAIN_CAUCHY`: the plain sum; `DD_ACC_NO_ERRORS`: `DdAcc` without the products' errors | yes (DD, QD, OD); yes (DD) |
| f64 `cauchy` is the plain sum | start the accumulator at +0 | yes |
| `cauchy` within (k + 9) u^n (\|Z\| + W) | results moved by twice the bound | yes |
| `parse` and `to_sci` against pi's digits | pi with a digit changed | yes |
| DD `parse` against the exactly rounded decimal | the decimals shifted by 10^9 units of their 40th digit | yes |
| -0 and overflow through `from_dd` and `parse` | `hi + lo`; `QD::to_dd` of the parse | yes |
| multishoot `tests/implicit.rs` pinned digests | `FROM_F64` | f64 and dd digests move (`dev_multishoot_shared_method_implicit.log`) |
| multishoot `tests/plane.rs` plane and log-volume checks | `FROM_F64` | P1, P2, P3 fire in dd and qd; **not in f64**, whose bars (1e4 eps) are above the perturbation, so nothing is asserted there |

The two multishoot controls were declared after the development runs of `dev_multishoot_shared_method_*.log`, as that
suite's README does for its controls. The implicit control passes in 0.03 s: with `from_f64` perturbed the walks end early,
and the digests differ for that reason as well as by rounding; it shows that the digests see the method, not how. The plane control's cases build their bases and references with `from_f64` too, so
it shows that the checks see the method's value change, not that the stepper alone does; the implicit digests'
decomposition of a value, which also went through `from_f64`, was moved to `from_dd` after a CodeRabbit finding on
multishoot#82 (the pinned digests are the same).

## What each consumer would change once a release exists

All four wait for releases of multidouble, multishoot and multisolver, none of which exists. A change of a consumer's
numbers is flagged; the rest is code removed.

| consumer | today | after |
|---|---|---|
| `taylor_polar` (`src/num.rs`, multidouble 6.1.0, multishoot =5.0.0) | `Num` with about 24 items and four impls of about 50 lines | `Num: multidouble::real::Real`, keeping `pi`, `abs`, `ratio`, `conj`, `abs2`, `mag`, `re_f64`; the four impls shrink to `Lib` and `EPS` (`ROUNDOFF`), or disappear: with `plane::Real` a blanket impl, `Lib` is `Self` for all four and `to_lib`, `from_lib` (17 uses) go. 7 uses of `parse` take a `Result`; 36 uses of `sci` become `to_sci` |
| `taylor_radial` (`src/num.rs`; multidouble =5.1.0, multishoot =4.2.0, multisolver =0.2.2) | the same trait without `Lib`, `conj`, `abs2`, `mag`, `re_f64` | the same, after moving three pins past 5.1.0, 4.2.0 and 0.2.2 (the plane and implicit modules differ across them) |
| `w2_crate` (`src/num.rs`, byte for byte `taylor_radial`'s; multidouble git `ba0ad10`) | the same | the same file or none: it can take `taylor_radial`'s extension trait |
| conical's `W<P>` (`conical_global/src/hp.rs:284-399`, multishoot =5.0.0, multisolver =0.3.0, multidouble =6.1.0) | a wrapper of `Precision::Scalar` with `Div` through the lane, `Scalar`, `Real` and `locate::Real` | `W<P>` is not needed where `P::Scalar` is `DD`, `QD` or `OD`: a helper trait over `P` with `Scalar: real::Real` gives the three impls. **That moves numbers**, see the next list |

Where a consumer's numbers would move, so that its own digests need re-deriving:
- `W<P>::div` divides in the lane (`Fl([P::splat(a)]) / Fl([P::splat(b)])`, the lanes' `sloppy_div` in quad- and
  octo-double), where `real::Real` for `QD` and `OD` divides with the scalar `/`; multishoot's pinned digests are of the
  scalar division;
- `W<P>::sqrt` for the locator is Newton from the f64 root (2, 3 and 4 steps); `real::Real::sqrt` is multidouble's own;
- `Num::ratio(a, b)` is `from_f64(a) / from_f64(b)`, not `from_ratio(a, b)`, which is correctly rounded: taylor_radial
  uses `ratio` 6 times and w2_crate twice; swapping to `from_ratio` is a numerical change, not a refactor;
- `Num::sci` for `f64` prints `1.5e-5`, `to_sci` `1.5000e-05`: output text, not values;
- `Num::from_dd` for `f64` is `hi + lo`; `real::Real::from_dd` is `DD::to_f64`, which differs only for a double-double
  -0 (a CodeRabbit finding on multidouble#208, fixed there): `Num` gives +0.

## Findings that disagree with the issue or the notes

1. **Four conventions, three found** (above).
2. **The accumulator is not more accurate than the plain sum on planted cancelling sums in double- and quad-double.**
   `implicit.rs` says the accumulators keep a cancelling sum's rounding below the plain sum's, from #190, whose regime
   (N's scale falling by 7e-38) I did not rerun. On two planted families (`planted_cancellation_measure.log`: b = 1,
   a_15 the negated sum; `planted_cancellation_products.log`: random a, b and a_15 set to cancel) both forms sit at
   the floor u^n W in DD and QD (accumulator 1.4 and 0.8, 2.0 and 1.3 of it; plain 0.4 and 0.08, 0.9 and 0.7). In OD with
   rounded products the accumulator is 1.3e-15 of the floor and the plain sum 2.3e-3. The accumulator's own bounds
   (`precision.rs`, `od_tests`) are relative to W, not to |Z|. The form stays because the digests pin it and the walks
   of #190 need it; the claim is true of octo-double and unshown in the other two on these families.
3. For `f64` the "accumulator form" of the issue is the plain sum of products (the type has no accumulator type).
4. `taylor_radial` and `w2_crate` pin multidouble 5.1.0 (w2_crate a git revision), a major release behind multidouble 6.1.0.

## What I did not do

- No release, no tag, no merge, no push to a library's main. No change to negative-mass's crates.
- No run on x86, AVX2, AVX-512 or the emulated targets locally; each pull request's CI covers them. When I last read
  them: multidouble#208 38 of 40 checks passed (Coverage pending, CodeRabbit skipped), multisolver#30 16 of 16,
  multishoot#82 pending after its last push.
- No implementation of `Branch::Auto` (#356).
- `real::Real` has no `abs`, `pi` or complex methods; those stay with the consumers.
- The multishoot and multisolver pull requests patch multidouble to a branch; they cannot merge before a multidouble
  release, and Nathan merges and releases.
