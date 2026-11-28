# The roundoff scatter of G's departure, member and plateau at δ = 1e-11 and 1e-12 (#285)

Issue [#285](https://github.com/nmoinvaz/negative-mass/issues/285). D = 4, family G at B = 0.1, h = 0.01 and 0.005, δ = 1e-11
and 1e-12. The runs were made on the Windows laptop (surface-laptop-4), and the scripts and analysis are the coordinator's.
Status words as in AGENTS.md: every number is **numerical evidence**. Units: a = 1, 8πG = 1.

- **Scripts.** [`settled_mass_rn.py`](settled_mass_rn.py) (#267's `settled_mass_member.py` with ulp noise on every data),
  [`settled_mass_rn_jobs.py`](settled_mass_rn_jobs.py) (lanes; groups for the chain and member, or for a bisection of p*ₕ;
  `--pstar=self`), [`settled_mass_rn_probe.py`](settled_mass_rn_probe.py) (where two machines' runs part),
  [`settled_mass_rn_analysis.py`](settled_mass_rn_analysis.py) (the declared analysis; output
  [`settled_mass_rn_analysis_output.txt`](settled_mass_rn_analysis_output.txt), exit 0) and
  [`settled_mass_rn_post.py`](settled_mass_rn_post.py) (post hoc; output [`settled_mass_rn_post_output.txt`](settled_mass_rn_post_output.txt)).
- **Raw.** negative-mass-raw `I285-win`: README with the method and amendments A1 to A3, written before each step they govern;
  `runs/` (each realization at the Mac's p*ₕ, the runs of record), `runs/n*/…/pstar` (the laptop's bisections),
  `runs_self/` (each realization at its own p*ₕ), the probe. `I285-mac`: the Mac's probe and the analysis's dry runs.

## Answer

**#267's h-difference of the departure time at δ = 1e-12, 21.664 − 21.613 = +0.0506, is roundoff.**
- With each realization at its own threshold, as #267's runs are, the eight realizations' t_dep has a sample standard
  deviation of 0.020 at h = 0.01 and 0.043 at h = 0.005.
- So σ_Δ = 0.047 for a difference of two runs, and #267's difference is 1.08 σ_Δ, inside the declared 2 σ_Δ.
- At the Mac's threshold the realizations scatter more (σ_Δ = 0.066; 0.77 σ_Δ), since their own thresholds differ by up to
  about 10 % of δ.

At δ = 1e-11 the same scatter is 2.0e-3 and 5.5e-3, and #267's h-difference there (+1.4e-3) is inside it as well.

## Machines, thresholds and realizations

- **The declared gate failed.** It said the noise-free laptop run reproduces #267's stored runs bit for bit. None of the four
  did.
- **The cause is the machine, not the scripts** (A1, A2; `settled_mass_rn_probe.py`). Both machines run numpy 2.5.4, scipy
  1.18.1 and numba 0.68.1, and each machine reproduces itself bit for bit. The runs part at the first static solve:
  `dn.ellis_dense` (scipy's DOP853) differs by up to 4.4e-13 relative between arm64 macOS and x86-64 Windows. Even
  `default_rng(285).uniform` differs. A second machine is therefore one more roundoff realization.
- **Thresholds.** The laptop's noise-free p*ₕ is above the Mac's by 5.7e-15 at h = 0.01 (one bracket step). At h = 0.005
  it is above by 1.14e-13, 11 % of δ = 1e-12. The eight ulp-noise realizations (U = 64, relative 64 × 2⁻⁵² per node) span
  1.0e-13 at both h, against #227's floor of 2e-14.

The realizations' scatter at their own threshold (sample standard deviation over eight; `runs_self`):

| h | δ | t_dep | r_th | γ₁ | plateau of M_AH |
|---|---|---|---|---|---|
| 0.01 | 1e-11 | 2.0e-3 | 6.0e-6 | 2.4e-7 | 2.3e-6 |
| 0.01 | 1e-12 | 2.0e-2 | 5.9e-5 | 2.2e-6 | 1.2e-5 |
| 0.005 | 1e-11 | 5.5e-3 | 1.0e-5 | 4.8e-7 | 1.3e-6 |
| 0.005 | 1e-12 | 4.3e-2 | 1.1e-4 | 5.0e-6 | 1.9e-5 |

- The laptop's noise-free run and #267's Mac run lie within 2 standard deviations of the noisy realizations' mean for
  every quantity, h and δ of the table (the analysis output, `runs_self`). The largest are 1.8 sd: the Mac's plateau at
  h = 0.005, δ = 1e-12 (−3.4e-5) and the laptop's at h = 0.005, δ = 1e-11. Each machine is one more realization.
- The plateau's scatter at 1e-12, 1.2e-5 to 1.9e-5, is a third of Paper V's settled-mass bar of 6e-5. At 1e-11 it is 1e-6
  to 2e-6.
- **The threshold's own effect.** At h = 0.005 the realizations' thresholds lie 1.48e-13 above the Mac's on average. The
  member read at the Mac's threshold sits 1.55e-4 lower in r_th than at its own: 1.0086162 against 1.0087715. At h = 0.01,
  where the mean offset is 7e-16, the two agree to 1.0e-5.

## Post hoc: the settled-mass form's residual at e12 (gates nothing)

#343 found the member at δ = 1e-12 (e12) pulling every refit of P4 by about 1.2e-4.
- **Scatter at e12.** The residual of #295's frozen P4 has a scatter of 9.6e-5 over the eight `runs_self` realizations at
  h = 0.005 (range −1.9e-4 to +1.1e-4). That is 7.0e-5 at h = 0.01.
- **Scatter at e11.** It is 1.0e-5 and 7.5e-6.
- **Where it comes from.** Mostly the speed term, c·ṙ_th, with a scatter of 8.3e-5 at h = 0.005. y = M/r_th − M₀ alone
  scatters by 2.2e-5.

So a single run at δ = 1e-12 carries a roundoff uncertainty of about 1e-4 in its P4 residual, which is the size of e12's
pull in #343. At δ = 1e-11 the uncertainty is 1e-5, a sixth of the bar.

## What these results do not show

- The scatter is that of ulp noise on the data, U = 64 × 2⁻⁵², and of one other machine. It is not a bound.
- Eight realizations fix a standard deviation to about 25 %.
- With σ_Δ smaller by that much, #267's difference would be 1.4 σ_Δ, still within 2 σ_Δ.
- The post hoc residual uses #295's frozen fit, not #343's refits.

## Proposed text (coordinator)

- `settled_mass_member.md`, after "At δ = 1e-12 the pair is at the roundoff floor (LIN2): t_dep carries ±0.03":
  "measured in #285 (`settled_mass_rn.md`): over eight ulp-noise realizations each at its own p*ₕ, t_dep scatters by 0.020
  (h = 0.01) and 0.043 (h = 0.005), so the h-difference 0.0506 is 1.08 σ_Δ, roundoff".
- `critical_ghost.md` §1.3 and `settled_mass_refit24.md` (#343): e12's P4 residual carries a roundoff scatter of 9.6e-5
  at h = 0.005, so a fit that includes e12 is limited by roundoff at that member.
