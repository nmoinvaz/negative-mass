# A unit certificate for #157's numerator ideals by modular cofactors: not obtained

November 2026, issue [#175](https://github.com/nmoinvaz/negative-mass/issues/175). Script
[`three_scalars_cert.py`](three_scalars_cert.py), its stdout [`three_scalars_cert_output.txt`](three_scalars_cert_output.txt).
It builds on [`three_scalars_ideal.md`](three_scalars_ideal.md) (#157), whose generators it regenerates from
`three_scalars_ideal.py` (imported, read only).

Status words as in `three_scalars_ideal.md`: **certified** (an exact certificate that sympy verifies), **computed**,
**numerical evidence** (modular results only), **conditional**.

## Answer

**No certificate. For R2, R3 = J_all and K22 = I₂₂ (with 1 − s u₁) no `liftstd` modulo a 31-bit prime finished within the
1 h stop, so no cofactors, no CRT and no exact verification exist.** Nothing about #157 changes: the unit ideal for R2 and
R3 is still *numerical evidence* (it holds modulo 32003 in #157 and modulo 2147483629 here), and H is still open over ℚ.

- R2: `liftstd` stopped at 3600 s, peak 4.8 GiB. R3: killed by the kernel's OOM killer at 50 min, peak 6.7 GiB, running alone.
  K22: OOM-killed at 33 min beside R2 (4.3 GiB) and again at 41 min alone (6.8 GiB), no output.
- The pipeline itself works. On two planted ideals (a known certificate with 60-bit constants; random quadrics whose
  Singular certificate over ℚ has a 186-digit κ) the reconstruction from 31-bit primes equals the known answer and verifies
  exactly, and a reconstruction from too few primes is detected. All 19 controls fire (16 on the planted cases, the 3
  `std-wrongcase` on the wall cases).
- A scale warning: the toy ideal PLANT2 (five quadrics in four variables) already needs about 40 primes. The cofactors of
  R2, R3 and K22 have degree about 15 to 30 in five or six variables; even a finished lift per prime would need hundreds of
  primes, and the lift does not finish for one.

## What ran

All Singular runs: 4.4.1, `nice -n 10`, one thread, one process at a time for the long ones. Raw
`negative-mass-raw/I175-rpi5`, README with the declarations and amendments.

| case | generators | run | result | wall | peak resident (MiB, GiB) |
|---|---|---|---|---|---|
| R2 | 11 (10 + `1 − s u₁`) | `liftstd`, mod 2147483629, `dp`, `redSB` | **stop at 3600 s, no output** (exit 124) | 3600 s | 4.8 GiB |
| R2 | 11 | `liftstd`, no `redSB` (dev probe, 600 s cap) | no finish in 10 min | 600 s | 1.1 GiB |
| R2 | 11 | `std`, mod 2147483629 | **unit ideal**, G = {1} | 430 s | 379 MB |
| R2 | 10 (without `1 − s u₁`), variables u₀..u₄ | `std`, mod 2147483629 | size 280, dim 3, **u₁¹⁴ ∈ I** | 446 s | 368 MB |
| R3 = J_all | 34 (33 + sat) | `liftstd`, mod 2147483629 | **OOM-killed at 50 min 21 s**, no output | 3021 s | 6.7 GiB |
| R3 | 34 | `std`, mod 2147483629 | **unit ideal**, G = {1} | 335 s | 348 MB |
| K22 = I₂₂ | 6 | `liftstd`, mod 2147483629 (with R2 beside it) | OOM-killed at 33 min | 1986 s | 4.3 GiB |
| K22 | 6 | `liftstd`, mod 2147483629, alone | **OOM-killed at 41 min**, no output | 2462 s | 6.8 GiB |
| K22 | 6 | `std`, mod 2147483629 | not unit: size 4, dim 3 (as #157 mod four primes) | 126 s | 156 MB |

Nothing was stopped over memory. The two OOM kills are the kernel's; the first (K22 beside R2) ended the previous session of
this task, which the coordinator then resumed. Raw README has the timeline. The mod-p `std` rows are the only modular
results: R2 and R3 are the unit ideal modulo 2147483629 (*numerical evidence*, the same as #157's modulo 32003), and the
5-variable form shows that the saturation exponent for R2 is u₁¹⁴ (modulo that prime).

## The pipeline, and what it was checked on

`three_scalars_cert.py` regenerates the generators, writes one `liftstd` input per prime (the 31-bit primes from 2147483629
downward), reads the finished runs, divides each run's cofactors by κ_p, keeps the runs with identical supports, applies
CRT and Wang's rational reconstruction, and requires R(K − 1) = R(K). It writes the certificate as text and verifies it by
parsing that text and summing Σ c_i f_i exactly in sympy against the regenerated generators.

| planted case | primes | support groups | stable from | cofactor terms | digits (num, den) | checks |
|---|---|---|---|---|---|---|
| PLANT: four generators, certificate by hand, unitriangular mixing | 12 | 1 of 12 | 8 | 118, 47, 19, 7 | 21, 36 | equals known / κ, verifies |
| PLANT2: five random quadrics, `liftstd` over ℚ as reference (κ has 186 digits) | 64 | 1 of 64 | 40 | 47, 47, 47, 47, 42 | 186, 186 | equals Singular over ℚ / κ, verifies |

For both, every R(k) with k below the stable point differs from R(K) and fails the exact verification (`too_few`).

| control (`--mutate=`) | change | fires on |
|---|---|---|
| `cert-corrupt` | 1 added to a cofactor coefficient | `cert_verify` |
| `cert-satoff` | the verification drops the last generator | `cert_verify` |
| `gen-corrupt` | a regenerated generator shifted by 1 | `gens_hash`, `cert_verify` |
| `run-scaled` | one run's cofactors off by a factor 2 | `stabilize`, `cert_verify` |
| `wrong-prime` | the last run read modulo another prime | `stabilize`, `cert_verify` |
| `few-primes` | a third of the primes | `stabilize`, `cert_verify` |
| `support-mix` | one run's cofactor gets an extra term | `support_agree` |
| `ref-corrupt`, `known-corrupt` | the reference or the hand-written certificate corrupted | `plant_ref`, `plant_known` |
| `std-wrongcase` | the mod-p `std` evidence read from another case | `modp_std` (R2, R3, K22) |

The controls of the certificate steps ran on the planted cases only, because the wall cases have no certificate to corrupt.
A first control `wrong-modulus` crashed instead of firing and was replaced (raw README A1).

## Observations for a next task (not part of the claim)

- **R1's generators factor.** In Singular over ℚ, `N00`, `N02` and `N22` at the equator (generators 1, 2, 4 of R2) all carry
  the quartic Φ′ = 4u₀²u₁² − u₁⁴ + u₁² + 2u₁u₂ + u₂² (the det h = 0 factor of #157) with cofactors of degree 11, 10, 8; `N11`
  and all six generators at (c, S) = (3/5, 4/5) are irreducible (`dev/R2_factor.out`). If B = (N11, the six at 3/5, 1 − s u₁), then 1 ∈ (Φ′, B) and
  1 ∈ (g₁, g₂, g₄, B) with Φ′ g_i the three generators give a certificate for R2 as a product of two certificates of smaller ideals.
  Only modular evidence for either piece exists (none was run here).
- **The saturation exponent.** Modulo 2147483629, u₁¹⁴ ∈ (R2) in ℚ[u₀..u₄]. A certificate Σ c_i f_i = κ u₁¹⁴ converts to the
  form with 1 − s u₁ by multiplying with s¹⁴.
- **K22 has an explicit structure** (`three_scalars_ideal.md`): g_j = α_j a + β_j b², so Δ_jk a and Δ_jk b² lie in I₂₂ with
  the cofactors written there. H follows from u₁^m ∈ (Δ_jk), with small hand-written cofactors; whether that holds is a
  question about ten polynomials, not about the Gröbner lift.

## Proposed text (not applied)

`three_scalars_ideal.md`, "What is not established", append:

> A modular-cofactor route to a certificate over ℚ (#175) did not finish: `liftstd` of R2 modulo 2147483629 stopped at
> 1 h (4.8 GiB), R3 = J_all was killed by the kernel at 50 min (6.7 GiB), and K22 = I₂₂ was killed twice by the kernel (33 min beside R2, 4.3 GiB; 41 min alone, 6.8 GiB). The unit ideal for R2 and R3 is
> still *numerical evidence* (two primes, 32003 and 2147483629), and H is still open over ℚ.

`three_scalars.md` and `two_scalars.md` need no change: their status (conditional on H at λ = 0) is unchanged.

## Not covered

- Any certificate over ℚ, for R2, R3 or H.
- More than one prime for a wall case, since no lift finished for one.
- The λ ≠ 0 branches (#176) and every other branch listed in `three_scalars_ideal.md`.

## Reproduce

From the repository root, with the raw folder `negative-mass-raw/I175-rpi5` and the stored runs:

    python3 notes/warp/three_scalars_cert.py check --case=PLANT,PLANT2,R2,R3,K22 --raw=PATH/negative-mass-raw/I175-rpi5
    python3 notes/warp/three_scalars_cert.py controls --case=PLANT,PLANT2,R2,R3,K22 --raw=...
    python3 notes/warp/three_scalars_cert.py status --raw=...                      (every Singular run with its exit status)
    python3 notes/warp/three_scalars_cert.py emit --case=R2 --primes=N [--kind=std] [--qlift]   (write Singular inputs)

The first command exits 1 for the wall cases by design: their `runs` check fails (no finished `liftstd`).
