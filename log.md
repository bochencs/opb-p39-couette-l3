# Verification record · 14 December 2026

| Quantity | Value |
|---|---:|
| Period | 1659/1000 |
| Reynolds number | 326/1 |
| Milestone | L3 |
| Local checker score | 64.9051/100 |
| Wall time including process startup and shutdown | 13.775852625 s |
| Certificate bytes | 5,606,988 |
| Real amplitudes / independently corrected | 40 / 24 |
| Gram blocks / upper-triangular entries | 65 / 231,231 |
| Largest block order | 231 |
| Omitted eigenvalue bound | −1.139058179 |
| Ritz allowance | 4.514e−10 |

SHA-256 of `submission/certificate.json`:

```text
1d9aad1c7d6706becd425da892ba9874ba7572dd57b4831ccc35006c133f0283
```

The unmodified checker ran as `python3 -IB "$CHECK_DIR/check.py" submission` with `RSI_CHECK_THREADS=1` and `VECLIB_MAXIMUM_THREADS=1`. A parent process measured elapsed time with `time.perf_counter_ns()`. The final line was:

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 64.9051, "Re": 326.0, "Re_exact": "326/1", "records_version": "b9bc5bb52d21", "message": "valid certificate: global stability of 2D plane Couette flow at Re = 326.0 for L = 1.659 (d=2, m=40, kappa=-1.139058); using built-in records (records file not present)"}
```

The statement caps L3 at 50 points. The supplied checker's `score_of` instead uses a 30-point base and a 70-point linear increment above the record. The table reports the returned JSON score.

## Numerical audit

The limiting omitted branch is harmonic 5, index 1. Maximum absorbed row sums were 1.85e−14 for C1, 3.04e−8 for C2 and 8.77e−16 for C3. All 48 nonempty quadratic bound certificates passed. The remaining 16 amplitudes have two identically zero bounds each.

The integrity and schema check passed with `-B`, `-BO` and `-BOO`. The optional checker invocation passed with `-BOO`. The final search and export used Python 3.13.13, NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.9.4 and SCS 3.3.2. Smaller preliminary searches used Clarabel 0.11.1.

## Search history

| Checked Re | Amplitudes | Branch counts by harmonic | Returned score |
|---:|---:|---|---:|
| 253 | 18 | 4, 3, 2, 2 | 30.2845 |
| 280 | 22 | 4, 3, 3, 2, 1 | 43.0894 |
| 310 | 33 | 5, 4, 4, 3, 2, 1 | 57.317 |
| 320 | 40 | 6, 5, 4, 4, 3, 1 | 62.0596 |
| 325 | 40 | 6, 5, 4, 4, 3, 1 | 64.4308 |
| 326 | 40 | 6, 5, 4, 4, 3, 1 | 64.9051 |

At 326 the search used 614 correction monomials and 34,332 coefficient equations in the decay identity. SCS stopped at 4,700 iterations with status `optimal_inaccurate` and nominal slack 0.00033293763960189873. The scaled decay Gram minimum after the first projection was −0.0004215761. Alternating spectral and coefficient projections raised it to 0.0000410153. The independently assembled checker identities, not the solver status, establish feasibility.

Exploratory runs at 350 and 400 produced no certificate. Neither is an upper bound on the stability threshold.
