# Plane Couette flow at period 1.659

**Re = 326, L3, checker score 64.9051/100** (+73.6 Reynolds units, +29.16% over the published Re = 252.4 record of Fuentes, Goluskin, and Chernyshenko). This quartic Lyapunov certificate covers two-dimensional, streamwise-periodic perturbations of plane Couette flow (`submission/certificate.json`, 5,606,988 bytes, SHA-256 `1d9aad1c7d6706becd425da892ba9874ba7572dd57b4831ccc35006c133f0283`). The length and velocity units are the full wall gap and the full wall-speed difference. The certificate concerns the stated Reynolds number, not an interval of Reynolds numbers.

## Verification

Run from this directory:

```sh
python3 -B verify.py
python3 -BO verify.py
python3 -BOO verify.py
python3 -B verify.py --checker /path/to/check.py
```

The first three commands use only the standard library to authenticate the bytes and validate the structure of `submission/certificate.json`. The last also runs the supplied checker with the same Python interpreter, which must have NumPy installed. It reads the final JSON verdict rather than relying on process exit status. Only the full check reconstructs the fluid tensors and verifies the SOS identities. `Proof.md` gives the argument; `log.md` records the measured verification and digest.

## Recomputing the search

Use a fresh copy containing the two Python scripts in `scratch/` and no cached intermediates. Set `CHECK_DIR` to the directory containing the supplied `check.py`. The search imports its tensor and target routines with bytecode writing disabled. The optimization uses NumPy, SciPy, CVXPY and SCS. Each search process requests one numerical thread.

```sh
export CHECK_DIR=/path/to/directory/containing/checker
export ACTIVE=6531 SCS=1 SCALING=0.001 MINMU=0.000015 TOL=0.000001 ITERS=4700
python3 -Bu scratch/search.py 326 654431
EXPORT=1 python3 -Bu scratch/search.py 326 654431
RSI_CHECK_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -IB "$CHECK_DIR/check.py" scratch/candidate
```

Digits of `654431` count consecutive branches starting at zero for harmonics zero through five. The six means and seventeen harmonic pairs give 40 real amplitudes. `ACTIVE` counts branches allowed to enter the correction independently. All other amplitudes participate in the projected dynamics but enter the correction through total energy, making their uncertainty mismatches zero. Inactive harmonics in `ACTIVE` have count zero. Within each active harmonic the branches are taken in descending energy-eigenvalue order.

The first command caches spectral data and the numerical SDP solution locally. The second constructs the positivity blocks, converts the Young weights to decimal, corrects the decay identity and exports a separate candidate. Use only locally generated caches. The stored certificate, not a new solver run, defines the digest. Different numerical libraries can change the candidate and the solver iteration count.
