# BPSnell — two-fluid interface, the violation between nodes

The two-fluid interface of the upstream `../Snell` case, re-timed for a 50-step explicit SSPRK33 run
with the bound-preserving (BP) limiter off and on. The initial concentration is the regularized profile
$c=0.05+0.9\ c_{\rm Snell}$ (`case profile = interior`). With the limiter off every node stays inside
$[0,1]$ while the element polynomial between the nodes leaves it; the case shows that with the limiter
on no node and no element mean of the committed state leaves $[0,1]$ and the phase mass is unchanged.

## Build and run

```bash
cd SETUP && make && cd ..                                   # with the options the solver was built with
./horses3d.mu bp_snell.control 2>&1 | tee bp_snell.log      # one run per control file
make -C SETUP clean                                         # removes the object and module files
```

## Control files

| Control files | Window | Single-thread wall clock | Asserted by `SETUP/ProblemFile.f90` |
|---|---|---|---|
| `bp_snell`, `bp_snell_bpoff` | 50 steps of $\Delta t=10^{-6}$ on `../Snell/MESH/N50.msh` (2500 elements) | about 50 s and 40 s | steps, storage refreshed, phase mass unchanged (within $10^{-10}\max(1,\lvert I_c(0)\rvert)$), six reference values; limiter on: no node outside $[0,1]$ (zero tolerance) and no element mean outside $[0,1]$ beyond $10^{-12}$ |

The pair differs in the limiter keys and the solution file name alone. The case key `case profile`
selects the initial profile: `interior` (default) or `original` (a diagnostic configuration using the
unregularized profile whose element means sit on the bound, so the limiter is expected to reject it on
the first step with `INFEASIBLE_MEAN`).

## What continuous integration checks

Continuous integration runs the `../Snell/MESH/N50.msh` pair with single-thread execution.
A run passes when it exits with code 0, which it does only if every assertion above held;
a failed assertion stops it with `error stop 99`. The record `BPSNELL_SAMPLED_BOUNDS`
reports the subcell concentration bounds sampled between the nodes (`samples`, `outside`,
`sample_min`, `sample_max`, and `sample_excess`); it is printed for diagnostics and not
asserted.

## Output

Each control file writes its own files, named after it: `RESULTS/<name>.hsol`, the per-step `bp_witness`
monitor table (extension 'witness') beside `RESULTS/<name>.hsol`, the residuals, the four probes and,
with the limiter on, the limiter's step table `RESULTS/<name>.bplimiter`. With the case key
`case interface snapshot = .true.` the final state is also written as plain text to
`RESULTS/<name>.interface`.
