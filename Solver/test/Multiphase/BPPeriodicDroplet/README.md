# BPPeriodicDroplet — periodic elliptical droplet, mass conservation

A single elliptical droplet in a fully periodic box, with equal densities, no gravity and no source
term, run with the bound-preserving (BP) limiter off and on. Nothing drives the flow except surface
tension and the Cahn–Hilliard dynamics, so the concentration integral is a constant of the motion: the
case checks that the limiter moves no mass and keeps every node inside $[0,1]$.

## Build and run

```bash
cd SETUP && make && cd ..                                   # with the options the solver was built with
./horses3d.mu bp_droplet.control 2>&1 | tee bp_droplet.log  # one run per control file
make -C SETUP clean                                         # removes the object and module files
```

## Control files

| Control files | Window | Single-thread wall clock | Asserted by `SETUP/ProblemFile.f90` |
|---|---|---|---|
| `bp_droplet`, `bp_droplet_bpoff` | 1000 steps of $\Delta t=10^{-5}$ on `../RisingBubble/MESH/RisingBubble16x32.mesh` (512 elements), $t=0.01$ | about 2.5 and 2 min | steps, storage refreshed, relative drift of the concentration integral within $10^{-10}\max(1,\lvert I_c(0)\rvert)$, nine reference values; limiter on: no node and no element mean outside $[0,1]$ |

The pair differs in the limiter keys and the solution file name alone; `Final time` is only an upper
limit. Both control files reuse `../RisingBubble/MESH/RisingBubble16x32.mesh` directly.

## What continuous integration checks

Continuous integration runs the pair with single-thread execution. A run passes when it
exits with code 0, which it does only if every assertion above held; a failed assertion
stops it with `error stop 99`. Droplet shape and energy carry no pass criterion; the case
asserts phase-mass conservation, step completion, storage refresh, nodal/mean bounds when
the limiter is on, and the single-thread reference values.

## Output

Each control file writes its own files, named after it: `RESULTS/<name>.hsol`, the per-step `bp_witness`
monitor table (extension `'witness'`) beside `RESULTS/<name>.hsol`, the residuals, and with the limiter
on the limiter's step table `RESULTS/<name>.bplimiter`. The final `BPDROPLET_SUMMARY` is printed on
standard output.

---

