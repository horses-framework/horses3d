title: Explicit Solvers
---


Explicit time integration schemes available in `HORSES3D`.
The main keywords to use it are shown in the table below

| Keyword             | Description                                                                                                                                                                                                                                                                                           | Default value |
|---------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------|
| time integration    | *CHARACTER*: This is the main keyword to activate the multigrid solvers. The value of it should be set to 'FAS' for the Full Approximation Scheme (FAS) nonlinear multigrid  solvers and to 'AnisFAS' for anisotropic FAS schemes.                                                                 | 'explicit'    |
| simulation type     | *CHARACTER*: Specifies if HORSES3D must perform a ’steady-state’ or a ’time-accurate’. If 'time-accurate' the solver switches to BDF integration and uses FAS as a pseudo problem solver. Compatible only with 'FAS'.                                                                                  | 'steady-state' |
| explicit method     | *CHARACTER*: Select desired Runge-Kutta solver. Options are: 'Euler', 'RK3', 'RK5', 'RKOpt', 'SSPRK33', 'SSPRK43, 'MixedRK' and 'Multi Level RK3' (see the Multi-level RK3 section below)                                                                                                                                                                            | RK3           |
| rk order            | *INTEGER*: Order of Runge-Kutta method optimized for steady-state solver ('RKOpt'). Possible orders are from 2 to 7.                                                                                                                                                                                  | 2             |
| limit timestep      | *LOGICAL*: Activate the positivity limiter of Zhang and Shu (only for SSPRK methods).                                                                                                                                                                                                                | .false.       |
| limiter minimum     | *REAL*: Minimum value of density and pressure allowed by the limiter.                                                                                                                                                                                                                               | 1e-13         |
| multiphase bp limiter | *LOGICAL*: Enable concentration bound preservation in the MU solver with SSPRK33 or RK3; `horses3d.mu` only. The requirements are listed below. | .false. |
| multiphase bp retry | *LOGICAL*: Discard the whole step, halve `dt` and recompute all three stages when an element mean is genuinely outside \([0,1]\). With `.false.` the first inadmissible mean stops the run. | .true. |
| multiphase bp mean snap | *REAL*: Nominal band parameter \(S\), in state units, for snapping an element mean onto a bound (\(\delta_{\text{mean}} = S\max(1,\lvert\text{mean}\rvert)\), equal to \(S\) when \(\lvert\text{mean}\rvert \le 1\)). Accepted values are \(0\), and the range from the built-in band to \(10^{-3}\). | absent |
| multiphase bp theta mode | *CHARACTER*: Which contraction factor \(\theta\) the limiter computes: `certificate` from the Bernstein enclosure of the element, `nodal` from the minimum ratio over the element's own nodes. | certificate |
| multiphase bp verbose | *LOGICAL*: Print the per-stage `BP_STAGE` and `BP_REFRESH` records. The description section, the failure and retry records, the step table and the run-end summary are written either way. | .false. |
| compute time derivative after timestep | *LOGICAL*: Evaluate the time derivative again after each time step, so that the residuals and the monitors that use the time derivative or the gradients correspond to the new solution. Without it, they come from the last stage of the step. | .false. |

## Multi-level RK3

'Multi Level RK3' is a local time-stepping version of the low-storage 'RK3'. The elements are grouped into levels by their advective CFL number. Level 1 takes the global time step `dt`, and every RK3 stage of a level contains a complete RK3 step of the next level, so the elements of higher levels take smaller sub-steps. During the sub-steps of a level, only the elements of that level and higher (and their face neighbours) are evaluated.

| Keyword                  | Description                                                                                                                                                                                                 | Default value |
|--------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|---------------|
| explicit method          | *CHARACTER*: 'Multi Level RK3' activates the method.                                                                                                                                                        | RK3           |
| dt                       | *REAL*: Global time step, taken by level 1. A fixed time step is required: with a CFL-based time step the global step is set by the smallest elements and the method brings no gain.                        | --            |
| number of level          | *INTEGER*: Maximum number of levels.                                                                                                                                                                        | 3             |
| cfl cut-off              | *REAL*: CFL number that separates level 1 from level 2. The threshold of each following level is 2.5 times the previous one. The value is limited to the range [1e-4, 10].                                  | 0.5           |
| relevel iteration        | *INTEGER*: The levels are assigned at the first time step and then every 'relevel iteration' steps.                                                                                                         | 1000000000    |
| optimized partition      | *LOGICAL*: MPI only. Builds a level-aware partition, so that every MPI rank owns a share of the elements of each level. Works with both 'metis' and 'SFC' partitioning.                                     | .false.       |
| MLRK interface tolerance | *REAL*: Multiphase only. A node with a concentration between this tolerance and one minus it belongs to the interface. Interface elements are placed in the highest level.                                  | 1e-4          |

How the levels are assigned:

- The advective CFL number of each element is computed with `dt` (viscous limits are not considered). An element is in level 1 if its CFL number is below 'cfl cut-off', in level 2 if it is below 2.5 times 'cfl cut-off', and so on. Elements above the last threshold go to the highest level, 'number of level'.
- Face neighbours of a higher-level element are raised so that neighbouring elements differ by at most one level.
- In multiphase simulations, the elements that contain the interface are placed in the highest level.
- The number of elements of each level is printed in the log under "Update Multi-Level Local Timestepping". If all the elements fall into level 1, the simulation stops: use a larger `dt` or a single-level method.

Notes:

- The method is only available for the Navier-Stokes (including Euler) and multiphase solvers. The other solvers (RANS, incompressible Navier-Stokes, Cahn-Hilliard, acoustics) stop with an error if it is selected.
- As with 'RK3', the residuals and the monitors that use the time derivative or the gradients come from the last evaluation of each level. Set 'compute time derivative after timestep' to `.true.` to evaluate them after the step.

### Level file

At the first level assignment, the solver writes the level of every element to `./MESH/<solution file name>.lmesh`. The first line holds the number of elements, followed by one line per element, in global element order, with two integers:

- `MLevel`: the level the element is advanced with.
- `MLevelwN`: the level at which the element is needed, i.e. its own level or, for a neighbour of a higher-level element, that level. The level-aware partition uses this value.

The file can be added to the post-processing with `horses2plt` (see [Post-processing](s-postprocessing.html)), which exports the variables `mlrk_level` and `mlrk_level_wn`:
```
horses2plt MESH/mesh.hmesh RESULTS/solution.hsol --mlrk-level-file=MESH/solution.lmesh
```
The levels can also be added to a mesh-only conversion (without a solution file):
```
horses2plt MESH/mesh.hmesh --mlrk-level-file=MESH/solution.lmesh
```

## Multiphase concentration bounds

The bound-preserving (BP) limiter keeps the Cahn-Hilliard concentration of the
MU solver inside \([0,1]\). After every SSPRK33 or RK3 stage, in its default
`certificate` mode, it certifies each element with a Bernstein enclosure and,
where needed, contracts that element's concentration towards its own
Jacobian-weighted mean, which leaves the discrete element integral unchanged
within floating-point tolerance. Only the
concentration is written, and the other four stored components are untouched.
If an element mean is genuinely outside \([0,1]\) beyond the active mean-snap
band, no element is modified and the whole step is rejected; the limiter has no
projection, no mass redistribution and no fallback path. It is a separate
mechanism from `limit timestep` and `limiter minimum`, which act on density and
pressure.

This page documents how to configure and drive the limiter.

### Availability by executable

The BP limiter is present in `horses3d.mu` alone. The adapter and the stage
interface enter the MU object list only, and the Bernstein kernel, although
compiled into the shared `libspectral.a` for every build, is referenced only by
the MU-side adapter and the stage interface and is therefore linked into
`horses3d.mu`. `horses3d.ns`,
`horses3d.ins`, `horses3d.nssa`, `horses3d.caa` and the standalone
Cahn-Hilliard solver `horses3d.ch` are unchanged, and the five keywords above
are ignored by them.

### Enabling the limiter

The limiter is part of the usual MU build, and existing control files need no
change, because omitting `multiphase bp limiter` leaves it disabled. The
entries below are the committed `Solver/test/Multiphase/BPPeriodicDroplet` case
reduced to its BP-relevant keys:

```text
time integration                        = explicit
explicit method                         = SSPRK33
simulation type                         = time-accurate
compute time derivative after timestep  = .true.
dt                                      = 1.0e-5
number of time steps                    = 1000
restart                                 = .false.
multiphase bp limiter                   = .true.
multiphase bp verbose                   = .true.
```

Build the case with the standard `SETUP/` Makefile, then run
`./horses3d.mu bp_droplet.control` from the case directory. `explicit method`
may be `SSPRK33` or `RK3`; when the key is absent the time integrator selects
RK3, which the limiter also accepts.

### Requirements

The following are checked once, at configuration, when
`multiphase bp limiter = .true.`:

* `time integration = explicit`, `explicit method = SSPRK33` or `RK3` (every
  other explicit method, and IMEX and MixedRK integration, is refused),
  `simulation type = time-accurate`, and
  `compute time derivative after timestep = .true.`;
* a finite, fixed positive `dt`. `cfl`, `dcfl` and computed time stepping are refused;
* `adaptive dt = .false.`, no p-adaptation block, `restart = .false.`, and a
  start from iteration 0 at \(t = 0\);
* `local time stepping`, `local dt`, `dual time stepping` and `limit timestep`
  all `.false.` or absent;
* fixed mesh and polynomial orders;
* a binary64 build. MPI and OpenACC builds are refused by this CPU limiter.

With the limiter on, all five keys are read at configuration. The logical keys
`multiphase bp limiter`, `multiphase bp retry` and `multiphase bp verbose`
accept only `.true.`, `true` or `t` and `.false.`, `false` or `f`, in any case;
any other value is refused at configuration with `BP_CONFIG rejected
status=INVALID_CONFIG` and a reason naming the key. `multiphase bp mean snap`
and `multiphase bp theta mode` are validated as their entries above describe.

The configuration check accepts any polynomial degree in \([0,32]\). Both theta
modes build the Bernstein transform of every degree at configuration and
require it to be valid, and the transform's condition number is checked before
every evaluation in either mode. The default `certificate` mode carries a
tighter limit that shows only while the solver runs: it refuses an element once
the conditioning risk estimate of the one-dimensional Bernstein transform
exceeds the certificate tolerance. On a single element outside the
solver build that refusal was measured to start at degree 7 on Gauss-Lobatto
nodes and at degree 6 on Gauss nodes; degrees up to 6 and 5 respectively were
accepted. A refused element carries the status `UNRELIABLE_TRANSFORM` with the
reason `CERTIFICATE_BELOW_TRANSFORM_NOISE`, and that status is not retried, so
the run stops at the first stage that meets it.
`multiphase bp theta mode = nodal` does not apply the transform, does not
subdivide and issues no certificate, so the certificate's condition-number
limit does not apply to it; the transform's own condition-number limit still
does.

The step size and the stepping mode are checked again before every step: the
step size must be finite, strictly positive and no larger than the configured
`dt`, and local, dual and adaptive time stepping must remain off. A shorter
step is legitimate, since the time integrator clips `dt` to end exactly on the
final time and on time-driven output events.

The step retry additionally requires a static mesh: at the start of the
integration it stops with a plain `error stop` when the mesh has active immersed
bodies or when actuator lines are in use, because the rollback covers the
solution only. The multiphase path constructs no particles, so the guard does
not read the particle state. Every feature refused here remains available with
BP disabled.

A rejection prints one record and stops the run, and its reason text names the
key to edit:

```text
BP_CONFIG rejected status=<STATUS> reason=<what to change>
```

`INVALID_CONFIG` means the control file asked for something BP does not support,
`UNSUPPORTED_BUILD` means this executable cannot run BP at all (MPI, OpenACC, or
a non-binary64 build), `INVALID_MESH` means the mesh or its nodal storage is not
the fixed, consistently sized one BP requires, `INVALID_TRANSFORM` means the
Bernstein transform of a directional node set could not be built reliably,
`ALLOCATION_FAILED` means the limiter could not allocate its caches, and
`DIAGNOSTIC_FAILURE` means the step table cannot be opened. `INVALID_STEP`,
which the per-step check raises rather than the configuration, means the step
size or the stepping mode failed that check. The full list of the statuses,
including the ones only an internal defect can produce, is the enumeration
`BP_STAGE_*` in `Solver/src/libs/timeintegrator/BoundPreservingStage.f90` and
the names `bp_stage_status_name` returns for them; `INVALID_STEP` is a per-step
code, not a configuration code.

### The store margin

The contraction aims at the inwardly shifted bounds
\([\ell + \mathrm{floor},\, u - \mathrm{floor}]\) with

\(\mathrm{floor} = 10\,\varepsilon\,(u-\ell)\),

which is \(2.22\times10^{-15}\) for the concentration bounds \([0,1]\). The
margin covers the write-back: the accepted state is rounded to working
precision when it is stored, and a contraction that puts a node exactly on a
bound leaves that rounding free to carry it an ulp outside. Aiming a few
epsilon inside removes that freedom, so the bound holds for the state a later
run reads back.

The margin is one-sided and enters nothing else. The feasibility test on the
element mean, the rounding band in which a mean is snapped onto a bound, the
certificate results and every tolerance are read against the original bounds. A
log shows two consequences of that split. An element certified against
\([0,1]\) whose enclosure still reaches into the margin band is contracted, and
is therefore counted in the `scaled` total of the `BP_STAGE` record instead of
the `unchanged` total, although \(1-\theta\) is of the order of
\(10^{-15}\). An element that is exactly constant on a bound is left bit for bit
as it was, because its mean is the bound itself, so no contraction about that
mean can move a node, and the stored value is already inside the admissible set.

The floor in force is printed as the entry `Store margin` of the description
section and in the header of the step table. No control key sets it: changing it
means editing `store_margin_factor` in `bp_options_t` and rebuilding.

### `multiphase bp theta mode`

This key selects which \(\theta\) the kernel computes, and it is the only
setting that changes what the limiter proves.

* `certificate`, the default, is the whole-element path documented above: the
  nodal values are transformed to Bernstein control points, subdivided, and the
  element is certified against the bounds before and after the contraction.
  \(\theta\) comes from the enclosure, so it is conservative, never larger than
  the sharp admissible value and often smaller. This mode carries the polynomial
  degree limit stated under Requirements above.
* `nodal` is the classic minimum ratio over the element's own nodes. It does not
  apply the transform, runs no subdivision and issues no certificate: for a
  feasible element the kernel reports `NODAL_UNCHANGED`, `NODAL_SCALED` or
  `NODAL_FAILED_AFTER_SCALING` (while infeasible means and input, geometry or
  transform rejections keep their general statuses) and leaves the certificate
  at `NONE`, so a nodal run cannot be read as a certified one, and nothing is
  proved between the nodes. The mode is cheaper and sharper, and it carries no
  guarantee.

Both modes contract about the same mean, so the element's Jacobian-weighted
concentration integral is preserved in either, the post-contraction mass check
is the same, and both are read against the same store margin. The value is read
without regard to case or surrounding blanks, and anything other than the two
spellings above is refused at configuration with
`BP_CONFIG rejected status=INVALID_CONFIG` and a reason naming the key. The mode
in force is printed as the entry `Theta mode` of the description section.

### `multiphase bp mean snap`

A cell mean that lies within a narrow band of a bound is treated as sitting
exactly on that bound and is snapped onto it. The band is built in at
\(256\,\varepsilon\) times the state scale \(\max(1,\lvert\text{mean}\rvert)\),
which for a concentration mean with \(\lvert\text{mean}\rvert \le 1\) is
\(5.68\times10^{-14}\). `multiphase bp mean snap` sets the nominal band
parameter \(S\): the actual snap threshold evaluated by the kernel is
\(\delta_{\text{mean}} = S\max(1,\lvert\text{mean}\rvert)\), which equals \(S\)
whenever \(\lvert\text{mean}\rvert \le 1\) and scales slightly above \(S\) when
\(\lvert\text{mean}\rvert > 1\).

* The key only widens the band. A value strictly between \(0\) and the built-in
  band would narrow it, which tightens the feasibility test instead of relaxing
  it, so such a value is refused at configuration. An absent key and an explicit
  \(0\) both leave the built-in band and the run unchanged.
* The key does not widen the admissible set. The entries `Lower bound` and
  `Upper bound` of the description section stay \(0\) and \(1\), and the
  committed concentration is still bounded in \([0,1]\) exactly, because a
  snapped mean lies exactly on the bound.
* What the key trades is phase mass: the amount by which the mean had drifted
  past the bound is discarded when the mean is put back onto it. Phase
  conservation is therefore no longer part of what the limiter gives, and any
  run that sets this key must report its measured mass drift.
* A value is accepted when it is finite and equal to \(0\), or at least the
  built-in band and at most \(10^{-3}\). Above
  the ceiling the key would silently suppress step rejection and absorb mean
  overshoots into phase-mass drift on any case whose overshoot is smaller than
  the snap; the ceiling expresses no judgement about an acceptable tolerance.

The nominal band parameter in force is printed as the entry `Mean snap band` of
the description section, while `BP_FAILURE_META` prints the scaled threshold
`delta_mean` evaluated on the failing element.

### Retry and the stop path

With `multiphase bp retry = .true.`, the default, a step rejected for an
inadmissible element mean restores all five MU components to the state at the
start of the step, halves `dt` and recomputes all three stages. The two steppers keep that state differently. In
SSPRK33 it is `G_NS`, which holds the state at the start of the step, and the
adapter copies `G_NS` back into `Q`. In RK3 `G_NS` accumulates the stage
derivatives and is not a state, so the limiter keeps a private copy of the
complete `QNS` of every element; the copy is allocated only when RK3 is the
configured method, saved once per step before the attempt loop, and reused by
every retry of the step. If the copy is not available the run stops rather than
fall back to `G_NS`. The copy is saved whenever the limiter is on, whether or
not the retry key is set. The smaller step size is retained after success, and
this recovery does not require enabling general adaptive stepping. Rejected
attempts do not advance time, accepted-step counts, monitors or scheduled
output. Only
the status `INFEASIBLE_MEAN` is retried. Every other failing status reports a
condition that a smaller step would not remove, such as an unsupported
configuration, a transform too ill-conditioned to certify, or an internal
defect, so it stops the run at once (when both `INFEASIBLE_MEAN` and a non-mean
failure occur in the same stage, the non-mean failure takes priority and stops
the run without retrying). `number of time steps` counts accepted
steps, and must therefore
be large enough to reach the requested final time when BP reduces the step size.

In cases whose interface moves, the element means of the MU discretization can
leave \([0,1]\). The limiter then rejects the whole step and halves `dt` as
described above, and the run may stop advancing in physical time, either because
the accepted steps become so small that `number of time steps` is used up or
because the halving limit below is reached. The mean is the centre of the
contraction, so no contraction factor repairs an inadmissible mean; this is a
property of the model and its discretization.

The retry stops when another halving would take `dt` below \(10^{-6}\) times the
configured initial `dt`. Setting `multiphase bp retry = .false.` removes the
halving: the first inadmissible mean restores the start-of-step state and then
stops the run. Both settings stop the run the same way, with this text in the
log (the first two records are single long lines; `\` marks where they are
wrapped here):

```text
BP_STAGE iter=... stage=... elements=... evaluated=... unchanged=... scaled=... failed=1 \
    integral_ratio=... coefficient_ratio=... element=<id> status=INFEASIBLE_MEAN reason=INFEASIBLE_MEAN: MEAN_OUTSIDE_UNCERTAINTY_BAND
BP_FAILURE_META iter=... stage=... element=<id> status=INFEASIBLE_MEAN nx=.. ny=.. nz=.. \
    mean=... volume=... integral=... delta_mean=...
BP_FAILURE iter=... stage=... element=<id> status=INFEASIBLE_MEAN reason=INFEASIBLE_MEAN: MEAN_OUTSIDE_UNCERTAINTY_BAND
ERROR STOP BP stage interface rejected
```

The record name separates the two failure classes: `BP_CONFIG rejected` is a
configuration or step-size rejection, `BP_FAILURE` is a numerical rejection
raised while the solver is running.

For the first failing element of the run only, the `BP_FAILURE_META` line is
followed by one `BP_FAILURE_NODE` line per quadrature node per axis and one
`BP_FAILURE_POINT` line per solution point, giving the nodal concentration and
Jacobian. Later failures print `BP_FAILURE_DUMP ... nodal_dump=suppressed`
instead, because the dump is up to \(33^3\) lines per element and the retries
would repeat it on every attempt. A run that stops this way prints no
summary section; its step table keeps one row for every step accepted before the
stop.

A run that exhausts `number of time steps` before reaching the final time stops
normally and does not take this path, whether or not BP halved the step along
the way.

### Log records

The following records and sections appear in the normal solver log. `iter` is
the solver iteration and `stage` the SSPRK33 or RK3 stage (1, 2 or 3).

| Record | When | Fields |
|---|---|---|
| section `Bound-preserving limiter` | once, after the description of the time integrator, when BP is on | entries `-> <label>: <value>`, among them `Lower bound` and `Upper bound` (the compiled-in bounds, \(0\) and \(1\)), `Theta mode`, `Step retry`, `Minimum retry dt` (the floor of the halving), `Mean snap band` (the band in force, in state units), `Store margin` (the store margin in force, in state units), `Subdivision depths` (the three subdivision depths of the Bernstein certificate), `Verbose` and `Step table` (the path of the step table) |
| `BP_CONFIG rejected ...` | at configuration, or when a step size or stepping mode is refused | `status` (symbolic, see above), `reason` (free text naming what to change) |
| `BP_FAILURE ...` | on a numerical rejection, immediately before the stop | `iter`, `stage`, `element`, `status`, `reason` |
| `BP_STAGE` | every stage under `multiphase bp verbose`; always on a failing stage | `elements` (elements in the mesh), `evaluated` (elements whose kernel ran), `unchanged` (accepted with \(\theta = 1\); the same values are written back, bit for bit), `scaled` (contracted with \(\theta < 1\), including the contractions caused by the store margin alone), `failed` (0 on an accepted stage, 1 on a rejected one), `integral_ratio`, `coefficient_ratio`; on failure also `element`, `status`, `reason`. Under `multiphase bp theta mode = nodal` the same two counters carry the `NODAL_UNCHANGED` and `NODAL_SCALED` elements, while a failing element reports `NODAL_FAILED_AFTER_SCALING` or the corresponding general failure status (`INFEASIBLE_MEAN`, `INVALID_INPUT`, `INVALID_GEOMETRY`, `UNRELIABLE_TRANSFORM`) |
| `BP_REFRESH` | under `multiphase bp verbose`: before stage 2, before stage 3, and once after the end-of-step derivative refresh, three per accepted step | `consistency` |
| `BP_REFRESH_FAILURE` | always, when the post-commit refresh disagrees | `iter`, `stage`, `reason` |
| `BP_RETRY` | always, when a step is discarded and retried | `iter`, `attempt`, `stage`, `rejected_dt`, `next_dt`, `status` |
| `BP_COMMIT ...` | always, when the accepted step size disagrees with the scheduled output events, immediately before the stop | the time, the accepted and the recomputed step size, and the next autosave, adaptation, surface-save and Lamb-vector save times, one per line |
| `BP_FAILURE_META`, `BP_FAILURE_NODE`, `BP_FAILURE_POINT`, `BP_FAILURE_DUMP` | always, on a failing stage | see above |
| section `Bound-preserving limiter summary` | once, at the end of a run that was not stopped by a failure | `Accepted steps`, `Rejected attempts`, `Smallest accepted dt`, `Scaled cell stages`, `Max integral ratio`, `Max coefficient ratio`, `Step table` |

`integral_ratio` and `coefficient_ratio` are dimensionless, and both are
reported as the worst value over all elements of the stage. `integral_ratio` is
the change of the element's Jacobian-weighted concentration integral caused by
the rescaling, divided by the budget allowed for it; it is exactly \(0\) for an
element that was certified without scaling. `coefficient_ratio` is the amount by
which the Bernstein enclosure of the committed concentration reaches outside
\([0,1]\) in `certificate` mode (or by which the nodal extrema reach outside
\([0,1]\) in `nodal` mode, where a zero value does not certify polynomial values
between nodes), divided by the corresponding round-off budget; it is \(0\) for an
element whose checked extrema lie strictly inside the bounds and can be non-zero, but
never above \(1\), for one accepted on the relaxed certificate. Both must stay
\(\le 1\), and a value above \(1\) causes a rejection. `consistency` is the
largest pointwise difference between the concentration the next time derivative
copied and the committed concentration `QNS(IMC)`, and is \(0\) when the refresh
agrees exactly.

`multiphase bp verbose` is off by default because `BP_STAGE` and `BP_REFRESH`
together add six lines per accepted step (three of each), which makes the
residual table of a long run hard to read.

Two further checks run on every evaluation in `certificate` mode, the solver
path included: the residual of the Bernstein transform
(`MATRIX_RESIDUAL_EXCEEDED`) and the monotonicity of the leaf enclosure against
the coefficient range (`ENVELOPE_MONOTONICITY_EXCEEDED`). Three checks of the
kernel's own floating-point behaviour concern no property of the solution:
constant preservation, the whole-element round trip, and dyadic subdivision
consistency. They are disabled on the solver path and are asserted by the
component test suites in `Solver/test/Components/BoundPreservingKernel`
instead, so the statuses `CONSTANT_PRESERVATION_EXCEEDED`,
`ROUND_TRIP_EXCEEDED` and `SUBDIVISION_CONSISTENCY_EXCEEDED` cannot appear in a
solver log. The certificate that decides whether an element is accepted, and
the contraction factor applied to it, are identical either way. The component
tests of the stage interface, the step retry and the log records are in
`Solver/test/Components/BoundPreservingMultiphase`.

### The step table

When BP is on, the accepted steps are written to the step table
`<stem>.bplimiter`, where `<stem>` is the `solution file name` without its
extension, so that a run with `solution file name = RESULTS/mu.hsol` writes
`RESULTS/mu.bplimiter` beside its monitor files. Its header holds one line
`#<label>: <value>` for every entry of the description section except
`Step table`, then a blank line and the column line. One row is written and
flushed for every accepted step, so a run that stops on a failure keeps every
row. The table is written with `MODE=HPC` as well, where the residual file is
not, because it is then the only record of the accepted step sizes and the
attempts. The accepted times and actual step sizes of runs that required
recovery are read from its columns `Time` and `dt`.

| Column | Content |
|---|---|
| `Iteration` | the solver iteration of the accepted step |
| `Time` | the time at the end of the step |
| `dt` | the accepted step size |
| `attempts` | the attempts the step took, 1 when the first attempt was accepted |
| `rejected-total` | the rejected attempts since the start of the run, this step's included |
| `scaled-cell-stages` | the pairs (element, stage) of the accepted attempt whose \(\theta\) is below 1 |
| `min-theta` | the smallest \(\theta\) of the accepted attempt, 1 when no element was contracted |
| `max-integral-ratio`, `max-coefficient-ratio` | the largest `integral_ratio` and `coefficient_ratio` of the accepted attempt |
| `max-snapped-mean-excess` | the largest distance outside the bounds of an element mean that was put back onto a bound, in units of \(\varepsilon\max(1,\lvert\text{bound}\rvert)\) |
| `max-rejected-mean-excess` | the largest distance outside the bounds of an element mean in the step's rejected attempts, in the same units, 0 when no attempt was rejected |
| `min-c-node`, `max-c-node` | the extremes of the concentration over the nodes of the committed state |
| `min-c-mean`, `max-c-mean` | the extremes of the element means of the concentration of the committed state |

### Relation to `limit timestep`

`limit timestep` enables the positivity limiter of Zhang and Shu, which
HORSES3D implements in `stage_limiter` for the compressible Navier-Stokes and
Spalart-Allmaras builds. Under MULTIPHASE that routine is an empty stub, and BP
is a separate mechanism with its own key. With BP on, `limit timestep = .true.`
is refused at configuration, so the refusal removes no working combination. In
the SSPRK33 stage `stage_limiter` is called before the BP limiter, because it
rescales the stage solution and BP must certify the state that is actually
committed. In the RK3 step `stage_limiter` is not called, because
`Enable_limiter` sets its flag for SSPRK33 and SSPRK43 only; BP still acts after
every stage update. The key is refused in RK3 by reading `limit timestep`
directly, because the flag alone would not show the request. BP is not placed
inside the `stage_limiter` stub because that hook carries no failure return path
or mesh/solver guard, so multiphase BP runs through its own stage interface.

### Example cases

Two example cases accompany the limiter. Each case directory holds its control
files, `SETUP/ProblemFile.f90`, `SETUP/Makefile`, and a short `README.md`
stating what the case tests and how to run it; both cases reuse existing
upstream meshes by relative path (`../Snell/MESH/N50.msh` and
`../RisingBubble/MESH/RisingBubble16x32.mesh`):

| case | what it shows |
|---|---|
| `Solver/test/Multiphase/BPSnell` | two-fluid interface derived from `Snell` on which the unconstrained polynomial leaves \([0,1]\) between quadrature nodes while the limiter keeps committed nodal values and element means admissible without changing phase mass |
| `Solver/test/Multiphase/BPPeriodicDroplet` | periodic elliptical droplet with equal densities and no gravity, asserting phase-mass conservation in both configurations and concentration bounds when the limiter is on (recording excursions when off) |

Both cases run with `explicit method = SSPRK33`; no case that runs RK3 ships
with the limiter. RK3 is covered by the component tests in
`Solver/test/Components/BoundPreservingMultiphase` — a step without the limiter,
an accepted limited step and a rejected-and-retried step — not by a full-case
run, and no mean-bound, energy or convergence-order result is claimed for RK3.

Build either case with the standard test-case Makefile in `SETUP/`, then run
`./horses3d.mu <case>.control` from the case directory. Python is needed neither
to run the solver nor to enable BP.
