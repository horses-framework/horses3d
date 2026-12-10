# MMS convergence tests

Method of manufactured solutions for the HORSES3D equation sets. A smooth periodic
solution is imposed with a source term, and the L2 error at the final time gives the
order of convergence under h-refinement.

| Case | Solver | Equations |
|---|---|---|
| `NS`    | `horses3d.ns`   | compressible Navier-Stokes with Sutherland's law |
| `Euler` | `horses3d.ns`   | compressible Euler |
| `NSSA`  | `horses3d.nssa` | compressible RANS with Spalart-Allmaras |
| `iNS`   | `horses3d.ins`  | incompressible Navier-Stokes, artificial compressibility |
| `MU`    | `horses3d.mu`   | Cahn-Hilliard + incompressible Navier-Stokes, two fluids |
| `CAA`   | `horses3d.caa`  | acoustic perturbation equations (APE-4) on a uniform base flow |

The Cahn-Hilliard solver alone (`horses3d.ch`) has no user source term, so it has no
case. `MU` solves Cahn-Hilliard with its own routines and free energy, and shares with
`horses3d.ch` only the BR1 discretization of the Laplacian.

## Step by step: using MMS in your development

Follow these steps to run a convergence study from a fresh checkout. The examples use the
NS case; for another case, replace `NS` with its name. Step 1 starts at the top of the
repository, and all other commands run from `Solver/test/MMS`.

### Before you begin

You need:

* Linux, because `run.py` builds the problem file as a shared library (`.so`).
* A Fortran compiler. The examples use gfortran, the default of the HORSES3D build.
* Python 3 with sympy, gmsh and matplotlib.
* Internet access the first time you run `run.py`, which downloads the mesh generator of
  horses3d-meshes.

To install the Python packages, run:

```bash
pip install sympy==1.14.0 gmsh==4.15.2 matplotlib   # the versions that the MMS workflow uses
```

If pip isn't installed, or refuses to install packages for the system Python, as on
Ubuntu 24.04, do one of the following:

* On Ubuntu 24.04 or later, install the system packages with
  `sudo apt install python3-sympy python3-gmsh python3-matplotlib`. These versions are
  older, but they work. The mesh generator needs gmsh 4.10 or later, so on Ubuntu 22.04
  (gmsh 4.8) use a virtual environment instead.
* Install venv with `sudo apt install python3-venv`, create a virtual environment with
  `python3 -m venv ~/mms && . ~/mms/bin/activate`, and then run the `pip` command above.

With pip, gmsh also needs the system libraries that the workflow installs:
`sudo apt install libglu1-mesa libgl1 libxcursor1 libxft2 libxinerama1 libfontconfig1`.

### The scripts and their options

The guide uses three scripts in `Solver/test/MMS`:

* `run.py` runs a case. It generates and compiles the problem file, makes the meshes,
  runs the solver for each polynomial order P and each mesh, and prints the errors and the
  orders of convergence.
* `plot.py` draws the errors of the last runs of a case. With `--history`, it draws instead
  the errors against time of every `<case>/CONTROL/N<N>_P<P>.history.csv`, including those
  left by earlier `--history` runs of other meshes or orders.
* `generate.py` writes the problem file of a case without running it (step 4).

You call `run.py` with the name of a case, `NS`, `Euler`, `NSSA`, `iNS`, `MU` or `CAA`, and these options:

| Option | What it does |
|---|---|
| `--P 3 4` | Runs these polynomial orders. By default, it runs the orders of the case in `sweeps.json`: 2 to 5 for NS, 3 to 5 for MU, and 3 to 6 for the other cases. |
| `--meshes 4 8` | Runs these meshes, given by the number N of elements per side of the N x N x N cube. By default, it runs the meshes of the case in `sweeps.json`: 4 and 8 for MU, and 4, 8 and 16 for the other cases. |
| `--check` | Compares the errors with `<case>/reference.csv`, and fails if one differs by more than a relative 1e-3. |
| `--set "KEY = VALUE"` | Changes a key of the control file for this run. Separate several keys with `;`. |
| `--force` | Runs again the runs that `<case>/errors.csv` already has for the same solver, problem file, control file and build settings. Without it, `run.py` skips them. |
| `--keep` | Keeps the solution files of the runs that it makes, in `<case>/RESULTS`. |
| `--history K` | Also writes the L2 error every K time steps, and at the final time, to `<case>/CONTROL/N<N>_P<P>.history.csv`, to check that the runs reach the asymptotic regime (see step 7). Runs again the runs already in `<case>/errors.csv`. |
| `--write-reference` | Writes `<case>/reference.csv` from the errors of the default sweep (step 8). |
| `--merge FILE ...` | Doesn't run the solver: replaces `<case>/errors.csv` with the rows of these files, such as the `errors.csv` of a GitHub run, and reports them. Of each file it takes the rows of its last build, and of a mesh and order in several files, the row of the last file. Give it the `--P`, `--meshes` and `--set` of those runs. |
| `--home DIR` | Uses the HORSES3D `Solver` directory DIR instead of the one in this checkout. |
| `-h`, `--help` | Lists the options and exits. |

For each mesh N and order P, `run.py` writes the control file that it runs and the
solver log to `<case>/CONTROL/`, as `N<N>_P<P>.control` and `N<N>_P<P>.log`, and adds the
errors to `<case>/errors.csv`. `plot.py` and `generate.py` take the name of the case, as
in `python3 plot.py NS`, and `plot.py` also takes `--history`.

`run.py` and the solver also read these environment variables:

| Variable | What it does |
|---|---|
| `COMPILER`, `MODE`, `COMM`, `ENABLE_THREADS`, `PLATFORM`, `EXTRA_FFLAGS` | Build settings of the problem file. Give them the values you built the solver with (see step 1). |
| `OMP_NUM_THREADS` | Number of OpenMP threads of the solver, if you built it with threads. |
| `HORSES3D_MESHES_DIR` | A local clone of horses3d-meshes, whose mesh generator `run.py` then uses instead of downloading it. |
| `GMSH_PYTHON` | The Python interpreter, with gmsh, that runs the mesh generator, if it isn't the one that runs `run.py`. |

### 1. Build the solver

`run.py` runs the solver executable from `Solver/bin`, so you need to build the solver for
your case first. The make target is the last part of the executable name in the table at
the top of this page: `ns` for NS and Euler, and `nssa`, `ins`, `mu` or `caa` for the other
cases.

```bash
cd Solver
./configure      # once per checkout, and again after a pull that changes Makefile.in
make ns          # the defaults: gfortran, RELEASE mode, OpenMP threads and no MPI
```

Keep the default build without MPI (`COMM=SEQUENTIAL`). `run.py` starts the solver as a
single process, and the problem file sums the error only over the elements of its own
process, so the suite doesn't support MPI runs.

`make` takes the options below. `run.py` compiles the problem file with the first six,
which it reads from the environment and from `Solver/make.inc`. If you build the solver
with non-default values of these six, give `run.py` the same values.

| Option | Values, default first | Give it to `run.py` too |
|---|---|---|
| `COMPILER` | `gfortran`, `ifort` | yes |
| `MODE` | `RELEASE`, `DEBUG`, `HPC` | yes |
| `COMM` | `SEQUENTIAL`, `PARALLEL` (MPI, which the suite doesn't support) | yes |
| `ENABLE_THREADS` | `YES` (OpenMP), `NO` | yes |
| `PLATFORM` | `LINUX`, `MACOSX` (the suite needs Linux) | yes |
| `EXTRA_FFLAGS` | extra compiler flags, none by default | yes |
| `WITH_MKL` | `NO`, `YES` | no |
| `WITH_METIS` | `NO`, `YES` | no |
| `WITH_HDF5` | `NO`, `YES` | no |
| `WITH_PETSC` | `NO`, `YES` | no |

Make doesn't track compiler options, so run `make clean` before you build with other
options. For example, for a debug build:

```bash
make clean
make ns MODE=DEBUG
cd test/MMS
MODE=DEBUG python3 run.py NS --P 3 --meshes 4 8
```

To go back to the default build, run `make clean` and `make ns` again in `Solver`.

### 2. Choose the manufactured solution

Each case imposes a known solution, called the manufactured solution, through a source
term. `generate.py` substitutes the solution into the equations that the solver
discretizes, and uses what is left over as the source term. The solution is then exact,
so the error of a run measures the error of the scheme.

The default solution makes every term of the equations active from the first time step.
For most changes to the solver, you can keep it. `FLOW` and `cells` in `generate.py`
define it, and it's periodic on the cube $[-1,1]^3$:

$$
\begin{aligned}
\rho &= 1 + 0.2\sin(\pi x)\cos(\pi y)\sin(\pi z)\cos(t) \\
(u, v, w) &= \cos(t)\ \big[(0.3\sin(\pi z),\ 0.3\cos(\pi z),\ 0) + 0.03\mathbf{A} + 0.15\mathbf{B}\big] \\
p &= 1 + 0.1\sin(\pi x)\sin(\pi y)\sin(\pi z)\cos(t)
\end{aligned}
$$

where

$$
\mathbf{A} = \begin{pmatrix}
\sin(\pi x)\cos(\pi y)\cos(\pi z) \\
\cos(\pi x)\sin(\pi y)\cos(\pi z) \\
-2\cos(\pi x)\cos(\pi y)\sin(\pi z)
\end{pmatrix},
\qquad
\mathbf{B} = \begin{pmatrix}
\sin(\pi x)\cos(\pi y)\cos(\pi z) \\
\cos(\pi x)\sin(\pi y)\cos(\pi z) \\
\cos(\pi x)\cos(\pi y)\sin(\pi z)
\end{pmatrix}
$$

$\mathbf{A}$ is divergence-free and makes the vorticity vary. $\mathbf{B}$ is irrotational
and compresses the flow. The shear term $(0.3\sin(\pi z),\ 0.3\cos(\pi z),\ 0)$ keeps
$\lvert\boldsymbol{\omega}\rvert \gt 0$ everywhere,
which keeps the Spalart-Allmaras source term smooth (see the conditions below).

| Case | Fields | Where in `generate.py` |
|---|---|---|
| `NS`, `Euler`, `iNS` | $\rho$, $(u, v, w)$ and $p$ above | `FLOW`, `cells` |
| `NSSA` | the same, and $\theta = 1 + 0.5\cos(\pi x)\cos(\pi y)\cos(\pi z)\cos(t)$ | `spalart_allmaras` |
| `MU` | $c = 0.5\big[1 + 0.8\cos(\pi x)\cos(\pi y)\cos(\pi z)\cos(t)\big]$, between 0.1 and 0.9, with $(u, v, w)$ and $p$ above; the density is the mixture $c\rho_1 + (1 - c)\rho_2$ of the two fluids in the control file | `multiphase` |
| `CAA` | the perturbations $\mathbf{u}' = \cos(t)\ \mathbf{B}$ and $p' = \sin(\pi x)\sin(\pi y)\sin(\pi z)\cos(t)$, and $\rho' = 0$, on the uniform base flow in the control file | `acoustics` |

To use a different solution, edit these expressions in `generate.py`. The source term,
the initial condition and the error computation all follow from them. A new solution
must meet these conditions:

* It's smooth. The source term contains derivatives of the solution, up to the fourth
  derivative of $c$ in MU. A jump would make the source term infinite, and the order of
  convergence would mean nothing. To model a shock, use a steep but smooth front, as in
  the example below. In NSSA, keep $\lvert\boldsymbol{\omega}\rvert \gt 0$ everywhere:
  with no walls, only the production term $c_{b1}\lvert\boldsymbol{\omega}\rvert\rho\theta$
  of Spalart-Allmaras remains, and it isn't smooth where $\boldsymbol{\omega} = 0$.
* It's periodic with period 2 in $x$, $y$ and $z$, because the meshes are periodic cubes
  $[-1,1]^3$. Build it from $\sin(\pi x)$, $\cos(\pi x)$ and so on.
* It's physically valid: $\rho \gt 0$ and $p \gt 0$ in the compressible cases,
  $\theta \ge 0$ in NSSA (the solver uses the $\theta \ge 0$ branch of Spalart-Allmaras),
  and $c \in [0, 1]$ in MU (the solver clips $c$ to this range).
* It's stable with the time step of the control file. A faster flow might need a smaller
  `dt` (see step 5).
* It keeps every term active. A term that vanishes for your solution isn't tested.

#### Example: add a moving density front

This example replaces the density with a front that moves in x. The front is steep, like a
shock, but smooth. In `generate.py`, replace the first line of `FLOW`:

```python
FLOW = dict(rho=1 + 0.2*sp.sin(pi*x)*sp.cos(pi*y)*sp.sin(pi*z)*sp.cos(t),
```

with these two lines:

```python
delta = 0.3                    # width of the front: smaller is steeper
FLOW = dict(rho=1 + 0.2*sp.tanh(sp.sin(pi*(x - t))/delta),
```

The function $\tanh\big(\sin(\pi(x - t))/\delta\big)$, where $\delta$ is `delta`, is close
to 1 or $-1$. It jumps smoothly wherever $\sin(\pi(x - t))$ changes sign: up at $x = t$
and down at $x = t \pm 1$. The jumps move in $x$ at speed 1, and their width is
proportional to $\delta$. NS, Euler, NSSA and iNS all take their
density from `FLOW`.

Run the case without `--check`, because the reference errors are for the default
solution. The orders below are for short runs to t = 0.02, 200 steps of 1.0e-4, which
`--set` selects; they weren't measured at the default final time, t = 0.5, by which the
front has moved 25 times as far:

```bash
python3 run.py NS --P 3 --meshes 4 8 16 --set "dt = 1.0e-4; Number of time steps = 200"
```

With $\delta = 0.3$, the order of the total error at P = 3 is 0.6 between meshes 4 and 8,
and 2.4 between meshes 8 and 16. The total is mostly the energy error, though: the
density, which carries the front, converges at only about order 1 between meshes 8 and
16, because mesh 16 only starts to resolve the front. With $\delta = 0.1$, the order of the
total between meshes 8 and 16 is 0.2, so a steeper front needs finer meshes.

Undo the change before you go on, or the `--check` runs of step 6 fail:

```bash
git checkout generate.py
```

### 3. Change the problem file (optional)

All cases use one problem file template, `ProblemFile.f90.in`. On every run,
`generate.py` inserts the solution (`MMS_State`) and the source term (`MMS_Source`) into
the template, and saves the result as `<case>/SETUP/ProblemFile.f90`. To change what the
problem file does, edit the template. If you edit `SETUP/ProblemFile.f90` instead, the
next run overwrites your change.

These routines in the template do the MMS work:

* `UserDefinedInitialCondition` sets the exact solution at t = 0.
* `UserDefinedSourceTermNS` adds the source term.
* `MMS_Errors`, in the module `MMS_ErrorsModule`, integrates the squared error of each
  variable over the mesh, with the quadrature of the nodes.
* `UserDefinedFinalize` computes the L2 error of each variable at the final time with
  `MMS_Errors`, prints it to the log and writes it to `mms_l2_error.dat`, which `run.py`
  reads.
* `UserDefinedPeriodicOperation`, which the solver calls before every time step, writes
  the L2 errors to `mms_history.dat` every K steps when `run.py --history K` sets
  `MMS_HISTORY_EVERY=K`. `run.py` moves them to `CONTROL/N<N>_P<P>.history.csv`.

Keep the arguments of these routines the same as in
`Solver/src/libs/problemfile/ProblemFile.f90`, the solver's own problem file.

#### Example: print the largest nodal error

To print the largest nodal error of each variable as well, edit `MMS_Errors` in
`ProblemFile.f90.in`. Change the line marked `! changed`, and add the three lines marked
`! new`:

```fortran
      real(kind=RP) :: Qex(NCONS), wq, emax(NCONS)                       ! changed
      ...
      sq   = 0.0_RP
      emax = 0.0_RP                                                      ! new
      ...
            sq  = sq + wq * (Qex - e % storage % Q(:,i,j,k))**2
            emax = max(emax, abs(Qex - e % storage % Q(:,i,j,k)))        ! new
         end do ; end do ; end do
         end associate
      end do
      print *, "MMS max error vars : ", emax                             ! new
```

Then run a case and open its log, `NS/CONTROL/N4_P3.log`:

```bash
python3 run.py NS --P 3 --meshes 4
```

The log has a line that starts with `MMS max error vars :`, followed by the largest error
of each variable at the final time (with `--history K`, also every K steps). This change
doesn't alter the L2 errors. To undo it, run `git checkout ProblemFile.f90.in`.

### 4. Generate the problem file (optional)

`run.py` generates and compiles the problem file on every run, so you don't need to do it
yourself. To read the Fortran code that `generate.py` writes, for example to check the
source term of a new solution before you run it, run `generate.py` with the name of a
case (`NS`, `Euler`, `NSSA`, `iNS`, `MU` or `CAA`):

```bash
python3 generate.py NS          # writes NS/SETUP/ProblemFile.f90
```

### 5. Set up the run

The control file of each case, `<case>/control_template.control`, sets everything else:
the physical parameters, the scheme, `dt` and the number of time steps. `run.py` fills in
the mesh, the solution file and the polynomial order, which appear in the file as
`{MESH_FILE}`, `{SOLUTION_FILE}` and `{P}`.

Use a fixed time step: `run.py` stops at once if the control file has no `dt`. If you add
`cfl`, for example with `--set`, HORSES3D uses it instead of `dt` and the runs fail: NS
stops at start-up unless `dcfl` is also set, and with both the runs stop at another time,
which `run.py` reports as a failure.

To change a case permanently, edit its control file, and then update its reference (see
step 8). For example, `NS/control_template.control` contains these lines:

```
                         Reynolds number = 10.0
                    Discretization nodes = Gauss-Lobatto
                          Riemann solver = Matrix dissipation
                 Inviscid discretization = Split-form
                                      dt = 4.0e-4
                    Number of time steps = 1250
```

To change keys for one run only, use `--set`:

```bash
python3 run.py NS --P 3 --meshes 4 --set "Reynolds number = 100"
python3 run.py NS --P 3 --meshes 4 --set "dt = 2.0e-4; Number of time steps = 2500"
```

The first command changes the error: the L2 error is 1.9099e-03 instead of 1.7010e-03. The
second halves the time step and keeps the final time. Its error changes by less than 1e-9
relative, which shows that the time-integration error is negligible.

If you set a key that isn't in the control file, `run.py` adds it and prints a warning,
because HORSES3D ignores keys that it doesn't read. Check the spelling of the key,
including any units in its name, such as `Viscosity (Pa.s)` in iNS.

### 6. Run the case

`run.py` runs the case for each polynomial order that you give with `--P`, on each mesh of
N x N x N elements that you give with `--meshes`. It prints the L2 error of each run, and
then a table of errors and orders of convergence. If you leave out `--P` and `--meshes`,
`run.py` runs the default sweep of the case in `sweeps.json`: P = 2 to 5 on meshes 4, 8
and 16 for NS, P = 3 to 5 on meshes 4 and 8 for MU, and P = 3 to 6 on meshes 4, 8 and 16
for the other cases (see Results). On one thread of a 2.3 GHz Xeon, the NS sweep takes
about 3.7 hours, 1.5 of them for mesh 16 at P = 5, and the MU sweep about 1.6 hours. The
sweeps of the other cases end at t = 0.02; estimated from their runs on meshes 4 and 8,
they take from about half an hour (Euler and CAA) to about 1.5 hours (NSSA). OpenMP
threads, which the default build has, make them faster.

`run.py` skips the runs that it has already done with the same solver, problem file,
control file and build settings. To run them again, use `--force`. `--keep` keeps the
solution files only of the runs that `run.py` makes, so combine it with `--force` for
runs already done. Only one `run.py` at a time can work on a case.

These are the most common commands:

```bash
python3 run.py NS --P 3 4 --meshes 4 8              # a short run
python3 run.py NS --P 3 4 --meshes 4 8 --check      # the same, compared with NS/reference.csv
python3 run.py NS --check                           # default sweep, compared with NS/reference.csv
python3 run.py NS --P 3 --meshes 4 8 --force        # run again the runs already in NS/errors.csv
python3 run.py NS --P 3 --meshes 4 --keep --force   # run again, keeping the solution files in NS/RESULTS
python3 run.py MU --P 3 4 --meshes 4 8 --check      # another case (build it first: make mu in Solver)
python3 plot.py NS                                  # draw NS/convergence.png
python3 run.py NS --P 3 --meshes 4 8 --history 25   # also write the error every 25 steps
python3 plot.py NS --history                        # draw it in NS/history.png
python3 run.py --help                               # list every option
```

To run every case on GitHub instead, use the workflow (see Checking a change and Run on
GitHub). The commands below need the GitHub CLI, logged in with `gh auth login`, and your
branch pushed. Running a workflow needs write access to the repository. Without it, run
the cases locally (see Checking a change), or use your fork: enable Actions there, add
`mms.yml` to the fork's default branch, since `gh workflow run` finds a workflow in the
fork only once it is there, push your branch, and add `-R <your-user>/horses3d` to the
commands.

```bash
gh workflow run mms.yml --ref <your-branch>                                   # every case, compared with the references
gh workflow run mms.yml --ref <your-branch> -f case=NS -f P="3 4" -f meshes="4 8 16"
gh workflow run mms.yml --ref <your-branch> -f case=NS -f set="Reynolds number = 100"
```

The workflow takes these inputs, each given as `-f NAME=VALUE`:

| Input | Values | Default |
|---|---|---|
| `case` | `all`, `NS`, `Euler`, `NSSA`, `iNS`, `MU` or `CAA` | `all` |
| `P` | polynomial orders, such as `"3 4"` | the orders of each case in `sweeps.json` |
| `meshes` | elements per side, such as `"4 8 16"` | the meshes of each case in `sweeps.json` |
| `set` | control-file changes for every selected case, as with `--set` | none |
| `check` | `true` or `false`: compare the errors with the references | `true` |

### 7. Read the results

After the runs, `run.py` prints a table for the case. For each P, the table lists every
mesh with:

* its number of degrees of freedom (NDOF)
* its total L2 error
* the order of convergence against the previous mesh, for the total error, for the
  variable with the lowest order (named in parentheses) and for each variable

Compare the orders between the two finest meshes with those in Results. With
`--check`, the last lines show how many runs `run.py` compared with the reference,
followed by `PASS` or `FAILED`.

For example, on a fresh checkout, `python3 run.py NS --P 3 4 --meshes 4 8 --check` prints
the following; the run times in brackets depend on the machine. Before the first run on
each new mesh, the mesh generator also prints a line that starts with `Mesh with`. If you
ran the short run first, the first four lines say instead that the runs were skipped.

```
NS N=4 P=3: L2 = 1.7010e-03 (30 s)
NS N=8 P=3: L2 = 1.7276e-04 (255 s)
NS N=4 P=4: L2 = 3.0292e-04 (51 s)
NS N=8 P=4: L2 = 8.8547e-06 (453 s)

MMS NS: dt = 0.0004, t_final = 0.5

| P | N | NDOF | L2 total | order total | lowest order | order rho | order rhou | order rhov | order rhow | order rhoe |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 4 | 4096 | 1.7010e-03 |  |  |  |  |  |  |  |
| 3 | 8 | 32768 | 1.7276e-04 | 3.30 | 2.89 (rhou) | 3.20 | 2.89 | 3.44 | 3.77 | 3.39 |
| 4 | 4 | 8000 | 3.0292e-04 |  |  |  |  |  |  |  |
| 4 | 8 | 64000 | 8.8547e-06 | 5.10 | 4.66 (rhov) | 4.90 | 5.38 | 4.66 | 5.62 | 5.17 |

Compared 4 of 4 runs with reference.csv, relative tolerance 0.001
PASS
```

`run.py` also writes these files:

* `NS/errors.csv`: the results of every run
* `NS/CONTROL/`: the control file and the log of each run

`python3 plot.py NS` draws the results of the last runs in `NS/convergence.png`.

#### Check that the runs are asymptotic

The initial condition is exact, so the error starts at zero. During an initial
transient it grows, as the truncation error of the scheme accumulates, until the
dissipation of the scheme balances it; after that it follows the time dependence of the
solution. Only past this transient do the orders measure the convergence of the scheme
rather than how fast the truncation error builds up. The NS runs end at t = 0.5, past
the transient at P = 3 and 5 between meshes 8 and 16, and close to its end at P = 2 and 4
and between meshes 4 and 8. The MU runs end at t = 0.05, still inside it (see Results). The other cases end at
t = 0.02, well inside it, so their orders are those of short runs.
After a change to the solution, the control file or the scheme, check where the
transient ends:

```bash
python3 run.py NS --P 3 4 --meshes 4 8 --history 25
python3 plot.py NS --history
```

For each P, `NS/history.png` shows the L2 error against time on each mesh (top) and the
order between consecutive meshes against time (bottom). The transient is over when the
errors stop growing and the orders settle. In this example, the errors on mesh 8 grow
until about t = 0.4, and change by at most 3% after it. On mesh 4 at P = 4 the error
still grows at t = 0.5, so the order between meshes 4 and 8 is still rising there (see
Results). If the errors on the
finer meshes still grow at the final time, run longer by raising
`Number of time steps`.

### 8. Update the reference

`<case>/reference.csv` contains the errors of the default sweep for the committed case. If
a deliberate change to the solution, the problem file or the control file changes the
errors of a case, `--check` fails until you write a new reference.

To update the reference, do the following:

1. Check that the orders of convergence are still right.
2. Write the new reference:

   ```bash
   python3 run.py NS --write-reference      # runs the default sweep, then writes NS/reference.csv
   ```

   `--write-reference` refuses `--set`, `--P` and `--meshes`: it runs the default sweep
   with the control file as it is.

3. Update the numbers in this README that changed, as described in Maintaining the suite.

To write the reference from a GitHub run instead, which is faster, see Maintaining the
suite.

## Checking a change

Run the default sweep of each case that the change can affect, compared with its
reference, for example:

```bash
python3 run.py NS --check     # about 3.7 hours on one thread
python3 run.py MU --check     # about 1.6 hours on one thread
```

`run.py` fails if a run fails or if an error differs from `<case>/reference.csv` by more
than a relative 1e-3, which leaves room for round-off from other compilers and versions.
If a change to a case is intended, check that its orders are still those of the Results
section, and regenerate its reference (see step 8 and Maintaining the suite).

The workflow runs the same sweeps on GitHub: run it on the branch with the default
inputs (see Run on GitHub). The summary of the report job of each case gives the errors,
the orders of convergence between consecutive meshes and the result of the comparison.

## Run on GitHub

Actions > MMS convergence > Run workflow. Choose the case (or all), the polynomial
orders and the meshes (empty for the defaults of each case in `sweeps.json`) and,
optionally, changes to the control file, which apply to every selected case (e.g.
`Reynolds number = 100; Riemann solver = Roe` with case NS: MU, iNS and CAA have no Roe
solver). Each case and order runs in its own job, with 4 OpenMP threads, in parallel; a
job has a 6-hour limit, which mesh 32 at high P may exceed. A final job per case merges
them, writes the table of errors and orders and the result of the comparison to the job
summary, fails if a run has no result or, with `check`, if the comparison fails, and
uploads `errors.csv`, `convergence.png` and the control files, logs and problem files of
the runs. The longest job of the default sweeps is NS at P = 5, which runs meshes 4, 8 and
16: about 1.7 hours on one thread of the Xeon of step 6, less with the 4 threads of a job.
Every report job waits for all the run jobs, so to
get the results of one case sooner, run that case alone.

The workflow has run in this repository with the earlier defaults (P = 3 to 6 for every
case, and shorter runs of NS and MU), not yet with the current ones of NS and MU. If it
fails, run the cases locally (see Checking a change).

GitHub shows the Run workflow button only for workflows on the default branch. On
another branch, once the workflow has run in the repository, use the GitHub CLI:

```
gh workflow run mms.yml --ref <branch> -f case=NS -f P="2 3 4" -f meshes="4 8 16" -f set="Reynolds number = 100"
```

## Run locally

The step-by-step guide above shows how to install the Python packages, build the solver
and run the cases; steps 5 and 6 cover the control file, `--set`, skipped runs and
`--force`. In more detail, `run.py` generates `<case>/SETUP/ProblemFile.f90`, builds it
with the HORSES3D build settings (`COMPILER`, `ENABLE_THREADS`, ... from the environment
and `Solver/make.inc`), and runs every mesh and P with `<case>/control_template.control`,
filling in the mesh, the solution file and the order. Results go to `<case>/errors.csv`.
`run.py` exits with an error if a run fails and, with `--check`, if an error differs by
more than a relative 1e-3 from the row of the same mesh and P in `<case>/reference.csv`,
or if a run of the default sweep has no row there. Runs with `--set`, and meshes or
orders outside the default sweep, are not compared; the last lines of the output say how
many runs were.

The meshes are periodic cubes $[-1,1]^3$ with $N^3$ elements, made by the cartesian-box
generator of [horses3d-meshes](https://github.com/horses-framework/horses3d-meshes)
(Gmsh Python API). `run.py` downloads the script at a fixed commit into `MESH/`, or uses
`$HORSES3D_MESHES_DIR/cartesian-box/` if that variable points to a clone, and runs it
with `$GMSH_PYTHON` if set, as in the CI workflows. The meshes are kept in `MESH/` and
reused: after changing the generator, delete `MESH/` and run with `--force`, since the
skipped pairs do not depend on the meshes. No mesh files are kept in this repository.

## Files

* `generate.py`: manufactured solutions and equations of each case. The solutions are at
  full amplitude from t = 0. Except in CAA, the density (concentration in MU) varies and
  the velocity is neither divergence-free nor irrotational, so that the terms of the
  equations are active from the first step; in CAA the density perturbation is 0, since
  APE-4 does not evolve it, and the velocity perturbation is irrotational. The source
  term is the residual of the solution, emitted without symbolic simplification. The
  physical parameters are read from the solver at run time, except the Sutherland
  constants of NS and NSSA and the Spalart-Allmaras constants of NSSA, which must keep
  their defaults (see Assumptions).
* `ProblemFile.f90.in`: problem file template. It sets the initial condition, adds the
  source term and writes `mms_l2_error.dat` with the total and per-variable L2 errors,
  normalised by the mesh volume (integral of 1), and with `run.py --history K` the same
  errors every K time steps to `mms_history.dat`.
* `<case>/control_template.control`: control file of each case.
* `sweeps.json`: default orders and meshes of each case, used by `run.py` and the workflow.
* `<case>/reference.csv`: errors of the default sweep of the committed case, written by
  `run.py --write-reference`. Those of NS and MU come from local runs with gfortran
  (RELEASE, without OpenMP): NS with the solver of upstream master a035ac4d2, and MU
  with that of this branch merged with master 3c528503c, which includes
  [#429](https://github.com/horses-framework/horses3d/pull/429). Those of the other cases
  come from a workflow run with the solver of upstream master 6c750adef (gfortran 15.2,
  RELEASE). Maintaining the suite explains how to regenerate them.

## Results

Orders of convergence of the default sweeps at their final times, gfortran. Each cell
gives the order of the total error between the two meshes and, in brackets, the lowest
order of any single variable (CAA leaves out rho, which APE-4 does not evolve). The table
that `run.py` prints, and the job summary of each run, give the order of every variable.

NS, to t = 0.5, and MU, to t = 0.05:

| P | NS, meshes 4 to 8 | NS, meshes 8 to 16 | MU, meshes 4 to 8 |
|---|---|---|---|
| 2 | 2.50 (2.34) | 2.91 (2.75) | |
| 3 | 3.30 (2.89) | 3.30 (3.14) | 3.31 (3.29) |
| 4 | 5.10 (4.66) | 5.51 (5.32) | 4.06 (2.82) |
| 5 | 5.41 (4.71) | 5.17 (5.13) | 5.61 (5.09) |

The other cases, to t = 0.02, between meshes 8 and 16:

| P | Euler | NSSA | iNS | CAA |
|---|---|---|---|---|
| 3 | 3.68 (3.41) | 3.11 (3.07) | 3.82 (3.18) | 3.16 (3.13) |
| 4 | 4.59 (4.33) | 4.48 (4.09) | 4.83 (4.01) | 4.34 (4.29) |
| 5 | 5.67 (5.45) | 5.05 (5.00) | 5.68 (5.06) | 5.32 (5.17) |
| 6 | 6.91 (6.65) | 6.66 (6.12) | 6.98 (6.00) | 6.43 (6.37) |

* NS runs to t = 0.5 (1250 steps of 4e-4), MU to t = 0.05 (4000 steps of 1.25e-5), whose
  explicit time step is limited by Cahn-Hilliard, and the other cases to t = 0.02 (200
  steps of 1e-4). Doubling the NS time step changes the errors on mesh 16 at P = 2 to 4
  by at most 1.3e-7 (relative), so the errors are those of the spatial discretization.
* NS between meshes 8 and 16, at P = 3 and 5: the orders have settled. They change by
  at most 0.01 between t = 0.4 and 0.5.
* NS at P = 2 and 4, and between meshes 4 and 8: the orders haven't fully settled at
  t = 0.5. Between t = 0.4 and 0.5, the orders of the total error still change by up to
  0.07 between meshes 8 and 16 and by up to 0.12 between meshes 4 and 8, and the lowest
  order at P = 4 between meshes 4 and 8 (4.66) by 0.19. At P = 4, the error on mesh 4
  still grows at t = 0.5. Read these orders as close to, but not yet, their asymptotic
  values.
* MU isn't in the asymptotic regime at t = 0.05. Between t = 0.04 and 0.05, the order of
  its total error changes by -0.17, -0.06 and 0.00 at P = 3, 4 and 5, and the error of c
  on mesh 4 still grows: it is 1.9, 1.6 and 1.7 times larger at t = 0.05 than at
  t = 0.025. c converges slowest at P = 4 (2.82). The MU sweep checks that the errors of
  the multiphase solver don't change: its orders aren't convergence rates.
* MU runs only on meshes 4 and 8. Its time-step limit scales like $h^4$, so mesh 16
  needs a much smaller step, and with one step small enough for mesh 16 the MU sweep
  would take more than a day on one thread.
* The runs of Euler, NSSA, iNS and CAA are short, so their orders aren't asymptotic
  rates. The initial condition is exact at the nodes, where the error is measured, so the
  whole error is made during the run by the truncation error of the spatial operator at
  the nodes, which is the residual printed at iteration 0 of each log (maximum norm).
  Between meshes 8 and 16 its order is about P in CAA, between P - 0.7 and P + 0.4 in
  Euler, and between P - 1.6 and P + 0.2 in NSSA and iNS (lowest at even P, from BR1).
  The dissipation of the scheme damps part of this error during the run, faster on finer
  meshes, so the orders change with the final time and with the meshes.
* In Euler, NSSA, iNS and CAA, every variable converges at order P - 0.1 or higher
  between meshes 8 and 16. In iNS and MU the total is mostly the pressure error (in iNS
  at least 71% of the squared total on mesh 16, and in MU 95 to 97% on mesh 8), so
  the order of the total is the order of the pressure.
* One-off runs on finer meshes with the same final time, t = 0.02, give the orders below
  (CI does not run them). iNS at P = 5 and 6 and NSSA at P = 6 used half the time step.
  Most orders rise. In NSSA the odd P stay near P and the even P rise well above P, as
  expected from BR1. The iNS total falls at P = 5 and 6; at P = 6 the density error, of
  order about P, grows to a third of the squared total on mesh 32. In Euler at P = 6,
  halving the step changes the mesh-32 errors (about 4e-13) by at most 1.6e-4 relative.

| Case, meshes | P = 3 | P = 4 | P = 5 | P = 6 |
|---|---|---|---|---|
| Euler, 16-32 | 3.62 (3.53) | 5.04 (4.58) | 6.05 (5.63) | 6.89 (6.11) |
| NSSA, 16-32 | 3.18 (3.11) | 4.82 (4.56) | 5.14 (5.06) | 7.28 (6.79) |
| iNS, 16-32 | 3.85 (3.14) | 5.00 (4.06) | 5.55 (5.06) | 6.83 (6.11) |
| CAA, 16-32 | 3.32 (3.15) | 4.62 (4.54) | 6.04 (5.89) | 6.91 (6.80) |

* Runs five times longer (t = 0.1) give these orders of the total error between meshes 8
  and 16 for P = 3 to 6: NSSA 3.34, 5.29, 5.25, 7.33; CAA 4.36, 5.06, 6.02, 6.91. To run
  longer, raise `Number of time steps`.
* Halving the time step changes the errors at P = 6 on mesh 16 by at most 5.3e-5 (iNS),
  2.3e-7 (Euler), 7.4e-8 (CAA) and 6.5e-8 (NSSA), so they are errors of the spatial
  discretization.
* NS runs at Re = 10 and iNS with a viscosity of 0.01, so that the viscous terms are about
  a fifth of the momentum source; NSSA runs at Re = 100. Euler runs the defaults of
  `horses3d.ns` (Gauss nodes, standard volume integral, Roe flux), and NS the split form
  on Gauss-Lobatto nodes. The two MU fluids have different densities, viscosities and
  sound speeds, so that the mixture laws, which weight each property by the
  concentration, are exercised. CAA runs a base flow with $\rho_0 = 1.2$ and $c_0^2 = 1.5$.
* Not tested: Riemann solvers other than matrix dissipation and Roe in the compressible
  cases, and other than the exact one in iNS and MU; two-point fluxes other than
  Chandrasekar (NS) and Skew-symmetric 2 (iNS); BR2 and IP; gradient variables other than
  the state; Gauss nodes with viscous terms; CAA fluxes other than Lax-Friedrichs; the
  rotational part of the APE-4 velocity flux, since the CAA velocity perturbation is
  irrotational; time integrators other than RK3; non-periodic boundary conditions; meshes
  other than uniform Cartesian ones (all elements are equal cubes with the same
  orientation, so the metric terms are constant and diagonal), non-conforming meshes, and
  orders that differ between elements or directions (mortars, p-adaptation); LES, SVV and
  shock capturing; the Spalart-Allmaras wall and destruction terms and its negative branch;
  the clipping of c in MU (c stays in [0.1, 0.9]); gravity; non-uniform CAA base flows and
  the Lamb source; `horses3d.ch` alone; MPI.

## Assumptions

* NS and NSSA use the default Sutherland constants, so do not set `sutherland temperature`
  or `sutherland reference temperature`. NSSA uses the default Spalart-Allmaras constants;
  with no walls the wall distance is huge and only the production $c_{b1}\lvert\boldsymbol{\omega}\rvert\rho\theta$
  remains, so the field keeps $\lvert\boldsymbol{\omega}\rvert \gt 0$. CAA assumes a uniform base flow and no Lamb
  vector. Gravity is not included.
* The time steps of the control files are stable on the finest mesh at the highest P of
  each default sweep: P = 5 on mesh 16 in NS and P = 6 on mesh 16 in Euler, NSSA, iNS and
  CAA, where twice the step is still stable, and P = 5 on mesh 8 in MU. Higher orders or
  finer meshes may need a smaller `dt`, with more steps to keep the final time.
* In MU the explicit step is limited by Cahn-Hilliard: the limit scales like $h^4$, falls
  steeply with P and grows with the chemical characteristic time.
  [#429](https://github.com/horses-framework/horses3d/pull/429), which moved the BR1
  interface penalty of the Cahn-Hilliard equation from c to the chemical potential, made
  this limit 2 to 6 times smaller: on mesh 8 at P = 5, 2.5e-5 is stable and 5e-5
  diverges, against 1e-4 and 1.6e-4 before it. The MU time step, 1.25e-5, is stable
  before and after it.
* The MU sweep starts at P = 3: in short runs (t = 2e-4), the errors of the MU momentum
  and of c don't converge at P = 2 (orders between -0.1 and 0.6 between meshes 8 and 16).
* The error sums are rank-local, so run without MPI (OpenMP is fine).
* The runs are bitwise reproducible, from run to run and with 1 or 4 OpenMP threads.

## Maintaining the suite

### How a run works

`generate.py <case>` writes `<case>/SETUP/ProblemFile.f90` from `ProblemFile.f90.in`,
with two routines generated from the manufactured solution: `MMS_State` gives the
solution and `MMS_Source` its residual at a point and time. The problem file sets the
initial condition with `MMS_State`, returns `MMS_Source` as the user source term, and at
the end of the run writes `mms_l2_error.dat` with the number of elements, P, the number
of degrees of freedom, the volume, the L2 errors and the final time. With
`MMS_HISTORY_EVERY=K` in the environment, which `run.py --history K` sets, it also appends
the errors to `mms_history.dat` every K time steps. `run.py` builds it
into `<case>/SETUP/libproblemfile_<solver>.so`, which the solver loads from `./SETUP`,
runs the solver on each mesh and P in `<case>`, checks that file, and adds the errors to
`<case>/errors.csv`. The control file and log of each run are in `<case>/CONTROL/`.

The workflow (`.github/workflows/mms.yml`) has three jobs: `setup` reads the case list,
the orders and the meshes; `run` runs one case and P per job, with `--check` unless
turned off; `report` merges the `errors.csv` of the run jobs of a case with
`run.py --merge`, compares them with the reference if the check is on, and plots them.

### Changing a case or the defaults

The control files, `sweeps.json` and the manufactured solutions of `generate.py` define
the cases. After changing one of them on purpose:

1. Regenerate the reference from a default sweep with the committed control file. On
   GitHub, run the case with the check off, download the merged errors and write them:

   ```
   gh workflow run mms.yml --ref <branch> -f case=MU -f check=false
   gh run download <run id> -n mms-MU -D /tmp/mms-MU
   python3 run.py MU --merge /tmp/mms-MU/errors.csv --write-reference
   ```

   Locally, `python3 run.py MU --write-reference` runs the default sweep and writes
   `MU/reference.csv` from it. `--write-reference` refuses runs with `--set`, with other
   orders or meshes than those of `sweeps.json`, or with missing pairs.
2. Measure again the numbers of the Results section that change: the orders (job
   summary), whether they still change with the final time (`--history`, see step 7),
   the stability margin (twice `dt` with half the steps, at the highest P on the finest
   mesh of the sweep) and the effect of halving `dt`, with
   `--set "dt = ...; Number of time steps = ..."`. The user manual page
   (`doc/pages/user_manual/s-verification.md`) quotes some of them too.
3. Copy the NS and MU files to horses3d-gpu (see below).

### Adding a case

1. In `generate.py`, write a function that returns the variables of the solver, the
   residual of each equation, the Fortran names of the variables (`IRHO`, ...) and the
   solver parameters it uses, as Fortran expressions of the arguments of the problem-file
   routines. Add it to `CASES` with the solver and the names of the variables in the
   order in which the solver stores them, and add the solver to `MACROS` if it is new.
2. Write `<case>/control_template.control`. `run.py` fills `{MESH_FILE}`,
   `{SOLUTION_FILE}` and `{P}`. Give `dt` and `Number of time steps`, keep every key
   before the first `#define`, and make the six boundaries periodic: `Left`, `Right`,
   `Bottom`, `Top`, `Back` and `Front`, as the mesh generator names them.
3. Run it, check that twice the time step is stable, regenerate its reference, and add
   it to the `options` and to the `all` list of `.github/workflows/mms.yml`, to the
   tables of this file and of `doc/pages/user_manual/s-verification.md` and, if it needs
   other orders or meshes, to `sweeps.json`.

### Pitfalls

* The problem file is a separate library with its own copies of the solver's modules,
  which are never initialised: read the solver parameters from the arguments of the
  problem-file routines (`thermodynamics_`, `dimensionless_`, `refValues_`, `multiphase_`,
  `Qbase`), never from module variables.
* `ProblemFile.f90.in` copies the interfaces of the problem-file routines from
  `Solver/src/libs/problemfile/ProblemFile.f90`; change it when they change.
* HORSES3D ignores the keys it does not read, and some defaults change the scheme:
  without `Riemann solver`, iNS and MU use the central flux although the log says
  `Exact`, and without `Penalty parameter` MU has no BR1 interface penalty (the log
  shows `Penalty parameter: 0.000`).
* The CAA case sets `Riemann solver = lax-friedrichs`, the default of `horses3d.caa`
  since [#440](https://github.com/horses-framework/horses3d/pull/440). #440 removed the
  vector-split (the default before it), exact-average and exact-jump solvers, which left
  out the base-flow terms of the face flux
  ([#422](https://github.com/horses-framework/horses3d/issues/422)), and added `exact`,
  `exact-heterogeneous` and `exact-supersonic`, which the suite doesn't test.
* `--merge` takes the rows of the last build of each file and checks that their `dt` and
  final time are those of the control file with `--set`, but not that the files come from
  the same case or the same other keys.

### horses3d-gpu

The suite is also in horses3d-gpu, for NS and MU. `generate.py`, `run.py`, `plot.py`,
`ProblemFile.f90.in`, `sweeps.json`, `.gitignore`, the NS and MU control files and the NS
reference are the same files in both repositories: change them in both, and copy the
references from here. Only this README, `doc/pages/user_manual/s-verification.md`,
`mms.yml` and, for now, `MU/reference.csv` differ. In horses3d-gpu, the solver is built
without OpenMP, which isn't maintained there, and the workflow runs each mesh and order
in its own job. Its MU reference is that of before
[#429](https://github.com/horses-framework/horses3d/pull/429), since its multiphase
solver doesn't have that change yet: copy `MU/reference.csv` when it does.
