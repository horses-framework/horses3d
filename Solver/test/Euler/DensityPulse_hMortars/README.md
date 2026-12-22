# Density pulse through h-mortars (Euler)

Verification test for 2:1 non-conforming (hanging-node) interfaces with the Euler equations. A Gaussian
density pulse is advected diagonally with uniform velocity and pressure, crosses the mortar planes, and is
compared against the exact solution after one period. Total mass is checked at the end. All runs use
**Gauss nodes**. [Appendix A](#appendix-a-gauss-vs-gauss-lobatto-nodes) compares them with Gauss-Lobatto
nodes and explains the choice.

## 1. Mesh

`MESH/BAND_mesh.h5` (HOPR, from `horses3d-meshes/cartesian-band-hanging-nodes/`), 55,022 linear hexahedra,
domain $[-3,3]\times[-3,3]\times[0,1]$, periodic in all directions.

| level | element size $(h_x, h_y, h_z)$ | region | elements |
|---|---|---|---|
| fine | $0.0366 \times 0.0375 \times 0.25$ | $\vert y \vert < 1.5$ | 52,480 |
| middle | $0.0732 \times 0.075 \times 0.5$ | $1.5 < \vert y \vert < 1.9$ | 1,968 |
| coarse | $0.146 \times 0.15 \times 1$ | $\vert y \vert > 1.9$ | 574 |

Each level spans the whole $x$ and $z$ range, so **every mortar face lies on a plane $y = \pm 1.5$ or
$y = \pm 1.9$**, and the refinement changes by 2:1 in all three directions across each plane.

Element local axes in this mesh are $\xi_1 = x$, $\xi_2 = z$, $\xi_3 = -y$ (node order in the file, mapped by
`HOPR2HORSESCornerMap` in `Solver/src/libs/mesh/Read_HDF5Mesh_HOPR.f90`). Consequences for anisotropic orders:

- `Polynomial order i` acts on $x$, `Polynomial order j` on $z$, `Polynomial order k` on $y$.
- The mortar faces are normal to $y$, so their two face orders come from `i` and `j`. Only a case with
  `j` (or `i`) different from the others produces anisotropic mortar faces. `k = 1` does not.

The control case (section 5.2) uses `MESH/cartesian_box_41_40_1.msh`: a uniform Cartesian Gmsh mesh with
$41 \times 40 \times 1$ elements of the coarse-band size, $h = 0.146 \times 0.15 \times 1$, over the same domain,
periodic in all directions. It is not stored in the repository; generate it with the `cartesian-box` script of
horses3d-meshes (section 7).

## 2. Exact solution

Uniform velocity $(u_0, v_0, w_0) = (1, 1, 0)$ and uniform pressure $p_0$, with any density field, is an
exact solution of the Euler equations (a pure contact wave). The density is a periodic Gaussian:

$$
\rho(x,y,t) = 1 + \exp\left(-\frac{X^2 + Y^2}{\sigma^2}\right), \qquad \sigma = 0.5
$$

$$
X = \mathrm{mod}(x - u_0 t + 3,\ 6) - 3, \qquad Y = \mathrm{mod}(y - v_0 t + 3,\ 6) - 3
$$

Only the nearest periodic image is kept: half a period away the Gaussian is $e^{-36} \approx 2\cdot 10^{-16}$.

The background pressure follows the control-file Mach number, $p_0 = 1/(\gamma M^2)$, with $M = 0.5$:

- background sound speed $c = 2$ ($\rho = 1$), and $c \approx 1.41$ at the pulse peak ($\rho = 2$);
- the face-normal Mach number, which is what the Roe solver sees, is at most $0.5$ in the background and
  $0.71$ at the peak, so no face sees a sonic point;
- the Mach number based on $\vert \mathbf{u} \vert = \sqrt{2}$ reaches $1.0$ at the peak, which is harmless
  for an exact contact solution.

The same function, `evalSolution(x, y, t, p0, gamma)` in `SETUP/ProblemFile.f90`, sets the initial condition and
the reference in `UserDefinedFinalize`.

### Trajectory

The pulse starts at the origin and returns to it at $t = 6$. Over this period its centre crosses each of the four
mortar planes once:

- fine → coarse: $y = 1.5$ at $t = 1.5$, then $y = 1.9$ at $t = 1.9$;
- it wraps at $y = 3$ ($t = 3$);
- coarse → fine: $y = -1.9$ at $t = 4.1$, then $y = -1.5$ at $t = 4.5$.

The pulse half-width is about 1, so its front reaches each plane $0.5$ to $1$ time units before its centre.

## 3. Numerical setup

| item | value |
|---|---|
| equations | Euler (`horses3d.ns`, `Flow equations = "Euler"`) |
| nodes | Gauss |
| Riemann solver | Roe |
| time integrator | RK3 (default explicit method) |
| time step | `cfl = 0.3`, computed each step by `MaxTimeStep` |
| final time | 6 (one period) |

For these Cartesian elements the CFL condition used by HORSES reduces to

$$
\Delta t \approx \frac{\mathrm{CFL}\ \Delta\xi_{\min}(N)}{2\left(\dfrac{\vert u_0 \vert + c}{h_x} + \dfrac{\vert v_0 \vert + c}{h_y} + \dfrac{c}{h_z}\right)}
$$

where $\Delta\xi_{\min}(N)$ is the smallest gap between Gauss nodes on $[-1,1]$. The limit is set by the
background state ($c = 2$) in the smallest elements, so $\Delta t$ is effectively constant during a run. The
final step is clipped to land exactly on $t = 6$.

A CFL-based $\Delta t$ was chosen over one fixed $\Delta t$ for all orders, which would make the low orders
much more expensive. The time error is negligible (section 5.5).

## 4. What is measured

At the end of the run `UserDefinedFinalize` prints:

```
 Error in L2 norm (density): ...
 Error in L2 norm (rho, rhou, rhov, rhow, rhoE): ...
 Total mass: initial = ..., final = ...
 Total mass relative drift: ...
```

- **L2 error** of each conservative variable against the exact solution, with the nodal quadrature:

$$
e_m = \left( \sum_{\mathrm{elements}} \sum_{i,j,k} w_i w_j w_k J_{ijk} \left( q_m^{\mathrm{exact}}(\mathbf{x}_{ijk}, t) - q_{m,ijk} \right)^2 \right)^{1/2}
$$

- **Total mass** $\sum w_i w_j w_k J_{ijk} \rho_{ijk}$, the discrete quantity DG conserves, at the initial
  condition and at the end (reduced over MPI ranks). With periodic boundaries the drift must be at round-off
  level. A drift of $10^{-10}$ or more points to a non-conservative mortar flux.
- The ProblemFile detects the node type from the mesh and uses the matching quadrature weights $w$.
- Only initial and final mass are reported, not a history. The `momentum` volume monitor (existing, no code
  needed) gives a history of $\int \rho \mathbf{u}\, dV$, which is also conserved here.

`UserDefinedFinalize` runs before the final solution is saved, so a failed check (`error stop 99`) loses the
final `.hsol` file. That is why the reference check is skipped for runs without a reference.

In every run below, the errors in $\rho u$, $\rho v$ and $\rho E$ equal $e_\rho$ to at least 8 digits, and
$e_{\rho w} \le 10^{-12}$: velocity and pressure stay uniform, and the whole error is in the transported density.

## 5. Results

### 5.1 p-convergence on the hanging-node mesh

Control files `DensityPulse_hMortars_conv_gauss_p{1..4}.control` (autosave every 0.1, every 0.25 for $N = 4$),
slurm files `srun_conv_gauss_p{1..4}.sh` (one job per order). There is no reference value; the check is skipped.

| $N$ | $\Delta t$ | steps | MPI ranks | solver time | $e_\rho$ | $e_\rho(N-1) / e_\rho(N)$ | mass drift |
|---|---|---|---|---|---|---|---|
| 1 | 1.019e-3 | 5940 | 15 | 2449 s | 1.3737411494217313e-02 | – | 2.5e-15 |
| 2 | 6.835e-4 | 8820 | 15 | 7443 s | 1.3788125248582182e-04 | 100 | 1.7e-14 |
| 3 | 4.598e-4 | 13080 | 20 | 16885 s | 6.8946333642855292e-06 | 20 | 3.9e-14 |
| 4 | 3.245e-4 | 18504 | 48 | 19248 s | 2.7359595799172122e-07 | 25 | 2.0e-14 |

### 5.2 Control: uniform coarse mesh (no hanging nodes)

The same flow on the conforming uniform mesh with the coarse-band element size separates the error that the
coarse band produces by itself from any error added by the mortars. The hanging-node mesh is finer almost
everywhere, so with correct mortars it should be at least as accurate.

Control files `DensityPulse_hMortars_uniform_coarse_gauss_p{1..4}.control` (autosave every 0.1), all four
orders in one job with `srun_uniform_coarse_gauss.sh` (16 ranks).

| $N$ | $\Delta t$ | steps | solver time | $e_\rho$ uniform coarse | $e_\rho$ hanging nodes | hanging / uniform | mass drift (uniform) |
|---|---|---|---|---|---|---|---|
| 1 | 4.075e-3 | 1500 | 42 s | 3.3668141305502317e-02 | 1.374e-02 | 0.41 | 2.1e-15 |
| 2 | 2.734e-3 | 2220 | 99 s | 4.6990829877978439e-04 | 1.379e-04 | 0.29 | 5.2e-15 |
| 3 | 1.839e-3 | 3300 | 203 s | 1.6001156605347371e-05 | 6.895e-06 | 0.43 | 2.3e-15 |
| 4 | 1.298e-3 | 4680 | 463 s | 7.2273763130014984e-07 | 2.736e-07 | 0.38 | 2.1e-14 |

(The solver times of the uniform runs are the wall-clock time per order of the slurm job.)

### 5.3 Error vs polynomial order

Best approximation ($L^2$ projection) of the pulse onto tensor polynomials of order $N$, for reference. It is a
lower bound for any single snapshot, not an accumulated error:

| $N$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| coarse ($h = 0.146$) | 5.0e-3 | 2.8e-4 | 1.4e-5 | 6.2e-7 | 2.5e-8 | 9.7e-10 |
| fine ($h = 0.037$) | 3.1e-4 | 4.4e-6 | 5.4e-8 | 6.1e-10 | 6.3e-12 | 6.0e-14 |

![Density L2 error at t = 6 vs polynomial order on the hanging-node and uniform coarse meshes, with the best approximation on coarse elements](error_vs_p_gauss.png)

- **Exponential convergence.** From $N = 2$ on, both meshes lose a roughly constant factor per order: 20 and 25
  on the hanging-node mesh, 29 and 22 on the uniform mesh, against 20 and 22 for the best approximation. The
  first step ($N = 1 \to 2$) is larger on both meshes because $N = 1$ is badly under-resolved on the coarse
  elements.
- **Close to optimal.** On the uniform mesh, $e_\rho$ is $1.16$ to $1.17$ times the coarse best approximation at
  $N = 3$ and $4$ ($1.7$ at $N = 2$, $6.7$ at $N = 1$).
- **The mortars add no visible error.** The hanging-node mesh is more accurate than the all-coarse mesh at every
  $N$ (ratio 0.29 to 0.43), with no trend in $N$.
- **Mass** is conserved to $4\cdot 10^{-14}$ or better in every run.

### 5.4 Error vs time

![Density L2 error vs time, N = 3 and 4, on the hanging-node and uniform coarse meshes](error_vs_time_gauss.png)

*How to read the figure:*

- Grey lines: the pulse centre crosses $y = 1.5$ and $1.9$ (fine → coarse).
- Black lines: it crosses $y = -1.9$ and $-1.5$ (coarse → fine).
- The hanging-node runs were saved every 0.1 ($N = 3$, sampled every 0.5 outside $t = 3.3$ to $4.7$) and every
  0.25 ($N = 4$).

| $t$ | 1.0 | 2.0 | 3.0 | 3.5 | 4.0 | 4.5 | 5.0 | 6.0 |
|---|---|---|---|---|---|---|---|---|
| uniform, $N = 3$ | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.60e-5 |
| hanging, $N = 3$ | 9.5e-7 | 1.20e-5 | 1.58e-5 | 1.56e-5 | 1.36e-5 | 8.8e-6 | 7.0e-6 | 6.9e-6 |
| uniform, $N = 4$ | 6.9e-7 | 7.0e-7 | 7.0e-7 | 7.0e-7 | 7.1e-7 | 7.1e-7 | 7.1e-7 | 7.2e-7 |
| hanging, $N = 4$ | 2.2e-8 | 5.0e-7 | 6.9e-7 | 6.7e-7 | 5.7e-7 | 3.5e-7 | 2.8e-7 | 2.7e-7 |

- **Uniform coarse mesh:** the error is reached within the first $0.1$ to $0.5$ time units and then stays flat.
  It is the cost of representing the pulse on coarse elements, not an accumulating error.
- **Fine → coarse:** while the pulse enters the coarse band, the hanging-node error rises to the uniform-coarse
  level and stays there while the pulse is in the coarse band.
- **Coarse → fine:** while the pulse leaves the coarse band, the error falls smoothly, with no step at the mortar
  planes, and ends below the uniform-coarse level. Part of the coarse representation error goes away once the
  pulse is back on finer elements.
- **Mass** is constant to $6\cdot 10^{-15}$ relative in every saved snapshot ($N = 4$).

### 5.5 Time error

`DensityPulse_hMortars_conv_gauss_p4_cfl015.control` (`srun_conv_gauss_p4_cfl015.sh`) repeats the $N = 4$
hanging-node run with half the CFL number:

| `cfl` | $\Delta t$ | steps | $e_\rho$ | mass drift |
|---|---|---|---|---|
| 0.3 | 3.245e-4 | 18504 | 2.7359595799172122e-07 | 2.0e-14 |
| 0.15 | 1.622e-4 | 36986 | 2.7356307362979584e-07 | 1.4e-14 |

The two errors differ by $3.3\cdot 10^{-11}$, $1.2\cdot 10^{-4}$ of $e_\rho$. For a third-order scheme this puts the
time error at `cfl = 0.3` at about $3.8\cdot 10^{-11}$, so every error in section 5 is spatial. $N = 4$ has the
smallest spatial error, so the lower orders are even less affected.

## 6. CI cases

Short regression cases with Gauss nodes: 10 steps of $\Delta t = 10^{-6}$ from the initial condition. The
reference is the density L2 error, selected in `UserDefinedFinalize` when `iter == 10` by the polynomial order,
and checked with a relative tolerance of $10^{-6}$. Any other run has no reference and skips the check.

The tolerance is looser than the $10^{-8}$ of the Navier-Stokes test because these errors are tiny: at $N = 3$,
$e_\rho \approx 2.8\cdot 10^{-10}$ after $t = 10^{-5}$. Round-off in the solution then moves them by about $10^{-8}$
relative from one compiler to another: GitHub's gfortran RELEASE build gave $N = 3$ at $1.16\cdot 10^{-8}$ from the
cluster reference. The two physically identical $N = 3$ and $(3,1,3)$ cases differ by $2.1\cdot 10^{-8}$.

| control file | order | CI step | workflow | reference $e_\rho$ |
|---|---|---|---|---|
| `DensityPulse_hMortars_p1.control` | 1 | Run DensityPulse_hMortars p=1 | `CI_sequential 2.yml` (HDF5 jobs) | 6.5458743000003736e-07 |
| `DensityPulse_hMortars_p3.control` | 3 | Run DensityPulse_hMortars p=3 | `CI_parallel.yml`, 4 ranks | 2.7691002400110950e-10 |
| `DensityPulse_hMortars_p313.control` | $(3,1,3)$ | Run DensityPulse_hMortars p=(3,1,3) | `CI_parallel.yml`, 4 ranks | 2.7691001820625669e-10 |
| `DensityPulse_hMortars_p3_rotated.control` | 3 | Run DensityPulse_hMortars p=3 rotated small elements | `CI_parallel.yml`, 4 ranks | same as $N = 3$ |
| `DensityPulse_hMortars_p313_rotated.control` | $(3,1,3)$ | Run DensityPulse_hMortars p=(3,1,3) rotated small elements | `CI_parallel.yml`, 4 ranks | same as $(3,1,3)$ |
| `DensityPulse_hMortars_p2_sheared.control` | 2 | Run DensityPulse_hMortars p=2 sheared mesh | `CI_parallel.yml`, 4 ranks | 1.0919898388234137e-08 |
| `DensityPulse_hMortars_p1_mlrk3_unsupported.control` | 1 | Run DensityPulse_hMortars ML-RK3 (must stop) | `CI_parallel.yml`, 4 ranks | must stop |
| `DensityPulse_hMortars_p1_numjac_unsupported.control` | 1 | Run DensityPulse_hMortars numerical Jacobian (must stop) | `CI_parallel.yml`, 4 ranks | must stop |

- **The anisotropic case** puts order 1 in $z$ (`Polynomial order j = 1`, see section 1), so the $y$-normal mortar
  faces have orders $(3,1)$. The pulse does not depend on $z$, so its error matches the isotropic $N = 3$ case
  to $2\cdot 10^{-8}$ relative.
- **How the references were obtained:** `srun_ci_references.sh` on the cluster (gcc 11.2, OpenMPI 4.1.6),
  with the same rank counts as the CI. A local sequential run (gfortran 15) gave the $N = 1$ value to
  $2\cdot 10^{-14}$ relative.

- **Rotated small elements:** `rotate_slave_elements.py` (needs `h5py` and `numpy`) writes
  `MESH/BAND_mesh_rotated.h5`, in which the local numbering of every small element (an element with a slave
  mortar side) is rotated by 90 degrees about its local $\eta$ axis. The geometry is unchanged, so the
  references of the $N = 3$ and $(3,1,3)$ cases apply (the rotation keeps the order 1 in $\eta$), but the small
  mortar faces are rotated with respect to the big faces and the small element side is not the opposite local
  side of the big one. This checks the slave side lookup, the small face rotation and geometry, and the MPI
  rotation data.
- **Sheared mesh:** `shear_mesh.py` (needs `h5py`) writes `MESH/BAND_mesh_sheared.h5`, with
  $x' = x + 0.25\,z$. The big mortar faces (normal $y$) become parallelograms that are both stretched (aspect
  ratio about 7) and skewed (about 14 degrees off orthogonal), which checks that the position and rotation of
  the small faces are found for any parallelogram. The $z$ periodic pair no longer matches, so `top` and
  `bottom` are free-slip walls; the pulse moves in $x$ and $y$ only, so it is still the exact solution. The
  reference is the local result (gfortran 15, 4 ranks); the sequential run gives it to $10^{-15}$ relative,
  and $N = 2$ on the original mesh to $3\cdot 10^{-8}$ relative. It is the only $N = 2$ reference.
- **Unsupported features:** ML-RK3 and the numerical Jacobian are not available with h-mortars yet: these cases
  check that the run stops with a clear message.

## 7. How to run

```bash
cd Solver/test/Euler/DensityPulse_hMortars/SETUP
make MODE=RELEASE COMPILER=gfortran COMM=PARALLEL WITH_HDF5=YES
```

```bash
cd Solver/test/Euler/DensityPulse_hMortars
mkdir -p MESH && ln -sf "$HORSES3D_MESHES_DIR/cartesian-band-hanging-nodes/BAND_mesh.h5" MESH/
```

```bash
sbatch srun_conv_gauss_p3.sh
```

```bash
sbatch srun_uniform_coarse_gauss.sh
```

For the uniform coarse mesh (needs the Gmsh Python API, `pip install gmsh`):

```bash
python3 $HORSES3D_MESHES_DIR/cartesian-box/generate_cartesian_box_mesh.py 41 40 1 -o MESH/cartesian_box_41_40_1.msh
```

Its default extent, $[-3,3]\times[-3,3]\times[0,1]$, is the domain of this test; its boundary names (`Left`/`Right`,
`Bottom`/`Top`, `Back`/`Front`) form the same periodic pairs as in the control files.

Build sequentially (no `make -j`). The solver must be built with HDF5 to read the hanging-node mesh; the uniform
mesh is a Gmsh file and needs no HDF5.

Slurm files (submit from this directory; they run `./horses3d.ns`, the link created by `configure`, and load the
modules of the cluster where the study was run, so adapt the `module` lines to your machine):

| file | runs |
|---|---|
| `srun_conv_gauss_p{1..4}.sh` | p-convergence on the hanging-node mesh, one order per job |
| `srun_conv_gauss_p4_cfl015.sh` | time-error check, $N = 4$ with `cfl = 0.15` |
| `srun_uniform_coarse_gauss.sh` | uniform coarse mesh, $N = 1$ to $4$ in one job |
| `srun_ci_references.sh` | the three CI cases, to regenerate their reference values |

---

## Appendix A: Gauss vs Gauss-Lobatto nodes

The same study was first run with Gauss-Lobatto nodes, the usual DGSEM choice. On the hanging-node mesh
the results were worse than on the all-coarse mesh from $N = 3$, which led to the switch to Gauss nodes.

Gauss-Lobatto files, in `GaussLobattoRuns/` (same settings apart from the nodes):

- `DensityPulse_hMortars_conv_p{1..4}.control` (hanging nodes; only $N = 3$ was autosaved, every 0.5);
- `DensityPulse_hMortars_uniform_coarse_p{1..4}.control` (uniform coarse, autosave every 0.1);
- `srun_uniform_coarse.sh` (uniform coarse, $N = 1$ to $4$ in one job).

The paths inside these files are relative to the `DensityPulse_hMortars` directory, so run them from there,
e.g. `sbatch GaussLobattoRuns/srun_uniform_coarse.sh` or
`mpiexec -n 20 ./horses3d.ns GaussLobattoRuns/DensityPulse_hMortars_conv_p3.control`.

### A.1 Final errors

| $N$ | Gauss, hanging | Gauss, uniform | hanging / uniform | Gauss-Lobatto, hanging | Gauss-Lobatto, uniform | hanging / uniform |
|---|---|---|---|---|---|---|
| 1 | 1.374e-2 | 3.367e-2 | 0.41 | 1.727e-1 | 2.967e-1 | 0.58 |
| 2 | 1.379e-4 | 4.699e-4 | 0.29 | 1.800e-3 | 5.158e-3 | 0.35 |
| 3 | 6.895e-6 | 1.600e-5 | 0.43 | 1.834e-4 | 7.812e-5 | **2.35** |
| 4 | 2.736e-7 | 7.227e-7 | 0.38 | 5.391e-6 | 2.894e-6 | **1.86** |

Gauss-Lobatto runs: hanging nodes 1424 s ($N = 1$, 15 ranks) to 23227 s ($N = 4$, 48 ranks); mass drift at most
$4\cdot 10^{-14}$ on both meshes.

![Density L2 error at t = 6 vs polynomial order, Gauss and Gauss-Lobatto on the hanging-node and uniform coarse meshes, with the best approximation on coarse elements](error_vs_p.png)

- **On the uniform mesh, Gauss-Lobatto is 4 to 11 times less accurate than Gauss** ($N = 1$ to $4$). This is a
  property of Gauss-Lobatto collocation, not related to the mortars. Both converge exponentially.
- **On the hanging-node mesh, Gauss-Lobatto is worse than all-coarse at $N = 3$ (2.35×) and $N = 4$ (1.86×).**
  With Gauss nodes the hanging-node mesh is better than all-coarse at every $N$.
- The Gauss-Lobatto excess falls about 36× from $N = 3$ to $4$, at least as fast as the uniform error (27×), so
  there is no sign that it converges more slowly.

### A.2 Error vs time, $N = 3$

![Density L2 error vs time, N = 3, Gauss and Gauss-Lobatto on the hanging-node and uniform coarse meshes](error_vs_time_p3.png)

*How to read the figure:* grey lines mark the fine → coarse crossings of the pulse centre, black lines the
coarse → fine crossings (section 2). The Gauss-Lobatto hanging-node run was saved every 0.5 only.

| $t$ | 1.0 | 2.0 | 3.0 | 3.5 | 4.0 | 4.5 | 5.0 | 6.0 |
|---|---|---|---|---|---|---|---|---|
| Gauss, uniform | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.59e-5 | 1.60e-5 |
| Gauss, hanging | 9.5e-7 | 1.20e-5 | 1.58e-5 | 1.56e-5 | 1.36e-5 | 8.8e-6 | 7.0e-6 | 6.9e-6 |
| Gauss-Lobatto, uniform | 7.10e-5 | 7.14e-5 | 7.25e-5 | 7.32e-5 | 7.40e-5 | 7.49e-5 | 7.59e-5 | 7.81e-5 |
| Gauss-Lobatto, hanging | 4.5e-6 | 6.35e-5 | 7.06e-5 | 7.64e-5 | 1.70e-4 | 2.05e-4 | 1.87e-4 | 1.83e-4 |

- **Fine → coarse:** with both node types the hanging-node error rises to the uniform-coarse level of the same
  node type.
- **Coarse → fine:** with Gauss nodes the error falls; with Gauss-Lobatto it nearly triples (from
  $7.6\cdot 10^{-5}$ to $2.05\cdot 10^{-4}$) and stays there. The excess appears only in this direction.
- **Not hidden coarse error.** The nodal norm could hide error between the nodes of the coarse elements, which
  would become visible once the pulse reaches finer elements. The true continuous error of the Gauss-Lobatto
  uniform-coarse solution (12-point Gauss quadrature per direction) is $4.7$ to $5.7\cdot 10^{-5}$, below its
  nodal-norm error, so this does not explain the jump.

### A.3 Suspected mechanism (unproven)

On a mortar face, the big element's surface term is the small faces' quadrature of $\int F^* \ell_i$, divided by
the diagonal mass $w_i$ (`small2big` in `InterpolationMatrix_Construct`). A conforming face uses the collocated
$w_i F^*_i$ instead.

- **With Gauss-Lobatto nodes the two differ in the highest mode $N$.** The interpolate-then-project round trip
  returns modes $0$ to $N-1$ exactly and changes mode $N$ by about 55%. In coarse → fine flow this enters the
  outflow flux of the upstream coarse element.
- **With Gauss nodes the round trip is exact**, because the $(N+1)$-point Gauss rule integrates degree $2N+1$.
- **This is not a coding error.** The projection is $P = M^{-1} P_{b2s}^T M_s$ with the diagonal masses of the
  scheme: the M-compatible choice, which makes the mortar conservative and is believed to be the condition for
  entropy-stable Gauss-Lobatto mortars. Using exact mass matrices instead would make the round trip exact and
  stay conservative, but would give up that structure.
- **p-nonconforming faces** (different orders on the two sides) show the same top-mode distortion (57–67%) with
  Gauss-Lobatto nodes.

The Gauss results are consistent with this mechanism but do not prove it, since Gauss nodes also change the rest
of the scheme. The direct test would be Gauss-Lobatto with exact mass matrices in the mortar projection.
