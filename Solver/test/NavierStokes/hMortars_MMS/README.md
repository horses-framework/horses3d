# Manufactured solution through h-mortars (Navier-Stokes)

Verification test for 2:1 non-conforming (hanging-node) interfaces with the compressible Navier-Stokes equations.
A manufactured travelling wave, smooth and non-zero everywhere, is solved on a mesh with three refinement levels,
so every mortar face is active at all times. The error in each conservative variable is compared against the
exact solution, and against the same run on a conforming mesh with the coarse element size. All runs use
**Gauss nodes** (see `Euler/DensityPulse_hMortars`, appendix A, for the comparison with Gauss-Lobatto nodes).

## 1. Mesh

`MESH/BAND_mesh.h5` (HOPR, from `horses3d-meshes/cartesian-band-hanging-nodes/`), 55,022 linear hexahedra,
domain $[-3,3]\times[-3,3]\times[0,1]$, periodic in all directions.

| level | element size $(h_x, h_y, h_z)$ | region | elements |
|---|---|---|---|
| fine | $0.0366 \times 0.0375 \times 0.25$ | $\vert y \vert < 1.5$ | 52,480 |
| middle | $0.0732 \times 0.075 \times 0.5$ | $1.5 < \vert y \vert < 1.9$ | 1,968 |
| coarse | $0.146 \times 0.15 \times 1$ | $\vert y \vert > 1.9$ | 574 |

- **Mortar faces:** every mortar face lies on a plane $y = \pm 1.5$ or $y = \pm 1.9$.
- **Area of the coarse band:** it covers $2.2/6 = 37\%$ of the domain.
- **Local axes:** $\xi_1 = x$, $\xi_2 = z$, $\xi_3 = -y$, so `Polynomial order j` acts on $z$ and `k` on $y$.
- **Control mesh:** `MESH/cartesian_box_41_40_1.msh`, a uniform Gmsh mesh with $41 \times 40 \times 1$ elements of the
  coarse-band size over the same domain. It is generated with the `cartesian-box` script of horses3d-meshes
  (section 7) and is not stored in the repository.

## 2. Manufactured solution

A travelling wave in the phase $\phi = k_x x + k_y y + k_z z - t$, with $k_x = k_y = 2\pi/6$ and $k_z = 0$:

$$
\rho = 3 + \sin\phi, \qquad u = \cos\phi, \qquad v = \sin\phi, \qquad w = \cos\phi
$$

$$
E = \frac{1}{\gamma(\gamma - 1) M^2} + \frac{u^2 + v^2 + w^2}{2}
$$

- **Bounded for all times:** $2 \le \rho \le 4$.
- **Uniform temperature:** the energy gives $p = \rho/(\gamma M^2)$, i.e. a uniform dimensionless temperature
  $T = 1$. Sutherland's law then gives exactly the constant viscosity $1/Re$, and the heat flux vanishes.
- **Source term:** derived with SymPy in `NavierStokes_MMS_hMortars.ipynb`, whose last cell prints the Fortran code
  of `UserDefinedSourceTermNS`.
- **Independent check of the source term:** $\partial_t Q + \nabla\cdot(F_{inv} - F_{visc}) - S$ was evaluated with
  4th-order finite differences of the HORSES fluxes (Sutherland viscosity, Fourier heat flux) at random points
  up to $t = 10$.
  - The residual is at most $5.5\cdot 10^{-12}$ relative.
  - With the viscosity in $S$ doubled, it rises to $10^{-5}$ to $10^{-3}$, so the check detects errors.
- **Same function everywhere:** `evalManufacturedSolution` in `SETUP/ProblemFile.f90` sets the initial condition
  and the reference in `UserDefinedFinalize`.

## 3. Numerical setup

| item | value |
|---|---|
| equations | Navier-Stokes (`horses3d.ns`, `Flow equations = "NS"`) |
| nodes | Gauss |
| inviscid flux / viscous discretization | Roe / BR1 |
| Mach, Reynolds numbers | 0.3, 1600 |
| time integrator | RK3 (default explicit method) |
| time step | `cfl = dcfl = 0.3`, computed each step by `MaxTimeStep` |
| final time | 1 |

At Mach 0.3 the sound speed is $c = 1/M = 3.33$, which sets the time step in the smallest elements.

## 4. What is measured

`UserDefinedFinalize` prints

```
 Error in L2 norm (rho, rhou, rhov, rhow, rhoE): ...
```

the L2 error of each conservative variable against the exact solution, with the nodal (Gauss) quadrature. The
variables are reported separately because $\rho E \approx 24\rho$: a summed norm would be almost only the
energy error. The ProblemFile detects the node type from the mesh and uses the matching quadrature weights.

`UserDefinedFinalize` runs before the final solution is saved, so a failed check (`error stop 99`) loses the
final `.hsol` file. The reference check is therefore skipped for runs without a reference.

## 5. Results

### 5.1 p-convergence on the hanging-node mesh and on the uniform coarse mesh

Control files `hMortars_MMS_conv_gauss_p{1..4}.control` (hanging nodes) and
`hMortars_MMS_uniform_coarse_gauss_p{1..4}.control` (uniform coarse), autosave every 0.1.

| $N$ | $\Delta t$ hanging | steps | MPI ranks | solver time | $\Delta t$ uniform | steps | solver time |
|---|---|---|---|---|---|---|---|
| 1 | 7.387e-4 | 1360 | 15 | 1588 s | 2.955e-3 | 340 | 14 s |
| 2 | 4.955e-4 | 2020 | 15 | 5063 s | 1.982e-3 | 510 | 39 s |
| 3 | 3.334e-4 | 3000 | 20 | 11402 s | 1.334e-3 | 750 | 107 s |
| 4 | 2.352e-4 | 4260 | 48 | 13622 s | 9.409e-4 | 1070 | 265 s |

(The uniform runs used 16 ranks.)

L2 errors at $t = 1$:

| mesh | $N$ | $\rho$ | $\rho u$ | $\rho v$ | $\rho w$ | $\rho E$ |
|---|---|---|---|---|---|---|
| hanging | 1 | 5.435e-3 | 1.321e-2 | 1.444e-2 | 1.704e-2 | 1.338e-1 |
| hanging | 2 | 8.313e-5 | 2.274e-4 | 2.316e-4 | 2.507e-4 | 1.947e-3 |
| hanging | 3 | 1.385e-6 | 3.593e-6 | 4.058e-6 | 4.885e-6 | 3.359e-5 |
| hanging | 4 | 2.033e-8 | 5.315e-8 | 4.731e-8 | 6.346e-8 | 4.919e-7 |
| uniform | 1 | 9.091e-3 | 2.081e-2 | 2.355e-2 | 2.788e-2 | 2.242e-1 |
| uniform | 2 | 1.410e-4 | 3.677e-4 | 3.096e-4 | 4.009e-4 | 3.307e-3 |
| uniform | 3 | 2.339e-6 | 5.691e-6 | 6.107e-6 | 7.990e-6 | 5.683e-5 |
| uniform | 4 | 3.439e-8 | 8.637e-8 | 6.740e-8 | 1.047e-7 | 8.334e-7 |

### 5.2 Error vs polynomial order

![L2 error of rho and rhoE at t = 1 vs polynomial order on the hanging-node and uniform coarse meshes](error_vs_p.png)

- **Exponential convergence.** On both meshes the error drops by a factor of 60 to 68 per order for $\rho$ and
  $\rho E$, and by 51 to 91 for the momenta.
- **The mortars add no measurable error.** The hanging-node error is a constant fraction of the uniform-coarse
  error: 0.59 to 0.60 for $\rho$ and $\rho E$ at every $N$, and 0.61 to 0.75 for the momenta.
  - The solution is active everywhere, so if only the coarse band contributed, the ratio would be the square root
    of its area fraction, $\sqrt{2.2/6} = 0.61$.
  - The fine and middle bands therefore contribute almost nothing, and nothing is added at the mortar planes.

### 5.3 Error vs time

![L2 error of rho vs time, N = 3 and 4, on the hanging-node and uniform coarse meshes](error_vs_time.png)

- **Error vs time:** on both meshes the error reaches its level within the first 0.1 time units and then stays
  constant to $t = 1$, with no growth that would point to an instability.
- **Mass:** the total mass $\sum w_i w_j w_k J \rho = 108$ ($= 3 \times 36$, since $\sin\phi$ integrates to zero over
  the box) is constant to $9\cdot 10^{-16}$ relative in every saved snapshot of every run.

### 5.4 Time error

The uniform runs use a time step 4 times larger than the hanging-node runs at the same $N$ (e.g. $9.4\cdot 10^{-4}$
against $2.35\cdot 10^{-4}$ at $N = 4$). The two meshes still show the same convergence factors and a constant
error ratio, which a significant time error would break. The time error is therefore negligible against the
spatial error. The Euler test measured this directly with a halved CFL number (`Euler/DensityPulse_hMortars`,
section 5.5).

## 6. CI cases

Short regression cases with Gauss nodes: 10 steps of $\Delta t = 10^{-4}$ from the initial condition. The
references are the five L2 errors, selected in `UserDefinedFinalize` when `iter == 10` by the polynomial order,
and each is checked with a relative tolerance of $10^{-8}$. Any other run has no reference and skips the check.

| control file | order | CI step | workflow | $e_\rho$ | $e_{\rho E}$ |
|---|---|---|---|---|---|
| `hMortars_MMS_p1.control` | 1 | Run hMortars_MMS p=1 | `CI_sequential 2.yml` (HDF5 jobs) | 5.9537706353415723e-04 | 1.6640150009274192e-02 |
| `hMortars_MMS_p3.control` | 3 | Run hMortars_MMS p=3 | `CI_parallel.yml`, 4 ranks | 3.5635774910569831e-07 | 9.9673538342462228e-06 |
| `hMortars_MMS_p313.control` | $(3,1,3)$ | Run hMortars_MMS p=(3,1,3) | `CI_parallel.yml`, 4 ranks | 3.5635774910704584e-07 | 9.9673538345949344e-06 |
| `hMortars_MMS_p2_shockcapturing.control` | 2 | Run hMortars_MMS p=2 shock-capturing (serial and parallel) | `CI_parallel.yml`, 1 and 4 ranks | 3.3448543826139647e-05 | 1.1811641877604632e-03 |

The momentum references are in `SETUP/ProblemFile.f90`.

- **The shock-capturing case** adds a constant artificial viscosity everywhere (`Shock sensor = ones`, physical
  fluxes, $\mu = \alpha = 0.1$). Its reference is a serial run; the same values must come out of the 4-rank run,
  which exchanges the artificial viscosity fluxes across mortar faces on partition boundaries.

- **The anisotropic case** puts order 1 in $z$ (`Polynomial order j = 1`), so the $y$-normal mortar faces have orders
  $(3,1)$. The solution does not depend on $z$, so all five errors match the $N = 3$ case to $4\cdot 10^{-12}$ relative.
- **How the references were obtained:** `srun_ci_references.sh` on the cluster (gcc 11.2, OpenMPI 4.1.6), with the
  same rank counts as the CI.
- **Consistency with the long runs:**
  - The errors recomputed from the saved CI solutions match the printed ones.
  - The CI errors at $t = 10^{-3}$ lie below the long-run levels reached by $t = 0.1$ (for example $N = 3$:
    $3.56\cdot 10^{-7}$ against $1.42\cdot 10^{-6}$), consistent with the error still building up.
  - The residuals after 10 steps are close to those of the long runs at a similar early time (identical to the
    printed digits at $N = 3$).

## 7. How to run

```bash
cd Solver/test/NavierStokes/hMortars_MMS/SETUP
make MODE=RELEASE COMPILER=gfortran COMM=PARALLEL WITH_HDF5=YES
```

```bash
cd Solver/test/NavierStokes/hMortars_MMS
mkdir -p MESH && ln -sf "$HORSES3D_MESHES_DIR/cartesian-band-hanging-nodes/BAND_mesh.h5" MESH/
```

For the uniform coarse mesh (needs the Gmsh Python API, `pip install gmsh`):

```bash
python3 $HORSES3D_MESHES_DIR/cartesian-box/generate_cartesian_box_mesh.py 41 40 1 -o MESH/cartesian_box_41_40_1.msh
```

```bash
sbatch srun_conv_gauss_p3.sh
```

Build sequentially. The solver must be built with HDF5 to read the hanging-node mesh.

Slurm files (submit from this directory; they run `./horses3d.ns`, the link created by `configure`, and load the
modules of the cluster where the study was run, so adapt the `module` lines to your machine):

| file | runs |
|---|---|
| `srun_conv_gauss_p{1..4}.sh` | p-convergence on the hanging-node mesh, one order per job |
| `srun_uniform_coarse_gauss.sh` | uniform coarse mesh, $N = 1$ to $4$ in one job |
| `srun_ci_references.sh` | the three CI cases, to regenerate their reference values |
