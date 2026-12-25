!
!////////////////////////////////////////////////////////////////////////
!
!      ProblemFile.f90 (Multiphase/GalileanShear)
!      By: Xinyu Li
!
!      Galilean tangential-translation invariance and energy-stability
!      regression test for the multiphase exact Riemann solver on the
!      periodic 4x4x4 domain [-1,1] x [0,2] x [-1,1] (UnitCube4x4.mesh).
!
!      Initial state:
!        x_bar < 0: c = 1, u = 1, v = a,       w = 0, p = 0
!        x_bar > 0: c = 0, u = 1, v = 0.5 + a, w = 0, p = 0
!      with rho_1 = 3, rho_2 = 1 (dimensionless rho = [1, 1/3]).
!
!      Across the two periodic x-interfaces (x = 0 and x = +-1, each of
!      cross-sectional area A_x = 4), the exact Riemann solver produces
!      semi-discrete interface dissipation
!        R_sd(0) = -A_x * 1/2 * (rho_A + rho_B) * u * (0.5)^2 = -2/3
!      independently of the tangential Galilean boost a.
!
!////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
#ifdef MULTIPHASE
module GalileanShearDiagnostics
   use SMConstants
   use HexMeshClass
   use PhysicsStorage
   use FluidData, only: Dimensionless_t, Multiphase_t
   use NodalStorageClass, only: NodalStorage_t
   implicit none
   private
   public :: gs_captured_t0, gs_shift_y, gs_rate0, gs_balance0, gs_energy0, gs_mass0
   public :: computeGalileanDiscreteEnergy

   logical,       save :: gs_captured_t0 = .false.
   real(kind=RP), save :: gs_shift_y     = 0.0_RP
   real(kind=RP), save :: gs_rate0       = 0.0_RP
   real(kind=RP), save :: gs_balance0    = 0.0_RP
   real(kind=RP), save :: gs_energy0     = 0.0_RP
   real(kind=RP), save :: gs_mass0       = 0.0_RP

contains

   subroutine computeGalileanDiscreteEnergy(mesh, dimensionless_, multiphase_, total_energy, total_mass)
      class(HexMesh),        intent(in)  :: mesh
      type(Dimensionless_t), intent(in)  :: dimensionless_
      type(Multiphase_t),    intent(in)  :: multiphase_
      real(kind=RP),         intent(out) :: total_energy, total_mass

      type(NodalStorage_t) :: quad(3)
      integer              :: n(3), d, eID, i, j, k
      real(kind=RP)        :: c, rho_lin, p, Ma2, grad2, weight
      real(kind=RP)        :: fchem, epress, ekin_lab

      total_energy = 0.0_RP
      total_mass   = 0.0_RP
      n = mesh % elements(1) % Nxyz
      do d = 1, 3
         call quad(d) % construct(mesh % nodeType, n(d))
      end do

      do eID = 1, size(mesh % elements)
         associate(sto => mesh % elements(eID) % storage, g => mesh % elements(eID) % geom)
            do k = 0, n(3); do j = 0, n(2); do i = 0, n(1)
               c       = sto % QNS(IMC, i, j, k)
               rho_lin = dimensionless_ % rho(1) * c + dimensionless_ % rho(2) * (1.0_RP - c)
               p       = sto % QNS(IMP, i, j, k)
               Ma2     = dimensionless_ % Ma2(1) * c + dimensionless_ % Ma2(2) * (1.0_RP - c)
               grad2   = sto % c_x(1, i, j, k)**2 + sto % c_y(1, i, j, k)**2 + sto % c_z(1, i, j, k)**2

               fchem    = 12.0_RP * multiphase_ % sigma * multiphase_ % invEps * c*c*(1.0_RP - c)**2 &
                        + 0.75_RP * multiphase_ % eps * multiphase_ % sigma * grad2
               epress   = 0.5_RP * Ma2 * p * p
               ekin_lab = 0.5_RP * sum(sto % QNS(IMSQRHOU:IMSQRHOW, i, j, k)**2)

               weight       = quad(1) % w(i) * quad(2) % w(j) * quad(3) % w(k) * g % jacobian(i, j, k)
               total_energy = total_energy + weight * (ekin_lab + fchem + epress)
               total_mass   = total_mass   + weight * rho_lin
            end do; end do; end do
         end associate
      end do

      do d = 1, 3
         call quad(d) % destruct()
      end do
   end subroutine computeGalileanDiscreteEnergy

end module GalileanShearDiagnostics
#endif

module ProblemFileFunctions
   implicit none

   abstract interface
      subroutine UserDefinedStartup_f
      end subroutine UserDefinedStartup_f

      SUBROUTINE UserDefinedFinalSetup_f(mesh &
#ifdef FLOW
                                     , thermodynamics_ &
                                     , dimensionless_  &
                                     , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                     , multiphase_ &
#endif
                                     )
         USE HexMeshClass
         use FluidData
         IMPLICIT NONE
         CLASS(HexMesh)                      :: mesh
#ifdef FLOW
         type(Thermodynamics_t), intent(in)  :: thermodynamics_
         type(Dimensionless_t),  intent(in)  :: dimensionless_
         type(RefValues_t),      intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
         type(Multiphase_t),     intent(in)  :: multiphase_
#endif
      END SUBROUTINE UserDefinedFinalSetup_f

      subroutine UserDefinedInitialCondition_f(mesh &
#ifdef FLOW
                                     , thermodynamics_ &
                                     , dimensionless_  &
                                     , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                     , multiphase_ &
#endif
                                     )
         use smconstants
         use physicsstorage
         use hexmeshclass
         use fluiddata
         implicit none
         class(hexmesh)                      :: mesh
#ifdef FLOW
         type(Thermodynamics_t), intent(in)  :: thermodynamics_
         type(Dimensionless_t),  intent(in)  :: dimensionless_
         type(RefValues_t),      intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
         type(Multiphase_t),     intent(in)  :: multiphase_
#endif
      end subroutine UserDefinedInitialCondition_f
#ifdef FLOW
      subroutine UserDefinedState_f(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
         use SMConstants
         use PhysicsStorage
         use FluidData
         implicit none
         real(kind=RP), intent(in)              :: x(NDIM)
         real(kind=RP), intent(in)              :: t
         real(kind=RP), intent(in)              :: nHat(NDIM)
         real(kind=RP), intent(inout)           :: Q(NCONS)
         type(Thermodynamics_t), intent(in)     :: thermodynamics_
         type(Dimensionless_t),  intent(in)     :: dimensionless_
         type(RefValues_t),      intent(in)     :: refValues_
      end subroutine UserDefinedState_f

      subroutine UserDefinedGradVars_f(x, t, nHat, Q, U, thermodynamics_, dimensionless_, refValues_)
         use SMConstants
         use PhysicsStorage
         use FluidData
         implicit none
         real(kind=RP), intent(in)          :: x(NDIM)
         real(kind=RP), intent(in)          :: t
         real(kind=RP), intent(in)          :: nHat(NDIM)
         real(kind=RP), intent(in)          :: Q(NCONS)
         real(kind=RP), intent(inout)       :: U(NGRAD)
         type(Thermodynamics_t), intent(in) :: thermodynamics_
         type(Dimensionless_t),  intent(in) :: dimensionless_
         type(RefValues_t),      intent(in) :: refValues_
      end subroutine UserDefinedGradVars_f

      subroutine UserDefinedNeumann_f(x, t, nHat, Q, U_x, U_y, U_z, flux, thermodynamics_, dimensionless_, refValues_)
         use SMConstants
         use PhysicsStorage
         use FluidData
         implicit none
         real(kind=RP), intent(in)          :: x(NDIM)
         real(kind=RP), intent(in)          :: t
         real(kind=RP), intent(in)          :: nHat(NDIM)
         real(kind=RP), intent(in)          :: Q(NCONS)
         real(kind=RP), intent(in)          :: U_x(NGRAD)
         real(kind=RP), intent(in)          :: U_y(NGRAD)
         real(kind=RP), intent(in)          :: U_z(NGRAD)
         real(kind=RP), intent(inout)       :: flux(NCONS)
         type(Thermodynamics_t), intent(in) :: thermodynamics_
         type(Dimensionless_t),  intent(in) :: dimensionless_
         type(RefValues_t),      intent(in) :: refValues_
      end subroutine UserDefinedNeumann_f
#endif

      SUBROUTINE UserDefinedPeriodicOperation_f(mesh, time, dt, Monitors &
#ifdef FLOW
         , thermodynamics_, dimensionless_, refValues_ &
#endif
#ifdef CAHNHILLIARD
         , multiphase_ &
#endif
         )
         use SMConstants
         USE HexMeshClass
         use MonitorsClass
         use FluidData
         IMPLICIT NONE
         CLASS(HexMesh)                     :: mesh
         REAL(KIND=RP)                      :: time
         REAL(KIND=RP)                      :: dt
         type(Monitor_t), intent(in)        :: monitors
#ifdef FLOW
         type(Thermodynamics_t), intent(in) :: thermodynamics_
         type(Dimensionless_t),  intent(in) :: dimensionless_
         type(RefValues_t),      intent(in) :: refValues_
#endif
#ifdef CAHNHILLIARD
         type(Multiphase_t),     intent(in) :: multiphase_
#endif
      END SUBROUTINE UserDefinedPeriodicOperation_f

#ifdef FLOW
      subroutine UserDefinedSourceTermNS_f(x, Q, time, S, thermodynamics_, dimensionless_, refValues_ &
#ifdef CAHNHILLIARD
         , multiphase_ &
#endif
         )
         use SMConstants
         USE HexMeshClass
         use FluidData
         use PhysicsStorage
         IMPLICIT NONE
         real(kind=RP),          intent(in)    :: x(NDIM)
         real(kind=RP),          intent(in)    :: Q(NCONS)
         real(kind=RP),          intent(in)    :: time
         real(kind=RP),          intent(inout) :: S(NCONS)
         type(Thermodynamics_t), intent(in)    :: thermodynamics_
         type(Dimensionless_t),  intent(in)    :: dimensionless_
         type(RefValues_t),      intent(in)    :: refValues_
#ifdef CAHNHILLIARD
         type(Multiphase_t),     intent(in)    :: multiphase_
#endif
      end subroutine UserDefinedSourceTermNS_f
#endif

      SUBROUTINE UserDefinedFinalize_f(mesh, time, iter, maxResidual &
#ifdef FLOW
                                     , thermodynamics_ &
                                     , dimensionless_  &
                                     , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                     , multiphase_ &
#endif
                                     , monitors, elapsedTime, CPUTime)
         use SMConstants
         USE HexMeshClass
         use FluidData
         use MonitorsClass
         IMPLICIT NONE
         CLASS(HexMesh)                        :: mesh
         REAL(KIND=RP)                         :: time
         integer                               :: iter
         real(kind=RP)                         :: maxResidual
#ifdef FLOW
         type(Thermodynamics_t), intent(in)    :: thermodynamics_
         type(Dimensionless_t),  intent(in)    :: dimensionless_
         type(RefValues_t),      intent(in)    :: refValues_
#endif
#ifdef CAHNHILLIARD
         type(Multiphase_t),     intent(in)    :: multiphase_
#endif
         type(Monitor_t),        intent(in)    :: monitors
         real(kind=RP),          intent(in)    :: elapsedTime
         real(kind=RP),          intent(in)    :: CPUTime
      END SUBROUTINE UserDefinedFinalize_f

      SUBROUTINE UserDefinedTermination_f
         implicit none
      END SUBROUTINE UserDefinedTermination_f
   end interface

end module ProblemFileFunctions

SUBROUTINE UserDefinedStartup
   IMPLICIT NONE
END SUBROUTINE UserDefinedStartup

SUBROUTINE UserDefinedFinalSetup(mesh &
#ifdef FLOW
                               , thermodynamics_ &
                               , dimensionless_  &
                               , refValues_ &
#endif
#ifdef CAHNHILLIARD
                               , multiphase_ &
#endif
                               )
   USE HexMeshClass
   use PhysicsStorage
   use FluidData
   IMPLICIT NONE
   CLASS(HexMesh)                      :: mesh
#ifdef FLOW
   type(Thermodynamics_t), intent(in)  :: thermodynamics_
   type(Dimensionless_t),  intent(in)  :: dimensionless_
   type(RefValues_t),      intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in)  :: multiphase_
#endif
END SUBROUTINE UserDefinedFinalSetup

subroutine UserDefinedInitialCondition(mesh &
#ifdef FLOW
                                     , thermodynamics_ &
                                     , dimensionless_  &
                                     , refValues_ &
#endif
#ifdef CAHNHILLIARD
                                     , multiphase_ &
#endif
                                     )
   use smconstants
   use physicsstorage
   use hexmeshclass
   use fluiddata
#ifdef MULTIPHASE
   use FileReaders,            only: ReadControlFile
   use FTValueDictionaryClass, only: FTValueDictionary
   use GalileanShearDiagnostics
#endif
   implicit none
   class(hexmesh)                      :: mesh
#ifdef FLOW
   type(Thermodynamics_t), intent(in)  :: thermodynamics_
   type(Dimensionless_t),  intent(in)  :: dimensionless_
   type(RefValues_t),      intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in)  :: multiphase_
#endif

#ifdef MULTIPHASE
   type(FTValueDictionary) :: control
   integer                 :: eID, i, j, k, Nx, Ny, Nz
   real(kind=RP)           :: xbar, c, u, v, w, p, rho, sqrtRho, shift_y

   call control % initWithSize(16)
   call ReadControlFile(control)
   shift_y = 0.0_RP
   if (control % containsKey("galilean tangential shift")) then
      shift_y = control % doublePrecisionValueForKey("galilean tangential shift")
   end if
   call control % destruct()

   gs_shift_y     = shift_y
   gs_captured_t0 = .false.

   do eID = 1, size(mesh % elements)
      associate(e => mesh % elements(eID))
         Nx   = e % Nxyz(1)
         Ny   = e % Nxyz(2)
         Nz   = e % Nxyz(3)
         xbar = sum(e % geom % x(IX, :, :, :)) / real((Nx + 1)*(Ny + 1)*(Nz + 1), kind=RP)
         if (xbar < 0.0_RP) then
            c = 1.0_RP
            v = shift_y
         else
            c = 0.0_RP
            v = 0.5_RP + shift_y
         end if
         u       = 1.0_RP
         w       = 0.0_RP
         p       = 0.0_RP
         rho     = dimensionless_ % rho(1) * c + dimensionless_ % rho(2) * (1.0_RP - c)
         sqrtRho = sqrt(rho)
         do k = 0, Nz; do j = 0, Ny; do i = 0, Nx
            e % storage % Q(:, i, j, k) = [c, sqrtRho*u, sqrtRho*v, sqrtRho*w, p]
         end do; end do; end do
      end associate
   end do
#endif
end subroutine UserDefinedInitialCondition

#ifdef FLOW
subroutine UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
   use SMConstants
   use PhysicsStorage
   use FluidData
   implicit none
   real(kind=RP), intent(in)          :: x(NDIM)
   real(kind=RP), intent(in)          :: t
   real(kind=RP), intent(in)          :: nHat(NDIM)
   real(kind=RP), intent(inout)       :: Q(NCONS)
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
end subroutine UserDefinedState1

subroutine UserDefinedGradVars1(x, t, nHat, Q, U, GetGradients, thermodynamics_, dimensionless_, refValues_)
   use SMConstants
   use PhysicsStorage
   use FluidData
   use VariableConversion, only: GetGradientValues_f
   implicit none
   real(kind=RP), intent(in)          :: x(NDIM)
   real(kind=RP), intent(in)          :: t
   real(kind=RP), intent(in)          :: nHat(NDIM)
   real(kind=RP), intent(in)          :: Q(NCONS)
   real(kind=RP), intent(inout)       :: U(NGRAD)
   procedure(GetGradientValues_f)     :: GetGradients
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
end subroutine UserDefinedGradVars1

subroutine UserDefinedNeumann1(x, t, nHat, Q, U_x, U_y, U_z, flux, thermodynamics_, dimensionless_, refValues_)
   use SMConstants
   use PhysicsStorage
   use FluidData
   implicit none
   real(kind=RP), intent(in)          :: x(NDIM)
   real(kind=RP), intent(in)          :: t
   real(kind=RP), intent(in)          :: nHat(NDIM)
   real(kind=RP), intent(in)          :: Q(NCONS)
   real(kind=RP), intent(in)          :: U_x(NGRAD)
   real(kind=RP), intent(in)          :: U_y(NGRAD)
   real(kind=RP), intent(in)          :: U_z(NGRAD)
   real(kind=RP), intent(inout)       :: flux(NCONS)
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
end subroutine UserDefinedNeumann1
#endif

SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors &
#ifdef FLOW
   , thermodynamics_, dimensionless_, refValues_ &
#endif
#ifdef CAHNHILLIARD
   , multiphase_ &
#endif
   )
   use SMConstants
   USE HexMeshClass
   use MonitorsClass
   use FluidData
#ifdef MULTIPHASE
   use GalileanShearDiagnostics
#endif
   IMPLICIT NONE
   CLASS(HexMesh)                     :: mesh
   REAL(KIND=RP)                      :: time
   REAL(KIND=RP)                      :: dt
   type(Monitor_t), intent(in)        :: monitors
#ifdef FLOW
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
#endif
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in) :: multiphase_
#endif

#ifdef MULTIPHASE
   if (.not. gs_captured_t0) then
      gs_rate0    = monitors % volumeMonitors(1) % values(1, 1)
      gs_balance0 = monitors % volumeMonitors(2) % values(1, 1)
      call computeGalileanDiscreteEnergy(mesh, dimensionless_, multiphase_, gs_energy0, gs_mass0)
      gs_captured_t0 = .true.
   end if
#endif
END SUBROUTINE UserDefinedPeriodicOperation

#ifdef FLOW
subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_ &
#ifdef CAHNHILLIARD
   , multiphase_ &
#endif
   )
   use SMConstants
   USE HexMeshClass
   use PhysicsStorage
   use FluidData
   IMPLICIT NONE
   real(kind=RP),          intent(in)    :: x(NDIM)
   real(kind=RP),          intent(in)    :: Q(NCONS)
   real(kind=RP),          intent(in)    :: time
   real(kind=RP),          intent(inout) :: S(NCONS)
   type(Thermodynamics_t), intent(in)    :: thermodynamics_
   type(Dimensionless_t),  intent(in)    :: dimensionless_
   type(RefValues_t),      intent(in)    :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in)    :: multiphase_
#endif
end subroutine UserDefinedSourceTermNS
#endif

SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual &
#ifdef FLOW
                             , thermodynamics_ &
                             , dimensionless_  &
                             , refValues_ &
#endif
#ifdef CAHNHILLIARD
                             , multiphase_ &
#endif
                             , monitors, elapsedTime, CPUTime)
   use SMConstants
   use FTAssertions
   USE HexMeshClass
   use PhysicsStorage
   use FluidData
   use MonitorsClass
#ifdef MULTIPHASE
   use FileReaders,            only: ReadControlFile
   use FTValueDictionaryClass, only: FTValueDictionary
   use Utilities,              only: toLower
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use GalileanShearDiagnostics
#endif
   IMPLICIT NONE
   CLASS(HexMesh)                        :: mesh
   REAL(KIND=RP)                         :: time
   integer                               :: iter
   real(kind=RP)                         :: maxResidual
#ifdef FLOW
   type(Thermodynamics_t), intent(in)    :: thermodynamics_
   type(Dimensionless_t),  intent(in)    :: dimensionless_
   type(RefValues_t),      intent(in)    :: refValues_
#endif
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in)    :: multiphase_
#endif
   type(Monitor_t),        intent(in)    :: monitors
   real(kind=RP),          intent(in)    :: elapsedTime
   real(kind=RP),          intent(in)    :: CPUTime

#ifdef MULTIPHASE
   character(len=34), parameter       :: testName = "Multiphase:: GalileanShear (Exact)"
   real(kind=RP),     parameter       :: EXPECTED_BALANCE0 = -2.0_RP / 3.0_RP
   type(FTAssertionsManager), pointer :: sharedManager
   type(FTValueDictionary)            :: control
   character(len=LINE_LENGTH)         :: riemann_name
   integer                            :: expected_steps
   real(kind=RP)                      :: shift_y, energy_end, mass_end, balance_tol
   logical                            :: finite_ok

   call control % initWithSize(16)
   call ReadControlFile(control)
   riemann_name = ""
   if (control % containsKey("riemann solver")) then
      riemann_name = control % stringValueForKey("riemann solver", LINE_LENGTH)
   end if
   call toLower(riemann_name)
   expected_steps = control % integerValueForKey("number of time steps")
   shift_y        = 0.0_RP
   if (control % containsKey("galilean tangential shift")) then
      shift_y = control % doublePrecisionValueForKey("galilean tangential shift")
   end if
   call control % destruct()

   call computeGalileanDiscreteEnergy(mesh, dimensionless_, multiphase_, energy_end, mass_end)

   call initializeSharedAssertionsManager
   sharedManager => sharedAssertionsManager()

   call FTAssert(trim(riemann_name) == "exact", "Exact Riemann solver is configured")
   call FTAssert(gs_captured_t0, "Initial t=0 entropy diagnostics were captured")
   call FTAssert(iter == expected_steps, "Completed the requested number of time steps")

   finite_ok = all(ieee_is_finite([gs_rate0, gs_balance0, gs_energy0, gs_mass0, energy_end, mass_end]))
   call FTAssert(finite_ok, "Entropy monitors, discrete total energy, and total mass are finite")

   if (finite_ok .and. gs_captured_t0) then
      balance_tol = 1.0e-12_RP * (1.0_RP + shift_y * shift_y)
      call FTAssert(abs(gs_balance0 - EXPECTED_BALANCE0) <= balance_tol, &
                    "Initial semi-discrete entropy balance equals -2/3 within kinetic-flux roundoff")
      call FTAssert(gs_rate0 < EXPECTED_BALANCE0, &
                    "Initial semi-discrete entropy rate is strictly negative")
      call FTAssert(energy_end - gs_energy0 < 0.0_RP, &
                    "Discrete mathematical entropy decays over two SSPRK33 steps")
      call FTAssert(abs(mass_end - gs_mass0) <= 1.0e-12_RP * max(1.0_RP, abs(gs_mass0)), &
                    "Total phase-weighted mass is conserved over two SSPRK33 steps")
   end if

   write(6, '(A,5(A,ES24.16E3))') "GALILEAN_CHECK", &
      " shift=", shift_y, &
      " rate0=", gs_rate0, &
      " balance0=", gs_balance0, &
      " dE_lab=", energy_end - gs_energy0, &
      " dMass=", mass_end - gs_mass0

   call sharedManager % summarizeAssertions(title = testName, iUnit = 6)

   if (sharedManager % numberOfAssertionFailures() == 0) then
      write(6, *) testName, " ... Passed"
   else
      write(6, *) testName, " ... Failed"
      error stop 99
   end if
   write(6, *)

   call finalizeSharedAssertionsManager
   call detachSharedAssertionsManager
#endif
END SUBROUTINE UserDefinedFinalize

SUBROUTINE UserDefinedTermination
   IMPLICIT NONE
END SUBROUTINE UserDefinedTermination
