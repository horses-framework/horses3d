!
! Smooth flow through h-mortars, for all the solvers but Cahn-Hilliard. Checks the conservation and the L2 norm of the solution.
!
#include "Includes.h"
#ifdef FLOW
#ifdef CAHNHILLIARD
#define PHYSICS thermodynamics_, dimensionless_, refValues_, multiphase_
#else
#define PHYSICS thermodynamics_, dimensionless_, refValues_
#endif

module BoxData
   use SMConstants
   use PhysicsStorage
   use HexMeshClass
   use MPI_Process_Info
#ifdef _HAS_MPI_
   use mpi
#endif
   implicit none
   real(kind=RP), parameter :: wG(0:2) = [5.0_RP, 8.0_RP, 5.0_RP] / 9.0_RP   ! Gauss weights for p=2
   real(kind=RP)            :: total0
   contains
      subroutine Integrals(mesh, total, L2)   ! of the first (conserved) variable, and of all of them squared
         class(HexMesh), intent(in)  :: mesh
         real(kind=RP),  intent(out) :: total, L2
         integer                     :: eID, i, j, k, ierr
         real(kind=RP)               :: w, q(NCONS), s(2), sAll(2)
         s = 0.0_RP
         do eID = 1, mesh % no_of_elements
            associate(e => mesh % elements(eID))
            do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
               w = wG(i) * wG(j) * wG(k) * e % geom % jacobian(i,j,k)
               q = e % storage % Q(:,i,j,k)
               s = s + w * [q(1), sum(q**2)]
            end do               ; end do               ; end do
            end associate
         end do
         sAll = s
#ifdef _HAS_MPI_
         call mpi_allreduce(s, sAll, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
         total = sAll(1)
         L2    = sqrt(sAll(2))
      end subroutine Integrals
end module BoxData

subroutine UserDefinedStartup
end subroutine UserDefinedStartup

subroutine UserDefinedFinalSetup(mesh, PHYSICS)
   use HexMeshClass
   use FluidData
   implicit none
   class(HexMesh) :: mesh
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in) :: multiphase_
#endif
end subroutine UserDefinedFinalSetup

subroutine UserDefinedInitialCondition(mesh, PHYSICS)
   use BoxData
   use FluidData
   implicit none
   class(HexMesh) :: mesh
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in) :: multiphase_
#endif
   integer       :: eID, i, j, k
   real(kind=RP) :: s, u(3), L2

   do eID = 1, mesh % no_of_elements
      associate(e => mesh % elements(eID))
      do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
         s = 0.1_RP * sin(2.0_RP * PI * sum(e % geom % x(:,i,j,k)) / 3.0_RP)
         u = [1.0_RP + s, 0.5_RP - s, 0.25_RP + 2.0_RP * s]
#if defined(NAVIERSTOKES)
         e % storage % Q(1:5,i,j,k) = [1.0_RP + s, (1.0_RP + s) * u, 1.0_RP / dimensionless_ % gammaM2 &
                                       / (thermodynamics_ % gamma - 1.0_RP) + 0.5_RP * (1.0_RP + s) * sum(u**2)]
#if defined(SPALARTALMARAS)
         e % storage % Q(6,i,j,k) = (1.0_RP + s)**2
#endif
#elif defined(INCNS)
         e % storage % Q(:,i,j,k) = [1.0_RP + s, u, s]
#elif defined(MULTIPHASE)
         e % storage % Q(:,i,j,k) = [0.5_RP + s, u, s]
#elif defined(ACOUSTIC)
         e % storage % Q(:,i,j,k) = s * [1.0_RP, 2.0_RP, -1.0_RP, 0.5_RP, 1.4_RP]
#endif
      end do               ; end do               ; end do
      end associate
   end do
   call Integrals(mesh, total0, L2)
end subroutine UserDefinedInitialCondition

subroutine UserDefinedState1(x, t, nHat, Q, PHYSICS)
   use SMConstants
   use PhysicsStorage
   use FluidData
   implicit none
   real(kind=RP), intent(in)    :: x(NDIM), t, nHat(NDIM)
   real(kind=RP), intent(inout) :: Q(NCONS)
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in) :: multiphase_
#endif
end subroutine UserDefinedState1

subroutine UserDefinedGradVars1(x, t, nHat, Q, U, GetGradients, thermodynamics_, dimensionless_, refValues_)
   use SMConstants
   use PhysicsStorage
   use FluidData
   use VariableConversion, only: GetGradientValues_f
   implicit none
   real(kind=RP), intent(in)    :: x(NDIM), t, nHat(NDIM), Q(NCONS)
   real(kind=RP), intent(inout) :: U(NGRAD)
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
   real(kind=RP), intent(in)    :: x(NDIM), t, nHat(NDIM), Q(NCONS), U_x(NGRAD), U_y(NGRAD), U_z(NGRAD)
   real(kind=RP), intent(inout) :: flux(NCONS)
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
end subroutine UserDefinedNeumann1

#ifdef ACOUSTIC
#define SOURCEARGS PHYSICS, Qbase, Lambbase, Lamb
#else
#define SOURCEARGS PHYSICS
#endif
subroutine UserDefinedSourceTermNS(x, Q, time, S, SOURCEARGS)   ! Only once: gcovr needs a single line per function
   use SMConstants
   use PhysicsStorage
   use FluidData
   implicit none
   real(kind=RP), intent(in)    :: x(NDIM), Q(NCONS), time
   real(kind=RP), intent(inout) :: S(NCONS)
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in) :: multiphase_
#endif
#ifdef ACOUSTIC
   real(kind=RP), intent(in)    :: Qbase(NCONSB), Lambbase(NDIM), Lamb(NDIM)
#endif
end subroutine UserDefinedSourceTermNS

subroutine UserDefinedPeriodicOperation(mesh, time, dt, monitors, PHYSICS)
   use SMConstants
   use HexMeshClass
   use MonitorsClass
   use FluidData
   implicit none
   class(HexMesh)              :: mesh
   real(kind=RP)               :: time, dt
   type(Monitor_t), intent(in) :: monitors
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in) :: multiphase_
#endif
end subroutine UserDefinedPeriodicOperation

subroutine UserDefinedFinalize(mesh, time, iter, maxResidual, PHYSICS, monitors, elapsedTime, CPUTime)
   use BoxData
   use FTAssertions
   use MonitorsClass
   use FluidData
   implicit none
   class(HexMesh)              :: mesh
   real(kind=RP)               :: time, maxResidual
   integer                     :: iter
   type(Monitor_t), intent(in) :: monitors
   real(kind=RP),   intent(in) :: elapsedTime, CPUTime
   type(Thermodynamics_t), intent(in) :: thermodynamics_
   type(Dimensionless_t),  intent(in) :: dimensionless_
   type(RefValues_t),      intent(in) :: refValues_
#ifdef CAHNHILLIARD
   type(Multiphase_t),     intent(in) :: multiphase_
#endif
   type(FTAssertionsManager), pointer :: sharedManager
   real(kind=RP)                      :: total, L2, tol
#if defined(SPALARTALMARAS)
   real(kind=RP), parameter :: L2ref(*) = [1.0709038217929437E+02_RP]
#elif defined(NAVIERSTOKES)
   real(kind=RP), parameter :: L2ref(*) = [1.0696021989858967E+02_RP, 1.0695941644117057E+02_RP, &
                                       1.0696023706455119E+02_RP, 1.0696022008787406E+02_RP, &
                                       1.0696024436528617E+02_RP, 1.0696023725885736E+02_RP]   ! IP, implicit IP, BR2, MLRK (IP, BR1, BR2)
#elif defined(INCNS)
   real(kind=RP), parameter :: L2ref(*) = [7.9946699266555825E+00_RP]
#elif defined(MULTIPHASE)
   real(kind=RP), parameter :: L2ref(*) = [6.7734130239859489E+00_RP, 6.7734130266303385E+00_RP]   ! RK3, MLRK
#else
   real(kind=RP), parameter :: L2ref(*) = [1.0486229635037283E+00_RP]
#endif

   call Integrals(mesh, total, L2)
   if ( MPI_Process % isRoot ) write(STD_OUT,'(A,2ES24.16)') " Conservation error and L2 norm: ", total - total0, L2

   call initializeSharedAssertionsManager
   sharedManager => sharedAssertionsManager()
   tol = merge(1.0e-8_RP, 1.0e-12_RP, allocated(mesh % MLRK % ML_Level))   ! MLRK is not conservative between levels
   call FTAssertEqual(expectedValue = total0 + 1.0_RP, actualValue = total + 1.0_RP, tol = tol, msg = "Conservation")
   call FTAssert(test = any(abs(L2 - L2ref) <= 1.0e-12_RP * L2ref), msg = "L2 norm of the solution")
   call sharedManager % summarizeAssertions(title = "h-mortars box", iUnit = STD_OUT)
   if ( sharedManager % numberOfAssertionFailures() /= 0 ) error stop 99
   call finalizeSharedAssertionsManager
   call detachSharedAssertionsManager
end subroutine UserDefinedFinalize

subroutine UserDefinedTermination
end subroutine UserDefinedTermination
#endif
