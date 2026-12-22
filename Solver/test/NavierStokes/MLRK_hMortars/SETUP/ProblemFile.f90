!
!////////////////////////////////////////////////////////////////////////
!
!      MLRK through 2:1 h-mortars (hanging nodes) whose small elements lie at different levels. Navier-Stokes.
!
!      Manufactured solution and source term of NavierStokes/hMortars_MMS (T = 1), with a shorter wave in x:
!         rho = 3 + sin(phi),  u = cos(phi),  v = sin(phi),  w = cos(phi),  phi = kx*x + ky*y - t.
!      The velocity changes the CFL along x, so the level boundary crosses some mortars. The mass source has zero
!      mean over the periodic domain: the total mass is constant.
!
!////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
module MLRK_hMortars
   use SMConstants
   use MeshTypes, only: MORTAR_BIG
   implicit none

   ! Periodic domain [-3,3]x[-3,3]x[0,1]
   real(kind=RP), parameter :: kx = 2.0_RP*PI*2.0_RP/6.0_RP, ky = 2.0_RP*PI/6.0_RP, kz = 0.0_RP
   real(kind=RP) :: initialMass = 0.0_RP

   contains
#if defined(NAVIERSTOKES)
   subroutine exactSolution(x, t, gamma, Mach, Q)
      implicit none
      real(kind=RP), intent(in)  :: x(3), t, gamma, Mach
      real(kind=RP), intent(out) :: Q(5)
      real(kind=RP) :: phi, rho, vel(3)

      phi = kx*x(1) + ky*x(2) + kz*x(3) - t
      rho = 3.0_RP + sin(phi)
      vel = [cos(phi), sin(phi), cos(phi)]
      Q(1)   = rho
      Q(2:4) = rho*vel
      Q(5)   = rho*(1.0_RP/(gamma*(gamma - 1.0_RP)*Mach**2) + 0.5_RP*sum(vel**2))      ! T = 1
   end subroutine exactSolution
#ifdef _HAS_MPI_
!
!  Splits every mortar over three ranks: the big element in domain 1, one small element in domain 2 and the other
!  three in domain 3. The remaining elements are split over all the domains in blocks of element IDs.
!
   subroutine mortarPartitioning(mesh, no_of_domains, elementsDomain, nodesDomain, controlVariables)
      use HexMeshClass
      use FTValueDictionaryClass, only: FTValueDictionary
      implicit none
      type(HexMesh),           intent(in)  :: mesh
      integer,                 intent(in)  :: no_of_domains
      integer,                 intent(out) :: elementsDomain(mesh % no_of_elements)
      integer,                 intent(out) :: nodesDomain(size(mesh % nodes))
      type(FTValueDictionary), intent(in)  :: controlVariables
      integer :: fID, m, eID, k, nFree

      if ( no_of_domains < 3 ) error stop "MLRK_hMortars: the custom partition needs at least 3 ranks"

      elementsDomain = 0
      do fID = 1, size(mesh % faces)
         if ( mesh % faces(fID) % MortarType /= MORTAR_BIG ) cycle
         elementsDomain(mesh % faces(fID) % elementIDs(1)) = 1
         do m = 1, 4
            elementsDomain(mesh % faces(mesh % faces(fID) % Mortar(m)) % elementIDs(2)) = merge(2, 3, m == 1)
         end do
      end do

      nFree = count(elementsDomain == 0)
      k = 0
      do eID = 1, mesh % no_of_elements
         if ( elementsDomain(eID) == 0 ) then
            elementsDomain(eID) = 1 + (k * no_of_domains) / nFree
            k = k + 1
         end if
         nodesDomain(mesh % elements(eID) % nodeIDs) = elementsDomain(eID)
      end do
   end subroutine mortarPartitioning
#endif
!
!  Number of mortars whose small elements have different levels, also in the halos used to exchange the solution
!
   integer function noOfMixedMortars(mesh)
      use HexMeshClass
      implicit none
      class(HexMesh), intent(in) :: mesh
      integer :: fID, m, lev(4)

      noOfMixedMortars = 0
      do fID = 1, size(mesh % faces)
         if ( mesh % faces(fID) % MortarType /= MORTAR_BIG ) cycle
         do m = 1, 4
            lev(m) = mesh % MLRK % depthLevel(2, mesh % faces(mesh % faces(fID) % Mortar(m)) % elementIDs(2))
         end do
         if ( any(lev /= lev(1)) ) noOfMixedMortars = noOfMixedMortars + 1
      end do
   end function noOfMixedMortars
!
!  L2 error of the conservative variables and total mass. Only for order 1 and Gauss nodes: all the weights are 1
!
   subroutine computeErrorAndMass(mesh, time, gamma, Mach, error, mass)
      use HexMeshClass
#ifdef _HAS_MPI_
      use mpi
#endif
      implicit none
      class(HexMesh), intent(in)  :: mesh
      real(kind=RP),  intent(in)  :: time, gamma, Mach
      real(kind=RP),  intent(out) :: error(5), mass
      integer       :: eID, i, j, k
      real(kind=RP) :: x(3), Q(5), w, sums(6)
#ifdef _HAS_MPI_
      real(kind=RP) :: localSums(6)
      integer       :: ierr
#endif

      sums = 0.0_RP
      do eID = 1, mesh % no_of_elements
         associate( e => mesh % elements(eID) )
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
            x = e % geom % x(:,i,j,k)
            w = e % geom % jacobian(i,j,k)
            call exactSolution(x, time, gamma, Mach, Q)
            sums(1:5) = sums(1:5) + w * (Q - e % storage % Q(1:5,i,j,k))**2
            sums(6)   = sums(6)   + w * e % storage % Q(1,i,j,k)
         end do ; end do ; end do
         end associate
      end do
#ifdef _HAS_MPI_
      if ( mesh % no_of_elements /= mesh % no_of_allElements ) then
         localSums = sums
         call mpi_allreduce(localSums, sums, 6, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
      error = sqrt(sums(1:5))
      mass  = sums(6)
   end subroutine computeErrorAndMass
#endif
end module MLRK_hMortars
!
!////////////////////////////////////////////////////////////////////////
!
!      The Problem File contains user defined procedures
!      that are used to "personalize" i.e. define a specific
!      problem to be solved. These procedures include initial conditions,
!      exact solutions (e.g. for tests), etc. and allow modifications 
!      without having to modify the main code.
!
!      The procedures, *even if empty* that must be defined are
!
!      UserDefinedSetUp
!      UserDefinedInitialCondition(mesh)
!      UserDefinedPeriodicOperation(mesh)
!      UserDefinedFinalize(mesh)
!      UserDefinedTermination
!
!//////////////////////////////////////////////////////////////////////// 
! 
         SUBROUTINE UserDefinedStartup
!
!        --------------------------------
!        Called before any other routines
!        --------------------------------
!
#if defined(NAVIERSTOKES) && defined(_HAS_MPI_)
            use MeshPartitioningPolicies, only: setPointerUserDefinedMeshPartitioning
            use MLRK_hMortars,            only: mortarPartitioning
#endif
            IMPLICIT NONE  
#if defined(NAVIERSTOKES) && defined(_HAS_MPI_)
            call setPointerUserDefinedMeshPartitioning(mortarPartitioning)
#endif
         END SUBROUTINE UserDefinedStartup
!
!//////////////////////////////////////////////////////////////////////// 
! 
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
!
!           ----------------------------------------------------------------------
!           Called after the mesh is read in to allow mesh related initializations
!           or memory allocations.
!           ----------------------------------------------------------------------
!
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
!
!//////////////////////////////////////////////////////////////////////// 
! 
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
!
!           ------------------------------------------------
!           called to set the initial condition for the flow
!           ------------------------------------------------
!
            use smconstants
            use physicsstorage
            use hexmeshclass
            use fluiddata
            use MLRK_hMortars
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
!
!           ---------------
!           Local variables
!           ---------------
!
            integer       :: i, j, k, eID
            real(kind=RP) :: x(NDIM), error(5)

#if defined(NAVIERSTOKES)
            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          Ny => mesh % elements(eID) % Nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx 
                  x = mesh % elements(eID) % geom % x(:,i,j,k)
                  call exactSolution(x, 0.0_RP, thermodynamics_ % gamma, dimensionless_ % Mach, &
                                     mesh % elements(eID) % storage % Q(1:5,i,j,k))
               end do;        end do;        end do
               end associate
            end do
            call computeErrorAndMass(mesh, 0.0_RP, thermodynamics_ % gamma, dimensionless_ % Mach, error, initialMass)
#endif
         end subroutine UserDefinedInitialCondition

         subroutine UserDefinedState1(x, t, nHat, Q & 
#ifdef FLOW
            , thermodynamics_ &
            , dimensionless_  &
            , refValues_ & 
#endif
#ifdef CAHNHILLIARD
            , multiphase_ &
#endif
            )
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: Q(NCONS)
#ifdef FLOW
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
         end subroutine UserDefinedState1

#ifdef FLOW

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
            real(kind=RP), intent(in)    :: x(NDIM)
            real(kind=RP), intent(in)    :: t
            real(kind=RP), intent(in)    :: nHat(NDIM)
            real(kind=RP), intent(in)    :: Q(NCONS)
            real(kind=RP), intent(in)    :: U_x(NGRAD)
            real(kind=RP), intent(in)    :: U_y(NGRAD)
            real(kind=RP), intent(in)    :: U_z(NGRAD)
            real(kind=RP), intent(inout) :: flux(NCONS)
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_
         end subroutine UserDefinedNeumann1
#endif
!
!//////////////////////////////////////////////////////////////////////// 
! 
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors &
#ifdef FLOW
         , thermodynamics_ &
         , dimensionless_  &
         , refValues_ & 
#endif   
#ifdef CAHNHILLIARD
         , multiphase_ &
#endif
      )
!
!           ----------------------------------------------------------
!           Called before every time-step to allow periodic operations
!           to be performed
!           ----------------------------------------------------------
!
            use SMConstants
            USE HexMeshClass
            use MonitorsClass
            use fluiddata
            use physicsstorage
            IMPLICIT NONE
            CLASS(HexMesh)               :: mesh
            REAL(KIND=RP)                :: time
            REAL(KIND=RP)                :: dt
            type(Monitor_t), intent(in) :: monitors
#ifdef FLOW
            type(Thermodynamics_t), intent(in)    :: thermodynamics_
            type(Dimensionless_t),  intent(in)    :: dimensionless_
            type(RefValues_t),      intent(in)    :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)    :: multiphase_
#endif
         END SUBROUTINE UserDefinedPeriodicOperation
!
!//////////////////////////////////////////////////////////////////////// 
! 
#ifdef FLOW
         subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_ &
#ifdef CAHNHILLIARD
, multiphase_ &
#endif
#ifdef ACOUSTIC
, Qbase, Lambbase, Lamb &
#endif
)
!
!           --------------------------------------------
!           Called to apply source terms to the equation
!           --------------------------------------------
!
            use SMConstants
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MLRK_hMortars, only: kx, ky, kz
            IMPLICIT NONE
            real(kind=RP),             intent(in)  :: x(NDIM)
            real(kind=RP),             intent(in)  :: Q(NCONS)
            real(kind=RP),             intent(in)  :: time
            real(kind=RP),             intent(inout) :: S(NCONS)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
#ifdef ACOUSTIC
            real(kind=RP),             intent(in)  :: Qbase(NCONSB)
            real(kind=RP),             intent(in)  :: Lambbase(NDIM)
            real(kind=RP),             intent(in)  :: Lamb(NDIM)
#endif
!
!           ---------------
!           Local variables
!           ---------------
!
            real(kind=RP) :: sn, cs, mu, gamma, M

#if defined(NAVIERSTOKES)
            sn = sin(kx*x(1) + ky*x(2) + kz*x(3) - time)
            cs = cos(kx*x(1) + ky*x(2) + kz*x(3) - time)
            ! Dimensionless viscosity (1/Re). No heat flux: the temperature is uniform
            mu    = dimensionless_ % mu
            gamma = thermodynamics_ % gamma
            M     = dimensionless_ % Mach

            S(IRHO) = cs**2*kx + cs**2*kz + 2.0_RP*cs*ky*sn + 3.0_RP*cs*ky - cs - kx*sn**2 - 3.0_RP*kx*sn - &
                kz*sn**2 - 3.0_RP*kz*sn
            S(IRHOU) = cs**3*kx + cs**3*kz + 2.0_RP*cs**2*ky*sn + 3.0_RP*cs**2*ky - cs**2 - 2.0_RP*cs*kx*sn**2 - &
                6.0_RP*cs*kx*sn - 2.0_RP*cs*kz*sn**2 - 6.0_RP*cs*kz*sn - ky*sn**3 - 3.0_RP*ky*sn**2 + &
                mu*(4.0_RP*cs*kx**2 + cs*kx*kz + 3.0_RP*cs*ky**2 + 3.0_RP*cs*kz**2 + kx*ky*sn)/3.0_RP + sn**2 + &
                3.0_RP*sn + cs*kx/(M**2*gamma)
            S(IRHOV) = 2.0_RP*cs**2*kx*sn + 3.0_RP*cs**2*kx + 2.0_RP*cs**2*kz*sn + 3.0_RP*cs**2*kz + &
                3.0_RP*cs*ky*sn**2 + 6.0_RP*cs*ky*sn - 2.0_RP*cs*sn - 3.0_RP*cs - kx*sn**3 - 3.0_RP*kx*sn**2 - &
                kz*sn**3 - 3.0_RP*kz*sn**2 + mu*(cs*kx*ky + cs*ky*kz + 3.0_RP*kx**2*sn + 4.0_RP*ky**2*sn + &
                3.0_RP*kz**2*sn)/3.0_RP + cs*ky/(M**2*gamma)
            S(IRHOW) = cs**3*kx + cs**3*kz + 2.0_RP*cs**2*ky*sn + 3.0_RP*cs**2*ky - cs**2 - 2.0_RP*cs*kx*sn**2 - &
                6.0_RP*cs*kx*sn - 2.0_RP*cs*kz*sn**2 - 6.0_RP*cs*kz*sn - ky*sn**3 - 3.0_RP*ky*sn**2 + &
                mu*(3.0_RP*cs*kx**2 + cs*kx*kz + 3.0_RP*cs*ky**2 + 4.0_RP*cs*kz**2 + ky*kz*sn)/3.0_RP + sn**2 + &
                3.0_RP*sn + cs*kz/(M**2*gamma)
            S(IRHOE) = cs**4*kx + cs**4*kz + 2.0_RP*cs**3*ky*sn + 3.0_RP*cs**3*ky - cs**3 - &
                3.0_RP*cs**2*kx*sn**2/2.0_RP - 6.0_RP*cs**2*kx*sn - 3.0_RP*cs**2*kz*sn**2/2.0_RP - &
                6.0_RP*cs**2*kz*sn - 3.0_RP*cs*ky*sn**2/2.0_RP + cs*sn**2/2.0_RP + 3.0_RP*cs*sn - &
                kx*sn**4/2.0_RP - 3.0_RP*kx*sn**3/2.0_RP - kz*sn**4/2.0_RP - 3.0_RP*kz*sn**3/2.0_RP + &
                2.0_RP*mu*(2.0_RP*cs**2*kx**2 + cs**2*kx*kz + cs**2*ky**2 + 2.0_RP*cs**2*kz**2 + &
                2.0_RP*cs*kx*ky*sn + 2.0_RP*cs*ky*kz*sn - 2.0_RP*kx**2*sn**2 - kx*kz*sn**2 - ky**2*sn**2 - &
                2.0_RP*kz**2*sn**2)/3.0_RP + (cs**2*gamma*kx + cs**2*gamma*kz + 2.0_RP*cs*gamma*ky*sn + &
                3.0_RP*cs*gamma*ky - cs - gamma*kx*sn**2 - 3.0_RP*gamma*kx*sn - gamma*kz*sn**2 - &
                3.0_RP*gamma*kz*sn)/(M**2*gamma*(gamma - 1.0_RP))
#endif
         end subroutine UserDefinedSourceTermNS
#endif
!
!//////////////////////////////////////////////////////////////////////// 
! 
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual &
#ifdef FLOW
                                                    , thermodynamics_ &
                                                    , dimensionless_  &
                                                    , refValues_ & 
#endif   
#ifdef CAHNHILLIARD
                                                    , multiphase_ &
#endif
                                                    , monitors, &
                                                      elapsedTime, &
                                                      CPUTime   )
!
!           --------------------------------------------------------
!           Called after the solution computed to allow, for example
!           error tests to be performed
!           --------------------------------------------------------
!
            use SMConstants
            use FTAssertions
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            use MLRK_hMortars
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
            real(kind=RP),             intent(in) :: elapsedTime
            real(kind=RP),             intent(in) :: CPUTime
!
!           ---------------
!           Local variables
!           ---------------
!
#if defined(NAVIERSTOKES)
            CHARACTER(LEN=29)                  :: testName = "MLRK h-mortars NS"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            CHARACTER(LEN=5), PARAMETER        :: varName(5) = ["rho  ", "rhou ", "rhov ", "rhow ", "rhoE "]
            INTEGER                            :: m, nMixed
            REAL(KIND=RP)                      :: error(5), mass, drift
            ! Sequential run, gfortran 13.3, RELEASE
            REAL(KIND=RP), PARAMETER           :: expectedError(5) = [4.2697757682484240E-03_RP, 1.1973940494803043E-02_RP, &
                                                                  5.2554005032979740E-03_RP, 7.2835115006913359E-03_RP, &
                                                                  1.2123009430619930E-01_RP]

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            call computeErrorAndMass(mesh, time, thermodynamics_ % gamma, dimensionless_ % Mach, error, mass)
            drift = (mass - initialMass)/initialMass
            write(STD_OUT,'(A,5ES24.16)') " Error in L2 norm (rho, rhou, rhov, rhow, rhoE): ", error
            write(STD_OUT,'(A,ES24.16)')  " Total mass relative drift: ", drift

            do m = 1, 5
               if ( expectedError(m) == 0.0_RP ) cycle
               CALL FTAssert(test = abs(error(m) - expectedError(m)) <= 1.0e-8_RP*expectedError(m), &
                             msg  = "L2 norm of " // trim(varName(m)) // " (relative error)")
            end do
            ! Not round-off: MLRK does not conserve mass exactly at the level jumps between conforming elements
            CALL FTAssert(test = abs(drift) <= 1.0e-9_RP, msg = "Total mass relative drift")

            ! With MPI the small elements of a mortar are in other ranks
            if ( mesh % no_of_elements == mesh % no_of_allElements ) then
               nMixed = noOfMixedMortars(mesh)
               write(STD_OUT,'(A,I0)') " Mortars with small elements at different levels: ", nMixed
               CALL FTAssert(test = nMixed > 0, msg = "Mortars with small elements at different levels")
            end if

            CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

            IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
               WRITE(6,*) testName, " ... Passed"
            ELSE
               WRITE(6,*) testName, " ... Failed"
               error stop 99
            END IF
            WRITE(6,*)

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager
#endif
         END SUBROUTINE UserDefinedFinalize
!
!//////////////////////////////////////////////////////////////////////// 
! 
      SUBROUTINE UserDefinedTermination
!
!        -----------------------------------------------
!        Called at the the end of the main driver after 
!        everything else is done.
!        -----------------------------------------------
!
         IMPLICIT NONE  
      END SUBROUTINE UserDefinedTermination
