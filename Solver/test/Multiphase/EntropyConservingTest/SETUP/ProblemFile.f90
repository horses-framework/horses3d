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
#include "Includes.h"
#ifdef MULTIPHASE
module EntropyConservingChemCheck
   implicit none

   private
   public :: CheckChemicalPotential

contains

   subroutine CheckChemicalPotential(mesh, multiphase_, monitors, iter, logarithmic_test)
      use SMConstants, only: RP, LINE_LENGTH
      use FTAssertions, only: FTAssert
      use HexMeshClass, only: HexMesh
      use PhysicsStorage, only: IMC
      use FluidData, only: Multiphase_t
      use FluidData_CH, only: CHEMFE_POLYNOMIAL, CHEMFE_LOGARITHMIC
      use MonitorsClass, only: Monitor_t
      use FileReaders, only: ReadControlFile
      use FTValueDictionaryClass, only: FTValueDictionary
      use Physics_CHKeywordsModule, only: CHEM_FREE_ENERGY_KEY, CHEM_FE_POLYNOMIAL_NAME, CHEM_FE_LOGARITHMIC_NAME
      use Utilities, only: toLower
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      class(HexMesh),     intent(in)  :: mesh
      type(Multiphase_t), intent(in)  :: multiphase_
      type(Monitor_t),    intent(in)  :: monitors
      integer,            intent(in)  :: iter
      logical,            intent(out) :: logarithmic_test
      type(FTValueDictionary)         :: control
      character(len=LINE_LENGTH)      :: requested
      integer                         :: expected_potential, expected_steps, eID, i, j, k, eq
      integer                         :: nx, ny, nz
!     Same scaled recomputation budget as the existing chemical-potential diagnostic.
      real(RP), parameter             :: MU_CHECK_ULPS = 256._RP
      real(RP)                        :: c, lap, dfe, polynomial_dfe, tau, mu_ratio, separation, mu_error, point_separation
      real(RP)                        :: mu_val, mon1, mon2
      logical                         :: finite_state, check_ok

      call control % initWithSize(16)
      call ReadControlFile(control)
      requested = CHEM_FE_POLYNOMIAL_NAME
      if (control % containsKey(CHEM_FREE_ENERGY_KEY)) &
         requested = control % stringValueForKey(CHEM_FREE_ENERGY_KEY, LINE_LENGTH)
      call toLower(requested)
      expected_steps = control % integerValueForKey("number of time steps")
      call control % destruct()
      logarithmic_test = trim(requested) == CHEM_FE_LOGARITHMIC_NAME
      select case (trim(requested))
      case (CHEM_FE_POLYNOMIAL_NAME)
         expected_potential = CHEMFE_POLYNOMIAL
      case (CHEM_FE_LOGARITHMIC_NAME)
         expected_potential = CHEMFE_LOGARITHMIC
      case default
         call FTAssert(.false., "Requested chemical free energy is recognized")
         return
      end select
      call FTAssert(multiphase_ % chemFE == expected_potential, "Requested and actual chemical free energy agree")
      if (multiphase_ % chemFE /= expected_potential) return
      call FTAssert(iter == expected_steps, "The specified number of steps is completed")

      finite_state = .true.
      do eID = 1, size(mesh % elements)
         nx = mesh % elements(eID) % Nxyz(1)
         ny = mesh % elements(eID) % Nxyz(2)
         nz = mesh % elements(eID) % Nxyz(3)
         do k = 0, nz
            do j = 0, ny
               do i = 0, nx
                  do eq = lbound(mesh % elements(eID) % storage % QNS, 1), ubound(mesh % elements(eID) % storage % QNS, 1)
                     if (.not. ieee_is_finite(mesh % elements(eID) % storage % QNS(eq,i,j,k))) finite_state = .false.
                  end do
                  if (.not. ieee_is_finite(mesh % elements(eID) % storage % c(1,i,j,k))) finite_state = .false.
                  if (.not. ieee_is_finite(mesh % elements(eID) % storage % cDot(1,i,j,k))) finite_state = .false.
                  if (.not. ieee_is_finite(mesh % elements(eID) % storage % mu(1,i,j,k))) finite_state = .false.
               end do
            end do
         end do
      end do
      mon1 = monitors % volumeMonitors(1) % values(1,1)
      mon2 = monitors % volumeMonitors(2) % values(1,1)
      finite_state = finite_state .and. ieee_is_finite(mon1) .and. ieee_is_finite(mon2)
      call FTAssert(finite_state, "State, chemical-potential fields and entropy monitors are finite")
      if (.not. finite_state) return

!     Use the committed concentration and the solver's retained discrete Laplacian.
      mu_ratio = 0._RP
      separation = 0._RP
      do eID = 1, size(mesh % elements)
         nx = mesh % elements(eID) % Nxyz(1)
         ny = mesh % elements(eID) % Nxyz(2)
         nz = mesh % elements(eID) % Nxyz(3)
         do k = 0, nz
            do j = 0, ny
               do i = 0, nx
                  c = mesh % elements(eID) % storage % QNS(IMC,i,j,k)
                  mu_val = mesh % elements(eID) % storage % mu(1,i,j,k)
                  lap = -1.5_RP * multiphase_ % eps * multiphase_ % sigma * mesh % elements(eID) % storage % cDot(1,i,j,k)
                  polynomial_dfe = 48._RP * multiphase_ % sigma * multiphase_ % invEps * c*(c-1._RP)*(c-0.5_RP)
                  dfe = polynomial_dfe
                  if (logarithmic_test) then
                     if (c < multiphase_ % regC(1)) then
                        dfe = multiphase_ % regDFE(1) + multiphase_ % regD2FE(1)*(c-multiphase_ % regC(1))
                     else if (c > multiphase_ % regC(2)) then
                        dfe = multiphase_ % regDFE(2) + multiphase_ % regD2FE(2)*(c-multiphase_ % regC(2))
                     else
                        dfe = multiphase_ % theta*log(c/(1._RP-c)) + multiphase_ % thetaC*(1._RP-2._RP*c)
                     end if
                  end if
                  tau = MU_CHECK_ULPS*epsilon(1._RP)*max(1._RP, abs(mu_val), abs(lap), abs(dfe))
!                 Check every recomputed quantity before the maximum reduction.
                  if (.not. (ieee_is_finite(lap) .and. ieee_is_finite(dfe) .and. &
                             ieee_is_finite(polynomial_dfe) .and. ieee_is_finite(tau))) then
                     finite_state = .false.
                     cycle
                  end if
                  if (tau <= 0._RP) then
                     finite_state = .false.
                     cycle
                  end if
                  mu_error = abs(lap+dfe-mu_val)/tau
                  point_separation = 0._RP
                  if (logarithmic_test) point_separation = abs(dfe-polynomial_dfe)/tau
                  if (.not. (ieee_is_finite(mu_error) .and. ieee_is_finite(point_separation))) then
                     finite_state = .false.
                     cycle
                  end if
                  mu_ratio = max(mu_ratio, mu_error)
                  separation = max(separation, point_separation)
               end do
            end do
         end do
      end do
      call FTAssert(finite_state, "Chemical-potential recomputation is finite")
      check_ok = ieee_is_finite(mu_ratio)
      if (check_ok) check_ok = mu_ratio <= 1._RP
      call FTAssert(check_ok, "Stored chemical potential matches independent recomputation")
      if (logarithmic_test) then
         check_ok = ieee_is_finite(separation)
         if (check_ok) check_ok = separation > 1._RP
         call FTAssert(check_ok, "The state distinguishes logarithmic and polynomial potentials")
      end if
      write(6,'(A,A,A,I0,2(A,ES24.16E3))') "CHEMFE_CHECK potential=", trim(requested), " steps=", iter, &
         " mu_ratio=", mu_ratio, " separation_ratio=", separation
!     Report the existing entropy monitors; no new energy-monotonicity assertion is added.
      write(6,'(A,2(A,ES24.16E3))') "CHEMFE_MONITORS", &
         " entropy_rate=", mon1, &
         " entropy_balance=", mon2
   end subroutine CheckChemicalPotential

end module EntropyConservingChemCheck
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
         real(kind=RP)  :: x(NDIM)
         real(kind=RP)  :: t
         real(kind=RP)  :: nHat(NDIM)
         real(kind=RP)  :: Q(NCONS)
         type(Thermodynamics_t), intent(in)  :: thermodynamics_
         type(Dimensionless_t),  intent(in)  :: dimensionless_
         type(RefValues_t),      intent(in)  :: refValues_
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
      end subroutine UserDefinedNeumann_f

#endif
!
!//////////////////////////////////////////////////////////////////////// 
! 
      SUBROUTINE UserDefinedPeriodicOperation_f(mesh, time, dt, Monitors)
         use SMConstants
         USE HexMeshClass
         use MonitorsClass
         IMPLICIT NONE
         CLASS(HexMesh)               :: mesh
         REAL(KIND=RP)                :: time
         REAL(KIND=RP)                :: dt
         type(Monitor_t), intent(in) :: monitors
      END SUBROUTINE UserDefinedPeriodicOperation_f
!
!//////////////////////////////////////////////////////////////////////// 
! 
#ifdef FLOW
      subroutine UserDefinedSourceTermNS_f(x, Q, time, S, thermodynamics_, dimensionless_, refValues_ &
#ifdef CAHNHILLIARD
,multiphase_ &
#endif
)
         use SMConstants
         USE HexMeshClass
         use FluidData
         use PhysicsStorage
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
      end subroutine UserDefinedSourceTermNS_f
#endif
!
!//////////////////////////////////////////////////////////////////////// 
! 
      SUBROUTINE UserDefinedFinalize_f(mesh, time, iter, maxResidual &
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
         real(kind=RP),             intent(in) :: elapsedTime
         real(kind=RP),             intent(in) :: CPUTime
      END SUBROUTINE UserDefinedFinalize_f

      SUBROUTINE UserDefinedTermination_f
         implicit none
      END SUBROUTINE UserDefinedTermination_f
   end interface
   
end module ProblemFileFunctions

         SUBROUTINE UserDefinedStartup
!
!        --------------------------------
!        Called before any other routines
!        --------------------------------
!
            IMPLICIT NONE  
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
!              - by default it sets an uniform initial
!                 condition.
!           ------------------------------------------------
!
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
!
!           ---------------
!           local variables
!           ---------------
!

            real(kind=RP), parameter :: x0 = -0.262053844469162_RP 
            real(kind=RP), parameter :: Vmax1 = 11.0561751684845_RP
            real(kind=RP), parameter :: Vmax2 = 1.05617516848446_RP
            real(kind=RP), parameter :: interface_width = 0.0424_RP

            integer :: i, j, k, eID
            real(kind=RP) :: x(NDIM), c, u, v, w, p, rho, sqrtRho

#ifdef MULTIPHASE

!           ---------------------------------------
!           Navier-Stokes default initial condition
!           ---------------------------------------
!
            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx 
                  
                  x =  mesh%elements(eID)%geom%x(:,i,j,k)
                  c = 0.5_RP + 0.5_RP * tanh( ( x(1) - x0 + &
                           (interface_width/10 * sin ( 10 * x(3) ) + &
                           interface_width/10 * sin ( 20 * x(2) ) ) ) / interface_width )

                  rho = dimensionless_ % rho(1) * c + dimensionless_ % rho(2) * (1.0_RP-c)
                  sqrtRho = sqrt(rho)
                  
                  u = 0._RP
                  v = 0._RP
           
                  w = Vmax1 * c + Vmax2 * ( 1.0_RP - c )
                  w = w * ( 1._RP - 4.0_RP*( x(1)*x(1) + x(2)*x(2) ))  

                  p = 0.0_RP
                  
                  mesh % elements(eID) % storage % q(:,i,j,k) = [c,sqrtRho*u,sqrtRho*v,sqrtRho*w, p]

               end do;        end do;        end do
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
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: Q(NCONS)
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_
!
!           ---------------
!           Local variables         
!           ---------------
!
            real(kind=RP), parameter :: x0 = -0.262053844469162_RP 
            real(kind=RP), parameter :: Vmax1 = 11.0561751684845_RP
            real(kind=RP), parameter :: Vmax2 = 1.05617516848446_RP

            real(kind=RP)  :: c, u, v, w, p, rho, sqrtRho

#ifdef MULTIPHASE

            c = 0.5_RP * (1.0_RP + tanh((x(IX)-x0)/0.0424_RP))

            rho = dimensionless_ % rho(1)*c + dimensionless_ % rho(2)*(1.0_RP - c)

            sqrtRho = sqrt(rho)

            u = 0.0_RP
            v = 0.0_RP

            w = Vmax1 * c + Vmax2 * (1.0_RP - c)
            w = w*(1.0_RP - 4.0_RP * (x(IX)*x(IX)+x(IY)*x(IY)))

            p = Q(IMP)

            Q = [c,sqrtRho*u, sqrtRho*v, sqrtRho*w, p]

#endif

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
!
!           ---------------
!           Local variables
!           ---------------
!
            real(kind=RP)  :: Q_aux(NCONS), rho, U_aux(NCONS)

#ifdef MULTIPHASE
         
            Q_aux = Q
!
!           Compute the state
!           -----------------
            call UserDefinedState1(x, t, nHat, Q_aux, thermodynamics_, dimensionless_, refValues_)

!
!           Get the entropy variables
!           -------------------------
            rho = dimensionless_ % rho(1)*Q(IMC) + dimensionless_ % rho(2)*(1.0_RP - Q(IMC))
            rho = max(min(rho,dimensionless_ % rho_max), dimensionless_ % rho_min)

            U_aux(IGMU)     = U(IGMU)
            U_aux(IMSQRHOU) = Q_aux(IMSQRHOU) / sqrt(rho)             
            U_aux(IMSQRHOV) = Q_aux(IMSQRHOV) / sqrt(rho)             
            U_aux(IMSQRHOW) = Q_aux(IMSQRHOW) / sqrt(rho)             
            U_aux(IMP)      = Q_aux(IMP)

            U = 0.5_RP * (U_aux + U)

#endif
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

#ifdef MULTIPHASE
            flux(IGMU) = 0.0_RP
#endif
         end subroutine UserDefinedNeumann1
#endif
!
!//////////////////////////////////////////////////////////////////////// 
! 
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors)
!
!           ----------------------------------------------------------
!           Called before every time-step to allow periodic operations
!           to be performed
!           ----------------------------------------------------------
!
            use SMConstants
            USE HexMeshClass
            use MonitorsClass
            IMPLICIT NONE
            CLASS(HexMesh)               :: mesh
            REAL(KIND=RP)                :: time
            REAL(KIND=RP)                :: dt
            type(Monitor_t), intent(in) :: monitors
            
         END SUBROUTINE UserDefinedPeriodicOperation
!
!//////////////////////////////////////////////////////////////////////// 
! 
#ifdef FLOW
         subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_ &
#ifdef CAHNHILLIARD
, multiphase_ &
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
!
!           ---------------
!           Local variables
!           ---------------
!
            integer  :: i, j, k, eID
!
!           Usage example
!           -------------
!           S(:) = x(1) + x(2) + x(3) + time
   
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
#ifdef MULTIPHASE
            use EntropyConservingChemCheck, only: CheckChemicalPotential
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
            real(kind=RP),             intent(in) :: elapsedTime
            real(kind=RP),             intent(in) :: CPUTime
            CHARACTER(LEN=29)                  :: testName           = "Multiphase:: Pipe"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
            real(kind=RP), parameter :: residuals_saved(5) = [  7.1078517814708857E+02_RP, &
                                                                4.6255275185794417E+03_RP, &
                                                                2.9389166901520975E+03_RP, &
                                                                2.3915958051890513E+04_RP, &
                                                                3.3733487700380390E+06_RP]
            real(kind=RP), parameter              :: entropyRate_saved =-7.8535366149447299E+01_RP
            real(kind=RP), parameter              :: entropyBal_saved = 1.8474111129762605E-13_RP
            integer :: i
#ifdef MULTIPHASE
            logical :: logarithmic_test
#endif

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()
#ifdef MULTIPHASE
!           Read the requested potential independently of the model returned by the solver.
            call CheckChemicalPotential(mesh, multiphase_, monitors, iter, logarithmic_test)
            if (logarithmic_test) then
               testName = "Multiphase:: Log potential"
            else
#endif
            
            CALL FTAssertEqual(expectedValue = entropyRate_saved+1.0_RP, &
                               actualValue   = monitors % volumeMonitors(1) % values(1,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Entropy-Rate")

            CALL FTAssertEqual(expectedValue = entropyBal_saved+1.0_RP, &
                               actualValue   = monitors % volumeMonitors(2) % values(1,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Entropy-Balance")

            CALL FTAssertEqual(expectedValue = residuals_saved(1)+100.0_RP, &
                               actualValue   = monitors % residuals % values(1,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Continuity Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(2)+100.0_RP, &
                               actualValue   = monitors % residuals % values(2,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "X-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(3)+100.0_RP, &
                               actualValue   = monitors % residuals % values(3,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Y-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(4)+100.0_RP, &
                               actualValue   = monitors % residuals % values(4,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Z-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(5)+100.0_RP, &
                               actualValue   = monitors % residuals % values(5,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Energy Residual")

#ifdef MULTIPHASE
            end if
#endif

            CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)
   
            IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
               WRITE(6,*) testName, " ... Passed"
#ifdef MULTIPHASE
               WRITE(6,'(A,I0,A)') "Selected chemistry and stored chemical potential checked after ", iter, " steps."
#else
               WRITE(6,*) "This test case has no expected solution yet, only checks the residual after 100 iterations."
#endif
            ELSE
               WRITE(6,*) testName, " ... Failed"
               WRITE(6,*) "NOTE: Failure is expected when the max eigenvalue procedure is changed."
               WRITE(6,*) "      If that is done, re-compute the expected values and modify this procedure"
                error stop 99
            END IF 
            WRITE(6,*)
            
            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager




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
      