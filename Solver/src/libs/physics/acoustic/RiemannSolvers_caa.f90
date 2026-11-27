#include "Includes.h"
module RiemannSolvers_CAAKeywordsModule

     integer,                       parameter :: KEYWORD_LENGTH           = 132
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_SOLVER_NAME_KEY  = "riemann solver"
     character(len=KEYWORD_LENGTH), parameter :: LAMBDA_STABILIZATION_KEY = "lambda stabilization"
!
!    --------------------------
!    Riemann solver definitions
!    --------------------------
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_CENTRAL_NAME    = "central"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_LXF_NAME        = "lax-friedrichs"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_EXACT_NAME      = "exact"

     enum, bind(C)
        enumerator :: RIEMANN_LXF = 1, RIEMANN_CENTRAL, RIEMANN_EXACT
     end enum

end module RiemannSolvers_CAAKeywordsModule
!
!////////////////////////////////////////////////////////////////////////
!
module RiemannSolvers_CAA
   use SMConstants
   use Physics_CAA
   use PhysicsStorage_CAA
   use VariableConversion_CAA
   use FluidData_CAA

   implicit none

   private
   public whichRiemannSolver
   public SetRiemannSolver, DescribeRiemannSolver
   public RiemannSolver

   abstract interface
      subroutine RiemannSolverFCN(QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, flux)
         use SMConstants
         use PhysicsStorage_CAA
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: QbaseL(1:NCONSB)
         real(kind=RP), intent(in)       :: QbaseR(1:NCONSB)
         real(kind=RP), intent(in)       :: nHat(1:NDIM)
         real(kind=RP), intent(in)       :: t1(1:NDIM)
         real(kind=RP), intent(in)       :: t2(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
      end subroutine RiemannSolverFCN
   end interface

   procedure(RiemannSolverFCN),      protected, pointer  :: RiemannSolver      => NULL()

   integer, protected :: whichRiemannSolver = -1
   integer, protected :: whichAverage = -1
   real(RP)           :: lambdaStab = 1.0_RP
!
!  ========
   contains
!  ========
!
      subroutine SetRiemannSolver(controlVariables)
!
!        -------
!        Modules
!        -------
         use Utilities, only: toLower
         use FTValueDictionaryClass
         use RiemannSolvers_CAAKeywordsModule
!
!        ---------
!        Interface
!        ---------
         type(FTValueDictionary), intent(in) :: controlVariables
!
!        ---------------
!        Local variables
!        ---------------
         character(len=KEYWORD_LENGTH) :: keyword

!
!        ---------------------------------------------
!        Choose the Riemann solver (by default is LF)
!        ---------------------------------------------
         if (controlVariables % containsKey(RIEMANN_SOLVER_NAME_KEY)) then

            keyword = controlVariables % stringValueForKey(RIEMANN_SOLVER_NAME_KEY, KEYWORD_LENGTH)
            call toLower(keyword)

            select case (keyword)
            case (RIEMANN_LXF_NAME)
               RiemannSolver => LxFRiemannSolver
               whichRiemannSolver = RIEMANN_LXF

            case (RIEMANN_EXACT_NAME)
               RiemannSolver => ExactRiemannSolver
               whichRiemannSolver = RIEMANN_EXACT

            case (RIEMANN_CENTRAL_NAME)
               RiemannSolver => CentralRiemannSolver
               whichRiemannSolver = RIEMANN_CENTRAL

            case default
               print*, "Riemann Solver not recognized."
               errorMessage(STD_OUT)
               error stop

            end select

         else
!
!           Select LF by default
!           ---------------------
            RiemannSolver => LxFRiemannSolver
            whichRiemannSolver = RIEMANN_LXF

         end if
!
!        --------------------
!        Lambda stabilization
!        --------------------
         if (controlVariables % containsKey(LAMBDA_STABILIZATION_KEY)) then
            lambdaStab = controlVariables % doublePrecisionValueForKey(LAMBDA_STABILIZATION_KEY)

         else
!
!           By default, lambda is 1 (full upwind stabilization)
!           ---------------------------------------------------
            lambdaStab = 1.0_RP

         end if
!
!        If central fluxes are used, set lambdaStab to zero
!        --------------------------------------------------
         if (whichRiemannSolver .eq. RIEMANN_CENTRAL) lambdaStab = 0.0_RP
!
      end subroutine SetRiemannSolver

      subroutine DescribeRiemannSolver
!
!        -------
!        Modules
!        -------
         use RiemannSolvers_CAAKeywordsModule

         select case (whichRiemannSolver)
         case (RIEMANN_LXF)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Lax-Friedrichs"
            write(STD_OUT,'(30X,A,A30,F10.3)') "->","Lambda stabilization: ", lambdaStab

         case (RIEMANN_CENTRAL)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Central"

         case (RIEMANN_EXACT)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Exact (homogeneous APE)"

         end select

      end subroutine DescribeRiemannSolver
!
!///////////////////////////////////////////////////////////////////////////////////////////
!
!        Riemann solvers
!        ---------------
!
!///////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine CentralRiemannSolver(QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, flux)
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: QbaseL(1:NCONSB)
         real(kind=RP), intent(in)       :: QbaseR(1:NCONSB)
         real(kind=RP), intent(in)       :: nHat(1:NDIM), t1(NDIM), t2(NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP) :: QLRot(NCONS), QRRot(NCONS)
         real(kind=RP) :: QbaseLRot(NCONSB), QbaseRRot(NCONSB)
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------
         call RotateState(QLeft , nHat, t1, t2, QLRot)
         call RotateState(QRight, nHat, t1, t2, QRRot)
         call RotateBaseState(QbaseL, nHat, t1, t2, QbaseLRot)
         call RotateBaseState(QbaseR, nHat, t1, t2, QbaseRRot)
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         call StandardAverage(QLRot, QRRot, QbaseLRot, QbaseRRot, flux)
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(2:4) = nHat*flux(2) + t1*flux(3) + t2*flux(4)

      end subroutine CentralRiemannSolver
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE LxFRiemannSolver( QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, flux )
         implicit none
!
!        ---------
!        Arguments
!        ---------
!
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: QbaseL(1:NCONSB)
         real(kind=RP), intent(in)       :: QbaseR(1:NCONSB)
         real(kind=RP), intent(in)       :: nHat(1:NDIM)
         real(kind=RP), intent(in)       :: t1(1:NDIM)
         real(kind=RP), intent(in)       :: t2(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local Variables
!        ---------------
!
         real(kind=RP) :: QLRot(NCONS), QRRot(NCONS)
         real(kind=RP) :: QbaseLRot(NCONSB), QbaseRRot(NCONSB)
         real(kind=RP) :: lambda, stab(NCONS)
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------
         call RotateState(QLeft , nHat, t1, t2, QLRot)
         call RotateState(QRight, nHat, t1, t2, QRRot)
         call RotateBaseState(QbaseL, nHat, t1, t2, QbaseLRot)
         call RotateBaseState(QbaseR, nHat, t1, t2, QbaseRRot)
!
!        Eigenvalues: lambda = max(|u_baseL|,|u_baseR|) + max(aL,aR)
!        -----------
         lambda = max(abs(QbaseLRot(IBU)), abs(QbaseRRot(IBU))) + sqrt(max(QbaseLRot(IBA2), QbaseRRot(IBA2)))
!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         call StandardAverage(QLRot, QRRot, QbaseLRot, QbaseRRot, flux)
!
!        Compute the Lax-Friedrichs stabilization
!        ----------------------------------------
         stab = 0.5_RP * lambda * (QRRot - QLRot)
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         flux = flux - lambdaStab * stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(2:4) = nHat*flux(2) + t1*flux(3) + t2*flux(4)

      END SUBROUTINE LxFRiemannSolver
!
!     ////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE ExactRiemannSolver( QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, flux )
!
!        **********************************************************************************************
!           Exact upwind (Godunov) flux of the APE-1/4 in a homogeneous medium with mean flow
!           (derived at UPM "Exact Upwind Riemann Solver for the APE").
!
!           Average-minus-penalization form, in the face frame (n, t1, t2):
!
!              F* = {{F_n}} - 1/2 |P_n| [[q]],      [[.]] = (.)_R - (.)_L
!
!              |P_n| [[q]] = ( c0 [[p']] + Z0 (U_n [[u_n']] + U_t1 [[u_t1']] + U_t2 [[u_t2']]) ,  -> pressure
!                              U_n/Z0 [[p']] + c0 [[u_n']] , 0 , 0 )                              -> momentum
!
!           with Z0 = rho0 c0. Eigenvalues U_n - c0, 0, 0, U_n + c0. The penalization swaps the two
!           physical flux components: the pressure row is penalized by the jump of the Bernoulli
!           scalar p'/rho0 + U0.u', the momentum row by the jump of the pressure flux.
!           For constant coefficients this is exactly P_n^+ q_L + P_n^- q_R.
!
!           {{F_n}} uses the base flow of each side (consistent with the volume flux). |P_n| uses the
!           arithmetic mean of the two base states; when they are equal the flux is exact.
!           Supersonic normal mean flow (|M_n| >= 1): full upwinding, F* = F_n(q_L) or F_n(q_R).
!        **********************************************************************************************
!
         IMPLICIT NONE
!
!        ---------
!        Arguments
!        ---------
!
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: QbaseL(1:NCONSB)
         real(kind=RP), intent(in)       :: QbaseR(1:NCONSB)
         real(kind=RP), intent(in)       :: nHat(1:NDIM)
         real(kind=RP), intent(in)       :: t1(1:NDIM)
         real(kind=RP), intent(in)       :: t2(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local Variables
!        ---------------
!
         real(kind=RP) :: QLRot(NCONS), QRRot(NCONS)
         real(kind=RP) :: QbaseLRot(NCONSB), QbaseRRot(NCONSB)
         real(kind=RP) :: rho0, c0, Z0, Un, Ut1, Ut2, Mn
         real(kind=RP) :: dp, dun, dut1, dut2
         real(kind=RP) :: stab(NCONS)
!
!        Rotate the perturbation and the base flow to the face frame (n, t1, t2)
!        -----------------------------------------------------------------------
         call RotateState(QLeft , nHat, t1, t2, QLRot)
         call RotateState(QRight, nHat, t1, t2, QRRot)
         call RotateBaseState(QbaseL, nHat, t1, t2, QbaseLRot)
         call RotateBaseState(QbaseR, nHat, t1, t2, QbaseRRot)
!
!        Mean base state at the face, used in |P_n|
!        ------------------------------------------
         rho0 = 0.5_RP * (QbaseLRot(IBRHO) + QbaseRRot(IBRHO))
         c0   = sqrt(0.5_RP * (QbaseLRot(IBA2) + QbaseRRot(IBA2)))
         Un   = 0.5_RP * (QbaseLRot(IBU) + QbaseRRot(IBU))
         Ut1  = 0.5_RP * (QbaseLRot(IBV) + QbaseRRot(IBV))
         Ut2  = 0.5_RP * (QbaseLRot(IBW) + QbaseRRot(IBW))
         Z0   = rho0 * c0
         Mn   = Un / c0

         if ( Mn .ge. 1.0_RP ) then
!
!           All waves right-going
!           ---------------------
            call APEFlux1D(QLRot, flux, Qbase=QbaseLRot)

         else if ( Mn .le. -1.0_RP ) then
!
!           All waves left-going
!           --------------------
            call APEFlux1D(QRRot, flux, Qbase=QbaseRRot)

         else
!
!           Subsonic: average minus the exact |P_n| penalization
!           ----------------------------------------------------
            call StandardAverage(QLRot, QRRot, QbaseLRot, QbaseRRot, flux)

            dp   = QRRot(ICAAP) - QLRot(ICAAP)
            dun  = QRRot(ICAAU) - QLRot(ICAAU)
            dut1 = QRRot(ICAAV) - QLRot(ICAAV)
            dut2 = QRRot(ICAAW) - QLRot(ICAAW)

            stab          = 0.0_RP
            stab(ICAAU)   = 0.5_RP * ( Un * dp / Z0 + c0 * dun )
            stab(ICAAP)   = 0.5_RP * ( c0 * dp + Z0 * ( Un * dun + Ut1 * dut1 + Ut2 * dut2 ) )

            flux = flux - stab

         end if
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(2:4) = nHat*flux(2) + t1*flux(3) + t2*flux(4)

      END SUBROUTINE ExactRiemannSolver
!
!////////////////////////////////////////////////////////////////////////////////////////////
!
!        Rotation to the face frame
!        --------------------------
!
!////////////////////////////////////////////////////////////////////////////////////////////
!
      pure subroutine RotateState(Q, nHat, t1, t2, QRot)
!
!        (rho', u', v', w', p') -> (rho', u_n', u_t1', u_t2', p')
!
         implicit none
         real(kind=RP), intent(in)  :: Q(1:NCONS)
         real(kind=RP), intent(in)  :: nHat(1:NDIM), t1(1:NDIM), t2(1:NDIM)
         real(kind=RP), intent(out) :: QRot(1:NCONS)

         QRot(ICAARHO) = Q(ICAARHO)
         QRot(ICAAU)   = sum( Q(ICAAU:ICAAW) * nHat )
         QRot(ICAAV)   = sum( Q(ICAAU:ICAAW) * t1   )
         QRot(ICAAW)   = sum( Q(ICAAU:ICAAW) * t2   )
         QRot(ICAAP)   = Q(ICAAP)

      end subroutine RotateState

      pure subroutine RotateBaseState(Qbase, nHat, t1, t2, QbaseRot)
!
!        (rho0, U0, V0, W0, p0, c0^2) -> (rho0, U_n, U_t1, U_t2, p0, c0^2)
!
         implicit none
         real(kind=RP), intent(in)  :: Qbase(1:NCONSB)
         real(kind=RP), intent(in)  :: nHat(1:NDIM), t1(1:NDIM), t2(1:NDIM)
         real(kind=RP), intent(out) :: QbaseRot(1:NCONSB)

         QbaseRot(IBRHO) = Qbase(IBRHO)
         QbaseRot(IBU)   = sum( Qbase(IBU:IBW) * nHat )
         QbaseRot(IBV)   = sum( Qbase(IBU:IBW) * t1   )
         QbaseRot(IBW)   = sum( Qbase(IBU:IBW) * t2   )
         QbaseRot(IBP)   = Qbase(IBP)
         QbaseRot(IBA2)  = Qbase(IBA2)

      end subroutine RotateBaseState


!////////////////////////////////////////////////////////////////////////////////////////////
!
!        Averaged states functions
!        -------------------------
!
!     To this averages, the states QLeft and QRight velocities have already been rotated,
!  so that only the first flux component has to be computed (Rotational invariance, see
!  E.F. Toro - Riemann solvers and numerical methods for fluid dynamics. Page 105).
!
!  Implemented two-point averages are:
!     -> Standard: Central fluxes
!
!////////////////////////////////////////////////////////////////////////////////////////////
      subroutine StandardAverage(QLeft, QRight, QbaseL, QbaseR, flux)
!
!        *********************************************************************
!           Computes the standard average of the two states:
!              F* = {{F}} = 0.5 * (FL + FR)
!
!           State vectors are rotated.
!        *********************************************************************
!
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: QbaseL(1:NCONSB)
         real(kind=RP), intent(in)       :: QbaseR(1:NCONSB)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP), dimension(1:NCONS)     :: fL, fR

!
!        Compute the flux
!        ----------------
         call APEFlux1D(QRight, fR, Qbase=QbaseR)
         call APEFlux1D(QLeft,  fL, Qbase=QbaseL)

         flux = 0.5_RP*(fR+fL)

      end subroutine StandardAverage

end module RiemannSolvers_CAA
