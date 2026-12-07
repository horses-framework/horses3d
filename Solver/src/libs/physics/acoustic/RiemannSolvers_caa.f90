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
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_EXACT_HET_NAME  = "exact-heterogeneous"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_EXACT_SUP_NAME  = "exact-supersonic"

     enum, bind(C)
        enumerator :: RIEMANN_LXF = 1, RIEMANN_CENTRAL, RIEMANN_EXACT, RIEMANN_EXACT_HET, RIEMANN_EXACT_SUP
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
      subroutine RiemannSolverFCN(QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, fL, fR)
         use SMConstants
         use PhysicsStorage_CAA
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: QbaseL(1:NCONSB)
         real(kind=RP), intent(in)       :: QbaseR(1:NCONSB)
         real(kind=RP), intent(in)       :: nHat(1:NDIM)
         real(kind=RP), intent(in)       :: t1(1:NDIM)
         real(kind=RP), intent(in)       :: t2(1:NDIM)
         real(kind=RP), intent(out)      :: fL(1:NCONS)   !< numerical flux returned to the left element
         real(kind=RP), intent(out)      :: fR(1:NCONS)   !< numerical flux returned to the right element (nHat from L to R)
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

            case (RIEMANN_EXACT_HET_NAME)
               RiemannSolver => ExactHeterogeneousRiemannSolver
               whichRiemannSolver = RIEMANN_EXACT_HET

            case (RIEMANN_EXACT_SUP_NAME)
               RiemannSolver => ExactSupersonicRiemannSolver
               whichRiemannSolver = RIEMANN_EXACT_SUP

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

         case (RIEMANN_EXACT_HET)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Exact (heterogeneous APE)"

         case (RIEMANN_EXACT_SUP)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Exact (supersonic base flow)"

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
      subroutine CentralRiemannSolver(QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, fL, fR)
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: QbaseL(1:NCONSB)
         real(kind=RP), intent(in)       :: QbaseR(1:NCONSB)
         real(kind=RP), intent(in)       :: nHat(1:NDIM), t1(NDIM), t2(NDIM)
         real(kind=RP), intent(out)      :: fL(1:NCONS)   !< numerical flux returned to the left element
         real(kind=RP), intent(out)      :: fR(1:NCONS)   !< numerical flux returned to the right element (nHat from L to R)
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
         call StandardAverage(QLRot, QRRot, QbaseLRot, QbaseRRot, fL)
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         fL(2:4) = nHat*fL(2) + t1*fL(3) + t2*fL(4)

!
!        Conservative flux: the same value is returned to both sides
!        -------------------------------------------------------------
         fR = fL

      end subroutine CentralRiemannSolver
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE LxFRiemannSolver( QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, fL, fR)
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
         real(kind=RP), intent(out)      :: fL(1:NCONS)   !< numerical flux returned to the left element
         real(kind=RP), intent(out)      :: fR(1:NCONS)   !< numerical flux returned to the right element (nHat from L to R)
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
         call StandardAverage(QLRot, QRRot, QbaseLRot, QbaseRRot, fL)
!
!        Compute the Lax-Friedrichs stabilization
!        ----------------------------------------
         stab = 0.5_RP * lambda * (QRRot - QLRot)
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         fL = fL - lambdaStab * stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         fL(2:4) = nHat*fL(2) + t1*fL(3) + t2*fL(4)

!
!        Conservative flux: the same value is returned to both sides
!        -------------------------------------------------------------
         fR = fL

      END SUBROUTINE LxFRiemannSolver
!
!     ////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE ExactRiemannSolver( QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, fL, fR)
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
!           Valid for subsonic normal mean flow, |M_n| < 1. Supersonic faces: ExactSupersonicRiemannSolver.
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
         real(kind=RP), intent(out)      :: fL(1:NCONS)   !< numerical flux returned to the left element
         real(kind=RP), intent(out)      :: fR(1:NCONS)   !< numerical flux returned to the right element (nHat from L to R)
!
!        ---------------
!        Local Variables
!        ---------------
!
         real(kind=RP) :: QLRot(NCONS), QRRot(NCONS)
         real(kind=RP) :: QbaseLRot(NCONSB), QbaseRRot(NCONSB)
         real(kind=RP) :: rho0, c0, Z0, Un, Ut1, Ut2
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
!
!        Average minus the exact |P_n| penalization
!        ------------------------------------------
         call StandardAverage(QLRot, QRRot, QbaseLRot, QbaseRRot, fL)

         dp   = QRRot(ICAAP) - QLRot(ICAAP)
         dun  = QRRot(ICAAU) - QLRot(ICAAU)
         dut1 = QRRot(ICAAV) - QLRot(ICAAV)
         dut2 = QRRot(ICAAW) - QLRot(ICAAW)

         stab          = 0.0_RP
         stab(ICAAU)   = 0.5_RP * ( Un * dp / Z0 + c0 * dun )
         stab(ICAAP)   = 0.5_RP * ( c0 * dp + Z0 * ( Un * dun + Ut1 * dut1 + Ut2 * dut2 ) )

         fL = fL - stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         fL(2:4) = nHat*fL(2) + t1*fL(3) + t2*fL(4)

!
!        Conservative flux: the same value is returned to both sides
!        -------------------------------------------------------------
         fR = fL

      END SUBROUTINE ExactRiemannSolver
!
!     ////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE ExactHeterogeneousRiemannSolver( QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, fL, fR)
!
!        **********************************************************************************************
!           Exact upwind flux of the APE-1/4 across a face where the medium (rho0, c0) and the mean
!           flow U0 may be discontinuous ("Exact Upwind Riemann Solver for
!           the APE in Heterogeneous Media").
!
!           Material-normalized fluxes on each side s = L, R (rotation invariant, no t1, t2 needed):
!
!              G1_s = u_n' + U_n,s p' / K_s         = F_p,s / K_s       (K_s = rho_s c_s^2)
!              G2_s = p'   + rho_s U0_s . u'        = rho_s F_u,s       (Bernoulli scalar)
!
!           Interface conditions [G1] = [G2] = 0 (energy conserving, material interface) and the
!           incoming invariants G2 + Z_L G1 (from L) and G2 - Z_R G1 (from R), Z_s = rho_s c_s:
!
!              G1* = ( Z_L G1_L + Z_R G1_R - [G2] ) / (Z_L + Z_R)
!              G2* = ( Z_R G2_L + Z_L G2_R - Z_L Z_R [G1] ) / (Z_L + Z_R)
!
!           Each element gets the flux of its own medium at the shared interface values:
!
!              F_s* = ( 0, (G2*/rho_s) nHat, K_s G1* )      (state order rho', u', v', w', p')
!
!           fL /= fR when the medium jumps (non-conservative, well balanced: no correction when
!           [G1] = [G2] = 0). With equal base states on both sides it reduces to ExactRiemannSolver.
!           Valid for subsonic normal mean flow on both sides, |M_n,s| < 1. Supersonic faces:
!           ExactSupersonicRiemannSolver.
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
         real(kind=RP), intent(out)      :: fL(1:NCONS)   !< numerical flux returned to the left element
         real(kind=RP), intent(out)      :: fR(1:NCONS)   !< numerical flux returned to the right element (nHat from L to R)
!
!        ---------------
!        Local Variables
!        ---------------
!
         real(kind=RP) :: rhoL, cL, KL, ZL, UnL, G1L, G2L
         real(kind=RP) :: rhoR, cR, KR, ZR, UnR, G1R, G2R
         real(kind=RP) :: G1s, G2s
!
!        Base state of each side
!        -----------------------
         rhoL = QbaseL(IBRHO)
         rhoR = QbaseR(IBRHO)
         cL   = sqrt(QbaseL(IBA2))
         cR   = sqrt(QbaseR(IBA2))
         KL   = rhoL * QbaseL(IBA2)
         KR   = rhoR * QbaseR(IBA2)
         ZL   = rhoL * cL
         ZR   = rhoR * cR
         UnL  = sum( QbaseL(IBU:IBW) * nHat )
         UnR  = sum( QbaseR(IBU:IBW) * nHat )
!
!        Material-normalized fluxes
!        --------------------------
         G1L = sum( QLeft(ICAAU:ICAAW)  * nHat ) + UnL * QLeft(ICAAP)  / KL
         G1R = sum( QRight(ICAAU:ICAAW) * nHat ) + UnR * QRight(ICAAP) / KR
         G2L = QLeft(ICAAP)  + rhoL * sum( QbaseL(IBU:IBW) * QLeft(ICAAU:ICAAW)  )
         G2R = QRight(ICAAP) + rhoR * sum( QbaseR(IBU:IBW) * QRight(ICAAU:ICAAW) )
!
!        Shared interface values
!        -----------------------
         G1s = ( ZL * G1L + ZR * G1R - (G2R - G2L) ) / (ZL + ZR)
         G2s = ( ZR * G2L + ZL * G2R - ZL * ZR * (G1R - G1L) ) / (ZL + ZR)
!
!        Flux of each medium
!        -------------------
         fL(ICAARHO)     = 0.0_RP
         fL(ICAAU:ICAAW) = (G2s / rhoL) * nHat
         fL(ICAAP)       = KL * G1s

         fR(ICAARHO)     = 0.0_RP
         fR(ICAAU:ICAAW) = (G2s / rhoR) * nHat
         fR(ICAAP)       = KR * G1s

      END SUBROUTINE ExactHeterogeneousRiemannSolver
!
!     ////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE ExactSupersonicRiemannSolver( QLeft, QRight, QbaseL, QbaseR, nHat, t1, t2, fL, fR)
!
!        **********************************************************************************************
!           Exact flux of the APE-1/4 for supersonic normal mean flow, |M_n| > 1 at the face: all
!           waves travel in the direction of U_n, so the interface state is the upwind one
!           (theo/summary.tex, Remark "supersonic"). Valid for homogeneous and heterogeneous media,
!           with the material-normalized fluxes of ExactHeterogeneousRiemannSolver:
!
!              G* = G_L  (U_n > 0),    G* = G_R  (U_n < 0),    U_n = mean normal base velocity
!
!              F_s* = ( 0, (G2*/rho_s) nHat, K_s G1* ),   s = L, R
!
!           The upwind element gets its own physical flux, F_L* = P_n,L q_L (U_n > 0); with equal
!           base states fR = fL. Must only be used where |M_n| > 1: it is not upwind for subsonic
!           faces, where ExactRiemannSolver or ExactHeterogeneousRiemannSolver must be used.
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
         real(kind=RP), intent(out)      :: fL(1:NCONS)   !< numerical flux returned to the left element
         real(kind=RP), intent(out)      :: fR(1:NCONS)   !< numerical flux returned to the right element (nHat from L to R)
!
!        ---------------
!        Local Variables
!        ---------------
!
         real(kind=RP) :: rhoL, KL, UnL, G1L, G2L
         real(kind=RP) :: rhoR, KR, UnR, G1R, G2R
         real(kind=RP) :: wL, G1s, G2s
!
!        Base state of each side
!        -----------------------
         rhoL = QbaseL(IBRHO)
         rhoR = QbaseR(IBRHO)
         KL   = rhoL * QbaseL(IBA2)
         KR   = rhoR * QbaseR(IBA2)
         UnL  = sum( QbaseL(IBU:IBW) * nHat )
         UnR  = sum( QbaseR(IBU:IBW) * nHat )
!
!        Material-normalized fluxes
!        --------------------------
         G1L = sum( QLeft(ICAAU:ICAAW)  * nHat ) + UnL * QLeft(ICAAP)  / KL
         G1R = sum( QRight(ICAAU:ICAAW) * nHat ) + UnR * QRight(ICAAP) / KR
         G2L = QLeft(ICAAP)  + rhoL * sum( QbaseL(IBU:IBW) * QLeft(ICAAU:ICAAW)  )
         G2R = QRight(ICAAP) + rhoR * sum( QbaseR(IBU:IBW) * QRight(ICAAU:ICAAW) )
!
!        Upwind interface values: weight 1 for the left side if U_n > 0, 0 otherwise
!        ---------------------------------------------------------------------------
         wL  = merge(1.0_RP, 0.0_RP, UnL + UnR > 0.0_RP)
         G1s = wL * G1L + (1.0_RP - wL) * G1R
         G2s = wL * G2L + (1.0_RP - wL) * G2R
!
!        Flux of each medium
!        -------------------
         fL(ICAARHO)     = 0.0_RP
         fL(ICAAU:ICAAW) = (G2s / rhoL) * nHat
         fL(ICAAP)       = KL * G1s

         fR(ICAARHO)     = 0.0_RP
         fR(ICAAU:ICAAW) = (G2s / rhoR) * nHat
         fR(ICAAP)       = KR * G1s

      END SUBROUTINE ExactSupersonicRiemannSolver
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
