#include "Includes.h"
      Module Physics_CHKeywordsModule
         IMPLICIT NONE 
         INTEGER, PARAMETER :: KEYWORD_LENGTH = 132
!
!        ******************
!        Required arguments
!        ******************
!
         character(len=KEYWORD_LENGTH), parameter    :: TCH_KEY               = "chem characteristic time (s)"
         character(len=KEYWORD_LENGTH), parameter    :: INTERFACE_WIDTH_KEY   = "interface width (m)"
         character(len=KEYWORD_LENGTH), parameter    :: INTERFACE_TENSION_KEY = "interface tension (n/m)"
         CHARACTER(LEN=KEYWORD_LENGTH), DIMENSION(3) :: physics_CHKeywords = [INTERFACE_WIDTH_KEY, &
                                                                              TCH_KEY,   &
                                                                              INTERFACE_TENSION_KEY ]
!
!        ****************************************************************************
!        Optional arguments of the logarithmic chemical free energy. They are read by
!        the multiphase solver only and are not in the required list above.
!        ****************************************************************************
!
         character(len=KEYWORD_LENGTH), parameter    :: CHEM_FREE_ENERGY_KEY     = "multiphase chemical free energy"
         character(len=KEYWORD_LENGTH), parameter    :: LOG_RATIO_KEY            = "multiphase logarithmic ratio"
         character(len=KEYWORD_LENGTH), parameter    :: LOG_REGULARIZATION_KEY   = "multiphase logarithmic regularization"
         character(len=KEYWORD_LENGTH), parameter    :: CH_TIME_INTEGRATION_KEY  = "time integration"
         character(len=KEYWORD_LENGTH), parameter    :: CHEM_FE_POLYNOMIAL_NAME  = "polynomial"
         character(len=KEYWORD_LENGTH), parameter    :: CHEM_FE_LOGARITHMIC_NAME = "logarithmic"
         character(len=KEYWORD_LENGTH), parameter    :: CH_EXPLICIT_NAME         = "explicit"
      END MODULE Physics_CHKeywordsModule
!
!////////////////////////////////////////////////////////////////////////
!    
!    ******
     MODULE PhysicsStorage_CH
!    ******
!
     USE SMConstants
     USE Physics_CHKeywordsModule
     use FluidData_CH
     use Utilities,            only: toLower, almostEqual
     
     IMPLICIT NONE

     private
     public    NCOMP

     public    ConstructPhysicsStorage_CH, DestructPhysicsStorage_CH, DescribePhysicsStorage_CH
     public    CheckPhysicsCHInputIntegrity

     integer, parameter    :: NCOMP = 1
!
!    Calibration constants of the logarithmic potential. The default ratio r = theta_c/theta
!    is the value at which the interface tension and the centre slope 1/eps of the equilibrium
!    profile normalised by c+ - c- are matched together while the gradient coefficient stays
!    3/2 sigma eps; the ratio is accepted in [LOG_RATIO_MIN, LOG_RATIO_MAX].
!
     real(kind=RP), parameter :: LOG_RATIO_DEFAULT = 4.06039569411068890_RP
     real(kind=RP), parameter :: LOG_RATIO_MIN     = 3.5_RP
     real(kind=RP), parameter :: LOG_RATIO_MAX     = 5.5_RP
     real(kind=RP), parameter :: LOG_REG_MIN       = 16.0_RP * epsilon(1.0_RP)
!
!    ========
     CONTAINS
!    ========
!
!     ///////////////////////////////////////////////////////
!
!     --------------------------------------------------
!!    Constructor: Define default values for the physics
!!    variables.
!     --------------------------------------------------
!
      SUBROUTINE ConstructPhysicsStorage_CH( controlVariables, Lref, timeRef, pRef, success )
      USE FTValueDictionaryClass
!
!     ---------
!     Arguments
!     ---------
!
      TYPE(FTValueDictionary)      :: controlVariables
      real(kind=RP),    intent(in) :: Lref, timeRef, pRef
      LOGICAL                      :: success
!
!     ---------------
!     Local variables
!     ---------------
!
      CHARACTER(LEN=KEYWORD_LENGTH) :: keyword
      type(Multiphase_t)            :: multiphase_ 

      multiphase_ = Multiphase_t()
!
!     --------------------
!     Collect input values
!     --------------------
!
      success = .TRUE.
      CALL CheckPhysicsCHInputIntegrity(controlVariables,success)
      IF(.NOT. success) RETURN 
!
!     *****************************
!     Read multiphase properties
!     *****************************
!
      multiphase_ % eps_wDim   = controlVariables % DoublePrecisionValueForKey(INTERFACE_WIDTH_KEY)
      multiphase_ % tCH_wDim   = controlVariables % DoublePrecisionValueForKey(TCH_KEY)
      multiphase_ % sigma_wDim = controlVariables % DoublePrecisionValueForKey(INTERFACE_TENSION_KEY)


      if ( almostEqual(multiphase_ % sigma_wDim, 0.0_RP) ) then
         multiphase_ % M0_wDim = 0.0_RP
      else if ( .not. almostEqual(multiphase_ % tCH_wDim, 0.0_RP) ) then
         multiphase_ % M0_wDim = POW2(Lref)*(multiphase_ % eps_wDim**2) / (multiphase_ % tCH_wDim * multiphase_ % sigma_wDim)
      else
         multiphase_ % M0_wDim = 0.0_RP
      end if


      multiphase_ % eps   = multiphase_ % eps_wDim / Lref
      multiphase_ % tCH   = multiphase_ % tCH_wDim / timeRef
      multiphase_ % sigma = multiphase_ % sigma_wDim / pRef

      if ( almostEqual(multiphase_ % sigma_wDim, 0.0_RP) ) then
         multiphase_ % M0 = 0.0_RP
      else if ( .not. almostEqual(multiphase_ % tCH, 0.0_RP) ) then
         multiphase_ % M0 = (multiphase_ % eps**2) / (multiphase_ % tCH * multiphase_ % sigma)
      else
         multiphase_ % M0 = 0.0_RP
      end if
!
!     ****************************************************************************
!     Chemical free energy of the multiphase solver. The optional keys are read,
!     the logarithmic potential is calibrated and its values are checked only when
!     the multiphase solver is running; the Cahn-Hilliard solver never reads them
!     and keeps the polynomial potential. A rejected value sets success to .false.
!     and returns before the module variable is written; the main program stops on
!     that flag.
!     ****************************************************************************
!
      if ( solver == MULTIPHASE_SOLVER ) then
         call ConfigureChemicalFreeEnergy( controlVariables, multiphase_, success )
         if ( .not. success ) return
      end if

!
!     ************************************
!     Set the global (proteted) multiphase
!     ************************************
!
      call setMultiphase( multiphase_ )

      END SUBROUTINE ConstructPhysicsStorage_CH
!
!     ///////////////////////////////////////////////////////
!
!     -------------------------------------------------
!!    Destructor: Does nothing for this storage
!     -------------------------------------------------
!
      SUBROUTINE DestructPhysicsStorage_CH
      
      END SUBROUTINE DestructPhysicsStorage_CH
!
!     //////////////////////////////////////////////////////
!
!     -----------------------------------------
!!    Descriptor: Shows the gathered data
!     -----------------------------------------
!
      SUBROUTINE DescribePhysicsStorage_CH(Lref)
         USE Headers
         use MPI_Process_Info
         IMPLICIT NONE
         real(kind=RP), intent(in)  :: Lref

         if ( .not. MPI_Process % isRoot ) return 

         call Section_Header("Loading Cahn-Hilliard physics")

         write(STD_OUT,'(/,/)')

         call SubSection_Header("Chemical properties")
         write(STD_OUT,'(30X,A,A40,ES10.3,A)') "->" , "Chemical characteristic time: " , multiphase % tCH_wDim, " (s)."

         if ( almostEqual(multiphase % tCH_wDim, 0.0_RP) ) then
            write(STD_OUT,'(30X,A,A40,ES10.3,A)') "->" , "Mobility diffusion: " , multiphase % M0_wDim, " (m^2/s)."
         else
            write(STD_OUT,'(30X,A,A40,ES10.3,A)') "->" , "Mobility diffusion: " , POW2(Lref)/multiphase % tCH_wDim, " (m^2/s)."
         end if
         write(STD_OUT,'(30X,A,A40,ES10.3,A)') "->" , "Interface tension: " , multiphase % sigma_wDim, " (N/m)."
         write(STD_OUT,'(30X,A,A40,ES10.3,A)') "->" , "Interface width: " , multiphase % eps_wDim, " (m)."

         write(STD_OUT,'(/)')
         call SubSection_Header("Dimensionless quantities")
         write(STD_OUT,'(30X,A,A40,ES10.3)') "->" , "Interface tension: " , multiphase % sigma, " [-]."
         write(STD_OUT,'(30X,A,A40,ES10.3)') "->" , "Epsilon: " , multiphase % eps, " [-]."
         write(STD_OUT,'(30X,A,A40,ES10.3)') "->" , "Mobility: " , multiphase % M0, " [-]."
!
!        Printed only when the logarithmic potential is selected, so the default output
!        is unchanged line for line. The digits suffice to recompute the calibration.
!
         if ( multiphase % chemFE == CHEMFE_LOGARITHMIC ) then
            write(STD_OUT,'(/)')
            call SubSection_Header("Logarithmic chemical free energy")
            write(STD_OUT,'(30X,A,A40,A)')       "->" , "Chemical free energy: " , "logarithmic (Flory-Huggins)"
            write(STD_OUT,'(30X,A,A40,ES24.16)') "->" , "Ratio theta_c/theta: " , multiphase % logRatio
            write(STD_OUT,'(30X,A,A40,ES24.16)') "->" , "Equilibrium concentration c_-: " , multiphase % deltaEq
            write(STD_OUT,'(30X,A,A40,ES24.16)') "->" , "Theta [-]: " , multiphase % theta
            write(STD_OUT,'(30X,A,A40,ES24.16)') "->" , "Theta_c [-]: " , multiphase % thetaC
            write(STD_OUT,'(30X,A,A40,ES24.16)') "->" , "Regularization threshold: " , multiphase % deltaReg
            write(STD_OUT,'(30X,A,A40,ES24.16)') "->" , "Interface tension (full precision) [-]: " , multiphase % sigma
            write(STD_OUT,'(30X,A,A40,ES24.16)') "->" , "Epsilon (full precision) [-]: " , multiphase % eps
            write(STD_OUT,'(30X,A,A)') "->" , " Contact angles other than 90 degrees are not implemented with this potential."
         end if

      END SUBROUTINE DescribePhysicsStorage_CH
!
!//////////////////////////////////////////////////////////////////////// 
! 
      SUBROUTINE CheckPhysicsCHInputIntegrity( controlVariables, success )  
         USE FTValueDictionaryClass
         IMPLICIT NONE
!
!        ---------
!        Arguments
!        ---------
!
         TYPE(FTValueDictionary) :: controlVariables
         LOGICAL                 :: success
!
!        ---------------
!        Local variables
!        ---------------
!
         CLASS(FTObject), POINTER :: obj
         INTEGER                  :: i
         success = .TRUE.
         
         DO i = 1, SIZE(physics_CHKeywords)
            obj => controlVariables % objectForKey(physics_CHKeywords(i))
            IF ( .NOT. ASSOCIATED(obj) )     THEN
               PRINT *, "Input file is missing entry for keyword: ",physics_CHKeywords(i)
               success = .FALSE. 
               errorMessage(STD_OUT)
               error stop
            END IF  
         END DO  
         
      END SUBROUTINE CheckPhysicsCHInputIntegrity
!
!//////////////////////////////////////////////////////////////////////// 
! 
!     -------------------------------------------------------------------------
!!    Chemical free energy of the multiphase solver: reads the optional keys,
!!    calibrates the logarithmic potential and stores its coefficients in the
!!    multiphase object, or leaves the polynomial potential selected. A rejected
!!    value prints the reason, sets success to .false. and returns. A value the
!!    dictionary could not parse comes back as a quiet NaN: it is tested first with
!!    ieee_is_nan, which raises no exception, and the range tests that follow are
!!    written as .not. (value in range), which rejects an infinite value too.
!     -------------------------------------------------------------------------
!
      SUBROUTINE ConfigureChemicalFreeEnergy( controlVariables, mp, success )
         USE FTValueDictionaryClass
         use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
         IMPLICIT NONE
!
!        ---------
!        Arguments
!        ---------
!
         TYPE(FTValueDictionary), intent(in)    :: controlVariables
         type(Multiphase_t),      intent(inout) :: mp
         LOGICAL,                 intent(inout) :: success
!
!        ---------------
!        Local variables
!        ---------------
!
         CHARACTER(LEN=KEYWORD_LENGTH) :: keyword
         real(kind=RP)                 :: r, deltaEq, deltaReg, cTheta, c
         logical                       :: calibrated
         integer                       :: i

         mp % chemFE = CHEMFE_POLYNOMIAL
         if ( .not. controlVariables % ContainsKey(CHEM_FREE_ENERGY_KEY) ) return

         keyword = controlVariables % StringValueForKey(CHEM_FREE_ENERGY_KEY, KEYWORD_LENGTH)
         call toLower(keyword)
         select case ( keyword )
         case ( CHEM_FE_POLYNOMIAL_NAME )
            return
         case ( CHEM_FE_LOGARITHMIC_NAME )
            mp % chemFE = CHEMFE_LOGARITHMIC
         case default
            print*, "Chemical free energy not recognized: ", trim(keyword)
            print*, "Accepted values: ", trim(CHEM_FE_POLYNOMIAL_NAME), ", ", trim(CHEM_FE_LOGARITHMIC_NAME)
            success = .FALSE.
            return
         end select
!
!        A positive dimensionless interface width, because theta = C_theta sigma/eps divides
!        by it; a zero tension is accepted and makes every coefficient zero.
!
         if ( .not. (mp % eps > 0.0_RP) ) then
            print*, "The logarithmic chemical free energy requires a positive interface width; found: ", mp % eps
            success = .FALSE.
            return
         end if
!
!        Explicit time integration only; the key is read as TimeIntegrator reads it,
!        lower-cased and taken as explicit when absent.
!
         if ( controlVariables % ContainsKey(CH_TIME_INTEGRATION_KEY) ) then
            keyword = controlVariables % StringValueForKey(CH_TIME_INTEGRATION_KEY, KEYWORD_LENGTH)
         else
            keyword = CH_EXPLICIT_NAME
         end if
         call toLower(keyword)
         if ( keyword /= CH_EXPLICIT_NAME ) then
            print*, "The logarithmic chemical free energy requires time integration = explicit; found: ", trim(keyword)
            success = .FALSE.
            return
         end if
!
!        Ratio r = theta_c/theta, default LOG_RATIO_DEFAULT, then the calibration
!
         if ( controlVariables % ContainsKey(LOG_RATIO_KEY) ) then
            r = controlVariables % DoublePrecisionValueForKey(LOG_RATIO_KEY)
         else
            r = LOG_RATIO_DEFAULT
         end if
         if ( ieee_is_nan(r) ) then
            print*, "multiphase logarithmic ratio could not be read as a number"
            success = .FALSE.
            return
         end if
         if ( .not. (r >= LOG_RATIO_MIN .and. r <= LOG_RATIO_MAX) ) then
            print*, "multiphase logarithmic ratio must lie in [", LOG_RATIO_MIN, ",", LOG_RATIO_MAX, "]; found: ", r
            success = .FALSE.
            return
         end if
         call LogPotentialCalibrate( r, deltaEq, cTheta, calibrated )
         if ( .not. calibrated ) then
            print*, "Calibration of the logarithmic chemical free energy failed for ratio ", r
            success = .FALSE.
            return
         end if
!
!        Regularization threshold, default deltaEq/2, required to lie in [LOG_REG_MIN, deltaEq)
!        so that 1 - deltaReg stays strictly below 1 in working precision
!
         if ( controlVariables % ContainsKey(LOG_REGULARIZATION_KEY) ) then
            deltaReg = controlVariables % DoublePrecisionValueForKey(LOG_REGULARIZATION_KEY)
         else
            deltaReg = 0.5_RP * deltaEq
         end if
         if ( ieee_is_nan(deltaReg) ) then
            print*, "multiphase logarithmic regularization could not be read as a number"
            success = .FALSE.
            return
         end if
         if ( .not. (deltaReg >= LOG_REG_MIN .and. deltaReg < deltaEq) ) then
            print*, "multiphase logarithmic regularization must lie in [", LOG_REG_MIN, ",", deltaEq, "); found: ", deltaReg
            success = .FALSE.
            return
         end if
!
!        Dimensionless coefficients: theta = C_theta(r) sigma/eps, written as the polynomial
!        coefficient is, and theta_c = r theta. Then the pure-phase value f_D(c_-) and, at
!        both ends of [deltaReg, 1 - deltaReg], the values of f_D - f_D(c_-) and of the first
!        and the second derivative of f_D, from which Physics_CH builds the extension. The
!        expression of f_D here is the one Physics_CH evaluates inside the interval.
!
         mp % logRatio = r
         mp % deltaEq  = deltaEq
         mp % deltaReg = deltaReg
         mp % theta    = cTheta * mp % sigma / mp % eps
         mp % thetaC   = r * mp % theta
         mp % feEq     = mp % theta * (deltaEq*log(deltaEq) + (1.0_RP - deltaEq)*log(1.0_RP - deltaEq)) &
                       + mp % thetaC * deltaEq * (1.0_RP - deltaEq)
         mp % regC(1)  = deltaReg
         mp % regC(2)  = 1.0_RP - deltaReg
         do i = 1, 2
            c = mp % regC(i)
            mp % regFE(i)   = mp % theta * (c*log(c) + (1.0_RP - c)*log(1.0_RP - c)) + mp % thetaC * c * (1.0_RP - c) &
                            - mp % feEq
            mp % regDFE(i)  = mp % theta * log(c / (1.0_RP - c)) + mp % thetaC * (1.0_RP - 2.0_RP * c)
            mp % regD2FE(i) = mp % theta / (c * (1.0_RP - c)) - 2.0_RP * mp % thetaC
         end do

      END SUBROUTINE ConfigureChemicalFreeEnergy
!
!//////////////////////////////////////////////////////////////////////// 
! 
!     -------------------------------------------------------------------------
!!    Calibration of the logarithmic potential from the one-dimensional planar
!!    equilibrium interface with the gradient coefficient kept at 3/2 sigma eps.
!!    With g(c) = c ln c + (1-c) ln(1-c) + r c (1-c), the equilibrium concentration
!!    c_- = deltaEq is the root of ln((1-d)/d) = r (1-2d) in (0, 1/2); the interface
!!    tension is sqrt(2 kappa theta) I(r), with I(r) the integral of sqrt(g(c) - g(c_-))
!!    over [c_-, c_+]; matching it to sigma gives theta = C_theta sigma/eps with
!!    C_theta = 1/(3 I(r)^2). The four procedures below use SMConstants only, so the
!!    physics library gains no dependency.
!     -------------------------------------------------------------------------
!
!
      pure function LogPotential_g(c, r) result(g)
         implicit none
         real(kind=RP), intent(in) :: c, r
         real(kind=RP)             :: g
         g = c*log(c) + (1.0_RP - c)*log(1.0_RP - c) + r*c*(1.0_RP - c)
      end function LogPotential_g
!
!     Root of ln((1-d)/d) = r (1-2d) in (0, 1/2) by bisection on [exp(-r), spinodal point]:
!     for every r > 2 the residual is positive at the left end and negative at the right
!     end. success is .false. when r is not above 2 (a NaN included) or the two signs are
!     not as expected.
!
      subroutine LogPotentialEquilibrium(r, deltaEq, success)
         implicit none
         real(kind=RP), intent(in)  :: r
         real(kind=RP), intent(out) :: deltaEq
         logical,       intent(out) :: success
         integer, parameter :: MAX_BISECTIONS = 200
         real(kind=RP)      :: lo, hi, mid
         integer            :: it

         deltaEq = 0.0_RP
         success = .false.
         if ( .not. (r > 2.0_RP) ) return
         lo = exp(-r)
         hi = 0.5_RP*(1.0_RP - sqrt(1.0_RP - 2.0_RP/r))
         if ( .not. (residual(lo) > 0.0_RP .and. residual(hi) < 0.0_RP) ) return
         do it = 1, MAX_BISECTIONS
            mid = 0.5_RP*(lo + hi)
            if ( mid <= lo .or. mid >= hi ) exit
            if ( residual(mid) > 0.0_RP ) then
               lo = mid
            else
               hi = mid
            end if
         end do
         deltaEq = 0.5_RP*(lo + hi)
         success = .true.
      contains
         pure function residual(d) result(h)
            real(kind=RP), intent(in) :: d
            real(kind=RP)             :: h
            h = log((1.0_RP - d)/d) - r*(1.0_RP - 2.0_RP*d)
         end function residual
      end subroutine LogPotentialEquilibrium
!
!     I(r), the integral of sqrt(g(c) - g(c_-)) over [c_-, c_+]: the positive half of the
!     8-point Gauss-Legendre rule (4 nodes, 4 weights, 20 significant digits, each the
!     correctly rounded double) on 12 panels
!     of [c_-, 1/2] whose widths double away from c_-, doubled by symmetry. The difference
!     under the root vanishes quadratically at c_- (the integrand linearly), so it is clipped
!     at zero before the square root against a rounding-induced negative value at the node
!     nearest to c_-.
!
      pure function LogPotentialIntegral(r, deltaEq) result(I_r)
         implicit none
         real(kind=RP), intent(in) :: r, deltaEq
         real(kind=RP)             :: I_r
         integer,       parameter :: N_PANELS = 12
         real(kind=RP), parameter :: XG(4) = [ 1.8343464249564980494e-01_RP, 5.2553240991632898582e-01_RP, &
                                               7.9666647741362673959e-01_RP, 9.6028985649753623168e-01_RP ]
         real(kind=RP), parameter :: WG(4) = [ 3.6268378337836198297e-01_RP, 3.1370664587788728734e-01_RP, &
                                               2.2238103445337447054e-01_RP, 1.0122853629037625915e-01_RP ]
         real(kind=RP) :: a, width, centre, half, g0, panel
         integer       :: p, j

         g0    = LogPotential_g(deltaEq, r)
         width = (0.5_RP - deltaEq) / real(2**N_PANELS - 1, kind=RP)
         a     = deltaEq
         I_r   = 0.0_RP
         do p = 1, N_PANELS
            half   = 0.5_RP*width
            centre = a + half
            panel  = 0.0_RP
            do j = 1, 4
               panel = panel + WG(j)*( sqrt(max(LogPotential_g(centre - half*XG(j), r) - g0, 0.0_RP)) &
                                     + sqrt(max(LogPotential_g(centre + half*XG(j), r) - g0, 0.0_RP)) )
            end do
            I_r   = I_r + half*panel
            a     = a + width
            width = 2.0_RP*width
         end do
         I_r = 2.0_RP*I_r
      end function LogPotentialIntegral
!
!     Calibration for a given ratio: deltaEq by bisection, I(r) by quadrature, then the
!     closed form C_theta = 1/(3 I(r)^2), the value of theta in units of sigma/eps.
!
      subroutine LogPotentialCalibrate(r, deltaEq, cTheta, success)
         implicit none
         real(kind=RP), intent(in)  :: r
         real(kind=RP), intent(out) :: deltaEq, cTheta
         logical,       intent(out) :: success
         real(kind=RP) :: I_r

         cTheta = 0.0_RP
         call LogPotentialEquilibrium(r, deltaEq, success)
         if ( .not. success ) return
         I_r    = LogPotentialIntegral(r, deltaEq)
         cTheta = 1.0_RP / (3.0_RP*I_r*I_r)
      end subroutine LogPotentialCalibrate
!
!    **********       
     END MODULE PhysicsStorage_CH
!    **********
