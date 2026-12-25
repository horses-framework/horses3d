#include "Includes.h"
module FluidData_CH
   use SMConstants
   implicit none

   private
   public   Multiphase_t, multiphase, SetMultiphase
   public   CHEMFE_POLYNOMIAL, CHEMFE_LOGARITHMIC

   integer, parameter   :: STR_LEN_FLUIDDATA = 128
!
!  Selector of the chemical free energy of the Cahn-Hilliard equation. CHEMFE_POLYNOMIAL is
!  the quartic double well and the default; CHEMFE_LOGARITHMIC is the Flory-Huggins
!  logarithmic potential.
!
   enum, bind(C)
      enumerator :: CHEMFE_POLYNOMIAL = 1, CHEMFE_LOGARITHMIC
   end enum
!
!  ----------------
!  Type definitions
!  ----------------
!
   type Multiphase_t
      real(kind=RP)  :: tCH           ! Chemical characteristic time
      real(kind=RP)  :: eps           ! Interface width
      real(kind=RP)  :: sigma         ! Interface tension
      real(kind=RP)  :: M0            ! Mobility
      real(kind=RP)  :: M0_star       ! Actual mobility
      real(kind=RP)  :: tCH_wDim      
      real(kind=RP)  :: eps_wDim    
      real(kind=RP)  :: sigma_wDim
      real(kind=RP)  :: M0_wDim
      real(kind=RP)  :: invEps        ! (Inverse of the) interface width
!
!     Logarithmic potential f_D(c) = theta [c ln c + (1-c) ln(1-c)] + thetaC c (1-c). These
!     components follow the existing ones and carry default initialization, so a
!     default-constructed value selects the polynomial potential. theta and thetaC are
!     dimensionless coefficients formed from the dimensionless sigma and eps:
!     ConfigureChemicalFreeEnergy stores theta = C_theta sigma/eps
!     and thetaC = logRatio*theta, so the stored theta already carries the factor sigma/eps;
!     the calibration constant C_theta is theta expressed in units of sigma/eps.
!     Outside [regC(1), regC(2)] = [deltaReg, 1 - deltaReg] the first derivative of f_D is
!     replaced by its first-order Taylor expansion about the nearer end, and f_D by the
!     matching second-order expansion; regFE, regDFE and regD2FE hold f_D - f_D(c_-), the
!     first and the second derivative of f_D at the two ends, index 1 the lower end and
!     index 2 the upper end.
!

      integer        :: chemFE     = CHEMFE_POLYNOMIAL  ! Free energy selector
      real(kind=RP)  :: theta      = 0.0_RP   ! Coefficient of the logarithmic terms
      real(kind=RP)  :: thetaC     = 0.0_RP   ! Coefficient of c(1-c): thetaC = logRatio*theta
      real(kind=RP)  :: logRatio   = 0.0_RP   ! r = thetaC/theta
      real(kind=RP)  :: deltaEq    = 0.0_RP   ! Equilibrium concentration c_-; c_+ = 1 - deltaEq
      real(kind=RP)  :: deltaReg   = 0.0_RP   ! Regularization threshold
      real(kind=RP)  :: feEq       = 0.0_RP   ! f_D(c_-), free energy density of a pure phase
      real(kind=RP)  :: regC(2)    = 0.0_RP   ! Ends of the interval where f_D is used as written
      real(kind=RP)  :: regFE(2)   = 0.0_RP   ! f_D(regC) - f_D(c_-)
      real(kind=RP)  :: regDFE(2)  = 0.0_RP   ! First derivative of f_D at regC
      real(kind=RP)  :: regD2FE(2) = 0.0_RP   ! Second derivative of f_D at regC
      contains
         procedure, nopass   :: SetStarMobility => Multiphase_SetStarMobility
   end type Multiphase_t

   type(Multiphase_t), protected    :: multiphase

   interface Multiphase_t
      module procedure ConstructMultiphase
   end interface Multiphase_t

   contains
      function ConstructMultiphase()
         implicit none
         type(Multiphase_t) :: ConstructMultiphase

         ConstructMultiphase % tCH        = 0.0_RP
         ConstructMultiphase % eps        = 0.0_RP
         ConstructMultiphase % sigma      = 0.0_RP
         ConstructMultiphase % M0         = 0.0_RP
         ConstructMultiphase % M0_star    = 0.0_RP
         ConstructMultiphase % tCH_wDim   = 0.0_RP
         ConstructMultiphase % eps_wDim   = 0.0_RP
         ConstructMultiphase % sigma_wDim = 0.0_RP
         ConstructMultiphase % M0_wDim    = 0.0_RP
         ConstructMultiphase % invEps     = 0.0_RP
         ConstructMultiphase % chemFE     = CHEMFE_POLYNOMIAL
         ConstructMultiphase % theta      = 0.0_RP
         ConstructMultiphase % thetaC     = 0.0_RP
         ConstructMultiphase % logRatio   = 0.0_RP
         ConstructMultiphase % deltaEq    = 0.0_RP
         ConstructMultiphase % deltaReg   = 0.0_RP
         ConstructMultiphase % feEq       = 0.0_RP
         ConstructMultiphase % regC       = 0.0_RP
         ConstructMultiphase % regFE      = 0.0_RP
         ConstructMultiphase % regDFE     = 0.0_RP
         ConstructMultiphase % regD2FE    = 0.0_RP

      end function ConstructMultiphase
   
      subroutine SetMultiphase( multiphase_ )
         implicit none
         type(Multiphase_t), intent(in)  :: multiphase_

         multiphase % tCH        = multiphase_ % tCH
         multiphase % eps        = multiphase_ % eps
         multiphase % sigma      = multiphase_ % sigma
         multiphase % M0         = multiphase_ % M0
         multiphase % M0_star    = multiphase_ % M0
         multiphase % tCH_wDim   = multiphase_ % tCH_wDim
         multiphase % eps_wDim   = multiphase_ % eps_wDim
         multiphase % sigma_wDim = multiphase_ % sigma_wDim
         multiphase % M0_wDim    = multiphase_ % M0_wDim
         multiphase % invEps     = 1.0_RP / multiphase % eps
         multiphase % chemFE     = multiphase_ % chemFE
         multiphase % theta      = multiphase_ % theta
         multiphase % thetaC     = multiphase_ % thetaC
         multiphase % logRatio   = multiphase_ % logRatio
         multiphase % deltaEq    = multiphase_ % deltaEq
         multiphase % deltaReg   = multiphase_ % deltaReg
         multiphase % feEq       = multiphase_ % feEq
         multiphase % regC       = multiphase_ % regC
         multiphase % regFE      = multiphase_ % regFE
         multiphase % regDFE     = multiphase_ % regDFE
         multiphase % regD2FE    = multiphase_ % regD2FE

      end subroutine SetMultiphase
   
      subroutine Multiphase_SetStarMobility(M0)
         implicit none
         real(kind=RP),       intent(in) :: M0

         multiphase % M0_star = M0

      end subroutine Multiphase_SetStarMobility
end module FluidData_CH