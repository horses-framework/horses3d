#include "Includes.h"
module Physics_CH 
!
      USE SMConstants
      USE PhysicsStorage_CH
      use FluidData_CH, only: multiphase
      use FluidData_CH, only: Multiphase_t, CHEMFE_LOGARITHMIC
      IMPLICIT NONE

      private
      public  CHDivergenceFlux, AddQuarticDWPDerivative, QuarticDWP
      public  Multiphase_AddChemFEDerivative
      public  Multiphase_ChemFreeEnergy
      public  PoiseuilleFlow
!
!     ---------
!     Constants
!     ---------
!
      INTEGER, PARAMETER   :: WALL_BC = 1, RADIATION_BC = 2
      INTEGER              :: boundaryCondition(4), bcType

!
!     ========
      CONTAINS 
!     ========
!
!//////////////////////////////////////////////////////////////////////////////////////////
!
!>        VISCOUS FLUXES
!         --------------
!
!//////////////////////////////////////////////////////////////////////////////////////////
!
      pure subroutine CHDivergenceFlux(nEqn, nGradEqn, Q, U_x, U_y, U_z, mu, beta, kappa, F)
         implicit none
         integer,       intent(in)  :: nEqn, nGradEqn
         real(kind=RP), intent(in)  :: Q   (nEqn)
         real(kind=RP), intent(in)  :: U_x (nGradEqn)
         real(kind=RP), intent(in)  :: U_y (nGradEqn)
         real(kind=RP), intent(in)  :: U_z (nGradEqn)
         real(kind=RP), intent(in)  :: mu
         real(kind=RP), intent(in)  :: beta
         real(kind=RP), intent(in)  :: kappa
         real(kind=RP), intent(out) :: F(1:nEqn, 1:NDIM)

         F(1,IX) = U_x(1)
         F(1,IY) = U_y(1)
         F(1,IZ) = U_z(1)

      end subroutine CHDivergenceFlux

      elemental subroutine AddQuarticDWPDerivative(c, mu)
         implicit none
         real(kind=RP), intent(in)    :: c
         real(kind=RP), intent(inout) :: mu
         
         mu = mu + 4.0_RP * c*(c-1.0_RP)*(c+1.0_RP) 

      end subroutine AddQuarticDWPDerivative
   
      elemental subroutine Multiphase_AddChemFEDerivative(c, mu)
         implicit none
         real(kind=RP), intent(in)    :: c
         real(kind=RP), intent(inout) :: mu
!
!        Logarithmic potential, when selected: theta ln(c/(1-c)) + thetaC (1-2c) inside
!        [regC(1), regC(2)] and its first-order Taylor expansion about the nearer end outside,
!        with coefficients stored in the multiphase object. Otherwise the polynomial potential.
!
         if ( multiphase % chemFE == CHEMFE_LOGARITHMIC ) then
            if ( c < multiphase % regC(1) ) then
               mu = mu + multiphase % regDFE(1) + multiphase % regD2FE(1) * (c - multiphase % regC(1))
            else if ( c > multiphase % regC(2) ) then
               mu = mu + multiphase % regDFE(2) + multiphase % regD2FE(2) * (c - multiphase % regC(2))
            else
               mu = mu + multiphase % theta * log(c / (1.0_RP - c)) + multiphase % thetaC * (1.0_RP - 2.0_RP * c)
            end if
            return
         end if

         mu = mu + 48.0_RP * multiphase % sigma * multiphase % invEps * c*(c-1.0_RP)*(c-0.5_RP)

      end subroutine Multiphase_AddChemFEDerivative
!
!     Chemical free energy density with the pure phases at zero. Logarithmic potential:
!     f_D(c) - f_D(c_-) inside [regC(1), regC(2)], and outside the second-order Taylor
!     expansion about the nearer end, so the density is twice continuously differentiable
!     and its derivative is the one Multiphase_AddChemFEDerivative adds. Polynomial
!     potential: the density 12 sigma/eps c^2 (1-c)^2, whose pure-phase value is zero
!     already. The coefficients are passed as an argument so that the function can also be
!     called from a problem file, whose copy of the module variable is not set by the solver.
!
      elemental function Multiphase_ChemFreeEnergy(c, mp) result(f)
         implicit none
         real(kind=RP),      intent(in) :: c
         type(Multiphase_t), intent(in) :: mp
         real(kind=RP)                  :: f
         real(kind=RP)                  :: dc

         if ( mp % chemFE == CHEMFE_LOGARITHMIC ) then
            if ( c < mp % regC(1) ) then
               dc = c - mp % regC(1)
               f  = mp % regFE(1) + dc * (mp % regDFE(1) + 0.5_RP * mp % regD2FE(1) * dc)
            else if ( c > mp % regC(2) ) then
               dc = c - mp % regC(2)
               f  = mp % regFE(2) + dc * (mp % regDFE(2) + 0.5_RP * mp % regD2FE(2) * dc)
            else
               f  = mp % theta * (c*log(c) + (1.0_RP - c)*log(1.0_RP - c)) + mp % thetaC * c * (1.0_RP - c) &
                  - mp % feEq
            end if
         else
            f = 12.0_RP * mp % sigma * mp % invEps * c * c * (1.0_RP - c)**2
         end if

      end function Multiphase_ChemFreeEnergy

      elemental subroutine QuarticDWP(c, f)
         implicit none
         real(kind=RP), intent(in)  :: c
         real(kind=RP), intent(out) :: f

         f = POW2((c-1.0_RP)*(c+1.0_RP))

      end subroutine QuarticDWP

      pure subroutine PoiseuilleFlow(x, v)
         implicit none
         real(kind=RP), intent(in)  :: x(NDIM)
         real(kind=RP), intent(out) :: v(NDIM)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP), parameter  :: L = 40.0_RP

         v(1) = 0.0_RP
         v(2) = 0.0_RP
         v(3) = 4.0_RP * x(1) * ( L - x(1) )

      end subroutine PoiseuilleFlow

END Module Physics_CH