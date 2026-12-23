#include "Includes.h"
!
!    SRF versions of the inviscid volume and face fluxes. They are copies of
!    the code in SpatialDiscretization with the rotating-frame fluxes, kept
!    apart so the SRF choice is made once, outside the loops.
!
module SpatialDiscretizationSRF
      use SMConstants
      use ElementClass
      use FaceClass
      use PhysicsStorage
      use Physics
      use FluidData
      use RiemannSolvers_NS
      implicit none

      private
      public   ComputeInnerFluxes_SRF, ComputeSplitFormFluxes_SRF
      public   computeFaceFlux_SRF, computeBoundaryFaceFlux_SRF
!
!     ========
      CONTAINS
!     ========
!
      subroutine ComputeInnerFluxes_SRF(e, contravariantFlux)
         implicit none
         type(Element), intent(in)  :: e
         real(kind=RP), intent(out) :: contravariantFlux(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM)
         real(kind=RP) :: cartesianFlux(1:NCONS, 1:NDIM)
         integer       :: i, j, k

         do k = 0, e%Nxyz(3); do j = 0, e%Nxyz(2); do i = 0, e%Nxyz(1)
            call EulerFlux_Rotref(e % storage % Q(:,i,j,k), e % geom % x(:,i,j,k), rotationParams % omega, rotationParams % center, cartesianFlux)
            contravariantFlux(:,i,j,k,IX) = cartesianFlux(:,IX) * e % geom % jGradXi(IX,i,j,k) + &
                                            cartesianFlux(:,IY) * e % geom % jGradXi(IY,i,j,k) + &
                                            cartesianFlux(:,IZ) * e % geom % jGradXi(IZ,i,j,k)
            contravariantFlux(:,i,j,k,IY) = cartesianFlux(:,IX) * e % geom % jGradEta(IX,i,j,k) + &
                                            cartesianFlux(:,IY) * e % geom % jGradEta(IY,i,j,k) + &
                                            cartesianFlux(:,IZ) * e % geom % jGradEta(IZ,i,j,k)
            contravariantFlux(:,i,j,k,IZ) = cartesianFlux(:,IX) * e % geom % jGradZeta(IX,i,j,k) + &
                                            cartesianFlux(:,IY) * e % geom % jGradZeta(IY,i,j,k) + &
                                            cartesianFlux(:,IZ) * e % geom % jGradZeta(IZ,i,j,k)
         end do; end do; end do

      end subroutine ComputeInnerFluxes_SRF

!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine ComputeSplitFormFluxes_SRF(e, contravariantFlux, fSharp, gSharp, hSharp)
         implicit none
         type(Element), intent(in)  :: e
         real(kind=RP), intent(in)  :: contravariantFlux(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM)
         real(kind=RP), intent(out) :: fSharp(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP), intent(out) :: gSharp(1:NCONS, 0:e%Nxyz(2), 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP), intent(out) :: hSharp(1:NCONS, 0:e%Nxyz(3), 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         integer       :: i, j, k, l

         do k = 0, e%Nxyz(3); do j = 0, e%Nxyz(2); do i = 0, e%Nxyz(1)
            fSharp(:,i,i,j,k) = contravariantFlux(:,i,j,k,IX)
            gSharp(:,j,i,j,k) = contravariantFlux(:,i,j,k,IY)
            hSharp(:,k,i,j,k) = contravariantFlux(:,i,j,k,IZ)
         end do; end do; end do
         do k = 0, e%Nxyz(3); do j = 0, e%Nxyz(2); do i = 0, e%Nxyz(1); do l = i+1, e%Nxyz(1)
            call TwoPointFlux_Rotref(e % storage % Q(:,i,j,k), e % storage % Q(:,l,j,k), e % geom % x(:,i,j,k), e % geom % x(:,l,j,k), &
                                     e % geom % jGradXi(:,i,j,k), e % geom % jGradXi(:,l,j,k), rotationParams % omega, rotationParams % center, fSharp(:,l,i,j,k))
            fSharp(:,i,l,j,k) = fSharp(:,l,i,j,k)
         end do; end do; end do; end do
         do k = 0, e%Nxyz(3); do j = 0, e%Nxyz(2); do i = 0, e%Nxyz(1); do l = j+1, e%Nxyz(2)
            call TwoPointFlux_Rotref(e % storage % Q(:,i,j,k), e % storage % Q(:,i,l,k), e % geom % x(:,i,j,k), e % geom % x(:,i,l,k), &
                                     e % geom % jGradEta(:,i,j,k), e % geom % jGradEta(:,i,l,k), rotationParams % omega, rotationParams % center, gSharp(:,l,i,j,k))
            gSharp(:,j,i,l,k) = gSharp(:,l,i,j,k)
         end do; end do; end do; end do
         do k = 0, e%Nxyz(3); do j = 0, e%Nxyz(2); do i = 0, e%Nxyz(1); do l = k+1, e%Nxyz(3)
            call TwoPointFlux_Rotref(e % storage % Q(:,i,j,k), e % storage % Q(:,i,j,l), e % geom % x(:,i,j,k), e % geom % x(:,i,j,l), &
                                     e % geom % jGradZeta(:,i,j,k), e % geom % jGradZeta(:,i,j,l), rotationParams % omega, rotationParams % center, hSharp(:,l,i,j,k))
            hSharp(:,k,i,j,l) = hSharp(:,l,i,j,k)
         end do; end do; end do; end do

      end subroutine ComputeSplitFormFluxes_SRF

!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine computeFaceFlux_SRF(f, visc_flux, Avisc_flux, flux)
         implicit none
         type(Face),    intent(in)  :: f
         real(kind=RP), intent(in)  :: visc_flux(1:NCONS,0:f % Nf(1),0:f % Nf(2))
         real(kind=RP), intent(in)  :: Avisc_flux(1:NCONS,0:f % Nf(1),0:f % Nf(2))
         real(kind=RP), intent(out) :: flux(1:NCONS,0:f % Nf(1),0:f % Nf(2))
         real(kind=RP) :: inv_flux(1:NCONS,0:f % Nf(1),0:f % Nf(2))
         integer       :: i, j

         do j = 0, f % Nf(2)
            do i = 0, f % Nf(1)
!
!              --------------
!              Invscid fluxes
!              --------------
!
               call RiemannSolver_Rotref(QLeft  = f % storage(1) % Q(:,i,j), &
                                         QRight = f % storage(2) % Q(:,i,j), &
                                         nHat   = f % geom % normal(:,i,j), &
                                         t1     = f % geom % t1(:,i,j), &
                                         t2     = f % geom % t2(:,i,j), &
                                         x      = f % geom % x(:,i,j), &
                                         omega  = rotationParams % omega, &
                                         x0     = rotationParams % center, &
                                         flux   = inv_flux(:,i,j) )
!
!              Multiply by the Jacobian
!              ------------------------
               flux(:,i,j) = ( inv_flux(:,i,j) - visc_flux(:,i,j)) * f % geom % jacobian(i,j) - Avisc_flux(:,i,j)

            end do
         end do

      end subroutine computeFaceFlux_SRF

!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine computeBoundaryFaceFlux_SRF(f, visc_flux, fStar)
         implicit none
         type(Face),    intent(in)  :: f
         real(kind=RP), intent(in)  :: visc_flux(NCONS, 0:f % Nf(1), 0:f % Nf(2))
         real(kind=RP), intent(out) :: fStar(NCONS, 0:f % Nf(1), 0: f % Nf(2))
         real(kind=RP) :: inv_flux(NCONS)
         integer       :: i, j

      do j = 0, f % Nf(2)
         do i = 0, f % Nf(1)
!
!           Hyperbolic part
!           -------------
            call RiemannSolver_Rotref(QLeft  = f % storage(1) % Q(:,i,j), &
                                      QRight = f % storage(2) % Q(:,i,j), &
                                      nHat   = f % geom % normal(:,i,j), &
                                      t1     = f % geom % t1(:,i,j), &
                                      t2     = f % geom % t2(:,i,j), &
                                      x      = f % geom % x(:,i,j), &
                                      omega  = rotationParams % omega, &
                                      x0     = rotationParams % center, &
                                      flux   = inv_flux )

            fStar(:,i,j) = (inv_flux - visc_flux(:,i,j) ) * f % geom % jacobian(i,j)
         end do
      end do

      end subroutine computeBoundaryFaceFlux_SRF

end module SpatialDiscretizationSRF
