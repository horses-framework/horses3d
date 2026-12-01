!
!////////////////////////////////////////////////////////////////////////
!
!      ExactRiemannGalileanTests.f90
!      By: Xinyu Li
!
!      Component tests for Galilean tangential-translation invariance and
!      non-negative interface entropy dissipation of ExactRiemannSolver in
!      RiemannSolvers_MU (Manzanero et al., J. Comput. Phys. 408 (2020)
!      109363, eqs. (103)-(106) and (137)).
!
!////////////////////////////////////////////////////////////////////////
!
MODULE ExactRiemannGalileanHelpers
   USE SMConstants
   USE PhysicsStorage_MU, ONLY: NCONS, IMC, IMSQRHOU, IMSQRHOV, IMSQRHOW, IMP
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: makeState, entropyVars, faceDissipation, closedFormDissipation
   PUBLIC :: buildOrthonormalFrame, nextUniform

CONTAINS

   PURE SUBROUTINE makeState(c, vel, p, rho, Q)
      REAL(KIND=RP), INTENT(IN)  :: c, vel(NDIM), p, rho
      REAL(KIND=RP), INTENT(OUT) :: Q(NCONS)
      REAL(KIND=RP)              :: sr

      sr = SQRT(rho)
      Q(IMC)      = c
      Q(IMSQRHOU) = sr * vel(1)
      Q(IMSQRHOV) = sr * vel(2)
      Q(IMSQRHOW) = sr * vel(3)
      Q(IMP)      = p
   END SUBROUTINE makeState

   PURE SUBROUTINE entropyVars(Q, rho, mu, invMa2, W)
      REAL(KIND=RP), INTENT(IN)  :: Q(NCONS), rho, mu, invMa2
      REAL(KIND=RP), INTENT(OUT) :: W(NCONS)
      REAL(KIND=RP)              :: invSr

      invSr = 1.0_RP / SQRT(rho)
      W(IMC)      = mu
      W(IMSQRHOU) = invSr * Q(IMSQRHOU)
      W(IMSQRHOV) = invSr * Q(IMSQRHOV)
      W(IMSQRHOW) = invSr * Q(IMSQRHOW)
      W(IMP)      = Q(IMP) / invMa2
   END SUBROUTINE entropyVars

   PURE REAL(KIND=RP) FUNCTION faceDissipation(WL, WR, fL, fR) RESULT(delta)
      REAL(KIND=RP), INTENT(IN) :: WL(NCONS), WR(NCONS), fL(NCONS), fR(NCONS)

      delta = DOT_PRODUCT(WL, fL) - DOT_PRODUCT(WR, fR)
   END FUNCTION faceDissipation

   PURE SUBROUTINE closedFormDissipation(QLeft, QRight, rhoL, rhoR, muL, muR, nHat, t1, t2, &
                                         invMa2L, invMa2R, deltaClosed, scale, rhoStar, uStar)
      REAL(KIND=RP), INTENT(IN)  :: QLeft(NCONS), QRight(NCONS)
      REAL(KIND=RP), INTENT(IN)  :: rhoL, rhoR, muL, muR
      REAL(KIND=RP), INTENT(IN)  :: nHat(NDIM), t1(NDIM), t2(NDIM)
      REAL(KIND=RP), INTENT(IN)  :: invMa2L, invMa2R
      REAL(KIND=RP), INTENT(OUT) :: deltaClosed, scale, rhoStar, uStar

      REAL(KIND=RP) :: cL, cR, uL, vL, wL, uR, vR, wR, pL, pR
      REAL(KIND=RP) :: invSrL, invSrR, lmL, lpL, lmR, lpR, pStar, rhoStarL, rhoStarR
      REAL(KIND=RP) :: vStar, wStar, velL(NDIM), velR(NDIM), velS(NDIM), dVel(NDIM), dVel2, press

      invSrL = 1.0_RP / SQRT(rhoL)
      cL = QLeft(IMC)
      uL = invSrL * DOT_PRODUCT(QLeft(IMSQRHOU:IMSQRHOW), nHat)
      vL = invSrL * DOT_PRODUCT(QLeft(IMSQRHOU:IMSQRHOW), t1)
      wL = invSrL * DOT_PRODUCT(QLeft(IMSQRHOU:IMSQRHOW), t2)
      pL = QLeft(IMP)

      invSrR = 1.0_RP / SQRT(rhoR)
      cR = QRight(IMC)
      uR = invSrR * DOT_PRODUCT(QRight(IMSQRHOU:IMSQRHOW), nHat)
      vR = invSrR * DOT_PRODUCT(QRight(IMSQRHOU:IMSQRHOW), t1)
      wR = invSrR * DOT_PRODUCT(QRight(IMSQRHOU:IMSQRHOW), t2)
      pR = QRight(IMP)

      lmR = 0.5_RP * (uR - SQRT(uR*uR + 4.0_RP*invMa2R/rhoR))
      lpR = 0.5_RP * (uR + SQRT(uR*uR + 4.0_RP*invMa2R/rhoR))
      lmL = 0.5_RP * (uL - SQRT(uL*uL + 4.0_RP*invMa2L/rhoL))
      lpL = 0.5_RP * (uL + SQRT(uL*uL + 4.0_RP*invMa2L/rhoL))

      uStar    = (pR - pL + rhoR*uR*lmR - rhoL*uL*lpL) / (rhoR*lmR - rhoL*lpL)
      pStar    = pR + rhoR*lmR*(uR - uStar)
      rhoStarL = (rhoL*lpL) / (uStar - lmL)
      rhoStarR = (rhoR*lmR) / (uStar - lpR)

      IF (uStar >= 0.0_RP) THEN
         rhoStar = rhoStarL
         vStar   = vL
         wStar   = wL
      ELSE
         rhoStar = rhoStarR
         vStar   = vR
         wStar   = wR
      END IF

      velL  = [uL, vL, wL]
      velR  = [uR, vR, wR]
      velS  = [uStar, vStar, wStar]
      dVel  = velR - velL
      dVel2 = DOT_PRODUCT(velR, velR) - DOT_PRODUCT(velL, velL)
      press = -pStar*(uR - uL) - uStar*(pR - pL) + (pR*uR - pL*uL)

      deltaClosed = 0.5_RP*rhoStar*uStar*dVel2 - rhoStar*uStar*DOT_PRODUCT(velS, dVel) + press
      scale = ABS(0.5_RP*rhoStar*uStar*dVel2) + ABS(rhoStar*uStar*DOT_PRODUCT(velS, dVel)) &
            + ABS(pStar*(uR - uL)) + ABS(uStar*(pR - pL)) + ABS(pR*uR - pL*uL) &
            + (ABS(muL*cL) + ABS(muR*cR))*(1.0_RP + ABS(uL) + ABS(uR)) + 1.0_RP
   END SUBROUTINE closedFormDissipation

   SUBROUTINE nextUniform(seed, u)
      INTEGER(KIND=8), INTENT(INOUT) :: seed
      REAL(KIND=RP),   INTENT(OUT)   :: u
      INTEGER(KIND=8), PARAMETER     :: MODULUS = 2147483647_8
      INTEGER(KIND=8), PARAMETER     :: MULT    = 48271_8
      INTEGER(KIND=8)                :: hi, lo

      seed = MOD(MOD(seed, MODULUS - 1_8) + (MODULUS - 1_8), MODULUS - 1_8) + 1_8
      seed = MOD(seed * MULT, MODULUS)
      hi   = seed - 1_8
      seed = MOD(seed * MULT, MODULUS)
      lo   = seed - 1_8
      u    = (REAL(hi, KIND=RP) * REAL(MODULUS - 1_8, KIND=RP) + REAL(lo, KIND=RP)) / &
             (REAL(MODULUS - 1_8, KIND=RP) * REAL(MODULUS - 1_8, KIND=RP))
   END SUBROUTINE nextUniform

   SUBROUTINE buildOrthonormalFrame(seed, nHat, t1, t2)
      INTEGER(KIND=8), INTENT(INOUT) :: seed
      REAL(KIND=RP),   INTENT(OUT)   :: nHat(NDIM), t1(NDIM), t2(NDIM)
      REAL(KIND=RP)                  :: raw(NDIM), nrm
      INTEGER                        :: d

      DO
         DO d = 1, NDIM
            CALL nextUniform(seed, raw(d))
            raw(d) = 2.0_RP * raw(d) - 1.0_RP
         END DO
         nrm = NORM2(raw)
         IF (nrm > 0.1_RP) EXIT
      END DO
      nHat = raw / nrm

      DO
         DO d = 1, NDIM
            CALL nextUniform(seed, raw(d))
            raw(d) = 2.0_RP * raw(d) - 1.0_RP
         END DO
         raw = raw - DOT_PRODUCT(raw, nHat) * nHat
         nrm = NORM2(raw)
         IF (nrm > 0.1_RP) EXIT
      END DO
      t1 = raw / nrm

      t2(1) = nHat(2)*t1(3) - nHat(3)*t1(2)
      t2(2) = nHat(3)*t1(1) - nHat(1)*t1(3)
      t2(3) = nHat(1)*t1(2) - nHat(2)*t1(1)
   END SUBROUTINE buildOrthonormalFrame

END MODULE ExactRiemannGalileanHelpers
!
!////////////////////////////////////////////////////////////////////////
!
SUBROUTINE testTangentialShearCounterexample
   USE FTAssertions
   USE SMConstants
   USE PhysicsStorage_MU, ONLY: NCONS
   USE RiemannSolvers_MU, ONLY: ExactRiemannSolver
   USE ExactRiemannGalileanHelpers
   IMPLICIT NONE

   REAL(KIND=RP) :: QL(NCONS), QR(NCONS), WL(NCONS), WR(NCONS), fL(NCONS), fR(NCONS)
   REAL(KIND=RP) :: nHat(NDIM), t1(NDIM), t2(NDIM), delta

   nHat = [1.0_RP, 0.0_RP, 0.0_RP]
   t1   = [0.0_RP, 1.0_RP, 0.0_RP]
   t2   = [0.0_RP, 0.0_RP, 1.0_RP]

   ! Pure tangential shear state: c = 0.5, rho = 2, mu = 0, p = 0, invMa2 = 100,
   ! uL = (1, 1, 0), uR = (1, 1.5, 0) -> exact dissipation 1/2 * 2 * 1 * (0.5)^2 = +0.25
   ! (the pre-#380 1/4 non-conservative momentum coefficient gave -0.125 < 0).
   CALL makeState(0.5_RP, [1.0_RP, 1.0_RP, 0.0_RP], 0.0_RP, 2.0_RP, QL)
   CALL makeState(0.5_RP, [1.0_RP, 1.5_RP, 0.0_RP], 0.0_RP, 2.0_RP, QR)
   CALL entropyVars(QL, 2.0_RP, 0.0_RP, 100.0_RP, WL)
   CALL entropyVars(QR, 2.0_RP, 0.0_RP, 100.0_RP, WR)
   CALL ExactRiemannSolver(QL, QR, 2.0_RP, 2.0_RP, 0.0_RP, 0.0_RP, nHat, t1, t2, fL, fR, 100.0_RP, 100.0_RP)
   delta = faceDissipation(WL, WR, fL, fR)
   CALL FTAssertEqual(0.25_RP, delta, 1.0e-14_RP, "Tangential shear state gives +0.25 face dissipation")
   CALL FTAssert(delta > 0.0_RP, "Tangential shear face dissipation is strictly positive")

   ! Unit-density tangential jump with negative normal velocity u = -1 -> +0.5
   CALL makeState(1.0_RP, [-1.0_RP, 2.0_RP, 0.0_RP], 0.0_RP, 1.0_RP, QL)
   CALL makeState(1.0_RP, [-1.0_RP, 3.0_RP, 0.0_RP], 0.0_RP, 1.0_RP, QR)
   CALL entropyVars(QL, 1.0_RP, 0.0_RP, 1.0_RP, WL)
   CALL entropyVars(QR, 1.0_RP, 0.0_RP, 1.0_RP, WR)
   CALL ExactRiemannSolver(QL, QR, 1.0_RP, 1.0_RP, 0.0_RP, 0.0_RP, nHat, t1, t2, fL, fR, 1.0_RP, 1.0_RP)
   delta = faceDissipation(WL, WR, fL, fR)
   CALL FTAssertEqual(0.5_RP, delta, 1.0e-14_RP, "Reverse normal flow tangential jump gives +0.5 face dissipation")
END SUBROUTINE testTangentialShearCounterexample
!
!////////////////////////////////////////////////////////////////////////
!
SUBROUTINE testTangentialGalileanInvariance
   USE FTAssertions
   USE SMConstants
   USE PhysicsStorage_MU, ONLY: NCONS, IMC, IMSQRHOU, IMSQRHOV, IMSQRHOW, IMP
   USE RiemannSolvers_MU, ONLY: ExactRiemannSolver
   USE ExactRiemannGalileanHelpers
   IMPLICIT NONE

   INTEGER, PARAMETER :: NBOOST = 8
   REAL(KIND=RP), PARAMETER :: BOOST1(NBOOST) = [-100.0_RP, -10.0_RP, -2.0_RP, -1.0_RP, 1.0_RP, 2.0_RP, 10.0_RP, 100.0_RP]
   REAL(KIND=RP), PARAMETER :: BOOST2(NBOOST) = [  50.0_RP,   0.0_RP,  3.0_RP, -1.0_RP, 0.0_RP,-5.0_RP, 20.0_RP,-100.0_RP]

   INTEGER(KIND=8) :: seed
   INTEGER         :: frameIdx, b, signDir
   REAL(KIND=RP)   :: nHat(NDIM), t1(NDIM), t2(NDIM), uCartL0(NDIM), uCartR0(NDIM), shiftVec(NDIM)
   REAL(KIND=RP)   :: cL, cR, rhoL, rhoR, muL, muR, pL, pR, invMa2
   REAL(KIND=RP)   :: QL0(NCONS), QR0(NCONS), WL0(NCONS), WR0(NCONS), fL0(NCONS), fR0(NCONS)
   REAL(KIND=RP)   :: QLb(NCONS), QRb(NCONS), WLb(NCONS), WRb(NCONS), fLb(NCONS), fRb(NCONS)
   REAL(KIND=RP)   :: delta0, deltab, deltaClosed, scale0, rhoStar, uStar, tol
   REAL(KIND=RP)   :: expectedMomShift(NDIM)

   seed = 20261115_8
   DO frameIdx = 1, 4
      IF (frameIdx == 1) THEN
         nHat = [1.0_RP, 0.0_RP, 0.0_RP]
         t1   = [0.0_RP, 1.0_RP, 0.0_RP]
         t2   = [0.0_RP, 0.0_RP, 1.0_RP]
      ELSE
         CALL buildOrthonormalFrame(seed, nHat, t1, t2)
      END IF

      DO signDir = 1, 2
         cL     = 0.82_RP
         cR     = 0.21_RP
         rhoL   = 1.0_RP + 2.0_RP * cL
         rhoR   = 1.0_RP + 2.0_RP * cR
         muL    = -0.45_RP
         muR    =  0.90_RP
         pL     =  0.35_RP
         pR     = -0.25_RP
         invMa2 = 100.0_RP

         IF (signDir == 1) THEN
            uCartL0 =  1.2_RP*nHat + 0.4_RP*t1 - 0.3_RP*t2
            uCartR0 =  0.9_RP*nHat + 1.1_RP*t1 + 0.5_RP*t2
         ELSE
            uCartL0 = -1.1_RP*nHat - 0.6_RP*t1 + 0.7_RP*t2
            uCartR0 = -1.4_RP*nHat + 0.3_RP*t1 - 0.2_RP*t2
         END IF

         CALL makeState(cL, uCartL0, pL, rhoL, QL0)
         CALL makeState(cR, uCartR0, pR, rhoR, QR0)
         CALL entropyVars(QL0, rhoL, muL, invMa2, WL0)
         CALL entropyVars(QR0, rhoR, muR, invMa2, WR0)
         CALL ExactRiemannSolver(QL0, QR0, rhoL, rhoR, muL, muR, nHat, t1, t2, fL0, fR0, invMa2, invMa2)
         delta0 = faceDissipation(WL0, WR0, fL0, fR0)
         CALL closedFormDissipation(QL0, QR0, rhoL, rhoR, muL, muR, nHat, t1, t2, invMa2, invMa2, &
                                    deltaClosed, scale0, rhoStar, uStar)
         CALL FTAssert(ABS(delta0 - deltaClosed) <= 64.0_RP*EPSILON(1.0_RP)*scale0, &
                       "Unshifted state matches closed-form dissipation")

         DO b = 1, NBOOST
            shiftVec = BOOST1(b)*t1 + BOOST2(b)*t2
            CALL makeState(cL, uCartL0 + shiftVec, pL, rhoL, QLb)
            CALL makeState(cR, uCartR0 + shiftVec, pR, rhoR, QRb)
            CALL entropyVars(QLb, rhoL, muL, invMa2, WLb)
            CALL entropyVars(QRb, rhoR, muR, invMa2, WRb)
            CALL ExactRiemannSolver(QLb, QRb, rhoL, rhoR, muL, muR, nHat, t1, t2, fLb, fRb, invMa2, invMa2)
            deltab = faceDissipation(WLb, WRb, fLb, fRb)

            tol = 128.0_RP * EPSILON(1.0_RP) * (scale0 + ABS(rhoStar*uStar)*(BOOST1(b)**2 + BOOST2(b)**2 &
                  + (ABS(BOOST1(b)) + ABS(BOOST2(b)))*(1.0_RP + NORM2(uCartL0) + NORM2(uCartR0))))

            CALL FTAssert(ABS(fLb(IMC) - fL0(IMC)) <= tol .AND. ABS(fRb(IMC) - fR0(IMC)) <= tol, &
                          "Concentration flux invariant under tangential Galilean shift")
            CALL FTAssert(ABS(fLb(IMP) - fL0(IMP)) <= tol .AND. ABS(fRb(IMP) - fR0(IMP)) <= tol, &
                          "Pressure flux invariant under tangential Galilean shift")
            expectedMomShift = 0.5_RP * rhoStar * uStar * shiftVec
            CALL FTAssert(NORM2((fLb(IMSQRHOU:IMSQRHOW) - fL0(IMSQRHOU:IMSQRHOW)) - expectedMomShift) <= tol, &
                          "Left momentum flux transforms by +1/2 rhoStar uStar V_t")
            CALL FTAssert(NORM2((fRb(IMSQRHOU:IMSQRHOW) - fR0(IMSQRHOU:IMSQRHOW)) - expectedMomShift) <= tol, &
                          "Right momentum flux transforms by +1/2 rhoStar uStar V_t")
            CALL FTAssert(ABS(deltab - delta0) <= tol, &
                          "Interface entropy dissipation invariant under tangential Galilean shift")
         END DO
      END DO
   END DO
END SUBROUTINE testTangentialGalileanInvariance
!
!////////////////////////////////////////////////////////////////////////
!
SUBROUTINE testReviewWorstStateAndClosedForm
   USE FTAssertions
   USE SMConstants
   USE PhysicsStorage_MU, ONLY: NCONS
   USE RiemannSolvers_MU, ONLY: ExactRiemannSolver
   USE ExactRiemannGalileanHelpers
   IMPLICIT NONE

   REAL(KIND=RP) :: QL(NCONS), QR(NCONS), WL(NCONS), WR(NCONS), fL(NCONS), fR(NCONS)
   REAL(KIND=RP) :: nHat(NDIM), t1(NDIM), t2(NDIM)
   REAL(KIND=RP) :: delta, deltaClosed, scale, rhoStar, uStar

   nHat = [1.0_RP, 0.0_RP, 0.0_RP]
   t1   = [0.0_RP, 1.0_RP, 0.0_RP]
   t2   = [0.0_RP, 0.0_RP, 1.0_RP]

   CALL makeState(1.00398977_RP, [1.63268052_RP, 1.45940684_RP, 0.97094788_RP], -1.75319327_RP, 3.0_RP, QL)
   CALL makeState(0.66384085_RP, [1.95678570_RP, 1.97856046_RP, 1.55019401_RP], -3.47152458_RP, 2.3276817_RP, QR)
   CALL entropyVars(QL, 3.0_RP, -0.78732043_RP, 100.0_RP, WL)
   CALL entropyVars(QR, 2.3276817_RP, 1.64606801_RP, 100.0_RP, WR)
   CALL ExactRiemannSolver(QL, QR, 3.0_RP, 2.3276817_RP, -0.78732043_RP, 1.64606801_RP, &
                           nHat, t1, t2, fL, fR, 100.0_RP, 100.0_RP)
   delta = faceDissipation(WL, WR, fL, fR)
   CALL closedFormDissipation(QL, QR, 3.0_RP, 2.3276817_RP, -0.78732043_RP, 1.64606801_RP, &
                              nHat, t1, t2, 100.0_RP, 100.0_RP, deltaClosed, scale, rhoStar, uStar)

   CALL FTAssert(delta > 0.0_RP, "General jump state has strictly positive dissipation")
   CALL FTAssert(ABS(delta - deltaClosed) <= 64.0_RP*EPSILON(1.0_RP)*scale, &
                 "General jump state matches closed-form formula (137)")
END SUBROUTINE testReviewWorstStateAndClosedForm
!
!////////////////////////////////////////////////////////////////////////
!
SUBROUTINE testRandomStatesNonNegativeDissipation
   USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
   USE FTAssertions
   USE SMConstants
   USE FTValueDictionaryClass, ONLY: FTValueDictionary
   USE PhysicsStorage_MU, ONLY: NCONS
   USE RiemannSolvers_MU, ONLY: ExactRiemannSolver, SetRiemannSolver, RiemannSolver, whichRiemannSolver
   USE RiemannSolvers_MUKeywordsModule, ONLY: RIEMANN_CENTRAL
   USE ExactRiemannGalileanHelpers
   IMPLICIT NONE

   REAL(KIND=RP), PARAMETER :: RHO1_LIST(4)   = [1.0_RP, 1000.0_RP, 1.0_RP, 3.0_RP]
   REAL(KIND=RP), PARAMETER :: RHO2_LIST(4)   = [1.0_RP,    1.0_RP, 0.1_RP, 1.0_RP]
   REAL(KIND=RP), PARAMETER :: INVMA2_LIST(4) = [1.0_RP, 1000.0_RP, 100.0_RP, 30.0_RP]

   TYPE(FTValueDictionary) :: control
   INTEGER(KIND=8) :: seed
   INTEGER         :: reg, s, d, nNonFinite, nBadSign, nBadClosed, nBadCentral
   REAL(KIND=RP)   :: cL, cR, rhoL, rhoR, muL, muR, pL, pR, invMa2, uL(NDIM), uR(NDIM), r
   REAL(KIND=RP)   :: nHat(NDIM), t1(NDIM), t2(NDIM)
   REAL(KIND=RP)   :: QL(NCONS), QR(NCONS), WL(NCONS), WR(NCONS), fL(NCONS), fR(NCONS), cfL(NCONS), cfR(NCONS)
   REAL(KIND=RP)   :: delta, deltaClosed, deltaCentral, scale, rhoStar, uStar

   CALL control % initWithSize(4)
   CALL control % addValueForKey("central", "riemann solver")
   CALL SetRiemannSolver(control)
   CALL control % destruct()
   CALL FTAssert(whichRiemannSolver == RIEMANN_CENTRAL, "Central Riemann solver selected for baseline comparison")

   seed = 20260928_8
   nNonFinite  = 0
   nBadSign    = 0
   nBadClosed  = 0
   nBadCentral = 0

   DO reg = 1, 4
      invMa2 = INVMA2_LIST(reg)
      DO s = 1, 50
         CALL nextUniform(seed, cL)
         CALL nextUniform(seed, cR)
         rhoL = RHO2_LIST(reg) + (RHO1_LIST(reg) - RHO2_LIST(reg)) * cL
         rhoR = RHO2_LIST(reg) + (RHO1_LIST(reg) - RHO2_LIST(reg)) * cR
         DO d = 1, NDIM
            CALL nextUniform(seed, r); uL(d) = 4.0_RP * r - 2.0_RP
            CALL nextUniform(seed, r); uR(d) = 4.0_RP * r - 2.0_RP
         END DO
         CALL nextUniform(seed, r); pL  = 4.0_RP * r - 2.0_RP
         CALL nextUniform(seed, r); pR  = 4.0_RP * r - 2.0_RP
         CALL nextUniform(seed, r); muL = 4.0_RP * r - 2.0_RP
         CALL nextUniform(seed, r); muR = 4.0_RP * r - 2.0_RP

         CALL buildOrthonormalFrame(seed, nHat, t1, t2)
         CALL makeState(cL, uL, pL, rhoL, QL)
         CALL makeState(cR, uR, pR, rhoR, QR)
         CALL entropyVars(QL, rhoL, muL, invMa2, WL)
         CALL entropyVars(QR, rhoR, muR, invMa2, WR)

         CALL ExactRiemannSolver(QL, QR, rhoL, rhoR, muL, muR, nHat, t1, t2, fL, fR, invMa2, invMa2)
         delta = faceDissipation(WL, WR, fL, fR)
         CALL closedFormDissipation(QL, QR, rhoL, rhoR, muL, muR, nHat, t1, t2, invMa2, invMa2, &
                                    deltaClosed, scale, rhoStar, uStar)
         IF (.NOT. (ALL(IEEE_IS_FINITE(fL)) .AND. ALL(IEEE_IS_FINITE(fR)) .AND. &
                    IEEE_IS_FINITE(delta) .AND. IEEE_IS_FINITE(deltaClosed) .AND. &
                    IEEE_IS_FINITE(scale) .AND. IEEE_IS_FINITE(rhoStar) .AND. IEEE_IS_FINITE(uStar))) THEN
            nNonFinite = nNonFinite + 1
         ELSE
            IF (rhoStar <= 0.0_RP) nBadSign = nBadSign + 1
            IF (delta < -64.0_RP * EPSILON(1.0_RP) * scale) nBadSign = nBadSign + 1
            IF (ABS(delta - deltaClosed) > 64.0_RP * EPSILON(1.0_RP) * scale) nBadClosed = nBadClosed + 1
         END IF

         CALL RiemannSolver(QL, QR, rhoL, rhoR, muL, muR, nHat, t1, t2, cfL, cfR, invMa2, invMa2)
         deltaCentral = faceDissipation(WL, WR, cfL, cfR)
         IF (.NOT. (ALL(IEEE_IS_FINITE(cfL)) .AND. ALL(IEEE_IS_FINITE(cfR)) .AND. IEEE_IS_FINITE(deltaCentral))) THEN
            nNonFinite = nNonFinite + 1
         ELSE IF (ABS(deltaCentral) > 64.0_RP * EPSILON(1.0_RP) * scale) THEN
            nBadCentral = nBadCentral + 1
         END IF
      END DO
   END DO

   CALL FTAssert(nNonFinite == 0, "All 200 multiphase jump states produce finite fluxes and diagnostics")
   CALL FTAssert(nBadSign == 0, "All 200 multiphase jump states satisfy rhoStar > 0 and non-negative dissipation")
   CALL FTAssert(nBadClosed == 0, "All 200 multiphase jump states match closed-form dissipation (137)")
   CALL FTAssert(nBadCentral == 0, "Central Riemann solver is entropy conserving across all 200 states")
END SUBROUTINE testRandomStatesNonNegativeDissipation
