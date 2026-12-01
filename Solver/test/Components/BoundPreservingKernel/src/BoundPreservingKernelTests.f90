!
!////////////////////////////////////////////////////////////////////////
!
!      BoundPreservingKernelTests.f90
!      By: Xinyu Li
!
!      Component tests of the bound-preserving kernel
!      (module BoundPreservingBernstein). Each test applies apply_bp_cell to
!      single elements with prescribed nodal states and checks the status,
!      the certificate, theta, the candidate and the element integral
!      against values computed by hand or in this file. The bounds are the
!      default [0,1] unless a test changes them.
!
!////////////////////////////////////////////////////////////////////////
!
      MODULE BoundPreservingKernelFixtures
         USE SMConstants, ONLY: RP
         USE FTAssertions
         USE BoundPreservingBernstein
         IMPLICIT NONE

         PRIVATE
         PUBLIC :: setupQuadraticCell, assertFailure, weightedMean, controlNetMinimum
!
!     ========
      CONTAINS
!     ========
!
!////////////////////////////////////////////////////////////////////////
!
!     Element of polynomial order 2 along the first axis: the three
!     Gauss-Lobatto nodes mapped to [0,1] with their weights on [-1,1], a
!     single node with weight 2 along the other two axes, and a unit
!     Jacobian.
!
      SUBROUTINE setupQuadraticCell(tr, wx, wy, wz, jac)
         IMPLICIT NONE
         TYPE(bp_transform_t), INTENT(OUT) :: tr(3)
         REAL(KIND=RP)       , INTENT(OUT) :: wx(3), wy(1), wz(1), jac(3,1,1)
         LOGICAL                           :: ok

         CALL init_bp_transform([0.0_RP, 0.5_RP, 1.0_RP], tr(1), ok)
         CALL init_bp_transform([0.5_RP], tr(2), ok)
         CALL init_bp_transform([0.5_RP], tr(3), ok)
         wx  = [1.0_RP/3, 4.0_RP/3, 1.0_RP/3]
         wy  = 2.0_RP
         wz  = 2.0_RP
         jac = 1.0_RP

      END SUBROUTINE setupQuadraticCell
!
!////////////////////////////////////////////////////////////////////////
!
!     A refused element: no success, the expected status and no candidate.
!
      SUBROUTINE assertFailure(r, candidate, status, label)
         IMPLICIT NONE
         TYPE(bp_result_t)         , INTENT(IN) :: r
         REAL(KIND=RP), ALLOCATABLE, INTENT(IN) :: candidate(:,:,:)
         INTEGER                   , INTENT(IN) :: status
         CHARACTER(LEN=*)          , INTENT(IN) :: label

         CALL FTAssert(.NOT. r % success .AND. r % status == status, label)
         CALL FTAssert(.NOT. ALLOCATED(candidate), 'failure must not return candidate: '//label)

      END SUBROUTINE assertFailure
!
!////////////////////////////////////////////////////////////////////////
!
!     Weighted mean of a state on the element of setupQuadraticCell,
!     computed independently of the kernel.
!
      PURE FUNCTION weightedMean(s, wx, wy, wz, jac) RESULT(m)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: s(3,1,1), wx(3), wy(1), wz(1), jac(3,1,1)
         REAL(KIND=RP)             :: m
         INTEGER                   :: j

         m = 0.0_RP
         DO j = 1, 3
            m = m + wx(j)*s(j,1,1)
         END DO
         m = m*wy(1)*wz(1)*jac(1,1,1)/(SUM(wx)*wy(1)*wz(1)*jac(1,1,1))

      END FUNCTION weightedMean
!
!////////////////////////////////////////////////////////////////////////
!
!     Smallest Bernstein coefficient of a state of polynomial order 2 that
!     varies along the first axis only: c0 = v0, c2 = v2 and
!     c1 = 2*v1 - (v0+v2)/2.
!
      PURE FUNCTION controlNetMinimum(s) RESULT(net_min)
         IMPLICIT NONE
         REAL(KIND=RP), INTENT(IN) :: s(3,1,1)
         REAL(KIND=RP)             :: net_min, cc(0:2)
         INTEGER                   :: j

         cc(0) = s(1,1,1)
         cc(2) = s(3,1,1)
         cc(1) = 2.0_RP*s(2,1,1) - 0.5_RP*(cc(0) + cc(2))
         net_min = HUGE(1.0_RP)
         DO j = 0, 2
            net_min = MIN(net_min, cc(j))
         END DO

      END FUNCTION controlNetMinimum

      END MODULE BoundPreservingKernelFixtures
!
!////////////////////////////////////////////////////////////////////////
!
!     Hand-computed scaling at depth zero. The state [0,1,0] has the mean
!     2/3 and the Bernstein coefficients [0,2,0]; theta is 1/4 and the
!     candidate is [1/2,3/4,1/2].
!
      SUBROUTINE testBPHandComputedScaling
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         LOGICAL                    :: ok
!
!        -----
!        Setup
!        -----
!
         CALL init_bp_transform([0.0_RP, 0.5_RP, 1.0_RP], tr(1), ok)
         CALL FTAssert(ok, 'valid GLL2 transform')
         CALL init_bp_transform([0.5_RP], tr(2), ok)
         CALL init_bp_transform([0.5_RP], tr(3), ok)
         wx  = [1.0_RP/3, 4.0_RP/3, 1.0_RP/3]
         wy  = 2.0_RP
         wz  = 2.0_RP
         jac = 1.0_RP
!
!        verify = .TRUE. adds the self-checks of the transform (constant
!        preservation, round trip, subdivision consistency).
!
         opt % verify = .TRUE.
         opt % depths = [0,0,0]
!
!        ----------------------
!        Contraction of [0,1,0]
!        ----------------------
!
         v(:,1,1) = [0.0_RP, 1.0_RP, 0.0_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, 'hand scaling status')
         CALL FTAssert(ALLOCATED(candidate), 'successful candidate allocated')
         CALL FTAssert(ABS(r % theta - 0.25_RP) < 1.0e-13_RP, 'hand theta 1/4')
         CALL FTAssert(ABS(r % mean - 2.0_RP/3) < 1.0e-13_RP, 'physical mean 2/3')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(MAXVAL(ABS(candidate(:,1,1) - [0.5_RP, 0.75_RP, 0.5_RP])) < 1.0e-13_RP, 'affine candidate')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, 'scaled integral')
         CALL FTAssert(r % lower_after >= -r % tau_coefficient .AND. r % upper_after <= 1 + r % tau_coefficient, 'post envelope')

      END SUBROUTINE testBPHandComputedScaling
!
!////////////////////////////////////////////////////////////////////////
!
!     Elements whose control net lies inside [0,1], one of them touching
!     zero, are certified and returned bitwise with the store margin off.
!     The control net and the weighted mean of each returned state are
!     recomputed in this file, and the mean uncertainty band reported by the
!     kernel is checked to be at round-off.
!
      SUBROUTINE testBPControlNet
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         REAL(KIND=RP), PARAMETER   :: NET_STATES(3,3) = RESHAPE([0.3_RP, 0.5_RP, 0.2_RP, &
                                                                  0.0_RP, 0.5_RP, 0.5_RP, &
                                                                  0.9_RP, 0.7_RP, 0.8_RP], [3,3])
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         INTEGER                    :: i, net_cells
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         opt = bp_options_t()
         opt % verify = .TRUE.
         opt % depths = [0,0,0]
         opt % store_margin_factor = 0.0_RP
!
!        ------------------------------------------------
!        One state per column of NET_STATES; the second
!        one touches zero
!        ------------------------------------------------
!
         net_cells = 0
         DO i = 1, 3
            v(:,1,1) = NET_STATES(:,i)
            CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
            CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                          'the feasible control net is certified without a contraction')
            IF (.NOT. ALLOCATED(candidate)) RETURN
            CALL FTAssert(ALL(candidate == v), 'the certified cell is returned bitwise')
            IF (controlNetMinimum(candidate) >= 0.0_RP) net_cells = net_cells + 1
            CALL FTAssert(ABS(r % mean - weightedMean(candidate, wx, wy, wz, jac)) <= 1.0e-14_RP, &
                          'the reported mean is the weighted mean of the state')
            CALL FTAssert(r % delta_mean > 0.0_RP .AND. r % delta_mean <= 1.0e-12_RP, &
                          'the mean uncertainty band the pass reports is at round-off')
         END DO
         CALL FTAssert(net_cells == 3, 'the number of cells with non-negative control points equals the number of cells passed')

      END SUBROUTINE testBPControlNet
!
!////////////////////////////////////////////////////////////////////////
!
!     Certification and contraction at depth 2: with the store margin off a
!     certified state is returned bitwise; constant states are returned
!     bitwise; theta of a profile that crosses both bounds is 2/3; the
!     post-scaling integral check refuses a candidate; an uncertified state
!     is refused when scaling is disabled.
!
      SUBROUTINE testBPSubdivisionAndScaling
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         INTEGER                    :: i
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         opt % verify = .TRUE.
         v(:,1,1) = [0.0_RP, 1.0_RP, 0.0_RP]
!
!        ---------------------------------------------------------------
!        Store margin off: the Bernstein coefficients [0,2,0] of [0,1,0]
!        leave the bounds, the subdivision recovers the range [0,1], and
!        the certified state is returned bitwise with the margin
!        reported as zero
!        ---------------------------------------------------------------
!
         opt % depths = [2,2,2]
         opt % store_margin_factor = 0.0_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, 'subdivision recovers quadratic')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == v), 'certified input preserved bitwise')
         CALL FTAssert(r % store_floor == 0.0_RP .AND. r % store_margin_factor == 0.0_RP, 'margin off is recorded as zero')
!
!        --------------------------------------------------------
!        Constant states, the pure phases 0 and 1 included, are
!        returned bitwise with the default store margin
!        --------------------------------------------------------
!
         opt % store_margin_factor = 10.0_RP
         DO i = 0, 2
            v = 0.5_RP*i
            CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
            IF (.NOT. ALLOCATED(candidate)) RETURN
            CALL FTAssert(r % success .AND. ALL(candidate == v), 'constant and pure phase')
         END DO
!
!        ------------------------------------------------
!        Profile [-0.2,0.65,1.2], mean 3/5: theta is 2/3
!        ------------------------------------------------
!
         v(:,1,1) = [-0.2_RP, 0.65_RP, 1.2_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssert(r % success .AND. ABS(r % theta - 2.0_RP/3) < 1.0e-13_RP, 'frozen rational theta 2/3')
!
!        ----------------------------------------------------------------
!        Post-scaling integral check. With integral_factor = 0 and no
!        mean snap the integral tolerance is zero, so the round-off
!        difference between the integrals of the input and of the
!        stored candidate refuses the element; the profile
!        [-0.05,0.8,1.3] has a nonzero difference. The factor is
!        restored afterwards.
!        ----------------------------------------------------------------
!
         v(:,1,1) = [-0.05_RP, 0.8_RP, 1.3_RP]
         opt % integral_factor = 0
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_UNCERTIFIED_AFTER_SCALING, 'post integral check on stored candidate')
         CALL FTAssert(TRIM(r % reason) == 'POST_INTEGRAL_MISMATCH', 'post integral rejection evidence')
         opt % integral_factor = 256
!
!        ----------------------------------------------------
!        Without scaling, an uncertified state is refused
!        ----------------------------------------------------
!
         v(:,1,1) = [-0.2_RP, 0.65_RP, 1.2_RP]
         opt % request_scaling = .FALSE.
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_UNCERTIFIED, 'scaling disabled')

      END SUBROUTINE testBPSubdivisionAndScaling
!
!////////////////////////////////////////////////////////////////////////
!
!     Element mean: weighted with the Jacobian and without an additional
!     reference-volume factor; a mean outside the uncertainty band is
!     refused; a mean at rounding level below the bound is snapped onto it.
!
      SUBROUTINE testBPCellMean
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         opt % verify = .TRUE.
         opt % depths = [2,2,2]
!
!        --------------------------------------------------------
!        Jacobian [1,1.5,2]: volume 12 and mean 5/9
!        --------------------------------------------------------
!
         v(:,1,1) = [0.0_RP, 0.5_RP, 1.0_RP]
         jac(:,1,1) = [1.0_RP, 1.5_RP, 2.0_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssert(r % success .AND. ABS(r % mean - 5.0_RP/9) < 1.0e-13_RP, 'Jacobian weighted mean')
         CALL FTAssert(ABS(r % volume - 12.0_RP) < 1.0e-13_RP, 'no extra reference-volume factor')
!
!        --------------------------------------------------------
!        Mean outside the uncertainty band, then a mean at
!        rounding level below the lower bound
!        --------------------------------------------------------
!
         jac = 1.0_RP
         v = -0.25_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INFEASIBLE_MEAN, 'infeasible mean')
         v = -1.0e-20_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssert(r % success, 'rounding-level mean snaps onto the bound')
         CALL FTAssert(r % mean == 0.0_RP, 'snapped mean equals the bound')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(ABS(candidate) < 1.0e-15_RP), 'snapped candidate stays at rounding level')
         CALL FTAssert(r % integral_after <= r % tau_integral .OR. &
                       ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       'snap mass change stays inside the integral budget')

      END SUBROUTINE testBPCellMean
!
!////////////////////////////////////////////////////////////////////////
!
!     Input screening: a zero or non-finite Jacobian, a non-finite value, a
!     depth above the limit or below zero, a negative tolerance factor,
!     bounds of zero width and a non-positive weight are refused without a
!     candidate.
!
      SUBROUTINE testBPInputScreening
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_VALUE, IEEE_QUIET_NAN
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         opt % verify = .TRUE.
         opt % depths = [2,2,2]
!
!        --------
!        Geometry
!        --------
!
         v = 0.5_RP
         jac(2,1,1) = 0
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_GEOMETRY, 'zero Jacobian')
         jac(2,1,1) = IEEE_VALUE(1.0_RP, IEEE_QUIET_NAN)
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_GEOMETRY, 'nonfinite Jacobian')
!
!        ------------------------------------
!        State, options and quadrature weights
!        ------------------------------------
!
         jac = 1
         v(2,1,1) = IEEE_VALUE(1.0_RP, IEEE_QUIET_NAN)
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'nonfinite input')
         v = 0.5_RP
         opt % depths = [13,0,0]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'depth resource limit')
         opt % depths = [-1,0,0]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'negative depth')
         opt % depths = [0,0,0]
         opt % coefficient_factor = -1
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'negative tolerance factor')
         opt % coefficient_factor = 64
         opt % upper = opt % lower
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'zero-width bounds')
         opt % upper = 1
         opt % depths = [0,0,0]
         wx(1) = 0
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'nonpositive weight')

      END SUBROUTINE testBPInputScreening
!
!////////////////////////////////////////////////////////////////////////
!
!     Nodal theta mode (theta_mode = BP_THETA_NODAL): theta is the minimum
!     nodal ratio, no certificate is issued, and the mean policy and the
!     input screening are those of the certificate path. Selecting the
!     certificate mode explicitly gives the default result bitwise. The
!     store margin is off in this test.
!
      SUBROUTINE testBPNodalThetaMode
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3), bad(3)
         TYPE(bp_options_t)         :: nopt
         TYPE(bp_result_t)          :: r, rref
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:), ccopy(:,:,:)
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
!
!        --------------------------------------------------------------
!        The default selector is the certificate mode; selecting it
!        explicitly gives the same status, theta and candidate
!        --------------------------------------------------------------
!
         CALL FTAssert(nopt % theta_mode == BP_THETA_CERTIFICATE, 'theta_mode defaults to the certificate')
         jac = 1.0_RP
         v(:,1,1) = [0.0_RP, 1.0_RP, 0.0_RP]
         nopt = bp_options_t()
         nopt % verify = .TRUE.
         nopt % depths = [0,0,0]
         nopt % store_margin_factor = 0.0_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, 'default selector keeps the certificate path')
         rref = r
         IF (.NOT. ALLOCATED(candidate)) RETURN
         ccopy = candidate
         nopt % theta_mode = BP_THETA_CERTIFICATE
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, 'explicit certificate mode accepted')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(r % theta == rref % theta .AND. ALL(candidate == ccopy), 'explicit certificate mode bitwise the default')
!
!        --------------------------------------------------------------
!        Nodal mode on the same state: the nodes [0,1,0] are inside
!        [0,1], so theta is one, the input is returned bitwise and no
!        certificate is issued, where the certificate mode contracted
!        the element with theta = 1/4
!        --------------------------------------------------------------
!
         nopt % theta_mode = BP_THETA_NODAL
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_UNCHANGED, 'nodal mode accepts in-bounds nodes')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_NONE, 'nodal mode issues no certificate')
         CALL FTAssert(r % theta == 1.0_RP .AND. .NOT. r % modified, 'nodal theta one, unmodified')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == v), 'nodal unchanged candidate bitwise the input')
         CALL FTAssert(r % integral_after == r % integral_before, 'nodal unchanged integral bitwise')
         CALL FTAssert(r % lower_before == 0.0_RP .AND. r % upper_before == 1.0_RP, 'nodal extrema reported, not the enclosure')
         CALL FTAssert(r % matrix_residual_before == 0.0_RP .AND. r % envelope_excess_before == 0.0_RP, &
                       'no certificate machinery runs in nodal mode')
!
!        --------------------------------------------------------------
!        Hand-computed nodal ratio. The mean of [-0.2,0.65,1.2] is
!        (1/3*(-0.2)+4/3*0.65+1/3*1.2)*4/8 = 3/5; the node below the
!        bound gives (3/5-0)/(3/5+1/5) = 3/4, the node above it gives
!        (1-3/5)/(6/5-3/5) = 2/3, so theta = 2/3 and the candidate is
!        [1/15,19/30,1]. The candidate keeps the mean 3/5.
!        --------------------------------------------------------------
!
         v(:,1,1) = [-0.2_RP, 0.65_RP, 1.2_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_SCALED, 'nodal scaled status')
         CALL FTAssert(TRIM(r % reason) == 'POST_NODAL_WITHIN_TOLERANCE', 'nodal scaled reason')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_NONE, 'nodal scaled carries no certificate')
         CALL FTAssert(ABS(r % theta - 2.0_RP/3) < 1.0e-13_RP, 'nodal theta is the hand ratio 2/3')
         CALL FTAssert(ABS(r % mean - 0.6_RP) < 1.0e-13_RP, 'nodal mean 3/5')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(MAXVAL(ABS(candidate(:,1,1) - [1.0_RP/15, 19.0_RP/30, 1.0_RP])) < 1.0e-13_RP, &
                       'nodal candidate from the same hand ratio')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       'nodal scaled integral inside the mass budget')
         CALL FTAssert(ABS(SUM(candidate(:,1,1)*wx)*4.0_RP/r % volume - 0.6_RP) < 1.0e-13_RP, &
                       'candidate mean invariant in nodal mode')
!
!        --------------------------------------------------------------
!        Mean policy of the certificate path: a mean at rounding level
!        below the bound is snapped onto it and the element is
!        contracted onto the bound; a mean outside the band is refused
!        --------------------------------------------------------------
!
         v = -1.0e-20_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_SCALED, 'nodal rounding-level snap scales')
         CALL FTAssert(r % theta == 0.0_RP .AND. r % mean == 0.0_RP, 'nodal snap: theta zero, mean on the bound')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == 0.0_RP), 'nodal snapped candidate is exactly the bound')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       'nodal snap mass inside the mass budget')
         v = -0.25_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INFEASIBLE_MEAN, 'nodal mode keeps the infeasible-mean refusal')
!
!        ------------------------------------------------
!        Without scaling, a nodal violation is final
!        ------------------------------------------------
!
         v(:,1,1) = [-0.2_RP, 0.65_RP, 1.2_RP]
         nopt % request_scaling = .FALSE.
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_NODAL_VIOLATED, 'nodal violation with scaling disabled')
         CALL FTAssert(TRIM(r % reason) == 'ORIGINAL_NODAL_VIOLATION', 'nodal violation names its reason')
         nopt % request_scaling = .TRUE.
!
!        ----------------------------------------------------------
!        The selector has two values; any other value is refused
!        as an options error
!        ----------------------------------------------------------
!
         nopt % theta_mode = 2
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, nopt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'unknown theta_mode refused')
         CALL FTAssert(TRIM(r % reason) == 'INVALID_BOUNDS_OR_OPTIONS', 'theta_mode refusal is an options error')
         nopt % theta_mode = BP_THETA_NODAL
!
!        ----------------------------------------------------------
!        The input screening is shared: an uninitialized transform
!        is refused in nodal mode, although the nodal path does not
!        apply the transform
!        ----------------------------------------------------------
!
         CALL apply_bp_cell(v, jac, wx, wy, wz, bad, nopt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'nodal mode shares the transform screening')

      END SUBROUTINE testBPNodalThetaMode
!
!////////////////////////////////////////////////////////////////////////
!
!     Store margin. theta aims at [lower+floor, upper-floor] with
!     floor = store_margin_factor*EPS*(upper-lower), so that the candidate
!     stays inside [lower,upper] after it is stored at working precision.
!     The first fixtures use the factor 1e12, for which the inner bound is
!     clearly separated from the bound; the last fixtures use the default
!     factor on states that touch or cross a bound.
!
      SUBROUTINE testBPStoreMargin
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: sopt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP)              :: floor_margin, peak, expected_theta
         REAL(KIND=RP)              :: touching(3,6)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:), mcopy(:,:,:)
         INTEGER                    :: profile
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         jac = 1.0_RP
         sopt = bp_options_t()
         sopt % verify = .TRUE.
         sopt % depths = [2,2,2]
         sopt % store_margin_factor = 1.0e12_RP
         floor_margin = sopt % store_margin_factor*EPSILON(1.0_RP)*(sopt % upper - sopt % lower)
!
!        --------------------------------------------------------------
!        The profile [0.5,peak,0.5] has its maximum at the middle node,
!        inside the band (1-floor,1). The subdivision reproduces that
!        maximum, so the enclosure is [0.5,peak]: certified against the
!        bounds and contracted all the same, with the maximum on the
!        inner bound
!        --------------------------------------------------------------
!
         peak = 1.0_RP - 0.5_RP*floor_margin
         v(:,1,1) = [0.5_RP, peak, 0.5_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, sopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, 'margin contracts an enclosure inside the band')
         CALL FTAssert(r % store_margin_factor == sopt % store_margin_factor .AND. &
                       ABS(r % store_floor - floor_margin) <= EPSILON(1.0_RP)*floor_margin, &
                       'store margin and its floor are reported')
         CALL FTAssert(r % theta < 1.0_RP, 'margin theta is below one')
         expected_theta = (1.0_RP - floor_margin - r % mean)/(peak - r % mean)
         CALL FTAssert(ABS(r % theta - expected_theta) <= 1.0e-12_RP, 'margin theta is the hand ratio against the inner bound')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(MAXVAL(candidate) <= 1.0_RP - floor_margin + 1.0e-12_RP, &
                       'contracted maximum is at or below the inner bound')
         CALL FTAssert(MAXVAL(candidate) >= 1.0_RP - floor_margin - 1.0e-12_RP, &
                       'contracted maximum reaches the inner bound, not further in')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, 'margin contraction keeps the mass')
!
!        --------------------------------------------------------------
!        With the margin off the same profile is certified and
!        returned bitwise
!        --------------------------------------------------------------
!
         sopt % store_margin_factor = 0.0_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, sopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, 'margin off leaves the same profile alone')
         CALL FTAssert(r % theta == 1.0_RP .AND. .NOT. r % modified, 'margin off: theta one, unmodified')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == v), 'margin off: candidate bitwise the input')
!
!        --------------------------------------------------------------
!        Nodal mode applies the same margin: the peak node gives theta
!        against the inner bound, and no certificate is issued
!        --------------------------------------------------------------
!
         sopt % store_margin_factor = 1.0e12_RP
         sopt % theta_mode = BP_THETA_NODAL
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, sopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_SCALED, 'nodal mode contracts inside the band')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_NONE, 'nodal margin fixture issues no certificate')
         expected_theta = (1.0_RP - floor_margin - r % mean)/(peak - r % mean)
         CALL FTAssert(ABS(r % theta - expected_theta) <= 1.0e-12_RP, 'nodal margin theta is the hand nodal ratio')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(MAXVAL(candidate) <= 1.0_RP - floor_margin + 1.0e-12_RP, 'nodal contracted maximum is on the inner bound')
         sopt % theta_mode = BP_THETA_CERTIFICATE
!
!        --------------------------------------------------------------
!        An element that is exactly constant at a bound is returned
!        unchanged at every factor: its mean is the bound, so the inner
!        bound cannot be reached and no contraction is made
!        --------------------------------------------------------------
!
         DO profile = 0, 1
            v = REAL(profile, RP)
            sopt % store_margin_factor = 10.0_RP
            CALL apply_bp_cell(v, jac, wx, wy, wz, tr, sopt, r, candidate)
            CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, 'constant on the bound is committed unchanged')
            IF (.NOT. ALLOCATED(candidate)) RETURN
            CALL FTAssert(ALL(candidate == v), 'constant on the bound is a bitwise no-operation')
            mcopy = candidate
            sopt % store_margin_factor = 1.0e12_RP
            CALL apply_bp_cell(v, jac, wx, wy, wz, tr, sopt, r, candidate)
            CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                          'constant on the bound is unchanged at any margin')
            IF (.NOT. ALLOCATED(candidate)) RETURN
            CALL FTAssert(ALL(candidate == mcopy), 'constant on the bound is unmoved at any margin')
         END DO
!
!        --------------------------------------------------------------
!        Default factor: the stored candidate of states that touch or
!        cross a bound is inside [0,1]. The fifth profile leaves the
!        bounds by 1e-14, inside the allowance of the relaxed
!        certificate; without the margin it would be returned as it is
!        --------------------------------------------------------------
!
         touching(:,1) = [0.0_RP, 1.0_RP, 0.0_RP]
         touching(:,2) = [-0.2_RP, 0.65_RP, 1.2_RP]
         touching(:,3) = [0.0_RP, 0.5_RP, 1.0_RP]
         touching(:,4) = [1.0_RP, 0.5_RP, 0.0_RP]
         touching(:,5) = [-1.0e-14_RP, 0.5_RP, 1.0_RP + 1.0e-14_RP]
         touching(:,6) = [1.0_RP, 1.0_RP, 1.0_RP]
         sopt = bp_options_t()
         sopt % verify = .TRUE.
         sopt % depths = [2,2,2]
         DO profile = 1, 6
            v(:,1,1) = touching(:,profile)
            CALL apply_bp_cell(v, jac, wx, wy, wz, tr, sopt, r, candidate)
            CALL FTAssert(r % success, 'bound-touching profile accepted')
            IF (.NOT. ALLOCATED(candidate)) RETURN
            CALL FTAssert(MINVAL(candidate) >= 0.0_RP, 'stored candidate never below the lower bound')
            CALL FTAssert(MAXVAL(candidate) <= 1.0_RP, 'stored candidate never above the upper bound')
            CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                          'bound-touching profile keeps its mass')
         END DO

      END SUBROUTINE testBPStoreMargin
!
!////////////////////////////////////////////////////////////////////////
!
!     Mean on the bound with nodes inside the store-margin band
!     [lower, lower+store_floor). A contraction moves a band node that lies
!     on the far side of the mean towards the bound, so such a node must not
!     constrain theta. On the Gauss-Lobatto weights with unit Jacobian the
!     element mean is (v1+4*v2+v3)/6; the store margin has its default
!     factor 10, so the band is [0,10*EPS).
!
      SUBROUTINE testBPMeanOnBoundInMarginBand
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: kopt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP)              :: u
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         u = EPSILON(1.0_RP)
         jac = 1.0_RP
         kopt = bp_options_t()
         kopt % verify = .TRUE.
!
!        --------------------------------------------------------------
!        Profile 1: the mean is exactly the bound ((-8+4*2+0)/6 = 0),
!        one node lies 8*EPS below the bound and one at 2*EPS, inside
!        the band. theta is zero and the element is contracted onto its
!        mean. In the certificate path the excursion of 8*EPS is inside
!        tau_coefficient (FLOATING_RELAXED), and the element is
!        contracted onto its mean as well
!        --------------------------------------------------------------
!
         kopt % theta_mode = BP_THETA_NODAL
         v(:,1,1) = [-8.0_RP*u, 2.0_RP*u, 0.0_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, kopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_SCALED, &
                       'mean on the bound: nodal cell is scaled, not refused')
         CALL FTAssert(TRIM(r % reason) == 'POST_NODAL_WITHIN_TOLERANCE', 'mean on the bound: nodal scaled reason')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_NONE, 'mean on the bound: nodal mode issues no certificate')
         CALL FTAssert(r % mean == 0.0_RP .AND. r % mean_snap == 0.0_RP, &
                       'mean on the bound: the mean is the bound itself, unsnapped')
         CALL FTAssert(r % theta == 0.0_RP, 'mean on the bound: the inset bound is out of reach, theta is zero')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == r % mean), 'mean on the bound: the candidate is the mean at every node')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       'mean on the bound: the collapse keeps the mass')
         kopt % theta_mode = BP_THETA_CERTIFICATE
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, kopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, &
                       '8 EPS excursion is collapsed, not committed unchanged')
         CALL FTAssert(r % lower_before < 0.0_RP .AND. -r % lower_before <= r % tau_coefficient_before, &
                       '8 EPS excursion: the enclosure left the bound by no more than the allowance')
         CALL FTAssert(r % theta == 0.0_RP .AND. r % modified, '8 EPS excursion: theta is zero and the cell is modified')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == r % mean), '8 EPS excursion: the candidate is the mean at every node')
         CALL FTAssert(MINVAL(candidate) >= 0.0_RP, '8 EPS excursion: the stored candidate is inside the bounds')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       '8 EPS excursion: the collapse keeps the mass')
!
!        --------------------------------------------------------------
!        Profile 2: the same configuration beyond the allowance
!        (512*EPS below the bound), with the mean 2/3*EPS below the
!        bound ((-512+4*2+500)/6), so that it is snapped onto it. Both
!        paths obtain theta = 0 and contract the element onto its mean
!        --------------------------------------------------------------
!
         kopt % theta_mode = BP_THETA_NODAL
         v(:,1,1) = [-512.0_RP*u, 2.0_RP*u, 500.0_RP*u]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, kopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_SCALED, 'snapped mean: nodal cell is scaled, not refused')
         CALL FTAssert(r % mean == 0.0_RP .AND. r % mean_snap > 0.0_RP, 'snapped mean: the mean was snapped onto the bound')
         CALL FTAssert(r % theta == 0.0_RP, 'snapped mean: nodal theta is zero')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == r % mean), 'snapped mean: the nodal candidate is the mean at every node')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       'snapped mean: the nodal collapse keeps the mass')
         kopt % theta_mode = BP_THETA_CERTIFICATE
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, kopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, 'snapped mean: the certificate path also scales')
         CALL FTAssert(r % theta == 0.0_RP, 'snapped mean: certificate theta is zero as well')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == r % mean), 'snapped mean: the certified candidate is the same collapse')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_STRICT, 'snapped mean: the collapsed cell certifies strictly')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       'snapped mean: the certified collapse keeps the mass')
!
!        --------------------------------------------------------------
!        Profile 3: all nodes and the mean inside the band
!        ((2+4*4+8)/6 = 13/3*EPS), two nodes below the mean and one above,
!        no bound violated. The inner bound is out of reach from this
!        mean, so both paths return the element unchanged
!        --------------------------------------------------------------
!
         kopt % theta_mode = BP_THETA_NODAL
         v(:,1,1) = [2.0_RP*u, 4.0_RP*u, 8.0_RP*u]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, kopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_UNCHANGED, &
                       'mean inside the band: nodal cell is committed unchanged')
         CALL FTAssert(r % mean > 0.0_RP .AND. r % mean < r % store_floor, &
                       'mean inside the band: the mean is inside the store floor')
         CALL FTAssert(r % theta == 1.0_RP .AND. .NOT. r % modified, 'mean inside the band: no contraction is attempted')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == v), 'mean inside the band: the nodal candidate is the input bitwise')
         CALL FTAssert(r % integral_after == r % integral_before, 'mean inside the band: the nodal mass is bitwise unchanged')
         kopt % theta_mode = BP_THETA_CERTIFICATE
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, kopt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                       'mean inside the band: the certificate path also commits unchanged')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_STRICT, &
                       'mean inside the band: the enclosure is strictly inside the bounds')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == v), 'mean inside the band: the certified candidate is the input bitwise')

      END SUBROUTINE testBPMeanOnBoundInMarginBand
!
!////////////////////////////////////////////////////////////////////////
!
!     Relaxed certificate with zero theta. With the store margin in force,
!     an element whose enclosure leaves the bounds by at most
!     tau_coefficient (FLOATING_RELAXED) and whose theta is zero is
!     contracted onto its mean and reported PASS_SCALED. An element whose
!     enclosure is inside the bounds (FLOATING_STRICT) is returned unchanged,
!     and so is an exactly constant element, for which
!     the contraction onto the mean is the input itself.
!
      SUBROUTINE testBPRelaxedCertificateThetaZero
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3), gtr(3)
         TYPE(bp_options_t)         :: ropt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP)              :: u, ga, gb, gnodes(6), gw(6), gv(6,1,1), gjac(6,1,1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         LOGICAL                    :: ok
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         u = EPSILON(1.0_RP)
         jac = 1.0_RP
         ropt = bp_options_t()
         ropt % verify = .TRUE.
!
!        --------------------------------------------------------------
!        Profile [1+32*EPS, 1-4*EPS, 1]: the mean, 1+8*EPS/3 in exact
!        arithmetic, is snapped onto the bound. The control net
!        [1+32*EPS, 1-24*EPS, 1] leaves the bound by 32*EPS against the
!        allowance 64*EPS (FLOATING_RELAXED) and theta is zero, so the
!        element is contracted onto the bound. The nodal path reads the
!        node at 1+32*EPS as a violation and does the same
!        --------------------------------------------------------------
!
         v(:,1,1) = [1.0_RP + 32.0_RP*u, 1.0_RP - 4.0_RP*u, 1.0_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, ropt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, &
                       'relaxed theta zero: the cell is collapsed, not committed unchanged')
         CALL FTAssert(r % upper_before > 1.0_RP .AND. r % upper_before - 1.0_RP <= r % tau_coefficient_before, &
                       'relaxed theta zero: the enclosure left the bound by no more than the allowance')
         CALL FTAssert(r % mean == 1.0_RP .AND. r % mean_snap > 0.0_RP, 'relaxed theta zero: the mean was snapped onto the bound')
         CALL FTAssert(r % theta == 0.0_RP .AND. r % modified, 'relaxed theta zero: theta is zero and the cell is modified')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == r % mean), 'relaxed theta zero: the candidate is the mean at every node')
         CALL FTAssert(MAXVAL(candidate) <= 1.0_RP, 'relaxed theta zero: the stored candidate is inside the bounds')
         CALL FTAssert(MAXVAL(v) > 1.0_RP, 'relaxed theta zero: the input it replaced was not')
         CALL FTAssert(ABS(r % integral_after - r % integral_before) <= r % tau_integral, &
                       'relaxed theta zero: the collapse keeps the mass')
         ropt % theta_mode = BP_THETA_NODAL
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, ropt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_SCALED, &
                       'relaxed theta zero: nodal mode collapses the same profile')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_NONE, 'relaxed theta zero: nodal mode issues no certificate')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(r % theta == 0.0_RP .AND. ALL(candidate == r % mean), &
                       'relaxed theta zero: the nodal candidate is the same collapse')
         CALL FTAssert(MAXVAL(candidate) <= 1.0_RP, 'relaxed theta zero: the nodal candidate is inside the bounds')
         ropt % theta_mode = BP_THETA_CERTIFICATE
!
!        --------------------------------------------------------------
!        Control: [1-2*EPS, 1-4*EPS, 1-8*EPS] has the control net
!        [1-2*EPS, 1-3*EPS, 1-8*EPS], strictly inside [0,1]
!        (FLOATING_STRICT). The mean, 13*EPS/3 below the bound in exact
!        arithmetic, lies inside the store floor, so theta is zero; the
!        element is returned unchanged in both paths
!        --------------------------------------------------------------
!
         v(:,1,1) = [1.0_RP - 2.0_RP*u, 1.0_RP - 4.0_RP*u, 1.0_RP - 8.0_RP*u]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, ropt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                       'strict theta zero: an enclosure inside the bounds is committed unchanged')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_STRICT, 'strict theta zero: the enclosure is strictly inside the bounds')
         CALL FTAssert(r % upper_before <= 1.0_RP .AND. 1.0_RP - r % mean < r % store_floor, &
                       'strict theta zero: the enclosure is inside the bound and the mean is inside the floor')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == v) .AND. .NOT. r % modified, 'strict theta zero: the candidate is the input bitwise')
         CALL FTAssert(r % integral_after == r % integral_before, 'strict theta zero: the mass is bitwise unchanged')
         ropt % theta_mode = BP_THETA_NODAL
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, ropt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_NODAL_UNCHANGED, &
                       'strict theta zero: nodal mode also commits unchanged')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == v) .AND. .NOT. r % modified, 'strict theta zero: the nodal candidate is the input bitwise')
         ropt % theta_mode = BP_THETA_CERTIFICATE
!
!        --------------------------------------------------------------
!        Exactly constant pure phase on six Gauss-Lobatto nodes along
!        the first axis (polynomial order 5). Its own enclosure leaves
!        the bound by a few EPS at the default depths (FLOATING_RELAXED),
!        every node equals the mean, and the element is returned
!        unchanged. The 0 phase is checked with it
!        --------------------------------------------------------------
!
         ga = SQRT(1.0_RP/3 - 2.0_RP*SQRT(7.0_RP)/21)
         gb = SQRT(1.0_RP/3 + 2.0_RP*SQRT(7.0_RP)/21)
         gnodes = [0.0_RP, 0.5_RP*(1 - gb), 0.5_RP*(1 - ga), 0.5_RP*(1 + ga), 0.5_RP*(1 + gb), 1.0_RP]
         gw = [1.0_RP/15, (14.0_RP - SQRT(7.0_RP))/30, (14.0_RP + SQRT(7.0_RP))/30, &
               (14.0_RP + SQRT(7.0_RP))/30, (14.0_RP - SQRT(7.0_RP))/30, 1.0_RP/15]
         CALL init_bp_transform(gnodes, gtr(1), ok)
         CALL FTAssert(ok, 'order-5 Gauss-Lobatto transform builds')
         gtr(2) = tr(2)
         gtr(3) = tr(3)
         gjac = 1.0_RP
         gv = 1.0_RP
         CALL apply_bp_cell(gv, gjac, gw, wy, wz, gtr, ropt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                       'constant pure phase: a vacuous collapse is reported unchanged')
         CALL FTAssert(r % certificate == BP_CERTIFICATE_RELAXED, &
                       'WITNESS: the enclosure of an exactly constant state on a bound leaves that bound')
         CALL FTAssert(r % upper_before > 1.0_RP .AND. r % upper_before - 1.0_RP <= r % tau_coefficient_before, &
                       'constant pure phase: the excursion is inside the allowance')
         CALL FTAssert(r % mean == 1.0_RP .AND. ALL(gv == r % mean), 'constant pure phase: every node already equals the mean')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == gv) .AND. .NOT. r % modified, 'constant pure phase: the candidate is the input bitwise')
         gv = 0.0_RP
         CALL apply_bp_cell(gv, gjac, gw, wy, wz, gtr, ropt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, 'constant 0 phase: committed unchanged')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == gv), 'constant 0 phase: the candidate is the input bitwise')

      END SUBROUTINE testBPRelaxedCertificateThetaZero
!
!////////////////////////////////////////////////////////////////////////
!
!     Transform construction refuses repeated, reversed and out-of-domain
!     nodes and a degree above the limit. The kernel refuses an
!     uninitialized transform, a transform checked with zero reconstruction
!     tolerance factors, and a number of refined control points above its
!     limit, which is a limit distinct from the depth limit.
!
      SUBROUTINE testBPTransformScreening
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3), invalid, bigtr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP)              :: big(9,9,9), bigjac(9,9,9), bigweights(9)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         LOGICAL                    :: ok
         INTEGER                    :: i
!
!        -----
!        Setup
!        -----
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         opt % verify = .TRUE.
         opt % depths = [0,0,0]
         v(:,1,1) = [0.2_RP, 0.8_RP, 0.4_RP]
!
!        ----------------------
!        Transform construction
!        ----------------------
!
         CALL init_bp_transform([0.0_RP, 0.5_RP, 0.5_RP], invalid, ok)
         CALL FTAssert(.NOT. ok, 'repeated nodes rejected')
         CALL init_bp_transform([0.0_RP, 0.6_RP, 0.5_RP], invalid, ok)
         CALL FTAssert(.NOT. ok, 'reversed nodes rejected')
         CALL init_bp_transform([-0.1_RP, 0.5_RP, 1.0_RP], invalid, ok)
         CALL FTAssert(.NOT. ok, 'out-of-domain nodes rejected')
         CALL init_bp_transform([(REAL(i, RP)/33, i = 0, 33)], invalid, ok)
         CALL FTAssert(.NOT. ok, 'degree resource limit')
!
!        --------------------------------------------------------------
!        Uninitialized transform, then Gauss nodes checked with zero
!        reconstruction tolerance factors
!        --------------------------------------------------------------
!
         tr(1) = invalid
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'uninitialized transform')
         CALL init_bp_transform([0.5_RP*(1 - SQRT(0.6_RP)), 0.5_RP, 0.5_RP*(1 + SQRT(0.6_RP))], tr(1), ok)
         wx = [5.0_RP/9, 8.0_RP/9, 5.0_RP/9]
         v(:,1,1) = [0.2_RP, 0.8_RP, 0.4_RP]
         opt % reconstruction_absolute_factor = 0
         opt % reconstruction_relative_factor = 0
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_UNRELIABLE_TRANSFORM, 'reliability thresholds cannot be ignored')
!
!        --------------------------------------------------------------
!        Nine nodes per axis at depths [4,4,4]: the number of refined
!        control points exceeds its limit
!        --------------------------------------------------------------
!
         DO i = 1, 3
            CALL init_bp_transform([0.0_RP, 0.125_RP, 0.25_RP, 0.375_RP, 0.5_RP, 0.625_RP, 0.75_RP, 0.875_RP, 1.0_RP], bigtr(i), ok)
         END DO
         big = 0.5_RP
         bigjac = 1
         bigweights = 2.0_RP/9
         opt = bp_options_t()
         opt % verify = .TRUE.
         opt % depths = [4,4,4]
         CALL apply_bp_cell(big, bigjac, bigweights, bigweights, bigweights, bigtr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_INPUT, 'refined control memory/resource bound')
         CALL FTAssert(TRIM(r % reason) == 'REFINED_CONTROL_RESOURCE_LIMIT', 'count limit distinct from depth limit')

      END SUBROUTINE testBPTransformScreening
!
!////////////////////////////////////////////////////////////////////////
!
!     Certifiable polynomial order. On Chebyshev-Lobatto nodes the forward
!     error of the Bernstein coefficients, of order cond_inf*EPS, exceeds
!     the coefficient allowance tau_coefficient (64*EPS here) above
!     polynomial order 6. At orders 7, 11 and 15 (8, 12 and 16 nodes) a
!     constant state and a resolved tanh interface are refused with reason
!     CERTIFICATE_BELOW_TRANSFORM_NOISE while the transform residual stays
!     inside its tolerance; at order 6 (7 nodes) a constant state is still
!     certified. The assertions labelled WITNESS check the quantities behind
!     these decisions; the two comparisons with 128*EPS are made from 12
!     nodes up.
!
      SUBROUTINE testBPCertifiableOrder
         USE FTAssertions
         USE SMConstants, ONLY: RP, PI
         USE BoundPreservingBernstein
         IMPLICIT NONE
         INTEGER      , PARAMETER   :: orders(3) = [8,12,16]
         INTEGER      , PARAMETER   :: nb = 7
         TYPE(bp_transform_t)       :: htr(3), btr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP), ALLOCATABLE :: hv(:,:,:), hjac(:,:,:), hw(:), hnodes(:)
         REAL(KIND=RP)              :: bnodes(nb), bw(nb), bv(nb,nb,nb), bjac(nb,nb,nb)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         LOGICAL                    :: ok
         INTEGER                    :: c, nn, p, q, s
!
!        ------------------------------------------------
!        Orders 7, 11 and 15: refused above the
!        certifiable order
!        ------------------------------------------------
!
         DO c = 1, 3
            nn = orders(c)
            ALLOCATE(hnodes(nn), hw(nn), hv(nn,nn,nn), hjac(nn,nn,nn))
            hnodes = [(0.5_RP*(1.0_RP - COS(PI*REAL(p-1, RP)/REAL(nn-1, RP))), p = 1, nn)]
            hw = 2.0_RP/nn
            hjac = 1.0_RP
            DO p = 1, 3
               CALL init_bp_transform(hnodes, htr(p), ok)
               CALL FTAssert(ok, 'high-order Chebyshev-Lobatto transform builds')
            END DO
            opt = bp_options_t()
            opt % verify = .TRUE.
            opt % depths = [2,2,2]
            hv = 0.5_RP
            CALL apply_bp_cell(hv, hjac, hw, hw, hw, htr, opt, r, candidate)
            CALL FTAssert(.NOT. r % success .AND. r % status == BP_STATUS_UNRELIABLE_TRANSFORM .AND. &
                          TRIM(r % reason) == 'CERTIFICATE_BELOW_TRANSFORM_NOISE', &
                          'constant state refused above the certifiable order, with the reason named')
            CALL FTAssert(r % enclosure_uncertainty > r % tau_coefficient_before, &
                          'WITNESS: the enclosure uncertainty exceeds the allowance the certificate grants')
            CALL FTAssert(r % matrix_residual_before <= r % tau_reconstruction_before, 'constant residual inside its tolerance')
            IF (nn >= 12) CALL FTAssert(r % constant_error_before > 128.0_RP*EPSILON(1.0_RP), &
                                        'WITNESS: constant preservation exceeds the single-column backward budget')
            DO p = 1, nn
               DO q = 1, nn
                  DO s = 1, nn
                     hv(p,q,s) = 0.5_RP*(1.0_RP + TANH((hnodes(p) - 0.5_RP)/0.1_RP))
                  END DO
               END DO
            END DO
            CALL apply_bp_cell(hv, hjac, hw, hw, hw, htr, opt, r, candidate)
            CALL FTAssert(.NOT. r % success .AND. TRIM(r % reason) == 'CERTIFICATE_BELOW_TRANSFORM_NOISE', &
                          'resolved interface refused above the certifiable order, with the reason named')
            CALL FTAssert(r % matrix_residual_before <= r % tau_reconstruction_before, 'interface residual inside its tolerance')
            IF (nn >= 12) CALL FTAssert(r % matrix_residual_before > 128.0_RP*EPSILON(1.0_RP), &
                                        'WITNESS: interface residual exceeds the single-column backward budget')
            DEALLOCATE(hnodes, hw, hv, hjac)
         END DO
!
!        ------------------------------------------------
!        Order 6: still certified
!        ------------------------------------------------
!
         bnodes = [(0.5_RP*(1.0_RP - COS(PI*REAL(p-1, RP)/REAL(nb-1, RP))), p = 1, nb)]
         bw = 2.0_RP/nb
         bjac = 1.0_RP
         DO p = 1, 3
            CALL init_bp_transform(bnodes, btr(p), ok)
            CALL FTAssert(ok, 'order-6 Chebyshev-Lobatto transform builds')
         END DO
         opt = bp_options_t()
         opt % verify = .TRUE.
         opt % depths = [2,2,2]
         bv = 0.5_RP
         CALL apply_bp_cell(bv, bjac, bw, bw, bw, btr, opt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                       'constant state still certified at the last certifiable order')
         CALL FTAssert(r % enclosure_uncertainty <= r % tau_coefficient_before, &
                       'WITNESS: at order 6 the enclosure uncertainty is still inside the allowance')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(ALL(candidate == bv), 'order-6 constant state returned bitwise')

      END SUBROUTINE testBPCertifiableOrder
!
!////////////////////////////////////////////////////////////////////////
!
!     Names of the status and certificate codes, and the reasons that
!     carry the name of the certificate.
!
      SUBROUTINE testBPStatusAndCertificateNames
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures, ONLY: setupQuadraticCell
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)

         CALL FTAssertEqual('INVALID_INPUT', bp_status_name(BP_STATUS_INVALID_INPUT), 'name of INVALID_INPUT')
         CALL FTAssertEqual('INVALID_GEOMETRY', bp_status_name(BP_STATUS_INVALID_GEOMETRY), 'name of INVALID_GEOMETRY')
         CALL FTAssertEqual('UNRELIABLE_TRANSFORM', bp_status_name(BP_STATUS_UNRELIABLE_TRANSFORM), &
                            'name of UNRELIABLE_TRANSFORM')
         CALL FTAssertEqual('INFEASIBLE_MEAN', bp_status_name(BP_STATUS_INFEASIBLE_MEAN), 'name of INFEASIBLE_MEAN')
         CALL FTAssertEqual('UNCERTIFIED', bp_status_name(BP_STATUS_UNCERTIFIED), 'name of UNCERTIFIED')
         CALL FTAssertEqual('UNCERTIFIED_AFTER_SCALING', bp_status_name(BP_STATUS_UNCERTIFIED_AFTER_SCALING), &
                            'name of UNCERTIFIED_AFTER_SCALING')
         CALL FTAssertEqual('PASS_UNCHANGED', bp_status_name(BP_STATUS_PASS_UNCHANGED), 'name of PASS_UNCHANGED')
         CALL FTAssertEqual('PASS_SCALED', bp_status_name(BP_STATUS_PASS_SCALED), 'name of PASS_SCALED')
         CALL FTAssertEqual('NODAL_UNCHANGED', bp_status_name(BP_STATUS_NODAL_UNCHANGED), 'name of NODAL_UNCHANGED')
         CALL FTAssertEqual('NODAL_SCALED', bp_status_name(BP_STATUS_NODAL_SCALED), 'name of NODAL_SCALED')
         CALL FTAssertEqual('NODAL_VIOLATED', bp_status_name(BP_STATUS_NODAL_VIOLATED), 'name of NODAL_VIOLATED')
         CALL FTAssertEqual('NODAL_FAILED_AFTER_SCALING', bp_status_name(BP_STATUS_NODAL_FAILED_AFTER_SCALING), &
                            'name of NODAL_FAILED_AFTER_SCALING')
         CALL FTAssertEqual('UNKNOWN', bp_status_name(0), 'name of an unknown status code')
         CALL FTAssertEqual('NONE', bp_certificate_name(BP_CERTIFICATE_NONE), 'name of the absent certificate')
         CALL FTAssertEqual('FLOATING_STRICT', bp_certificate_name(BP_CERTIFICATE_STRICT), 'name of the strict certificate')
         CALL FTAssertEqual('FLOATING_RELAXED', bp_certificate_name(BP_CERTIFICATE_RELAXED), &
                            'name of the relaxed certificate')
         CALL FTAssertEqual('UNKNOWN', bp_certificate_name(-1), 'name of an unknown certificate code')
!
!        A certified element and a contracted one at depth zero: the reasons
!        carry the name of the certificate they obtained
!
         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         opt % verify = .TRUE.
         opt % depths = [0,0,0]
         opt % store_margin_factor = 0.0_RP
         v(:,1,1) = [0.3_RP, 0.5_RP, 0.2_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssertEqual('ORIGINAL_FLOATING_STRICT', TRIM(r % reason), 'reason of a certified element')
         v(:,1,1) = [0.0_RP, 1.0_RP, 0.0_RP]
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssertEqual('POST_FLOATING_STRICT', TRIM(r % reason), 'reason of a contracted element')

      END SUBROUTINE testBPStatusAndCertificateNames
!
!////////////////////////////////////////////////////////////////////////
!
!     Production defaults without transform self-checks. Pure phases stay
!     unchanged. A linear profile with a nonuniform Jacobian has mean 35/52
!     and contracts with theta 17/30, apart from the existing store margin.
!     Bounds and the weighted integral are checked independently. An
!     infeasible mean or invalid geometry returns no candidate.
!
      SUBROUTINE testBPProductionDefaults
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures, ONLY: setupQuadraticCell, assertFailure
         IMPLICIT NONE
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP)              :: v(3,1,1), original(3,1,1), jac(3,1,1), wx(3), wy(1), wz(1)
         REAL(KIND=RP)              :: integral_before, integral_after
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         INTEGER                    :: phase

         CALL setupQuadraticCell(tr, wx, wy, wz, jac)
         jac(:,1,1) = [1.0_RP, 2.0_RP, 4.0_RP]
         opt = bp_options_t()
         CALL FTAssert(.NOT. opt % verify, 'production defaults disable transform self-checks')
         DO phase = 0, 1
            v = REAL(phase, RP)
            original = v
            CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
            CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                          'production default preserves a pure phase')
            CALL FTAssert(ALLOCATED(candidate), 'production pure phase returns a candidate')
            IF (.NOT. ALLOCATED(candidate)) RETURN
            CALL FTAssert(ALL(candidate == original) .AND. ALL(v == original), &
                          'production pure phase and input stay unchanged')
         END DO

         v(:,1,1) = [-0.25_RP, 0.5_RP, 1.25_RP]
         original = v
         integral_before = SUM(wx*jac(:,1,1)*v(:,1,1))*wy(1)*wz(1)
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_SCALED, &
                       'production default contracts the linear overshoot')
         CALL FTAssert(ABS(r % mean - 35.0_RP/52) < 1.0e-13_RP, 'Jacobian-weighted mean is 35/52')
         CALL FTAssert(ABS(r % theta - 17.0_RP/30) < 1.0e-13_RP, 'linear contraction agrees with hand theta')
         CALL FTAssert(ALL(v == original), 'production contraction does not write the input')
         CALL FTAssert(ALLOCATED(candidate), 'production contraction returns a candidate')
         IF (.NOT. ALLOCATED(candidate)) RETURN
         CALL FTAssert(MINVAL(candidate) >= 0.0_RP .AND. MAXVAL(candidate) <= 1.0_RP, &
                       'production linear candidate lies within the bounds')
         integral_after = SUM(wx*jac(:,1,1)*candidate(:,1,1))*wy(1)*wz(1)
         CALL FTAssert(ABS(integral_after-integral_before) < 1.0e-13_RP, &
                       'production contraction preserves the independent weighted integral')
         CALL FTAssert(r % certificate /= BP_CERTIFICATE_NONE, 'production contraction returns a certificate')

         v = -0.125_RP
         original = v
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INFEASIBLE_MEAN, 'production infeasible mean')
         CALL FTAssert(ALL(v == original), 'production infeasible mean does not write the input')

         v = 0.5_RP
         original = v
         jac(2,1,1) = 0.0_RP
         CALL apply_bp_cell(v, jac, wx, wy, wz, tr, opt, r, candidate)
         CALL assertFailure(r, candidate, BP_STATUS_INVALID_GEOMETRY, 'production invalid geometry')
         CALL FTAssert(ALL(v == original), 'production invalid geometry does not write the input')

      END SUBROUTINE testBPProductionDefaults
!
!////////////////////////////////////////////////////////////////////////
!
!     Adjacent polynomial orders at the declared Gauss and GLL limits,
!     using the solver's nodes and matching quadrature weights. With
!     production defaults, interior constant and linear states pass at the
!     lower order and are refused at the higher order. These assertions
!     check the implemented restriction, not a universal error bound.
!
      SUBROUTINE testBPGaussOrderLimits
         USE FTAssertions
         USE SMConstants, ONLY: RP
         USE BoundPreservingBernstein
         USE BoundPreservingKernelFixtures, ONLY: assertFailure
         USE GaussQuadrature, ONLY: GaussLegendreNodesAndWeights, LegendreLobattoNodesAndWeights
         IMPLICIT NONE
         INTEGER, PARAMETER         :: last_order(2) = [5,6]
         TYPE(bp_transform_t)       :: tr(3)
         TYPE(bp_options_t)         :: opt
         TYPE(bp_result_t)          :: r
         REAL(KIND=RP), ALLOCATABLE :: nodes(:), weights(:), v(:,:,:), jac(:,:,:), original(:,:,:), candidate(:,:,:)
         REAL(KIND=RP)              :: transverse_weights(1)
         LOGICAL                    :: ok
         INTEGER                    :: family, degree, profile

         CALL init_bp_transform([0.5_RP], tr(2), ok)
         CALL FTAssert(ok, 'order-limit transverse transform')
         CALL init_bp_transform([0.5_RP], tr(3), ok)
         CALL FTAssert(ok, 'order-limit second transverse transform')
         transverse_weights = 2.0_RP
         opt = bp_options_t()
         CALL FTAssert(.NOT. opt % verify, 'Gauss order limits use production self-check setting')
         DO family = 1, 2
            DO degree = last_order(family), last_order(family)+1
               ALLOCATE(nodes(0:degree), weights(0:degree), v(degree+1,1,1), jac(degree+1,1,1), &
                        original(degree+1,1,1))
               IF (family == 1) THEN
                  CALL GaussLegendreNodesAndWeights(degree, nodes, weights)
               ELSE
                  CALL LegendreLobattoNodesAndWeights(degree, nodes, weights)
               END IF
               nodes = 0.5_RP*(nodes+1.0_RP)
               CALL init_bp_transform(nodes, tr(1), ok)
               CALL FTAssert(ok, 'Gauss or GLL order-limit transform builds')
               jac = 1.0_RP
               DO profile = 1, 2
                  v = 0.5_RP
                  IF (profile == 2) v(:,1,1) = 0.25_RP + 0.5_RP*nodes
                  original = v
                  CALL apply_bp_cell(v, jac, weights, transverse_weights, transverse_weights, tr, opt, r, candidate)
                  IF (degree == last_order(family)) THEN
                     CALL FTAssert(r % success .AND. r % status == BP_STATUS_PASS_UNCHANGED, &
                                   'Gauss or GLL state passes below the declared order limit')
                     CALL FTAssert(ALLOCATED(candidate), 'accepted Gauss or GLL state returns a candidate')
                     IF (ALLOCATED(candidate)) CALL FTAssert(ALL(candidate == original), &
                                                            'accepted interior state stays unchanged')
                  ELSE
                     CALL assertFailure(r, candidate, BP_STATUS_UNRELIABLE_TRANSFORM, 'Gauss or GLL order restriction')
                     CALL FTAssertEqual('CERTIFICATE_BELOW_TRANSFORM_NOISE', TRIM(r % reason), &
                                        'Gauss or GLL rejection names the existing restriction')
                  END IF
                  CALL FTAssert(ALL(v == original), 'Gauss or GLL order check does not write the input')
               END DO
               DEALLOCATE(nodes, weights, v, jac, original)
            END DO
         END DO

      END SUBROUTINE testBPGaussOrderLimits
