!
!////////////////////////////////////////////////////////////////////////
!
!      BoundPreservingBernstein.f90
!      By: Xinyu Li
!
!      Element kernel of the bound-preserving limiter. For one element it
!      computes an outer enclosure of the nodal polynomial from its Bernstein
!      coefficients (dyadic de Casteljau subdivision) and certifies it against
!      the bounds [lower, upper]. An element that is not certified, or whose
!      enclosure reaches into the store margin (below), is contracted towards
!      its mean when options % request_scaling is set,
!
!         candidate = mean + theta * (values - mean),   0 <= theta <= 1,
!
!      with the largest theta for which the contracted enclosure fits inside
!      the bounds. The candidate is certified again before it is returned. The
!      kernel uses no physics module.
!
!      Assumptions: IEEE double precision with round to nearest (the format is
!      checked when a transform is built), compiled without reassociation or
!      contraction of the written expressions; on x86-64 the RELEASE and DEBUG
!      flags of Makefile.in satisfy this, the HPC flags do not. The values are
!      the point values of a tensor-product polynomial at the nodes the
!      transforms were built from, the quadrature weights belong to the same
!      nodes, and the Jacobian and the weights are positive.
!
!      Properties, in exact arithmetic:
!        - [lower_before, upper_before] encloses the polynomial on the whole
!          element (convex-hull property of the Bernstein basis); it is an outer
!          bound of the range, not the range itself;
!        - FLOATING_STRICT certifies lower <= u(x) <= upper on the element, and
!          FLOATING_RELAXED certifies it up to tau_coefficient;
!        - the element integral of the candidate is theta*I(u) + (1-theta)*mean*V,
!          so it changes only when the mean was snapped onto a bound, by
!          (1-theta)*mean_snap*V.
!      In floating point the kernel measures the residual of the transform and,
!      with options % verify, its constant preservation, round trip and
!      subdivision consistency. An element that fails a check is returned
!      without a candidate; its status gives the kind of failure and its
!      reason the check that failed.
!
!      Conditioning screen. The certificate path compares a condition-based
!      risk estimate with the coefficient allowance and refuses a larger
!      estimate. This configured screen measures no actual forward error
!      and supplies no general tensor-transform error bound. Admissible
!      orders follow the computed conditions and selected factors.
!
!      Theta modes. BP_THETA_CERTIFICATE (default) is the certified path above.
!      BP_THETA_NODAL takes theta from the nodal values alone: the transforms are
!      checked but not applied, nothing is subdivided and no certificate is
!      issued, so the bounds are checked at the nodes only, up to tau_coefficient.
!
!      Store margin. theta aims at [lower+floor, upper-floor] with
!      floor = store_margin_factor*EPS*(upper-lower), so that the candidate is
!      still inside [lower, upper] after it is rounded and stored. Every test
!      other than the choice of theta uses the original bounds;
!      store_margin_factor = 0 switches the margin off.
!
!////////////////////////////////////////////////////////////////////////
!
module BoundPreservingBernstein
   use SMConstants, only: RP
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none

   private
   public :: bp_transform_t, bp_options_t, bp_result_t
   public :: init_bp_transform, apply_bp_cell, bp_status_name, bp_certificate_name
   public :: BP_THETA_CERTIFICATE, BP_THETA_NODAL, BP_MEAN_UNCERTAINTY_FACTOR
   public :: BP_STATUS_INVALID_INPUT, BP_STATUS_INVALID_GEOMETRY, BP_STATUS_UNRELIABLE_TRANSFORM
   public :: BP_STATUS_INFEASIBLE_MEAN, BP_STATUS_UNCERTIFIED, BP_STATUS_UNCERTIFIED_AFTER_SCALING
   public :: BP_STATUS_PASS_UNCHANGED, BP_STATUS_PASS_SCALED, BP_STATUS_NODAL_UNCHANGED
   public :: BP_STATUS_NODAL_SCALED, BP_STATUS_NODAL_VIOLATED, BP_STATUS_NODAL_FAILED_AFTER_SCALING
   public :: BP_CERTIFICATE_NONE, BP_CERTIFICATE_STRICT, BP_CERTIFICATE_RELAXED
!
!  Theta modes of apply_bp_cell
!  ----------------------------
   integer, parameter :: BP_THETA_CERTIFICATE = 0
   integer, parameter :: BP_THETA_NODAL       = 1
!
!  Status of an element. PASS_UNCHANGED, PASS_SCALED, NODAL_UNCHANGED and
!  NODAL_SCALED return a candidate; the others do not. INFEASIBLE_MEAN means
!  that the element mean lies outside the bounds by more than the mean
!  uncertainty band, so no contraction can make the element admissible.
!  ------------------------------------------------------------------------
   enum, bind(C)
      enumerator :: BP_STATUS_INVALID_INPUT = 1, BP_STATUS_INVALID_GEOMETRY, BP_STATUS_UNRELIABLE_TRANSFORM, &
                    BP_STATUS_INFEASIBLE_MEAN, BP_STATUS_UNCERTIFIED, BP_STATUS_UNCERTIFIED_AFTER_SCALING, &
                    BP_STATUS_PASS_UNCHANGED, BP_STATUS_PASS_SCALED, BP_STATUS_NODAL_UNCHANGED, &
                    BP_STATUS_NODAL_SCALED, BP_STATUS_NODAL_VIOLATED, BP_STATUS_NODAL_FAILED_AFTER_SCALING
   end enum
!
!  Whole-element certificate
!  -------------------------
   enum, bind(C)
      enumerator :: BP_CERTIFICATE_NONE = 0, BP_CERTIFICATE_STRICT, BP_CERTIFICATE_RELAXED
   end enum
!
!  Limits: largest polynomial degree per axis, largest sum of the three
!  subdivision depths and largest number of refined control points
!  ----------------------------------------------------------------------
   integer, parameter :: MAX_DEGREE    = 32
   integer, parameter :: MAX_DEPTH_SUM = 12
   integer, parameter :: MAX_CONTROLS  = 2000000
   real(kind=RP), parameter :: EPS = epsilon(1.0_RP)
!
!  Implementation cutoff for a severely ill-conditioned transform.
!  The scale 1/EPS does not determine every right-hand side's actual error.
   real(kind=RP), parameter :: MAX_CONDITION = 1.0_RP/EPS
!
!  Default subdivision depth per axis (64 leaves in three dimensions). The
!  enclosure is an outer bound at every depth; the depth only sets how sharp
!  it is, and so how often a certifiable element is contracted.
!  --------------------------------------------------------------------------
   integer, parameter :: DEFAULT_DEPTH = 2
!
!  Implementation budgets, expressed through EPS. coefficient_factor is
!  shared by coefficient acceptance, transform-risk screening, envelope
!  monotonicity and the scaled nodal recheck. Mean and integral factors
!  control separate allowances; the values are not general derived bounds.
   real(kind=RP), parameter :: RECONSTRUCTION_ABSOLUTE_FACTOR = 64.0_RP
   real(kind=RP), parameter :: RECONSTRUCTION_RELATIVE_FACTOR = 64.0_RP
   real(kind=RP), parameter :: COEFFICIENT_FACTOR             = 64.0_RP
   real(kind=RP), parameter :: BP_MEAN_UNCERTAINTY_FACTOR     = 256.0_RP
   real(kind=RP), parameter :: INTEGRAL_FACTOR                = 256.0_RP
   real(kind=RP), parameter :: WEIGHT_SCREEN_FACTOR           = 64.0_RP
   real(kind=RP), parameter :: STORE_MARGIN_FACTOR            = 10.0_RP
!
!  Bernstein transform of one axis: the evaluation matrix of the Bernstein basis
!  at the nodes (mapped to [0,1]), its LU factors and its condition number
!  ------------------------------------------------------------------------------
   type :: bp_transform_t
      private
      logical                    :: valid = .false.
      integer                    :: n = 0
      real(kind=RP), allocatable :: nodes(:), evaluation(:,:), lu(:,:)
      integer, allocatable       :: pivots(:)
      real(kind=RP)              :: condition_inf = 0
   end type
!
!  Bernstein evaluation matrices of the subdivision leaves of one axis, one per
!  dyadic offset
!  ------------------------------------------------------------------------------
   type :: leaf_basis_t
      real(kind=RP), allocatable :: matrix(:,:,:)
   end type
!
!  Options
!  -------
!     lower, upper            : bounds of the state
!     depths                  : subdivision depth per axis
!     request_scaling         : contract elements; without it an element that is
!                               not certified is refused (UNCERTIFIED, NODAL_VIOLATED)
!                               and no store-margin contraction is made
!     verify                  : add the self-checks of the transform (constant
!                               preservation, round trip, subdivision consistency).
!                               They never change theta or the candidate, only
!                               whether an element is refused; off by default
!     theta_mode              : BP_THETA_CERTIFICATE or BP_THETA_NODAL
!     store_margin_factor     : store margin, in multiples of EPS*(upper-lower)
!     mean_uncertainty_factor : width of the band, in multiples of EPS, inside which
!                               a mean outside the bounds is taken to lie on the
!                               bound and is snapped there
!     integral_factor         : round-off budget of the mass check, in multiples of EPS
!  -----------------------------------------------------------------------------------------
   type :: bp_options_t
      real(kind=RP) :: lower = 0.0_RP, upper = 1.0_RP
      integer       :: depths(3) = [DEFAULT_DEPTH, DEFAULT_DEPTH, DEFAULT_DEPTH]
      logical       :: request_scaling = .true.
      logical       :: verify = .false.
      integer       :: theta_mode = BP_THETA_CERTIFICATE
      real(kind=RP) :: reconstruction_absolute_factor = RECONSTRUCTION_ABSOLUTE_FACTOR
      real(kind=RP) :: reconstruction_relative_factor = RECONSTRUCTION_RELATIVE_FACTOR
      real(kind=RP) :: coefficient_factor = COEFFICIENT_FACTOR
      real(kind=RP) :: store_margin_factor = STORE_MARGIN_FACTOR
      real(kind=RP) :: mean_uncertainty_factor = BP_MEAN_UNCERTAINTY_FACTOR
      real(kind=RP) :: integral_factor = INTEGRAL_FACTOR
   end type
!
!  Result of apply_bp_cell. lower/upper_before and lower/upper_after are the
!  enclosure brackets of the input and of the candidate; in nodal mode they are
!  the nodal extrema, and matrix_residual_*, constant_error_*, round_trip_*,
!  subdivision_error_*, envelope_excess_*, tau_reconstruction_* and
!  enclosure_uncertainty stay zero. modified is true on PASS_SCALED and
!  NODAL_SCALED. mean_snap is the distance the mean was moved onto a bound.
!  tau_integral is the tolerance of the mass check, the sum of the snap term
!  tau_integral_snap and the round-off term tau_integral_round. A candidate
!  that is certified again but fails the mass check is reported
!  UNCERTIFIED_AFTER_SCALING and keeps the certificate it obtained.
!  ---------------------------------------------------------------------------
!  With verify false, constant_error_*, round_trip_* and subdivision_error_*
!  retain their initialized zeros and are unevaluated.
   type :: bp_result_t
      integer       :: status = BP_STATUS_INVALID_INPUT, certificate = BP_CERTIFICATE_NONE
      character(96) :: reason = 'NOT_EVALUATED'
      logical       :: success = .false.
      logical       :: modified = .false.
      real(kind=RP) :: theta = 0, mean = 0, volume = 0, delta_mean = 0
      real(kind=RP) :: store_margin_factor = 0, store_floor = 0
      real(kind=RP) :: mean_snap = 0
      real(kind=RP) :: integral_before = 0, integral_after = 0, tau_integral = 0
      real(kind=RP) :: tau_integral_snap = 0, tau_integral_round = 0
      real(kind=RP) :: lower_before = 0, upper_before = 0, lower_after = 0, upper_after = 0
      real(kind=RP) :: tau_coefficient = 0, tau_coefficient_before = 0
      real(kind=RP) :: enclosure_uncertainty = 0
      real(kind=RP) :: condition_inf_by_axis(3) = 0
      real(kind=RP) :: matrix_residual_before = 0, matrix_residual_after = 0
      real(kind=RP) :: constant_error_before = 0, constant_error_after = 0
      real(kind=RP) :: round_trip_before = 0, round_trip_after = 0
      real(kind=RP) :: subdivision_error_before = 0, subdivision_error_after = 0
      real(kind=RP) :: envelope_excess_before = 0, envelope_excess_after = 0
      real(kind=RP) :: tau_reconstruction_before = 0, tau_reconstruction_after = 0
   end type
!
!  Evidence gathered on one nodal tensor (input or candidate)
!  ----------------------------------------------------------
   type :: evidence_t
      real(kind=RP) :: lower = 0, upper = 0, matrix_residual = 0, constant_error = 0
      real(kind=RP) :: round_trip = 0, subdivision_error = 0, envelope_excess = 0
      real(kind=RP) :: tau_reconstruction = 0, tau_coefficient = 0, tau_constant = 0
   end type

contains
!
!////////////////////////////////////////////////////////////////////////
!
!  Neumaier compensated summation, one value at a time
!
   subroutine add_sum(total, correction, value)
      real(kind=RP), intent(inout) :: total, correction
      real(kind=RP), intent(in)    :: value
      real(kind=RP)                :: updated

      updated = total+value
      if (abs(total) >= abs(value)) then
         correction = correction+((total-updated)+value)
      else
         correction = correction+((value-updated)+total)
      end if
      total = updated
   end subroutine add_sum
!
!////////////////////////////////////////////////////////////////////////
!
!  Compensated sum of a vector, in index order
!
   function vector_sum(values) result(total)
      real(kind=RP), intent(in) :: values(:)
      real(kind=RP)             :: total, correction
      integer                   :: i

      total = 0
      correction = 0
      do i = 1, size(values)
         call add_sum(total, correction, values(i))
      end do
      total = total+correction
   end function vector_sum
!
!////////////////////////////////////////////////////////////////////////
!
!  Infinity norm of a matrix, with compensated row sums
!
   function matrix_norm(values) result(norm)
      real(kind=RP), intent(in) :: values(:,:)
      real(kind=RP)             :: norm
      integer                   :: i

      norm = 0
      do i = 1, size(values,1)
         norm = max(norm, vector_sum(abs(values(i,:))))
      end do
   end function matrix_norm
!
!////////////////////////////////////////////////////////////////////////
!
!  Evaluation matrix of the degree n-1 Bernstein basis at the nodes:
!  matrix(i,j+1) = C(n-1,j) * nodes(i)**j * (1-nodes(i))**(n-1-j)
!
   subroutine evaluation_matrix(nodes, n, matrix)
      real(kind=RP), intent(in)  :: nodes(:)
      integer,       intent(in)  :: n
      real(kind=RP), intent(out) :: matrix(:,:)
      real(kind=RP)              :: binomial
      integer                    :: j

      binomial = 1
      do j = 0, n-1
         if (j > 0) binomial = binomial*real(n-j,RP)/real(j,RP)
         matrix(:,j+1) = binomial*nodes**j*(1._RP-nodes)**(n-1-j)
      end do
   end subroutine evaluation_matrix
!
!////////////////////////////////////////////////////////////////////////
!
!  Builds the transform of one axis from 1 to MAX_DEGREE+1 finite, strictly
!  increasing nodes in [0,1]: evaluation matrix, LU factors with partial
!  pivoting, inverse and infinity-norm condition number. The kernel carries
!  its own LU so that the transform does not depend on the LAPACK library the
!  solver is linked with and is reproduced bit for bit for a given compiler and
!  set of flags.
!
   subroutine init_bp_transform(nodes_unit, transform, success)
      real(kind=RP),        intent(in)  :: nodes_unit(:)
      type(bp_transform_t), intent(out) :: transform
      logical,              intent(out) :: success
      real(kind=RP), allocatable        :: inverse(:,:), row(:)
      integer                           :: n, i, j, p

      success = .false.
      if (storage_size(1._RP) /= 64 .or. digits(1._RP) /= 53) return
      n = size(nodes_unit)
      if (n < 1 .or. n > MAX_DEGREE+1) return
      if (.not. all(ieee_is_finite(nodes_unit))) return
      if (any(nodes_unit < 0._RP) .or. any(nodes_unit > 1._RP)) return
      if (any(nodes_unit(2:) <= nodes_unit(:n-1))) return
      transform % n = n
      transform % nodes = nodes_unit
      allocate(transform % evaluation(n,n), transform % lu(n,n), transform % pivots(n), row(n), inverse(n,n))
      call evaluation_matrix(nodes_unit, n, transform % evaluation)
      transform % lu = transform % evaluation
      do j = 1, n
         p = j-1+maxloc(abs(transform % lu(j:n,j)), dim=1)
         transform % pivots(j) = p
         if (transform % lu(p,j) == 0._RP) return
         row = transform % lu(j,:)
         transform % lu(j,:) = transform % lu(p,:)
         transform % lu(p,:) = row
         do i = j+1, n
            transform % lu(i,j) = transform % lu(i,j)/transform % lu(j,j)
            transform % lu(i,j+1:n) = transform % lu(i,j+1:n)-transform % lu(i,j)*transform % lu(j,j+1:n)
         end do
      end do
      if (.not. all(ieee_is_finite(transform % lu))) return
      inverse = 0
      do i = 1, n
         inverse(i,i) = 1
      end do
      call lu_solve(transform, inverse)
      if (.not. all(ieee_is_finite(inverse))) return
      transform % condition_inf = matrix_norm(transform % evaluation)*matrix_norm(inverse)
      if (.not. ieee_is_finite(transform % condition_inf)) return
      transform % valid = .true.
      success = .true.
   end subroutine init_bp_transform
!
!////////////////////////////////////////////////////////////////////////
!
!  Solves P*L*U*x = rhs in place for every column of rhs
!
   subroutine lu_solve(transform, rhs)
      type(bp_transform_t), intent(in)    :: transform
      real(kind=RP),        intent(inout) :: rhs(:,:)
      real(kind=RP)                       :: row(size(rhs,2))
      integer                             :: i, j, p, n

      n = transform % n
      do i = 1, n
         p = transform % pivots(i)
         row = rhs(i,:)
         rhs(i,:) = rhs(p,:)
         rhs(p,:) = row
      end do
      do i = 2, n
         do j = 1, i-1
            rhs(i,:) = rhs(i,:)-transform % lu(i,j)*rhs(j,:)
         end do
      end do
      do i = n, 1, -1
         do j = i+1, n
            rhs(i,:) = rhs(i,:)-transform % lu(i,j)*rhs(j,:)
         end do
         rhs(i,:) = rhs(i,:)/transform % lu(i,i)
      end do
   end subroutine lu_solve
!
!////////////////////////////////////////////////////////////////////////
!
!  Applies a matrix along one tensor axis: output = matrix*values, or, when the
!  transform is present, the LU solve of matrix*output = values. The two other
!  axes are packed as columns, the last one fastest. In the solve, residual is
!  the infinity norm of matrix*output - values summed over all columns, and
!  coefficient_scale is the largest magnitude of the solution.
!
   subroutine axis_operation(values, axis, matrix, output, transform, residual, coefficient_scale)
      real(kind=RP),                  intent(in)  :: values(:,:,:), matrix(:,:)
      integer,                        intent(in)  :: axis
      real(kind=RP),                  intent(out) :: output(:,:,:)
      type(bp_transform_t), optional, intent(in)  :: transform
      real(kind=RP),        optional, intent(out) :: residual, coefficient_scale
      real(kind=RP), allocatable                  :: rhs(:,:), solved(:,:), difference(:,:)
      integer                                     :: n(3), i, j, k, col

      n = shape(values)
      allocate(rhs(n(axis), size(values)/n(axis)))
      col = 0
      select case (axis)
      case (1)
         do j = 1, n(2); do k = 1, n(3)
            col = col+1
            rhs(:,col) = values(:,j,k)
         end do; end do
      case (2)
         do i = 1, n(1); do k = 1, n(3)
            col = col+1
            rhs(:,col) = values(i,:,k)
         end do; end do
      case (3)
         do i = 1, n(1); do j = 1, n(2)
            col = col+1
            rhs(:,col) = values(i,j,:)
         end do; end do
      end select
      if (present(transform)) then
         solved = rhs
         call lu_solve(transform, solved)
         difference = matmul(matrix, solved)-rhs
         if (present(residual)) then
            residual = matrix_norm(difference)
            if (.not. all(ieee_is_finite(difference))) residual = huge(1._RP)
         end if
         if (present(coefficient_scale)) coefficient_scale = maxval(abs(solved))
      else
         solved = matmul(matrix, rhs)
      end if
      col = 0
      select case (axis)
      case (1)
         do j = 1, n(2); do k = 1, n(3)
            col = col+1
            output(:,j,k) = solved(:,col)
         end do; end do
      case (2)
         do i = 1, n(1); do k = 1, n(3)
            col = col+1
            output(i,:,k) = solved(:,col)
         end do; end do
      case (3)
         do i = 1, n(1); do j = 1, n(2)
            col = col+1
            output(i,j,:) = solved(:,col)
         end do; end do
      end select
   end subroutine axis_operation
!
!////////////////////////////////////////////////////////////////////////
!
!  Nodal values to Bernstein coefficients, axis by axis. residual is the
!  largest axis residual; columns and coefficient_scale are the largest
!  number of right-hand sides and the largest coefficient magnitude of any
!  axis solve, the two factors the residual tolerance carries.
!
   subroutine transform_tensor(values, transforms, controls, residual, columns, coefficient_scale)
      real(kind=RP),           intent(in)  :: values(:,:,:)
      type(bp_transform_t),    intent(in)  :: transforms(3)
      real(kind=RP),           intent(out) :: controls(:,:,:), residual
      integer,       optional, intent(out) :: columns
      real(kind=RP), optional, intent(out) :: coefficient_scale
      real(kind=RP)                        :: work(size(values,1),size(values,2),size(values,3))
      real(kind=RP)                        :: axis_residual, axis_scale
      integer                              :: axis

      controls = values
      residual = 0
      if (present(columns)) columns = 1
      if (present(coefficient_scale)) coefficient_scale = 0
      do axis = 1, 3
         call axis_operation(controls, axis, transforms(axis) % evaluation, work, transforms(axis), &
                             axis_residual, axis_scale)
         residual = max(residual, axis_residual)
         controls = work
         if (present(columns)) columns = max(columns, size(values)/size(values,axis))
         if (present(coefficient_scale)) coefficient_scale = max(coefficient_scale, axis_scale)
      end do
   end subroutine transform_tensor
!
!////////////////////////////////////////////////////////////////////////
!
!  Bernstein evaluation matrices at the nodes of every subdivision leaf: axis a
!  is split depths(a) times, so a leaf sits at offset 0..2**depths(a)-1
!
   subroutine build_leaf_basis(transforms, depths, basis)
      type(bp_transform_t), intent(in)  :: transforms(3)
      integer,              intent(in)  :: depths(3)
      type(leaf_basis_t),   intent(out) :: basis(3)
      integer                           :: axis, offset, divisions, n

      do axis = 1, 3
         n = transforms(axis) % n
         divisions = 2**depths(axis)
         allocate(basis(axis) % matrix(n,n,divisions))
         do offset = 0, divisions-1
            call evaluation_matrix((offset+transforms(axis) % nodes)/real(divisions,RP), n, &
                                   basis(axis) % matrix(:,:,offset+1))
         end do
      end do
   end subroutine build_leaf_basis
!
!////////////////////////////////////////////////////////////////////////
!
!  Bernstein coefficients to nodal values: on the whole element, or, with
!  basis and offset, at the nodes of the leaf named by offset
!
   subroutine evaluate_tensor(controls, transforms, values, basis, offset)
      real(kind=RP),                intent(in)  :: controls(:,:,:)
      type(bp_transform_t),         intent(in)  :: transforms(3)
      real(kind=RP),                intent(out) :: values(:,:,:)
      type(leaf_basis_t), optional, intent(in)  :: basis(3)
      integer,            optional, intent(in)  :: offset(3)
      real(kind=RP)                             :: work(size(controls,1),size(controls,2),size(controls,3))
      integer                                   :: axis

      values = controls
      do axis = 1, 3
         if (present(basis)) then
            call axis_operation(values, axis, basis(axis) % matrix(:,:,offset(axis)+1), work)
         else
            call axis_operation(values, axis, transforms(axis) % evaluation, work)
         end if
         values = work
      end do
   end subroutine evaluate_tensor
!
!////////////////////////////////////////////////////////////////////////
!
!  One de Casteljau midpoint subdivision of a control polygon
!
   subroutine split_line(values, left, right)
      real(kind=RP), intent(in)  :: values(:)
      real(kind=RP), intent(out) :: left(:), right(:)
      real(kind=RP)              :: work(size(values))
      integer                    :: n, level

      n = size(values)
      work = values
      do level = 1, n
         left(level) = work(1)
         right(n+1-level) = work(n+1-level)
         work(:n-level) = .5_RP*work(:n-level)+.5_RP*work(2:n+1-level)
      end do
   end subroutine split_line
!
!////////////////////////////////////////////////////////////////////////
!
!  Midpoint subdivision of every control polygon along one axis
!
   subroutine split_tensor(values, axis, left, right)
      real(kind=RP), intent(in)  :: values(:,:,:)
      integer,       intent(in)  :: axis
      real(kind=RP), intent(out) :: left(:,:,:), right(:,:,:)
      integer                    :: i, j, k

      select case (axis)
      case (1)
         do j = 1, size(values,2); do k = 1, size(values,3)
            call split_line(values(:,j,k), left(:,j,k), right(:,j,k))
         end do; end do
      case (2)
         do i = 1, size(values,1); do k = 1, size(values,3)
            call split_line(values(i,:,k), left(i,:,k), right(i,:,k))
         end do; end do
      case (3)
         do i = 1, size(values,1); do j = 1, size(values,2)
            call split_line(values(i,j,:), left(i,j,:), right(i,j,:))
         end do; end do
      end select
   end subroutine split_tensor
!
!////////////////////////////////////////////////////////////////////////
!
!  Visits the subdivision leaves one at a time and accumulates the minimum and
!  maximum control coefficient, which bound the polynomial on the element.
!  With verify, each leaf is also evaluated at its nodes and compared with
!  base resampled on the same leaf (subdivision consistency). offset and
!  divisions are the dyadic address of the current block.
!
   recursive subroutine visit_leaves(current, base, transforms, remaining, offset, divisions, basis, &
                                     verify, evidence, ok)
      real(kind=RP),        intent(in)    :: current(:,:,:), base(:,:,:)
      type(bp_transform_t), intent(in)    :: transforms(3)
      integer,              intent(in)    :: remaining(3), offset(3), divisions(3)
      type(leaf_basis_t),   intent(in)    :: basis(3)
      logical,              intent(in)    :: verify
      type(evidence_t),     intent(inout) :: evidence
      logical,              intent(inout) :: ok
      real(kind=RP), allocatable          :: left(:,:,:), right(:,:,:)
      integer                             :: axis, next_depth(3), next_offset(3), next_divisions(3)

      if (.not. ok) return
      if (.not. all(ieee_is_finite(current))) then
         ok = .false.
         return
      end if
      if (all(remaining == 0)) then
         evidence % lower = min(evidence % lower, minval(current))
         evidence % upper = max(evidence % upper, maxval(current))
         if (.not. verify) return
         allocate(left(size(current,1),size(current,2),size(current,3)), &
                  right(size(current,1),size(current,2),size(current,3)))
         call evaluate_tensor(current, transforms, left)
         call evaluate_tensor(base, transforms, right, basis, offset)
         left = left-right
         if (.not. all(ieee_is_finite(left))) then
            ok = .false.
            return
         end if
         evidence % subdivision_error = max(evidence % subdivision_error, maxval(abs(left)))
      else
         do axis = 1, 3
            if (remaining(axis) > 0) exit
         end do
         next_depth = remaining
         next_depth(axis) = next_depth(axis)-1
         next_divisions = divisions
         next_divisions(axis) = 2*next_divisions(axis)
         next_offset = offset
         next_offset(axis) = 2*next_offset(axis)
         allocate(left(size(current,1),size(current,2),size(current,3)), &
                  right(size(current,1),size(current,2),size(current,3)))
         call split_tensor(current, axis, left, right)
         call visit_leaves(left, base, transforms, next_depth, next_offset, next_divisions, basis, verify, evidence, ok)
         next_offset(axis) = next_offset(axis)+1
         call visit_leaves(right, base, transforms, next_depth, next_offset, next_divisions, basis, verify, evidence, ok)
      end if
   end subroutine visit_leaves
!
!////////////////////////////////////////////////////////////////////////
!
!  Tolerance of the transform residual. The residual of the LU solve of
!  V*c = u is bounded by a multiple of EPS times |L||U||c|; the rows of the
!  Bernstein evaluation matrix V are non-negative with unit sum, and the
!  tolerance is taken proportional to the coefficient magnitude, which callers
!  pass in norm (the factors are budgets, not derived bounds). The residual is
!  summed over the columns of an axis solve, hence the factor columns (1 for a
!  pointwise quantity).
!
   function reconstruction_tolerance(norm, options, columns) result(tau)
      real(kind=RP),      intent(in) :: norm
      type(bp_options_t), intent(in) :: options
      integer,            intent(in) :: columns
      real(kind=RP)                  :: tau

      tau = real(max(1,columns),RP)* &
            (options % reconstruction_absolute_factor*EPS+options % reconstruction_relative_factor*EPS*max(1._RP,norm))
   end function reconstruction_tolerance
!
!////////////////////////////////////////////////////////////////////////
!
!  Evidence on one nodal tensor: Bernstein coefficients and transform residual,
!  leaf enclosure and envelope monotonicity, and, with options % verify,
!  constant preservation, round trip and subdivision consistency. reason names
!  the first check that fails ('' when all pass).
!
   subroutine compute_evidence(values, transforms, options, evidence, reason)
      real(kind=RP),        intent(in)  :: values(:,:,:)
      type(bp_transform_t), intent(in)  :: transforms(3)
      type(bp_options_t),   intent(in)  :: options
      type(evidence_t),     intent(out) :: evidence
      character(*),         intent(out) :: reason
      real(kind=RP)                     :: controls(size(values,1),size(values,2),size(values,3))
      real(kind=RP), allocatable        :: work(:,:,:), ones(:,:,:)
      real(kind=RP)                     :: unused, coefficient_scale, reconstruction_scale
      integer                           :: columns
      type(leaf_basis_t)                :: basis(3)
      logical                           :: ok

      reason = ''
      evidence = evidence_t()
      call transform_tensor(values, transforms, controls, evidence % matrix_residual, columns, coefficient_scale)
!
!     The residual tolerance carries the column count and the coefficient
!     magnitude of the solve. A non-finite coefficient scale is left out here;
!     the transform is then refused below.
!
      reconstruction_scale = maxval(abs(values))
      if (ieee_is_finite(coefficient_scale)) reconstruction_scale = max(reconstruction_scale, coefficient_scale)
      evidence % tau_reconstruction = reconstruction_tolerance(reconstruction_scale, options, columns)
!
!     Constant preservation compares transformed unit data with one.
!     Its self-check budget uses the largest single-axis condition estimate
!     and does not establish a full tensor forward-error bound.
!
      evidence % tau_constant = reconstruction_tolerance(maxval(transforms % condition_inf), options, 1)
      if (.not. all(ieee_is_finite(controls))) then
         reason = 'NONFINITE_TRANSFORM_OR_SUBDIVISION'
         return
      end if
      if (options % verify) then
         allocate(work(size(values,1),size(values,2),size(values,3)), &
                  ones(size(values,1),size(values,2),size(values,3)))
         ones = 1
         call transform_tensor(ones, transforms, work, unused)
         if (.not. all(ieee_is_finite(work))) then
            reason = 'NONFINITE_TRANSFORM_OR_SUBDIVISION'
            return
         end if
         evidence % constant_error = maxval(abs(work-1._RP))
         call evaluate_tensor(controls, transforms, work)
         work = work-values
         if (.not. all(ieee_is_finite(work))) then
            reason = 'NONFINITE_TRANSFORM_OR_SUBDIVISION'
            return
         end if
         evidence % round_trip = maxval(abs(work))
         call build_leaf_basis(transforms, options % depths, basis)
      end if
      evidence % lower = huge(1._RP)
      evidence % upper = -huge(1._RP)
      ok = .true.
      call visit_leaves(controls, controls, transforms, options % depths, [0,0,0], [1,1,1], basis, options % verify, &
                        evidence, ok)
      if (.not. ok) then
         reason = 'NONFINITE_TRANSFORM_OR_SUBDIVISION'
         return
      end if
      evidence % tau_coefficient = options % coefficient_factor*EPS*max(1._RP, abs(options % lower), abs(options % upper), &
                                                                       abs(evidence % lower), abs(evidence % upper))
!
!     Subdivision can only shrink the control range, so the leaf enclosure lies
!     inside the range of the coefficients; any excess comes from rounding.
!
      evidence % envelope_excess = max(0._RP, minval(controls)-evidence % lower, evidence % upper-maxval(controls))
      if (.not. all(ieee_is_finite([evidence % tau_reconstruction, evidence % tau_constant, evidence % tau_coefficient]))) then
         reason = 'NONFINITE_DERIVED_TOLERANCE'
      else if (.not. ieee_is_finite(evidence % envelope_excess)) then
         reason = 'NONFINITE_TRANSFORM_OR_SUBDIVISION'
      else if (evidence % matrix_residual > evidence % tau_reconstruction) then
         reason = 'MATRIX_RESIDUAL_EXCEEDED'
      else if (evidence % constant_error > evidence % tau_constant) then
         reason = 'CONSTANT_PRESERVATION_EXCEEDED'
      else if (evidence % round_trip > evidence % tau_reconstruction) then
         reason = 'ROUND_TRIP_EXCEEDED'
      else if (evidence % subdivision_error > evidence % tau_reconstruction) then
         reason = 'SUBDIVISION_CONSISTENCY_EXCEEDED'
      else if (evidence % envelope_excess > evidence % tau_coefficient) then
         reason = 'ENVELOPE_MONOTONICITY_EXCEEDED'
      end if
   end subroutine compute_evidence
!
!////////////////////////////////////////////////////////////////////////
!
!  Copies an evidence record into the result: the after-scaling fields when
!  post is true, the before-scaling fields otherwise
!
   subroutine record_evidence(e, result, post)
      type(evidence_t),  intent(in)    :: e
      type(bp_result_t), intent(inout) :: result
      logical,           intent(in)    :: post

      if (post) then
         result % lower_after = e % lower
         result % upper_after = e % upper
         result % matrix_residual_after = e % matrix_residual
         result % constant_error_after = e % constant_error
         result % round_trip_after = e % round_trip
         result % subdivision_error_after = e % subdivision_error
         result % envelope_excess_after = e % envelope_excess
         result % tau_reconstruction_after = e % tau_reconstruction
         result % tau_coefficient = e % tau_coefficient
      else
         result % lower_before = e % lower
         result % upper_before = e % upper
         result % matrix_residual_before = e % matrix_residual
         result % constant_error_before = e % constant_error
         result % round_trip_before = e % round_trip
         result % subdivision_error_before = e % subdivision_error
         result % envelope_excess_before = e % envelope_excess
         result % tau_reconstruction_before = e % tau_reconstruction
         result % tau_coefficient_before = e % tau_coefficient
      end if
   end subroutine record_evidence
!
!////////////////////////////////////////////////////////////////////////
!
!  Screens the quadrature weights of one axis; reason is '' when they are
!  accepted. The kernel needs only finite positive weights, one per transform
!  node. The sum-to-2 and symmetry tests are sanity checks of the solver's
!  Gauss and Gauss-Lobatto rules on [-1,1]: any positive symmetric rule that
!  sums to 2 passes, so Gauss weights paired with Gauss-Lobatto nodes of the
!  same count are not detected; both must come from one nodal storage.
!
   subroutine screen_weights(weights, transform, reason)
      real(kind=RP),        intent(in)  :: weights(:)
      type(bp_transform_t), intent(in)  :: transform
      character(*),         intent(out) :: reason
      real(kind=RP)                     :: tau
      integer                           :: n

      reason = ''
      n = transform % n
      if (size(weights) /= n) then
         reason = 'QUADRATURE_WEIGHT_COUNT'
         return
      end if
      if (.not. all(ieee_is_finite(weights))) then
         reason = 'QUADRATURE_WEIGHT_NONFINITE'
         return
      end if
      if (any(weights <= 0._RP)) then
         reason = 'QUADRATURE_WEIGHT_NONPOSITIVE'
         return
      end if
      tau = WEIGHT_SCREEN_FACTOR*EPS*n
      if (abs(vector_sum(weights)-2._RP) > tau) then
         reason = 'QUADRATURE_WEIGHT_SUM'
         return
      end if
      if (any(abs(weights-weights(n:1:-1)) > tau)) then
         reason = 'QUADRATURE_WEIGHT_SYMMETRY'
         return
      end if
      if (any(abs(2*transform % nodes-1._RP+(2*transform % nodes(n:1:-1)-1._RP)) > tau)) then
         reason = 'QUADRATURE_NODE_SYMMETRY'
         return
      end if
   end subroutine screen_weights
!
!////////////////////////////////////////////////////////////////////////
!
!  Element volume and integral of the values, with compensated sums. reason is
!  '' on success; on failure, failure returns the status that goes with it.
!
   subroutine physical_integral(values, jacobian, wx, wy, wz, volume, integral, reason, failure)
      real(kind=RP),     intent(in)  :: values(:,:,:), jacobian(:,:,:), wx(:), wy(:), wz(:)
      real(kind=RP),     intent(out) :: volume, integral
      character(*),      intent(out) :: reason
      integer, optional, intent(out) :: failure
      real(kind=RP)                  :: w, product, vc, ic
      integer                        :: i, j, k

      volume = 0
      integral = 0
      vc = 0
      ic = 0
      reason = ''
      if (present(failure)) failure = BP_STATUS_INVALID_GEOMETRY
      do i = 1, size(values,1); do j = 1, size(values,2); do k = 1, size(values,3)
         w = wx(i)*wy(j)*wz(k)*jacobian(i,j,k)
         if (.not. ieee_is_finite(w)) then
            reason = 'NONFINITE_VOLUME_PRODUCTS'
            return
         end if
         call add_sum(volume, vc, w)
         product = w*values(i,j,k)
         if (.not. ieee_is_finite(product)) then
            reason = 'NONFINITE_INTEGRAL_PRODUCTS'
            if (present(failure)) failure = BP_STATUS_UNRELIABLE_TRANSFORM
            return
         end if
         call add_sum(integral, ic, product)
      end do; end do; end do
      volume = volume+vc
      integral = integral+ic
      if (.not. ieee_is_finite(volume) .or. volume <= 0._RP) then
         reason = 'INVALID_PHYSICAL_VOLUME'
      else if (.not. ieee_is_finite(integral)) then
         reason = 'NONFINITE_PHYSICAL_INTEGRAL'
         if (present(failure)) failure = BP_STATUS_UNRELIABLE_TRANSFORM
      end if
   end subroutine physical_integral
!
!////////////////////////////////////////////////////////////////////////
!
!  Tolerance of the mass check: the change a mean snap introduces,
!  (1-theta)*mean_snap*volume, plus a round-off allowance scaled with the
!  element integral and with the mass scale volume*max(1,|lower|,|upper|)
!
   subroutine integral_tolerance(options, result)
      type(bp_options_t), intent(in)    :: options
      type(bp_result_t),  intent(inout) :: result

      result % tau_integral_round = options % integral_factor*EPS* &
         max(1._RP, abs(result % integral_before), abs(result % integral_after), &
             result % volume*max(1._RP, abs(options % lower), abs(options % upper)))
      result % tau_integral_snap = (1._RP-result % theta)*result % mean_snap*result % volume
      result % tau_integral = result % tau_integral_round+result % tau_integral_snap
   end subroutine integral_tolerance
!
!////////////////////////////////////////////////////////////////////////
!
!  Certificate of an enclosure: STRICT inside the bounds, RELAXED when the
!  largest one-sided excursion is within tau_coefficient, NONE otherwise
!
   function certificate(e, options) result(kind)
      type(evidence_t),   intent(in) :: e
      type(bp_options_t), intent(in) :: options
      integer                        :: kind

      kind = BP_CERTIFICATE_NONE
      if (e % lower >= options % lower .and. e % upper <= options % upper) then
         kind = BP_CERTIFICATE_STRICT
      else if (max(0._RP, options % lower-e % lower, e % upper-options % upper) <= e % tau_coefficient) then
         kind = BP_CERTIFICATE_RELAXED
      end if
   end function certificate
!
!////////////////////////////////////////////////////////////////////////
!
!  Contraction factor of one side for one extreme value (an enclosure bracket,
!  or a nodal value): the largest ratio for which mean + ratio*(extreme-mean)
!  reaches the bound moved inwards by the store floor. ratio = 1 when the side
!  is not reached or the extreme equals the mean; a mean inside the margin band
!  gives ratio = 0. refuse is set for a non-finite or inconsistent quantity
!  (an extreme on the far side of the mean).
!
   subroutine side_ratio(extreme, upper_side, options, result, ratio, refuse)
      real(kind=RP),      intent(in)  :: extreme
      logical,            intent(in)  :: upper_side
      type(bp_options_t), intent(in)  :: options
      type(bp_result_t),  intent(in)  :: result
      real(kind=RP),      intent(out) :: ratio
      logical,            intent(out) :: refuse
      real(kind=RP)                   :: bound_gap, numerator, denominator

      refuse = .true.
      ratio = 1._RP
      if (upper_side) then
         if (extreme <= options % upper-result % store_floor) then
            refuse = .false.
            return
         end if
         bound_gap = options % upper-result % mean
         denominator = extreme-result % mean
      else
         if (extreme >= options % lower+result % store_floor) then
            refuse = .false.
            return
         end if
         bound_gap = result % mean-options % lower
         denominator = result % mean-extreme
      end if
      numerator = bound_gap-result % store_floor
      if (.not. all(ieee_is_finite([bound_gap, numerator, denominator]))) return
      if (bound_gap < 0._RP .or. denominator < 0._RP) return
      if (denominator > 0._RP) then
         ratio = max(0._RP, numerator)/denominator
         if (.not. ieee_is_finite(ratio) .or. ratio > 1._RP) return
      end if
      refuse = .false.
   end subroutine side_ratio
!
!////////////////////////////////////////////////////////////////////////
!
!  Theta of the certified path: the smaller of the two side ratios, taken on
!  the enclosure brackets, so it never exceeds the sharp admissible value
!
   subroutine enclosure_theta(lower_enclosure, upper_enclosure, options, result, refuse)
      real(kind=RP),      intent(in)    :: lower_enclosure, upper_enclosure
      type(bp_options_t), intent(in)    :: options
      type(bp_result_t),  intent(inout) :: result
      logical,            intent(out)   :: refuse
      real(kind=RP)                     :: ratio

      result % theta = 1._RP
      call side_ratio(lower_enclosure, .false., options, result, ratio, refuse)
      if (refuse) return
      result % theta = min(result % theta, ratio)
      call side_ratio(upper_enclosure, .true., options, result, ratio, refuse)
      if (refuse) return
      result % theta = min(result % theta, ratio)
   end subroutine enclosure_theta
!
!////////////////////////////////////////////////////////////////////////
!
!  Theta of the nodal path: the minimum over the nodes of the side ratio. A
!  node constrains theta only on the side of the mean it lies on; a node in the
!  margin band on the far side of the mean is skipped, since contracting moves
!  it towards the mean and keeps it inside the original bounds.
!
   subroutine nodal_theta(values, options, result, refuse)
      real(kind=RP),      intent(in)    :: values(:,:,:)
      type(bp_options_t), intent(in)    :: options
      type(bp_result_t),  intent(inout) :: result
      logical,            intent(out)   :: refuse
      real(kind=RP)                     :: u, ratio
      integer                           :: n(3), i, j, k

      refuse = .false.
      result % theta = 1._RP
      n = shape(values)
      do i = 1, n(1); do j = 1, n(2); do k = 1, n(3)
         u = values(i,j,k)
         if (u < options % lower+result % store_floor .and. u < result % mean) then
            call side_ratio(u, .false., options, result, ratio, refuse)
         else if (u > options % upper-result % store_floor .and. u > result % mean) then
            call side_ratio(u, .true., options, result, ratio, refuse)
         else
            cycle
         end if
         if (refuse) return
         result % theta = min(result % theta, ratio)
      end do; end do; end do
   end subroutine nodal_theta
!
!////////////////////////////////////////////////////////////////////////
!
!  Bound-preserving limiter for one element
!  ----------------------------------------
!     values     : nodal state, shape (n1,n2,n3)
!     jacobian   : Jacobian at the same nodes
!     wx, wy, wz : quadrature weights on [-1,1] at the nodes of the transforms
!     transforms : transforms of the three axes, from init_bp_transform
!     options    : bounds, depths, mode and tolerances
!     result     : status, certificate, theta and diagnostics
!     candidate  : allocated only on success: mean + theta*(values-mean)
!
!  The element is screened, its mean computed, and then it is limited on the
!  nodal or on the certified path. A candidate that fails the mass check is
!  refused (UNCERTIFIED_AFTER_SCALING or NODAL_FAILED_AFTER_SCALING): the
!  element integral never changes by more than the snap term and round-off.
!
   subroutine apply_bp_cell(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
      real(kind=RP),              intent(in)  :: values(:,:,:), jacobian(:,:,:), wx(:), wy(:), wz(:)
      type(bp_transform_t),       intent(in)  :: transforms(3)
      type(bp_options_t),         intent(in)  :: options
      type(bp_result_t),          intent(out) :: result
      real(kind=RP), allocatable, intent(out) :: candidate(:,:,:)
      logical                                 :: ok

      result = bp_result_t()
      call screen_inputs(values, jacobian, wx, wy, wz, transforms, options, result, ok)
      if (.not. ok) return
      call element_mean(values, jacobian, wx, wy, wz, options, result, ok)
      if (.not. ok) return
      if (options % theta_mode == BP_THETA_NODAL) then
         call limit_nodal(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
      else
         call limit_certified(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
      end if
   end subroutine apply_bp_cell
!
!////////////////////////////////////////////////////////////////////////
!
!  Screens the options, the transforms and shapes, the weights, the values and
!  the Jacobian. On failure the result carries the status and the reason.
!
   subroutine screen_inputs(values, jacobian, wx, wy, wz, transforms, options, result, ok)
      real(kind=RP),        intent(in)    :: values(:,:,:), jacobian(:,:,:), wx(:), wy(:), wz(:)
      type(bp_transform_t), intent(in)    :: transforms(3)
      type(bp_options_t),   intent(in)    :: options
      type(bp_result_t),    intent(inout) :: result
      logical,              intent(out)   :: ok
      real(kind=RP)                       :: factors(6)
      integer                             :: n(3), axis
      character(96)                       :: reason

      ok = .false.
      result % reason = 'INVALID_BOUNDS_OR_OPTIONS'
      if (.not. all(ieee_is_finite([options % lower, options % upper]))) return
      if (options % lower >= options % upper) return
      factors = [options % reconstruction_absolute_factor, options % reconstruction_relative_factor, &
                 options % coefficient_factor, options % mean_uncertainty_factor, options % integral_factor, &
                 options % store_margin_factor]
      if (.not. all(ieee_is_finite(factors)) .or. any(factors < 0._RP)) return
!
!     The store margin must leave the inner bounds the right way round
!
      result % store_margin_factor = options % store_margin_factor
      result % store_floor = options % store_margin_factor*EPS*(options % upper-options % lower)
      if (.not. ieee_is_finite(result % store_floor)) return
      if (2._RP*result % store_floor >= options % upper-options % lower) return
      if (options % theta_mode /= BP_THETA_CERTIFICATE .and. options % theta_mode /= BP_THETA_NODAL) return
      if (any(options % depths < 0) .or. any(options % depths > MAX_DEPTH_SUM)) return
      if (sum(options % depths) > MAX_DEPTH_SUM) return

      result % reason = 'INVALID_TRANSFORM_OR_SHAPE'
      n = shape(values)
      do axis = 1, 3
         if (.not. transforms(axis) % valid) return
         if (n(axis) /= transforms(axis) % n) return
         result % condition_inf_by_axis(axis) = transforms(axis) % condition_inf
      end do
      if (any(shape(jacobian) /= n)) return
      result % status = BP_STATUS_UNRELIABLE_TRANSFORM
      result % reason = 'ILL_CONDITIONED_TRANSFORM'
      if (any(result % condition_inf_by_axis >= MAX_CONDITION)) return

      result % status = BP_STATUS_INVALID_INPUT
      result % reason = 'REFINED_CONTROL_RESOURCE_LIMIT'
      if (size(values) > MAX_CONTROLS/2**sum(options % depths)) return
      call screen_weights(wx, transforms(1), reason)
      if (reason /= '') then
         result % reason = trim(reason)//'_AXIS_1'
         return
      end if
      call screen_weights(wy, transforms(2), reason)
      if (reason /= '') then
         result % reason = trim(reason)//'_AXIS_2'
         return
      end if
      call screen_weights(wz, transforms(3), reason)
      if (reason /= '') then
         result % reason = trim(reason)//'_AXIS_3'
         return
      end if
      result % reason = 'NONFINITE_VALUES'
      if (.not. all(ieee_is_finite(values))) return
!
!     Early screen of the residual tolerance on the nodal norm; the full
!     tolerance, with the coefficient scale, is screened in compute_evidence
!
      result % reason = 'NONFINITE_DERIVED_TOLERANCE'
      if (.not. ieee_is_finite(reconstruction_tolerance(maxval(abs(values)), options, size(values)/minval(n)))) return

      result % status = BP_STATUS_INVALID_GEOMETRY
      result % reason = 'NONFINITE_JACOBIAN'
      if (.not. all(ieee_is_finite(jacobian))) return
      result % reason = 'NONPOSITIVE_JACOBIAN'
      if (any(jacobian <= 0._RP)) return
      ok = .true.
   end subroutine screen_inputs
!
!////////////////////////////////////////////////////////////////////////
!
!  Element volume, integral, mean and mean uncertainty band
!
   subroutine element_mean(values, jacobian, wx, wy, wz, options, result, ok)
      real(kind=RP),      intent(in)    :: values(:,:,:), jacobian(:,:,:), wx(:), wy(:), wz(:)
      type(bp_options_t), intent(in)    :: options
      type(bp_result_t),  intent(inout) :: result
      logical,            intent(out)   :: ok
      character(96)                     :: reason
      integer                           :: failure

      ok = .false.
      call physical_integral(values, jacobian, wx, wy, wz, result % volume, result % integral_before, reason, failure)
      if (reason /= '') then
         result % reason = reason
         result % status = failure
         return
      end if
      result % status = BP_STATUS_UNRELIABLE_TRANSFORM
      result % reason = 'NONFINITE_PHYSICAL_MEAN'
      result % mean = result % integral_before/result % volume
      if (.not. ieee_is_finite(result % mean)) return
      result % delta_mean = options % mean_uncertainty_factor*EPS* &
                            max(1._RP, abs(options % lower), abs(options % upper), abs(result % mean))
      if (.not. ieee_is_finite(result % delta_mean)) then
         result % status = BP_STATUS_INVALID_INPUT
         result % reason = 'NONFINITE_DERIVED_TOLERANCE'
         return
      end if
      ok = .true.
   end subroutine element_mean
!
!////////////////////////////////////////////////////////////////////////
!
!  Mean feasibility. A mean outside [lower,upper] by more than delta_mean makes
!  the element infeasible (INFEASIBLE_MEAN). A mean outside by less lies on the
!  bound up to rounding: it is snapped onto the bound and the distance kept in
!  mean_snap for the mass check.
!
   subroutine check_mean(options, result, feasible)
      type(bp_options_t), intent(in)    :: options
      type(bp_result_t),  intent(inout) :: result
      logical,            intent(out)   :: feasible
      real(kind=RP)                     :: gap

      feasible = .false.
      gap = max(0._RP, options % lower-result % mean, result % mean-options % upper)
      if (gap > result % delta_mean) then
         result % status = BP_STATUS_INFEASIBLE_MEAN
         result % reason = 'MEAN_OUTSIDE_UNCERTAINTY_BAND'
         return
      end if
      if (gap > 0._RP) then
         result % mean_snap = gap
         if (result % mean < options % lower) then
            result % mean = options % lower
         else
            result % mean = options % upper
         end if
      end if
      feasible = .true.
   end subroutine check_mean
!
!////////////////////////////////////////////////////////////////////////
!
!  Nodal path: theta from the nodal values, no certificate
!
   subroutine limit_nodal(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
      real(kind=RP),              intent(in)    :: values(:,:,:), jacobian(:,:,:), wx(:), wy(:), wz(:)
      type(bp_transform_t),       intent(in)    :: transforms(3)
      type(bp_options_t),         intent(in)    :: options
      type(bp_result_t),          intent(inout) :: result
      real(kind=RP), allocatable, intent(out)   :: candidate(:,:,:)
      logical                                   :: feasible, refuse, margin_pending

      call check_mean(options, result, feasible)
      if (.not. feasible) return
      result % lower_before = minval(values)
      result % upper_before = maxval(values)
      result % tau_coefficient_before = options % coefficient_factor*EPS* &
         max(1._RP, abs(options % lower), abs(options % upper), abs(result % lower_before), abs(result % upper_before))
      result % tau_coefficient = result % tau_coefficient_before
      if (.not. ieee_is_finite(result % tau_coefficient)) then
         result % status = BP_STATUS_INVALID_INPUT
         result % reason = 'NONFINITE_DERIVED_TOLERANCE'
         return
      end if

      margin_pending = .false.
      if (result % lower_before >= options % lower .and. result % upper_before <= options % upper) then
!
!        Every node inside the bounds. With a store margin, nodes inside the
!        margin band are contracted when 0 < theta < 1; theta = 1 or 0 commits
!        the element unchanged.
!
         if (options % request_scaling .and. result % store_floor > 0._RP .and. &
             (result % lower_before < options % lower+result % store_floor .or. &
              result % upper_before > options % upper-result % store_floor)) then
            call nodal_theta(values, options, result, refuse)
            margin_pending = (.not. refuse) .and. result % theta < 1._RP .and. result % theta > 0._RP
         end if
         if (.not. margin_pending) then
            call commit_unchanged(values, options, BP_STATUS_NODAL_UNCHANGED, 'ORIGINAL_NODAL_WITHIN_BOUNDS', &
                                  result, candidate)
            return
         end if
         result % status = BP_STATUS_UNRELIABLE_TRANSFORM
         result % reason = 'INVALID_SCALING_THETA'
      end if

      if (.not. margin_pending) then
!
!        A node outside the bounds. theta = 0 collapses the element onto its
!        mean; theta = 1 contradicts the violation and is refused.
!
         if (.not. options % request_scaling) then
            result % status = BP_STATUS_NODAL_VIOLATED
            result % reason = 'ORIGINAL_NODAL_VIOLATION'
            return
         end if
         result % status = BP_STATUS_UNRELIABLE_TRANSFORM
         result % theta = 1._RP
         result % reason = 'INVALID_SCALING_THETA'
         call nodal_theta(values, options, result, refuse)
         if (refuse) return
         if (result % theta == 1._RP) return
      end if
      call commit_scaled(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
   end subroutine limit_nodal
!
!////////////////////////////////////////////////////////////////////////
!
!  Certified path: enclosure, certificate and theta from the enclosure brackets
!
   subroutine limit_certified(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
      real(kind=RP),              intent(in)    :: values(:,:,:), jacobian(:,:,:), wx(:), wy(:), wz(:)
      type(bp_transform_t),       intent(in)    :: transforms(3)
      type(bp_options_t),         intent(in)    :: options
      type(bp_result_t),          intent(inout) :: result
      real(kind=RP), allocatable, intent(out)   :: candidate(:,:,:)
      type(evidence_t)                          :: pre
      character(96)                             :: reason
      logical                                   :: feasible, refuse, margin_pending, relaxed

      call compute_evidence(values, transforms, options, pre, reason)
      call record_evidence(pre, result, .false.)
      if (reason /= '') then
         result % reason = reason
         if (reason == 'NONFINITE_DERIVED_TOLERANCE') result % status = BP_STATUS_INVALID_INPUT
         return
      end if
      call check_mean(options, result, feasible)
      if (.not. feasible) return
!
!     Compare the condition-based risk estimate and coefficient allowance
!     on the same state scale. Their shared factor also controls other
!     acceptance checks; increasing it changes more than this screen.
!     Neither quantity is a measured transform error.
!
      result % enclosure_uncertainty = maxval(result % condition_inf_by_axis)*EPS* &
         max(1._RP, abs(options % lower), abs(options % upper), abs(pre % lower), abs(pre % upper))
      result % status = BP_STATUS_UNRELIABLE_TRANSFORM
      result % reason = 'CERTIFICATE_BELOW_TRANSFORM_NOISE'
      if (.not. ieee_is_finite(result % enclosure_uncertainty)) return
      if (result % enclosure_uncertainty > pre % tau_coefficient) return

      result % certificate = certificate(pre, options)
      margin_pending = .false.
      if (result % certificate /= BP_CERTIFICATE_NONE) then
!
!        Certified against the original bounds. With a store margin, an enclosure
!        reaching into the margin band is contracted when 0 < theta < 1. With
!        theta = 0 (mean within the store floor of the bound) a STRICT element is
!        committed unchanged, while a RELAXED one, whose enclosure leaves the
!        bounds, is collapsed onto its mean unless it already equals the mean at
!        every node.
!
         relaxed = result % certificate == BP_CERTIFICATE_RELAXED
         if (options % request_scaling .and. result % store_floor > 0._RP .and. &
             (pre % lower < options % lower+result % store_floor .or. &
              pre % upper > options % upper-result % store_floor)) then
            call enclosure_theta(pre % lower, pre % upper, options, result, refuse)
            if (refuse) then
               if (relaxed) then
                  result % certificate = BP_CERTIFICATE_NONE
                  result % status = BP_STATUS_UNRELIABLE_TRANSFORM
                  result % reason = 'INVALID_SCALING_THETA'
                  return
               end if
            else if (result % theta < 1._RP) then
               margin_pending = result % theta > 0._RP
               if (.not. margin_pending .and. relaxed) margin_pending = any(values /= result % mean)
            end if
         end if
         if (.not. margin_pending) then
            call commit_unchanged(values, options, BP_STATUS_PASS_UNCHANGED, &
                                  'ORIGINAL_'//bp_certificate_name(result % certificate), result, candidate, pre)
            return
         end if
         result % certificate = BP_CERTIFICATE_NONE
         result % status = BP_STATUS_UNRELIABLE_TRANSFORM
         result % reason = 'INVALID_SCALING_THETA'
      end if

      if (.not. margin_pending) then
!
!        Not certified. Without scaling the element is UNCERTIFIED; otherwise
!        theta is the admissible contraction of the enclosure brackets.
!
         if (.not. options % request_scaling) then
            result % status = BP_STATUS_UNCERTIFIED
            result % reason = 'ORIGINAL_CERTIFICATE_FAILED'
            return
         end if
         result % theta = 1._RP
         result % reason = 'INVALID_SCALING_THETA'
         call enclosure_theta(pre % lower, pre % upper, options, result, refuse)
         if (refuse) return
         if (result % theta == 1._RP) return
      end if
      call commit_scaled(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
   end subroutine limit_certified
!
!////////////////////////////////////////////////////////////////////////
!
!  Commits the element unchanged (theta = 1) with the given status and reason.
!  The after-scaling fields are copied from the evidence on the certified path
!  and from the nodal extrema on the nodal path.
!
   subroutine commit_unchanged(values, options, status, reason, result, candidate, evidence)
      real(kind=RP),              intent(in)           :: values(:,:,:)
      type(bp_options_t),         intent(in)           :: options
      integer,                    intent(in)           :: status
      character(*),               intent(in)           :: reason
      type(bp_result_t),          intent(inout)        :: result
      real(kind=RP), allocatable, intent(out)          :: candidate(:,:,:)
      type(evidence_t),           intent(in), optional :: evidence

      result % theta = 1._RP
      result % integral_after = result % integral_before
      call integral_tolerance(options, result)
      if (.not. ieee_is_finite(result % tau_integral)) then
         result % status = BP_STATUS_INVALID_INPUT
         result % certificate = BP_CERTIFICATE_NONE
         result % reason = 'NONFINITE_DERIVED_TOLERANCE'
         return
      end if
      if (present(evidence)) then
         call record_evidence(evidence, result, .true.)
      else
         result % lower_after = result % lower_before
         result % upper_after = result % upper_before
      end if
      result % status = status
      result % reason = reason
      result % success = .true.
      result % modified = .false.
      candidate = values
   end subroutine commit_unchanged
!
!////////////////////////////////////////////////////////////////////////
!
!  Commits the contraction mean + theta*(values-mean) after checking it: on the
!  certified path the candidate is certified again, on the nodal path its nodes
!  are checked against the bounds up to tau_coefficient; on both the change of
!  the element integral must stay within tau_integral.
!
   subroutine commit_scaled(values, jacobian, wx, wy, wz, transforms, options, result, candidate)
      real(kind=RP),              intent(in)    :: values(:,:,:), jacobian(:,:,:), wx(:), wy(:), wz(:)
      type(bp_transform_t),       intent(in)    :: transforms(3)
      type(bp_options_t),         intent(in)    :: options
      type(bp_result_t),          intent(inout) :: result
      real(kind=RP), allocatable, intent(out)   :: candidate(:,:,:)
      real(kind=RP), allocatable                :: trial(:,:,:)
      real(kind=RP)                             :: post_volume
      type(evidence_t)                          :: post
      character(96)                             :: reason
      logical                                   :: nodal

      nodal = options % theta_mode == BP_THETA_NODAL
      trial = result % mean+result % theta*(values-result % mean)
      result % reason = 'NONFINITE_SCALED_CANDIDATE'
      if (.not. all(ieee_is_finite(trial))) return
      if (.not. nodal) then
         call compute_evidence(trial, transforms, options, post, reason)
         call record_evidence(post, result, .true.)
         if (reason /= '') then
            result % reason = 'POST_'//trim(reason)
            if (reason == 'NONFINITE_DERIVED_TOLERANCE') result % status = BP_STATUS_INVALID_INPUT
            return
         end if
      end if
!
!     The scaling changes neither the Jacobian nor the weights, so the volume
!     is the one of the input and post_volume is not used
!
      call physical_integral(trial, jacobian, wx, wy, wz, post_volume, result % integral_after, reason)
      if (reason /= '') then
         result % reason = 'POST_'//trim(reason)
         return
      end if
      call integral_tolerance(options, result)
      if (.not. ieee_is_finite(result % tau_integral)) then
         result % status = BP_STATUS_INVALID_INPUT
         result % reason = 'NONFINITE_DERIVED_TOLERANCE'
         return
      end if
      if (nodal) then
         result % lower_after = minval(trial)
         result % upper_after = maxval(trial)
         result % tau_coefficient = options % coefficient_factor*EPS* &
            max(1._RP, abs(options % lower), abs(options % upper), abs(result % lower_after), abs(result % upper_after))
         if (.not. ieee_is_finite(result % tau_coefficient)) then
            result % status = BP_STATUS_INVALID_INPUT
            result % reason = 'NONFINITE_DERIVED_TOLERANCE'
            return
         end if
         result % status = BP_STATUS_NODAL_FAILED_AFTER_SCALING
         result % reason = 'POST_NODAL_VIOLATION'
         if (max(0._RP, options % lower-result % lower_after, result % upper_after-options % upper) &
             > result % tau_coefficient) return
      else
         result % status = BP_STATUS_UNCERTIFIED_AFTER_SCALING
         result % reason = 'POST_CERTIFICATE_FAILED'
         result % certificate = certificate(post, options)
         if (result % certificate == BP_CERTIFICATE_NONE) return
      end if
      result % reason = 'POST_INTEGRAL_MISMATCH'
      if (abs(result % integral_after-result % integral_before) > result % tau_integral) return
      if (nodal) then
         result % status = BP_STATUS_NODAL_SCALED
         result % reason = 'POST_NODAL_WITHIN_TOLERANCE'
      else
         result % status = BP_STATUS_PASS_SCALED
         result % reason = 'POST_'//bp_certificate_name(result % certificate)
      end if
      result % success = .true.
      result % modified = .true.
      call move_alloc(trial, candidate)
   end subroutine commit_scaled
!
!////////////////////////////////////////////////////////////////////////
!
!  Name of a status code
!
   function bp_status_name(status) result(name)
      integer, intent(in)           :: status
      character(len=:), allocatable :: name

      select case (status)
      case (BP_STATUS_INVALID_INPUT)
         name = 'INVALID_INPUT'
      case (BP_STATUS_INVALID_GEOMETRY)
         name = 'INVALID_GEOMETRY'
      case (BP_STATUS_UNRELIABLE_TRANSFORM)
         name = 'UNRELIABLE_TRANSFORM'
      case (BP_STATUS_INFEASIBLE_MEAN)
         name = 'INFEASIBLE_MEAN'
      case (BP_STATUS_UNCERTIFIED)
         name = 'UNCERTIFIED'
      case (BP_STATUS_UNCERTIFIED_AFTER_SCALING)
         name = 'UNCERTIFIED_AFTER_SCALING'
      case (BP_STATUS_PASS_UNCHANGED)
         name = 'PASS_UNCHANGED'
      case (BP_STATUS_PASS_SCALED)
         name = 'PASS_SCALED'
      case (BP_STATUS_NODAL_UNCHANGED)
         name = 'NODAL_UNCHANGED'
      case (BP_STATUS_NODAL_SCALED)
         name = 'NODAL_SCALED'
      case (BP_STATUS_NODAL_VIOLATED)
         name = 'NODAL_VIOLATED'
      case (BP_STATUS_NODAL_FAILED_AFTER_SCALING)
         name = 'NODAL_FAILED_AFTER_SCALING'
      case default
         name = 'UNKNOWN'
      end select
   end function bp_status_name
!
!////////////////////////////////////////////////////////////////////////
!
!  Name of a certificate code
!
   function bp_certificate_name(certificate) result(name)
      integer, intent(in)           :: certificate
      character(len=:), allocatable :: name

      select case (certificate)
      case (BP_CERTIFICATE_NONE)
         name = 'NONE'
      case (BP_CERTIFICATE_STRICT)
         name = 'FLOATING_STRICT'
      case (BP_CERTIFICATE_RELAXED)
         name = 'FLOATING_RELAXED'
      case default
         name = 'UNKNOWN'
      end select
   end function bp_certificate_name

end module BoundPreservingBernstein
