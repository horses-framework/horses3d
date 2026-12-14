!
!////////////////////////////////////////////////////////////////////////
!
!      CahnHilliardLogPotentialTests.f90
!      By: Xinyu Li
!
!      Tests of the logarithmic chemical free energy of the Cahn-Hilliard
!      physics: the polynomial default is unchanged, the Cahn-Hilliard solver
!      ignores the new keys, the calibration matches high-precision reference
!      values, the derivative and the density are continuous at the
!      regularization thresholds, and illegal values are refused without
!      changing the stored configuration. The main program runs the tests with
!      the IEEE divide-by-zero and invalid traps enabled.
!
!////////////////////////////////////////////////////////////////////////
!
module CahnHilliardLogPotentialFixtures
   use SMConstants
   use FTValueDictionaryClass
   use FTAssertions
   use PhysicsStorage_CH, only: ConstructPhysicsStorage_CH
   use FluidData_CH,      only: multiphase, Multiphase_t, CHEMFE_POLYNOMIAL, CHEMFE_LOGARITHMIC
   use Physics_CH,        only: Multiphase_AddChemFEDerivative, Multiphase_ChemFreeEnergy
   use, intrinsic :: ieee_arithmetic,  only: ieee_is_finite
   use, intrinsic :: ieee_exceptions,  only: ieee_divide_by_zero, ieee_invalid, ieee_get_flag
   implicit none

   real(kind=RP), parameter :: UNIT_ROUNDOFF = epsilon(1.0_RP)
!
!  Reference length, time and pressure, and the dimensional width, time and
!  tension: they give the dimensionless eps = 0.25 and sigma = 0.5
!
   real(kind=RP), parameter :: LREF = 2.0_RP, TIMEREF = 4.0_RP, PREF = 8.0_RP
   real(kind=RP), parameter :: WIDTH_M = 0.5_RP, TIME_CH = 2.0_RP, TENSION = 4.0_RP
!
!  Calibration references, computed with 60 significant digits and rounded to
!  double precision: default ratio and r = 4
!
   real(kind=RP), parameter :: REF_RATIO_DEFAULT    = 4.06039569411068890_RP
   real(kind=RP), parameter :: REF_DELTA_EQ_DEFAULT = 1.98570173387784878035e-2_RP
   real(kind=RP), parameter :: REF_CTHETA_DEFAULT   = 2.03171718265069071072_RP
   real(kind=RP), parameter :: REF_DELTA_EQ_R4      = 2.12479879613656296617e-2_RP
   real(kind=RP), parameter :: REF_CTHETA_R4        = 2.13692546951484483309_RP
   real(kind=RP), parameter :: CAL_TOL = 1.e-13_RP

contains
!
!////////////////////////////////////////////////////////////////////////
!
!  Control dictionary with the three required keys and any of the optional
!  ones; keys are lower case, as the control file reader passes them
!
   subroutine make_control(control, tension_, time_ch_, free_energy, ratio, regularization, time_integration, width)
      type(FTValueDictionary), intent(out)          :: control
      real(kind=RP),           intent(in)           :: tension_, time_ch_
      character(*),            intent(in), optional :: free_energy, ratio, regularization, time_integration
      real(kind=RP),           intent(in), optional :: width
      real(kind=RP)                                 :: w

      w = WIDTH_M
      if (present(width)) w = width
      call control % initWithSize(8)
      call control % addValueForKey(w, 'interface width (m)')
      call control % addValueForKey(time_ch_, 'chem characteristic time (s)')
      call control % addValueForKey(tension_, 'interface tension (n/m)')
      if (present(free_energy)) call control % addValueForKey(free_energy, 'multiphase chemical free energy')
      if (present(ratio)) call control % addValueForKey(ratio, 'multiphase logarithmic ratio')
      if (present(regularization)) call control % addValueForKey(regularization, 'multiphase logarithmic regularization')
      if (present(time_integration)) call control % addValueForKey(time_integration, 'time integration')
   end subroutine make_control
!
!////////////////////////////////////////////////////////////////////////
!
!  No IEEE divide-by-zero or invalid flag raised so far
!
   subroutine expect_no_flag_raised(where)
      character(*), intent(in) :: where
      logical                  :: raised

      call ieee_get_flag(ieee_divide_by_zero, raised)
      call FTAssert(.not. raised, 'divide-by-zero raised: '//where)
      call ieee_get_flag(ieee_invalid, raised)
      call FTAssert(.not. raised, 'invalid raised: '//where)
   end subroutine expect_no_flag_raised
!
!////////////////////////////////////////////////////////////////////////
!
!  The polynomial selector and every logarithmic coefficient at its default;
!  the derivative and the density equal the polynomial expressions bit for bit
!
   subroutine expect_polynomial_unchanged(where)
      character(*), intent(in) :: where
      real(kind=RP), parameter :: cs(7) = [-0.1_RP, 0.0_RP, 0.3_RP, 0.5_RP, 0.75_RP, 1.0_RP, 1.1_RP]
      real(kind=RP)            :: mu, potential, f
      integer                  :: k

      call FTAssert(multiphase % chemFE == CHEMFE_POLYNOMIAL, 'selector not polynomial: '//where)
      call FTAssert(all([multiphase % theta, multiphase % thetaC, multiphase % logRatio, multiphase % deltaEq, &
                         multiphase % deltaReg, multiphase % feEq, multiphase % regC, multiphase % regFE, &
                         multiphase % regDFE, multiphase % regD2FE] == 0.0_RP), &
                    'a logarithmic component left its default: '//where)
      do k = 1, size(cs)
         mu = 0.25_RP
         call Multiphase_AddChemFEDerivative(cs(k), mu)
         potential = 0.25_RP+48.0_RP*multiphase % sigma*multiphase % invEps*cs(k)*(cs(k)-1.0_RP)*(cs(k)-0.5_RP)
         call FTAssert(mu == potential, 'polynomial derivative changed bitwise: '//where)
         f = Multiphase_ChemFreeEnergy(cs(k), multiphase)
         call FTAssert(f == 12.0_RP*multiphase % sigma*multiphase % invEps*cs(k)*cs(k)*(1.0_RP-cs(k))**2, &
                       'polynomial density differs from the polynomial expression: '//where)
      end do
      call expect_no_flag_raised(where)
   end subroutine expect_polynomial_unchanged
!
!////////////////////////////////////////////////////////////////////////
!
!  Configures the logarithmic potential under the multiphase solver
!
   subroutine construct_logarithmic(where, ratio, regularization, time_integration, free_energy)
      character(*), intent(in)           :: where
      character(*), intent(in), optional :: ratio, regularization, time_integration, free_energy
      type(FTValueDictionary)            :: control
      logical                            :: success
      character(len=16)                  :: name

      name = 'logarithmic'
      if (present(free_energy)) name = free_energy
      call SetSolver(MULTIPHASE_SOLVER)
      call make_control(control, TENSION, TIME_CH, free_energy=trim(name), ratio=ratio, &
                        regularization=regularization, time_integration=time_integration)
      call ConstructPhysicsStorage_CH(control, LREF, TIMEREF, PREF, success)
      call control % destruct()
      call FTAssert(success, 'logarithmic configuration rejected: '//where)
      if (.not. success) return
      call FTAssert(multiphase % chemFE == CHEMFE_LOGARITHMIC, 'selector not logarithmic: '//where)
      call expect_no_flag_raised(where)
   end subroutine construct_logarithmic
!
!////////////////////////////////////////////////////////////////////////
!
!  actual is finite and within a relative tolerance of reference
!
   subroutine expect_close(actual, reference, tolerance, what)
      real(kind=RP), intent(in) :: actual, reference, tolerance
      character(*),  intent(in) :: what

      call FTAssert(ieee_is_finite(actual), 'nonfinite: '//what)
      if (.not. ieee_is_finite(actual)) return
      call FTAssert(abs(actual-reference) <= tolerance*max(1.0_RP, abs(reference)), 'out of tolerance: '//what)
   end subroutine expect_close
!
!////////////////////////////////////////////////////////////////////////
!
!  The configuration is refused and no IEEE flag is raised
!
   subroutine expect_rejected(where, ratio, regularization, time_integration, free_energy, width)
      character(*),  intent(in)           :: where
      character(*),  intent(in), optional :: ratio, regularization, time_integration, free_energy
      real(kind=RP), intent(in), optional :: width
      type(FTValueDictionary)             :: control
      logical                             :: success
      character(len=16)                   :: name

      name = 'logarithmic'
      if (present(free_energy)) name = free_energy
      call make_control(control, TENSION, TIME_CH, free_energy=trim(name), ratio=ratio, &
                        regularization=regularization, time_integration=time_integration, width=width)
      call ConstructPhysicsStorage_CH(control, LREF, TIMEREF, PREF, success)
      call control % destruct()
      call FTAssert(.not. success, 'accepted: '//where)
      call expect_no_flag_raised(where)
   end subroutine expect_rejected
!
!////////////////////////////////////////////////////////////////////////
!
!  Derivative of the chemical free energy density at c
!
   function derivative(c) result(d)
      real(kind=RP), intent(in) :: c
      real(kind=RP)             :: d

      d = 0.0_RP
      call Multiphase_AddChemFEDerivative(c, d)
   end function derivative

end module CahnHilliardLogPotentialFixtures
!
!////////////////////////////////////////////////////////////////////////
!
!  The default path is unchanged in five stages (under a non-Cahn-Hilliard
!  solver (Navier-Stokes), under the Cahn-Hilliard solver, and under the
!  multiphase solver without the key, with the key set to polynomial, and
!  with the key set to polynomial while the two logarithmic keys carry
!  illegal values, which must be ignored), each with the five pairs of
!  tension and time below
!
subroutine testDefaultPathUnchanged
   use CahnHilliardLogPotentialFixtures
   implicit none
   real(kind=RP), parameter :: tensions(5) = [4.0_RP, 0.0_RP, UNIT_ROUNDOFF, 4.0_RP, 4.0_RP*UNIT_ROUNDOFF]
   real(kind=RP), parameter :: times_ch(5) = [2.0_RP, 2.0_RP, 2.0_RP, 0.0_RP, 2.0_RP]
   type(FTValueDictionary)  :: control
   logical                  :: success
   integer                  :: item, stage

   do stage = 1, 5
      select case (stage)
      case (1)
         call SetSolver(NAVIERSTOKES_SOLVER)
      case (2)
         call SetSolver(CAHNHILLIARD_SOLVER)
      case (3, 4, 5)
         call SetSolver(MULTIPHASE_SOLVER)
      end select
      do item = 1, size(tensions)
         select case (stage)
         case (4)
            call make_control(control, tensions(item), times_ch(item), free_energy='polynomial')
         case (5)
            call make_control(control, tensions(item), times_ch(item), free_energy='polynomial', &
                              ratio='9.0', regularization='0.5')
         case default
            call make_control(control, tensions(item), times_ch(item))
         end select
         call ConstructPhysicsStorage_CH(control, LREF, TIMEREF, PREF, success)
         call FTAssert(success, 'default path rejected a complete control')
         call expect_polynomial_unchanged('default path')
         call control % destruct()
      end do
   end do
end subroutine testDefaultPathUnchanged
!
!////////////////////////////////////////////////////////////////////////
!
!  The Cahn-Hilliard solver does not read the multiphase keys: illegal values
!  pass and the selector stays polynomial
!
subroutine testCahnHilliardSolverIgnoresKeys
   use CahnHilliardLogPotentialFixtures
   implicit none
   type(FTValueDictionary) :: control
   logical                 :: success

   call SetSolver(CAHNHILLIARD_SOLVER)
   call make_control(control, TENSION, TIME_CH, free_energy='logarithmic', ratio='9.0', time_integration='imex')
   call ConstructPhysicsStorage_CH(control, LREF, TIMEREF, PREF, success)
   call FTAssert(success, 'Cahn-Hilliard solver read the multiphase keys')
   call expect_polynomial_unchanged('Cahn-Hilliard solver with logarithmic keys')
   call control % destruct()
end subroutine testCahnHilliardSolverIgnoresKeys
!
!////////////////////////////////////////////////////////////////////////
!
!  Calibration: default ratio (value in mixed case, explicit time integration
!  given), r = 4, the two ends of the accepted range and the regularization
!  key; theta is compared in units of sigma/eps
!
subroutine testCalibration
   use CahnHilliardLogPotentialFixtures
   implicit none
   real(kind=RP) :: c_theta
   character(len=26) :: at_min_reg

   call construct_logarithmic('default ratio', free_energy='Logarithmic', time_integration='Explicit')
   c_theta = multiphase % theta*multiphase % eps/multiphase % sigma
   call expect_close(multiphase % logRatio, REF_RATIO_DEFAULT, 4.0_RP*UNIT_ROUNDOFF, 'default ratio')
   call expect_close(multiphase % deltaEq, REF_DELTA_EQ_DEFAULT, CAL_TOL, 'delta_eq at the default ratio')
   call expect_close(c_theta, REF_CTHETA_DEFAULT, CAL_TOL, 'C_theta at the default ratio')
   call FTAssert(multiphase % thetaC == multiphase % logRatio*multiphase % theta, 'theta_c is not r*theta')
   call FTAssert(multiphase % deltaReg == 0.5_RP*multiphase % deltaEq, 'default regularization is not delta_eq/2')
   call FTAssert(multiphase % regC(1) == multiphase % deltaReg .and. multiphase % regC(2) == 1.0_RP-multiphase % deltaReg, &
                 'extension thresholds')
   call construct_logarithmic('ratio 4', ratio='4.0')
   c_theta = multiphase % theta*multiphase % eps/multiphase % sigma
   call expect_close(multiphase % deltaEq, REF_DELTA_EQ_R4, CAL_TOL, 'delta_eq at r = 4')
   call expect_close(c_theta, REF_CTHETA_R4, CAL_TOL, 'C_theta at r = 4')
   call construct_logarithmic('ratio 3.5', ratio='3.5')
   call construct_logarithmic('ratio 5.5', ratio='5.5')
   call construct_logarithmic('regularization key', ratio='4.5', regularization='0.005')
   call FTAssert(multiphase % deltaReg == 0.005_RP, 'regularization key not stored')
   write(at_min_reg, '(ES26.18)') 16.0_RP*UNIT_ROUNDOFF
   call construct_logarithmic('regularization at lower bound', ratio='4.5', regularization=trim(adjustl(at_min_reg)))
   call FTAssert(multiphase % regC(2) < 1.0_RP .and. all(ieee_is_finite([multiphase % regFE, multiphase % regDFE, &
                 multiphase % regD2FE])), 'lower-bound regularization did not stay strictly inside (0,1) and finite')
end subroutine testCalibration
!
!////////////////////////////////////////////////////////////////////////
!
!  Continuity at both thresholds. The derivative at the threshold (interior
!  formula) and at the neighbouring representable number outside (extension)
!  differ by no more than rounding plus the variation over that one ulp,
!  |f''|*|cout-c0|; the stored end values equal the interior values; the
!  density is continuous under the same budget; its finite-difference slope
!  equals the derivative on both sides; the second derivative of the extension
!  equals the interior one at the threshold. The difference step is
!  1e-3*deltaReg. Pure phases have zero density; the derivative is
!  antisymmetric about 1/2; the extension is finite outside [0,1].
!
subroutine testContinuity
   use CahnHilliardLogPotentialFixtures
   implicit none
   real(kind=RP), parameter :: cs(3) = [0.1_RP, 0.3_RP, 0.45_RP]
   real(kind=RP)            :: c0, cout, d0, dout, f0, fout, h, fd, d2_in, d2_out, d2_exact, scale
   integer                  :: i, s, k

   call construct_logarithmic('continuity')
!
!  The checks below divide by deltaReg, regC and theta: after a failed
!  configuration (already reported) they would raise an IEEE exception
!
   if (.not. (multiphase % chemFE == CHEMFE_LOGARITHMIC .and. multiphase % deltaReg > 0.0_RP .and. &
              multiphase % regC(1) > 0.0_RP .and. multiphase % regC(1) < multiphase % regC(2) .and. &
              multiphase % regC(2) < 1.0_RP .and. multiphase % theta > 0.0_RP)) return
   h = 1.e-3_RP*multiphase % deltaReg
   do i = 1, 2
      c0 = multiphase % regC(i)
      s = merge(-1, 1, i == 1)
      cout = nearest(c0, real(s,RP))
      d0 = derivative(c0)
      dout = derivative(cout)
      scale = max(1.0_RP, abs(d0))
      call FTAssert(abs(dout-d0) <= 64.0_RP*UNIT_ROUNDOFF*scale+abs(multiphase % regD2FE(i))*abs(cout-c0), &
                    'derivative jump at a threshold')
      call FTAssert(abs(multiphase % regDFE(i)-d0) <= 64.0_RP*UNIT_ROUNDOFF*scale, 'stored end derivative')
      f0 = Multiphase_ChemFreeEnergy(c0, multiphase)
      fout = Multiphase_ChemFreeEnergy(cout, multiphase)
      scale = max(1.0_RP, abs(f0))
      call FTAssert(abs(fout-f0) <= 64.0_RP*UNIT_ROUNDOFF*scale+abs(multiphase % regDFE(i))*abs(cout-c0), &
                    'density jump at a threshold')
      call FTAssert(abs(multiphase % regFE(i)-f0) <= 64.0_RP*UNIT_ROUNDOFF*scale, 'stored end density')
!
!     Second derivative: exact value at the threshold; one-sided difference of
!     the derivative on the extension (linear, exact to rounding) and inside
!     (first order in h, loose tolerance)
!
      d2_exact = multiphase % theta/(c0*(1.0_RP-c0))-2.0_RP*multiphase % thetaC
      call expect_close(multiphase % regD2FE(i), d2_exact, 1.e-12_RP, 'stored second derivative')
      d2_out = (derivative(c0+real(s,RP)*h)-d0)/(real(s,RP)*h)
      call expect_close(d2_out, d2_exact, 1.e-7_RP, 'second derivative of the extension')
      d2_in = (d0-derivative(c0-real(s,RP)*h))/(real(s,RP)*h)
      call expect_close(d2_in, d2_exact, 1.e-2_RP, 'second derivative inside, one-sided')
!
!     Slope of the density equals the derivative on both sides (central difference)
!
      do k = -3, 3, 6
         fd = (Multiphase_ChemFreeEnergy(c0+real(k,RP)*h+h, multiphase) &
              -Multiphase_ChemFreeEnergy(c0+real(k,RP)*h-h, multiphase))/(2.0_RP*h)
         call expect_close(fd, derivative(c0+real(k,RP)*h), 1.e-5_RP, 'density slope near a threshold')
      end do
   end do
   scale = max(1.0_RP, abs(multiphase % feEq))
   call FTAssert(abs(Multiphase_ChemFreeEnergy(multiphase % deltaEq, multiphase)) <= 16.0_RP*UNIT_ROUNDOFF*scale, &
                 'pure phase c_- density not zero')
   call FTAssert(abs(Multiphase_ChemFreeEnergy(1.0_RP-multiphase % deltaEq, multiphase)) <= 64.0_RP*UNIT_ROUNDOFF*scale, &
                 'pure phase c_+ density not zero')
   do k = 1, size(cs)
      call expect_close(derivative(cs(k))+derivative(1.0_RP-cs(k)), 0.0_RP, 1.e-12_RP*max(1.0_RP, abs(derivative(cs(k)))), &
                        'antisymmetry of the derivative')
   end do
   call FTAssert(all(ieee_is_finite([derivative(-1.0_RP), derivative(0.0_RP), derivative(1.0_RP), derivative(2.0_RP), &
                                     Multiphase_ChemFreeEnergy(-1.0_RP, multiphase), &
                                     Multiphase_ChemFreeEnergy(2.0_RP, multiphase)])), &
                 'extension not finite outside [0,1]')
   call expect_no_flag_raised('continuity')
end subroutine testContinuity
!
!////////////////////////////////////////////////////////////////////////
!
!  Every illegal value is refused without raising an IEEE flag (a NaN is tested
!  with ieee_is_nan before any ordered comparison; a zero width is refused
!  before any division by eps), and the stored configuration keeps the last
!  accepted one
!
subroutine testRejections
   use CahnHilliardLogPotentialFixtures
   implicit none
   character(len=26) :: at_delta_eq, at_eps_quarter, at_eps_half, below_min_reg

   call construct_logarithmic('reference before rejections', ratio='4.5')
!
!     The value at delta_eq is the one the program computes for this ratio,
!     written with 19 significant digits so that it reads back as the same double
!
   write(at_delta_eq, '(ES26.18)') multiphase % deltaEq
   write(at_eps_quarter, '(ES26.18)') 0.25_RP*UNIT_ROUNDOFF
   write(at_eps_half, '(ES26.18)') 0.5_RP*UNIT_ROUNDOFF
   write(below_min_reg, '(ES26.18)') nearest(16.0_RP*UNIT_ROUNDOFF, -1.0_RP)
   call expect_rejected('zero interface width', width=0.0_RP)
   call expect_rejected('ratio below range', ratio='3.4')
   call expect_rejected('ratio above range', ratio='5.6')
   call expect_rejected('ratio not a number', ratio='abc')
   call expect_rejected('ratio infinite', ratio='Infinity')
   call expect_rejected('ratio negative', ratio='-4.0')
   call expect_rejected('regularization zero', regularization='0.0')
   call expect_rejected('regularization negative', regularization='-1.0e-3')
   call expect_rejected('regularization sub-eps 1e-17', regularization='1.0e-17')
   call expect_rejected('regularization eps/4', regularization=trim(adjustl(at_eps_quarter)))
   call expect_rejected('regularization eps/2', regularization=trim(adjustl(at_eps_half)))
   call expect_rejected('regularization just below lower bound', regularization=trim(adjustl(below_min_reg)))
   call expect_rejected('regularization at delta_eq', ratio='4.5', regularization=trim(adjustl(at_delta_eq)))
   call expect_rejected('regularization above delta_eq', regularization='0.5')
   call expect_rejected('regularization not a number', regularization='abc')
   call expect_rejected('time integration imex', time_integration='imex')
   call expect_rejected('time integration implicit', time_integration='IMPLICIT')
   call expect_rejected('unknown free energy', free_energy='quartic')
   call FTAssert(multiphase % chemFE == CHEMFE_LOGARITHMIC .and. multiphase % logRatio == 4.5_RP .and. &
                 multiphase % deltaReg == 0.5_RP*multiphase % deltaEq, &
                 'a rejected configuration wrote the module variable')
end subroutine testRejections
