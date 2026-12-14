!
!////////////////////////////////////////////////////////////////////////
!
!      BoundPreservingMultiphaseTests.f90
!      By: Xinyu Li
!
!      Component tests of the bound-preserving limiter of the multiphase
!      solver (modules MUBoundPreservingLimiter and BoundPreservingStage)
!      and of its calls from TakeSSPRK33Step and TakeRK3Step: the
!      configurations the limiter accepts and refuses, the step-size check,
!      its control keys, the transaction of a stage (evaluate, commit,
!      refresh check), the records and status names, and whole SSPRK33 and
!      RK3 steps with and without the limiter. Each test configures the
!      limiter itself on the fixture mesh of
!      BoundPreservingMultiphaseFixtures and destructs it at the end.
!      The six tests that write step tables under ./build/ expect the
!      component test directory as working directory (run
!      ./bin/BoundPreservingMultiphase from
!      Solver/test/Components/BoundPreservingMultiphase).
!
!////////////////////////////////////////////////////////////////////////
!
!
!////////////////////////////////////////////////////////////////////////
!

!     Configurations the limiter accepts. Without the key and with the key
!     false the limiter is off: every step of the transaction is accepted
!     as DISABLED and an infeasible state is left untouched. The key is
!     read with the strict logical grammar. Destructing twice leaves the
!     limiter unconstructed, a new configuration restores it, and the
!     header of the step table repeats the entries of the description
!     section.
!
      SUBROUTINE testBPConfigurationAccepted
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE FTValueDictionaryClass  , ONLY: FTValueDictionary
         USE PhysicsStorage          , ONLY: IMC, NCONS
         USE BoundPreservingBernstein, ONLY: bp_options_t, BP_MEAN_UNCERTAINTY_FACTOR
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         CHARACTER(LEN=*), PARAMETER :: TABLE = './build/BPConfigurationAccepted.bplimiter'
         CHARACTER(LEN=8), PARAMETER :: SPELLINGS_ON(4)  = [CHARACTER(LEN=8) :: '.True.', 'T', ' true', 'TRUE']
         CHARACTER(LEN=8), PARAMETER :: SPELLINGS_OFF(3) = [CHARACTER(LEN=8) :: 'F', '.FALSE.', 'false']
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageConfig_t)   :: config
         TYPE(BPStageResult_t)   :: result
         TYPE(BPStageToken_t)    :: token
         TYPE(bp_options_t)      :: defaults
         REAL(KIND=RP)           :: before(NCONS,0:NDEG,0:0,0:0,NELEM), value
         LOGICAL                 :: found
         INTEGER                 :: e, k
!
!        -----
!        Setup
!        -----
!
         CALL requireBuildDirectory('testBPConfigurationAccepted')
         CALL setupFixture()
         CALL bp_destruct()
         config = stageConfig(FIXTURE_DT)
         CALL makeControl(control, solutionFile = './build/BPConfigurationAccepted.hsol')
         DO e = 1, NELEM
            fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:) = 1.25_RP
         END DO
         CALL saveMeshState(before)
!
!        ------------------------------------------------------------
!        Key absent: the limiter is off and accepts every step of the
!        transaction as DISABLED without writing the state
!        ------------------------------------------------------------
!
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'absent key: configuration accepted')
         CALL FTAssertEqual(BP_STAGE_DISABLED, result % status, 'absent key: status DISABLED')
         CALL FTAssert(.NOT. bp_enabled, 'absent key: limiter off')
         CALL bp_evaluate_all(fixtureMesh, 1, 1, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_DISABLED, 'absent key: evaluation accepted as DISABLED')
         token = result % token
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_DISABLED, 'absent key: commit accepted as DISABLED')
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_DISABLED, &
                       'absent key: refresh check accepted as DISABLED')
         CALL bp_validate_step(FIXTURE_DT, .FALSE., .FALSE., .FALSE., result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_VALID_STEP, 'absent key: step size accepted')
         CALL FTAssert(meshStateEquals(before), 'absent key: the infeasible state is left untouched')
!
!        ----------------------------
!        Key false: the limiter is off
!        ----------------------------
!
         CALL setControlKey(control, 'multiphase bp limiter', '.false.')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'key false: configuration accepted')
         CALL FTAssertEqual(BP_STAGE_DISABLED, result % status, 'key false: status DISABLED')
         CALL FTAssert(.NOT. bp_enabled, 'key false: limiter off')
         CALL bp_evaluate_all(fixtureMesh, 1, 1, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_DISABLED, 'key false: evaluation accepted as DISABLED')
         CALL FTAssert(meshStateEquals(before), 'key false: the infeasible state is left untouched')
!
!        ------------------------------------------------------------------
!        Strict logical grammar: .true., true, t, .false., false or f after
!        conversion to lower case and removal of leading blanks
!        ------------------------------------------------------------------
!
         DO k = 1, SIZE(SPELLINGS_ON)
            CALL setControlKey(control, 'multiphase bp limiter', TRIM(SPELLINGS_ON(k)))
            CALL configureLimiter(control, config, result)
            CALL FTAssert(result % success .AND. bp_enabled, 'key '//TRIM(SPELLINGS_ON(k))//': limiter on')
         END DO
         DO k = 1, SIZE(SPELLINGS_OFF)
            CALL setControlKey(control, 'multiphase bp limiter', TRIM(SPELLINGS_OFF(k)))
            CALL configureLimiter(control, config, result)
            CALL FTAssert(result % success .AND. .NOT. bp_enabled, 'key '//TRIM(SPELLINGS_OFF(k))//': limiter off')
         END DO
!
!        -------------------------
!        Key true: the limiter is on
!        -------------------------
!
         CALL setControlKey(control, 'multiphase bp limiter', '.true.')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'key true: configuration accepted')
         CALL FTAssertEqual(BP_STAGE_READY, result % status, 'key true: status READY')
         CALL FTAssert(bp_enabled, 'key true: limiter on')
!
!        -----------------------------------------------------------------
!        RK3: the configuration of the fixtures selects SSPRK33, the method
!        'rk3' selects RK3 only, and the limiter accepts RK3
!        -----------------------------------------------------------------
!
         config = stageConfig(FIXTURE_DT)
         CALL FTAssert(config % ssprk33 .AND. .NOT. config % rk3, 'the fixture configuration selects SSPRK33')
         config = stageConfig(FIXTURE_DT, 'rk3')
         CALL FTAssert(config % rk3 .AND. .NOT. config % ssprk33, 'the method rk3 selects RK3 only')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'RK3 configuration accepted')
         CALL FTAssertEqual(BP_STAGE_READY, result % status, 'RK3 configuration: status READY')
         CALL FTAssert(bp_enabled, 'RK3 configuration: limiter on')
         config = stageConfig(FIXTURE_DT)
!
!        ---------------------------------------------------------------
!        Destructing twice leaves the limiter unconstructed; a new
!        configuration restores it
!        ---------------------------------------------------------------
!
         CALL bp_destruct()
         CALL bp_destruct()
         CALL FTAssert(.NOT. bp_enabled, 'destructed twice: limiter off')
         CALL bp_evaluate_all(fixtureMesh, 1, 1, result)
         CALL FTAssert(.NOT. result % success, 'destructed twice: evaluation refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, 'destructed twice: status INVALID_STATE')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_READY .AND. bp_enabled, &
                       'configured again after the destructs')
!
!        ---------------------------------------------------------------
!        The header of the step table repeats the description entries:
!        bounds [0,1], certificate mode, the store margin and the mean
!        snap band of the kernel defaults. bp_destruct closes the table.
!        ---------------------------------------------------------------
!
         CALL bp_destruct()
         CALL readStepTableReal(TABLE, 'Lower bound', value, found)
         CALL FTAssert(found .AND. value == 0.0_RP, 'step-table header: lower bound 0')
         CALL readStepTableReal(TABLE, 'Upper bound', value, found)
         CALL FTAssert(found .AND. value == 1.0_RP, 'step-table header: upper bound 1')
         CALL FTAssertEqual('certificate', TRIM(stepTableEntry(TABLE, 'Theta mode')), 'step-table header: theta mode certificate')
         CALL readStepTableReal(TABLE, 'Store margin', value, found)
         CALL FTAssert(found .AND. value == defaults % store_margin_factor*EPSILON(1.0_RP), &
                       'step-table header: store margin of the kernel default')
         CALL readStepTableReal(TABLE, 'Mean snap band', value, found)
         CALL FTAssert(found .AND. value == BP_MEAN_UNCERTAINTY_FACTOR*EPSILON(1.0_RP), &
                       'step-table header: mean snap band of the kernel default')
         CALL control % destruct()

      END SUBROUTINE testBPConfigurationAccepted
!
!////////////////////////////////////////////////////////////////////////
!
!     Configurations the limiter refuses. Each is refused with its status
!     and a reason that names the key or the value to change, and leaves
!     the limiter off and unconstructed. In an MPI build the limiter
!     refuses every run.
!
      SUBROUTINE testBPConfigurationRefused
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE NodalStorageClass     , ONLY: NodalStorage
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_VALUE, IEEE_QUIET_NAN, IEEE_POSITIVE_INF
         IMPLICIT NONE
         INTEGER          , PARAMETER :: NMODES = 27
         CHARACTER(LEN=24), PARAMETER :: MODES(NMODES) = [CHARACTER(LEN=24) ::                             &
            'invalid logical'    , 'imex'               , 'ssprk43'            , 'steady state'       , &
            'zero dt'            , 'negative dt'        , 'NaN dt'             , 'infinite dt'        , &
            'cfl'                , 'dcfl'               , 'computed dt'        , 'adaptive dt'        , &
            'p-adaptation'       , 'local time stepping', 'local dt'           , 'dual time stepping' , &
            'limit timestep'     , 'restart'            , 'initial iteration'  , 'initial time'       , &
            'no refresh'         , 'refresh key false'  , 'invalid nodes'      , 'order above 32'     , &
            'ssprk33 and rk3'    , 'limit timestep rk3' , 'step table'         ]
         CHARACTER(LEN=40), PARAMETER :: REASONS(NMODES) = [CHARACTER(LEN=40) ::                          &
            'multiphase bp limiter'                 , 'time integration'                      , &
            'SSPRK33'                               , 'simulation type'                       , &
            'dt must be positive'                   , 'dt must be positive'                   , &
            'dt must be finite'                     , 'dt must be finite'                     , &
            'cfl'                                   , 'dcfl'                                  , &
            'computed stepping'                     , 'adaptive dt'                           , &
            'p-adaptation'                          , 'local time stepping'                   , &
            'local dt'                              , 'dual time stepping'                    , &
            'limit timestep'                        , 'restart'                               , &
            'fresh initialization'                  , 'fresh initialization'                  , &
            'compute time derivative after timestep', 'compute time derivative after timestep', &
            'transform'                             , 'polynomial degree'                     , &
            'mutually exclusive'                    , 'limit timestep'                        , &
            'step table'                            ]
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageConfig_t)   :: config
         TYPE(BPStageResult_t)   :: result
         INTEGER                 :: m, expected

#ifdef _HAS_MPI_
!
!        ----------------------------------------------
!        An MPI build refuses every run of the limiter
!        ----------------------------------------------
!
         CALL setupFixture()
         CALL makeControl(control, limiter = '.true.')
         config = stageConfig(FIXTURE_DT)
         CALL configureLimiter(control, config, result)
         CALL FTAssert(.NOT. result % success .AND. .NOT. bp_enabled, 'MPI build: configuration refused')
         CALL FTAssertEqual(BP_STAGE_UNSUPPORTED_BUILD, result % status, 'MPI build: status UNSUPPORTED_BUILD')
         CALL FTAssert(INDEX(result % reason, 'MPI is not supported') > 0, 'MPI build: the reason names MPI')
         CALL control % destruct()
#else
!
!        ------------------------------------------------------------------
!        One refused mode at a time, on the configuration of the fixtures:
!        the control keys, the state the time integrator resolved, the
!        nodal storage, the orders and the directory of the step table
!        ------------------------------------------------------------------
!
         DO m = 1, NMODES
            CALL setupFixture()
            config = stageConfig(FIXTURE_DT)
            IF (m == 1) THEN
               CALL makeControl(control, limiter = 'perhaps')
            ELSE IF (m == NMODES) THEN
               CALL makeControl(control, limiter = '.true.', solutionFile = './build/missing-directory/BPConfigurationRefused.hsol')
            ELSE
               CALL makeControl(control, limiter = '.true.')
            END IF
            expected = BP_STAGE_INVALID_CONFIG
            SELECT CASE (m)
            CASE (2)
               config % explicit_integration = .FALSE.
            CASE (3)
               config % ssprk33 = .FALSE.
            CASE (4)
               config % time_accurate = .FALSE.
            CASE (5)
               config % dt = 0.0_RP
            CASE (6)
               config % dt = -1.0_RP
            CASE (7)
               config % dt = IEEE_VALUE(1.0_RP, IEEE_QUIET_NAN)
            CASE (8)
               config % dt = IEEE_VALUE(1.0_RP, IEEE_POSITIVE_INF)
            CASE (9)
               CALL setControlKey(control, 'cfl', '0.1')
            CASE (10)
               CALL setControlKey(control, 'dcfl', '0.1')
            CASE (11)
               config % compute_dt = .TRUE.
            CASE (12)
               config % adaptive_dt = .TRUE.
            CASE (13)
               config % p_adaptation = .TRUE.
            CASE (14)
               CALL setControlKey(control, 'local time stepping', '.true.')
            CASE (15)
               CALL setControlKey(control, 'local dt', '.true.')
            CASE (16)
               CALL setControlKey(control, 'dual time stepping', '.true.')
            CASE (17)
               config % stage_limiter_on = .TRUE.
            CASE (18)
               CALL setControlKey(control, 'restart', '.true.')
            CASE (19)
               config % initial_iter = 1
            CASE (20)
               config % initial_time = 1.0_RP
            CASE (21)
               config % refresh_after_step = .FALSE.
            CASE (22)
               CALL setControlKey(control, 'compute time derivative after timestep', '.false.')
            CASE (23)
               NodalStorage(NDEG) % x(1) = NodalStorage(NDEG) % x(0)
               expected = BP_STAGE_INVALID_TRANSFORM
            CASE (24)
               fixtureMesh % elements(1) % Nxyz(1) = 33
               expected = BP_STAGE_INVALID_MESH
            CASE (25)
!              Both methods at once are refused as mutually exclusive
               config % rk3 = .TRUE.
            CASE (26)
!              With RK3 the upstream stage limiter leaves its request flag
!              false, so the control key itself must be read and refused
               config % ssprk33 = .FALSE.
               config % rk3     = .TRUE.
               CALL setControlKey(control, 'limit timestep', '.true.')
            CASE (NMODES)
               expected = BP_STAGE_DIAGNOSTIC_FAILURE
            END SELECT
            CALL configureLimiter(control, config, result)
            CALL FTAssert(.NOT. result % success .AND. .NOT. bp_enabled, 'refused: '//TRIM(MODES(m)))
            CALL FTAssertEqual(expected, result % status, 'status of the refusal: '//TRIM(MODES(m)))
            CALL FTAssert(INDEX(result % reason, TRIM(REASONS(m))) > 0, 'reason of the refusal: '//TRIM(MODES(m)))
            CALL control % destruct()
         END DO
!
!        ---------------------------------------------
!        A refused configuration leaves no limiter
!        ---------------------------------------------
!
         CALL setupFixture()
         CALL bp_evaluate_all(fixtureMesh, 1, 1, result)
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, 'a refused configuration leaves the limiter unconstructed')
#endif
         CALL bp_destruct()

      END SUBROUTINE testBPConfigurationRefused
!
!////////////////////////////////////////////////////////////////////////
!
!     Step-size check before a step: local, dual and adaptive time stepping
!     and a step above the configured dt are refused, a shorter step (a
!     step clipped to an output time or to the final time) is accepted,
!     and an unconstructed limiter refuses every step.
!
      SUBROUTINE testBPStepSizeChecks
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
!
!        -----
!        Setup
!        -----
!
         CALL setupFixture()
         CALL makeControl(control, limiter = '.true.')
         CALL configureLimiter(control, stageConfig(FIXTURE_DT), result)
         CALL FTAssert(result % success, 'configuration accepted')
!
!        -------------------------------------------------------
!        Refused: dt_vec, dual time, dt adaptation, a larger dt
!        -------------------------------------------------------
!
         CALL bp_validate_step(FIXTURE_DT, .TRUE., .FALSE., .FALSE., result)
         CALL FTAssert(.NOT. result % success, 'local time step (dt_vec) refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STEP, result % status, 'local time step (dt_vec): status INVALID_STEP')
         CALL bp_validate_step(FIXTURE_DT, .FALSE., .TRUE., .FALSE., result)
         CALL FTAssert(.NOT. result % success, 'dual time stepping refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STEP, result % status, 'dual time stepping: status INVALID_STEP')
         CALL bp_validate_step(FIXTURE_DT, .FALSE., .FALSE., .TRUE., result)
         CALL FTAssert(.NOT. result % success, 'dt adaptation refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STEP, result % status, 'dt adaptation: status INVALID_STEP')
         CALL bp_validate_step(2.0_RP*FIXTURE_DT, .FALSE., .FALSE., .FALSE., result)
         CALL FTAssert(.NOT. result % success, 'dt above the configured dt refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STEP, result % status, 'dt above the configured dt: status INVALID_STEP')
!
!        ----------------------------------------------
!        Accepted: a shorter dt and the configured dt
!        ----------------------------------------------
!
         CALL bp_validate_step(0.5_RP*FIXTURE_DT, .FALSE., .FALSE., .FALSE., result)
         CALL FTAssert(result % success, 'dt below the configured dt accepted')
         CALL FTAssertEqual(BP_STAGE_VALID_STEP, result % status, 'dt below the configured dt: status VALID_STEP')
         CALL bp_validate_step(FIXTURE_DT, .FALSE., .FALSE., .FALSE., result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_VALID_STEP, 'configured dt accepted')
!
!        --------------------------------------
!        An unconstructed limiter refuses steps
!        --------------------------------------
!
         CALL bp_destruct()
         CALL bp_validate_step(FIXTURE_DT, .FALSE., .FALSE., .FALSE., result)
         CALL FTAssert(.NOT. result % success, 'unconstructed limiter: step refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, 'unconstructed limiter: status INVALID_STATE')
         CALL control % destruct()

      END SUBROUTINE testBPStepSizeChecks
!
!////////////////////////////////////////////////////////////////////////
!
!     Key 'multiphase bp mean snap'. It widens the band inside which an
!     element mean outside [0,1] is placed on the bound, not the bounds.
!     Absent, 0 and -0 keep the band of the kernel (256 epsilon), so a mean
!     1e-12 above 1 is refused. 1e-8 snaps a mean 5e-9 above 1 onto the
!     bound and still refuses a mean 2e-8 above it; the committed
!     concentration stays inside [0,1]. A negative value, a value above
!     1e-3, a text that is not a number and a value inside the band of the
!     kernel are refused with INVALID_CONFIG.
!
      SUBROUTINE testBPMeanSnapKey
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE FTValueDictionaryClass  , ONLY: FTValueDictionary
         USE PhysicsStorage          , ONLY: IMC, NCONS
         USE BoundPreservingBernstein, ONLY: bp_options_t, BP_STATUS_INFEASIBLE_MEAN
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         CHARACTER(LEN=8), PARAMETER :: KEEP_TEXTS(3)    = [CHARACTER(LEN=8) :: 'absent', '0.0d0', '-0.0d0']
         CHARACTER(LEN=8), PARAMETER :: REFUSED_TEXTS(4) = [CHARACTER(LEN=8) :: '-1.0d-8', '1.0d-2', 'coarse', '1.0d-14']
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageConfig_t)   :: config
         TYPE(BPStageResult_t)   :: result
         TYPE(BPStageToken_t)    :: token
         TYPE(bp_options_t)      :: defaults
         REAL(KIND=RP)           :: before(NCONS,0:NDEG,0:0,0:0,NELEM)
         INTEGER                 :: k
!
!        -----
!        Setup
!        -----
!
         CALL setupFixture()
         config = stageConfig(FIXTURE_DT)
         CALL makeControl(control, limiter = '.true.')
         CALL FTAssert(defaults % mean_uncertainty_factor == 256.0_RP, 'kernel options: mean uncertainty factor 256')
         CALL FTAssert(defaults % lower == 0.0_RP .AND. defaults % upper == 1.0_RP, 'kernel options: bounds [0,1]')
!
!        -------------------------------------------------
!        Absent, 0 and -0: a mean 1e-12 above 1 is refused
!        -------------------------------------------------
!
         DO k = 1, SIZE(KEEP_TEXTS)
            IF (k == 1) THEN
               CALL removeControlKey(control, 'multiphase bp mean snap')
            ELSE
               CALL setControlKey(control, 'multiphase bp mean snap', TRIM(KEEP_TEXTS(k)))
            END IF
            CALL configureLimiter(control, config, result)
            CALL FTAssert(result % success, 'mean snap '//TRIM(KEEP_TEXTS(k))//': configuration accepted')
            CALL setConstantConcentration(1, 0.25_RP)
            CALL setConstantConcentration(2, 1.0_RP + 1.0e-12_RP)
            CALL bp_evaluate_all(fixtureMesh, 30 + k, 1, result)
            CALL FTAssert(.NOT. result % success, 'mean snap '//TRIM(KEEP_TEXTS(k))//': a mean 1e-12 above 1 is refused')
            CALL FTAssert(result % failed_element == 2 .AND. result % status == BP_STATUS_INFEASIBLE_MEAN, &
                          'mean snap '//TRIM(KEEP_TEXTS(k))//': element 2 refused with INFEASIBLE_MEAN')
         END DO
!
!        ---------------------------------------------------------------
!        1e-8: a mean 2e-8 above 1 is refused, the bounds stay [0,1]; a
!        mean 5e-9 above 1 is placed on the bound and accepted
!        ---------------------------------------------------------------
!
         CALL setControlKey(control, 'multiphase bp mean snap', '1.0d-8')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'mean snap 1e-8: configuration accepted')
         CALL setConstantConcentration(1, 0.25_RP)
         CALL setConstantConcentration(2, 1.0_RP + 2.0e-8_RP)
         CALL bp_evaluate_all(fixtureMesh, 34, 1, result)
         CALL FTAssert(.NOT. result % success, 'mean snap 1e-8: a mean 2e-8 above 1 is refused')
         CALL FTAssert(result % failed_element == 2 .AND. result % status == BP_STATUS_INFEASIBLE_MEAN, &
                       'mean snap 1e-8: element 2 refused with INFEASIBLE_MEAN')
         CALL setConstantConcentration(2, 1.0_RP + 5.0e-9_RP)
         CALL saveMeshState(before)
         CALL bp_evaluate_all(fixtureMesh, 35, 1, result)
         CALL FTAssert(result % success, 'mean snap 1e-8: a mean 5e-9 above 1 is accepted')
         CALL FTAssertEqual(0, result % failed_element, 'mean snap 1e-8: no failed element')
         CALL FTAssert(result % scaled == 1 .AND. result % unchanged == 1, &
                       'mean snap 1e-8: the element placed on the bound is scaled, the other unchanged')
         CALL FTAssert(meshStateEquals(before), 'mean snap 1e-8: the evaluation writes nothing')
         token = result % token
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success, 'mean snap 1e-8: commit accepted')
         CALL FTAssert(MAXVAL(fixtureMesh % elements(2) % storage % QNS(IMC,:,:,:)) <= 1.0_RP, &
                       'mean snap 1e-8: the committed concentration is not above 1')
         CALL FTAssert(MINVAL(fixtureMesh % elements(2) % storage % QNS(IMC,:,:,:)) >= 0.0_RP, &
                       'mean snap 1e-8: the committed concentration is not below 0')
         CALL FTAssert(otherComponentsEqual(before), 'mean snap 1e-8: the other components are untouched')
!
!        ------------------------------------------------------------
!        Refused: negative, above 1e-3, not a number, inside the band
!        ------------------------------------------------------------
!
         DO k = 1, SIZE(REFUSED_TEXTS)
            CALL setControlKey(control, 'multiphase bp mean snap', TRIM(REFUSED_TEXTS(k)))
            CALL configureLimiter(control, config, result)
            CALL FTAssert(.NOT. result % success, 'mean snap '//TRIM(REFUSED_TEXTS(k))//': configuration refused')
            CALL FTAssert(result % status == BP_STAGE_INVALID_CONFIG .AND. INDEX(result % reason, 'multiphase bp mean snap') > 0, &
                          'mean snap '//TRIM(REFUSED_TEXTS(k))//': INVALID_CONFIG with a reason naming the key')
         END DO
!
!        ----------------------------------------------------------
!        Accepted: the ceiling 1e-3 and 1e-13, just above the band
!        ----------------------------------------------------------
!
         CALL setControlKey(control, 'multiphase bp mean snap', '1.0d-3')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'mean snap 1e-3 (the ceiling): configuration accepted')
         CALL setControlKey(control, 'multiphase bp mean snap', '1.0d-13')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'mean snap 1e-13 (above the band of the kernel): configuration accepted')
         CALL bp_destruct()
         CALL control % destruct()

      END SUBROUTINE testBPMeanSnapKey
!
!////////////////////////////////////////////////////////////////////////
!
!     Key 'multiphase bp theta mode'. Both elements carry the quadratic
!     through [0.9, 0.95, 0.2]: every node lies inside [0,1] while the
!     polynomial leaves it between the nodes. The certificate mode (the
!     default) contracts both elements, the nodal mode leaves them. The
!     value is read without case and leading blanks; any other value is
!     refused with a reason that names the key and the accepted values.
!
      SUBROUTINE testBPThetaModeKey
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE FTValueDictionaryClass  , ONLY: FTValueDictionary
         USE PhysicsStorage          , ONLY: IMC
         USE BoundPreservingBernstein, ONLY: bp_options_t, BP_THETA_CERTIFICATE
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         CHARACTER(LEN=*) , PARAMETER :: TABLE = './build/BPThetaModeKey.bplimiter'
         CHARACTER(LEN=12), PARAMETER :: MODES(3) = [CHARACTER(LEN=12) :: 'absent', 'certificate', 'nodal']
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageConfig_t)   :: config
         TYPE(BPStageResult_t)   :: result
         TYPE(bp_options_t)      :: defaults
         INTEGER                 :: e, k
!
!        -----
!        Setup
!        -----
!
         CALL requireBuildDirectory('testBPThetaModeKey')
         CALL setupFixture()
         config = stageConfig(FIXTURE_DT)
         CALL makeControl(control, limiter = '.true.', solutionFile = './build/BPThetaModeKey.hsol')
         CALL FTAssert(defaults % theta_mode == BP_THETA_CERTIFICATE, 'kernel options: certificate theta mode')
!
!        ---------------------------------------------------------------
!        Absent key and certificate contract both elements, nodal leaves
!        them unchanged
!        ---------------------------------------------------------------
!
         DO k = 1, SIZE(MODES)
            IF (k == 1) THEN
               CALL removeControlKey(control, 'multiphase bp theta mode')
            ELSE
               CALL setControlKey(control, 'multiphase bp theta mode', TRIM(MODES(k)))
            END IF
            CALL configureLimiter(control, config, result)
            CALL FTAssert(result % success, 'theta mode '//TRIM(MODES(k))//': configuration accepted')
            DO e = 1, NELEM
               fixtureMesh % elements(e) % storage % QNS(IMC,:,0,0) = [0.9_RP, 0.95_RP, 0.2_RP]
            END DO
            CALL bp_evaluate_all(fixtureMesh, 40 + k, 1, result)
            CALL FTAssert(result % success, 'theta mode '//TRIM(MODES(k))//': stage accepted')
            IF (k < 3) THEN
               CALL FTAssert(result % scaled == NELEM .AND. result % unchanged == 0, &
                             'theta mode '//TRIM(MODES(k))//': both elements contracted')
            ELSE
               CALL FTAssert(result % unchanged == NELEM .AND. result % scaled == 0, &
                             'theta mode nodal: both elements unchanged')
            END IF
         END DO
!
!        -----------------------------------------------------------------
!        Case and leading blanks are ignored; the header of the step table
!        names the mode in force (bp_destruct closes the table)
!        -----------------------------------------------------------------
!
         CALL setControlKey(control, 'multiphase bp theta mode', '  NoDaL ')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, "theta mode '  NoDaL ': configuration accepted")
         CALL bp_destruct()
         CALL FTAssertEqual('nodal', TRIM(stepTableEntry(TABLE, 'Theta mode')), "theta mode '  NoDaL ': step-table header nodal")
         CALL setControlKey(control, 'multiphase bp theta mode', '  Certificate')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, "theta mode '  Certificate': configuration accepted")
         CALL bp_destruct()
         CALL FTAssertEqual('certificate', TRIM(stepTableEntry(TABLE, 'Theta mode')), &
                            "theta mode '  Certificate': step-table header certificate")
!
!        ---------------------------
!        Any other value is refused
!        ---------------------------
!
         CALL setControlKey(control, 'multiphase bp theta mode', 'foo')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(.NOT. result % success, 'theta mode foo: configuration refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_CONFIG, result % status, 'theta mode foo: status INVALID_CONFIG')
         CALL FTAssert(INDEX(result % reason, 'multiphase bp theta mode') > 0 .AND. INDEX(result % reason, 'nodal') > 0, &
                       'theta mode foo: the reason names the key and the accepted values')
         CALL setControlKey(control, 'multiphase bp theta mode', '.true.')
         CALL configureLimiter(control, config, result)
         CALL FTAssert(.NOT. result % success, 'theta mode .true.: configuration refused')
         CALL bp_destruct()
         CALL control % destruct()

      END SUBROUTINE testBPThetaModeKey
!
!////////////////////////////////////////////////////////////////////////
!
!     Transaction of a stage: an evaluation issues the token of its
!     iteration and stage, and only a commit with that token, in the
!     evaluated state and with the state of every element still of the
!     configured shape, writes the mesh, in one pass and only the
!     concentration. A refused commit writes no element. A committed stage
!     awaits its refresh check before the next evaluation, and a refused
!     evaluation cannot be committed. Twenty cycles of configuration,
!     evaluation, commit and destruct each refuse the token of the
!     previous cycle.
!
      SUBROUTINE testBPTransactionState
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE FTValueDictionaryClass  , ONLY: FTValueDictionary
         USE PhysicsStorage          , ONLY: NCONS
         USE BoundPreservingBernstein, ONLY: BP_STATUS_INFEASIBLE_MEAN
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         INTEGER          , PARAMETER :: CYCLES = 20
         CHARACTER(LEN=24), PARAMETER :: SHAPES(3) = [CHARACTER(LEN=24) :: 'one node fewer', 'one component fewer', &
                                                                           'shifted node indices']
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageConfig_t)   :: config
         TYPE(BPStageResult_t)   :: result
         TYPE(BPStageToken_t)    :: token, wrong, old
         REAL(KIND=RP)           :: before(NCONS,0:NDEG,0:0,0:0,NELEM), infeasible(NCONS,0:NDEG,0:0,0:0,NELEM)
         INTEGER                 :: shapeCase, iCycle, nConfigured, nEvaluated, nRefused, nUnchanged, nCommitted
!
!        -----
!        Setup
!        -----
!
         CALL setupFixture()
         CALL bp_destruct()
         config = stageConfig(FIXTURE_DT)
         CALL makeControl(control, limiter = '.true.')
         CALL saveMeshState(before)
!
!        ------------------------------------------------
!        An unconstructed limiter refuses an evaluation
!        ------------------------------------------------
!
         CALL bp_evaluate_all(fixtureMesh, 4, 2, result)
         CALL FTAssert(.NOT. result % success, 'evaluation before any configuration refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, 'evaluation before any configuration: status INVALID_STATE')
         CALL FTAssert(meshStateEquals(before), 'evaluation before any configuration writes nothing')
!
!        ---------------------------
!        A commit without evaluation
!        ---------------------------
!
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'configuration accepted')
         CALL bp_commit_all(fixtureMesh, BPStageToken_t(), result)
         CALL FTAssert(.NOT. result % success, 'commit without an evaluation refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, 'commit without an evaluation: status INVALID_STATE')
         CALL FTAssert(meshStateEquals(before), 'commit without an evaluation writes nothing')
!
!        --------------------------------------------------------
!        Tokens of another stage and of another iteration
!        --------------------------------------------------------
!
         CALL bp_evaluate_all(fixtureMesh, 4, 2, result)
         CALL FTAssert(result % success, 'evaluation of iteration 4, stage 2 accepted')
         token = result % token
         CALL FTAssert(token % iteration == 4 .AND. token % stage == 2, 'the token names the iteration and the stage')
         CALL FTAssert(meshStateEquals(before), 'an evaluation writes nothing')
         wrong = token
         wrong % stage = 3
         CALL bp_commit_all(fixtureMesh, wrong, result)
         CALL FTAssert(.NOT. result % success, 'commit with the token of another stage refused')
         CALL FTAssert(meshStateEquals(before), 'refused commit with the token of another stage writes nothing')
         wrong = token
         wrong % iteration = token % iteration + 1
         CALL bp_commit_all(fixtureMesh, wrong, result)
         CALL FTAssert(.NOT. result % success, 'commit with the token of another iteration refused')
         CALL FTAssert(meshStateEquals(before), 'refused commit with the token of another iteration writes nothing')
!
!        ------------------------------------------------------------------
!        The state of element 2 changes shape between evaluation and commit
!        ------------------------------------------------------------------
!
         DO shapeCase = 1, 3
            CALL reshapeElementState(2, shapeCase)
            CALL bp_commit_all(fixtureMesh, token, result)
            CALL FTAssert(.NOT. result % success, 'commit refused, element 2 changed shape: '//TRIM(SHAPES(shapeCase)))
            CALL FTAssert(ALL(fixtureMesh % elements(1) % storage % QNS == before(:,:,:,:,1)), &
                          'no element written, element 2 changed shape: '//TRIM(SHAPES(shapeCase)))
            CALL restoreElementState(2, before)
         END DO
!
!        -----------------------------------------------------------
!        The evaluation is still committed with its own token; the
!        committed stage then awaits its refresh check
!        -----------------------------------------------------------
!
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_COMMITTED, &
                       'the evaluation is committed with its own token after the refused commits')
         CALL FTAssert(ANY(fixtureMesh % elements(1) % storage % QNS /= before(:,:,:,:,1)), &
                       'the commit writes the contracted element')
         CALL bp_evaluate_all(fixtureMesh, 4, 3, result)
         CALL FTAssert(.NOT. result % success, 'evaluation refused while the committed stage awaits its refresh check')
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, &
                            'evaluation while the committed stage awaits its refresh check: status INVALID_STATE')
!
!        ----------------------------------------
!        A refused evaluation cannot be committed
!        ----------------------------------------
!
         CALL setStageState()
         CALL setConstantConcentration(2, 1.25_RP)
         CALL saveMeshState(infeasible)
         CALL configureLimiter(control, config, result)
         CALL bp_evaluate_all(fixtureMesh, 8, 2, result)
         CALL FTAssert(.NOT. result % success .AND. result % status == BP_STATUS_INFEASIBLE_MEAN, &
                       'evaluation with the mean 1.25 in element 2 refused with INFEASIBLE_MEAN')
         wrong = result % token
         CALL bp_commit_all(fixtureMesh, wrong, result)
         CALL FTAssert(.NOT. result % success, 'a refused evaluation cannot be committed')
         CALL FTAssert(meshStateEquals(infeasible), 'a refused evaluation and its commit write nothing')
!
!        ------------------------------------------------------------
!        Twenty cycles: the token of the previous cycle is refused, the
!        token of the cycle is committed
!        ------------------------------------------------------------
!
         old         = token
         nConfigured = 0
         nEvaluated  = 0
         nRefused    = 0
         nUnchanged  = 0
         nCommitted  = 0
         DO iCycle = 1, CYCLES
            CALL setStageState()
            CALL configureLimiter(control, config, result)
            IF (result % success) nConfigured = nConfigured + 1
            CALL bp_evaluate_all(fixtureMesh, iCycle, 2, result)
            IF (result % success) nEvaluated = nEvaluated + 1
            token = result % token
            CALL bp_commit_all(fixtureMesh, old, result)
            IF (.NOT. result % success) nRefused = nRefused + 1
            IF (meshStateEquals(before)) nUnchanged = nUnchanged + 1
            CALL bp_commit_all(fixtureMesh, token, result)
            IF (result % success) nCommitted = nCommitted + 1
            old = token
            CALL bp_destruct()
         END DO
         CALL FTAssertEqual(CYCLES, nConfigured, 'cycles: every configuration accepted')
         CALL FTAssertEqual(CYCLES, nEvaluated, 'cycles: every evaluation accepted')
         CALL FTAssertEqual(CYCLES, nRefused, 'cycles: the token of the previous cycle refused')
         CALL FTAssertEqual(CYCLES, nUnchanged, 'cycles: the refused commit writes nothing')
         CALL FTAssertEqual(CYCLES, nCommitted, 'cycles: the token of the cycle committed')
         CALL bp_destruct()
         CALL control % destruct()

      END SUBROUTINE testBPTransactionState
!
!////////////////////////////////////////////////////////////////////////
!
!     Evaluation of a stage. Pure phases pass unchanged. An element mean
!     outside [0,1] beyond the rounding band refuses the stage
!     (INFEASIBLE_MEAN, lowest-numbered element) for a unit and for a tiny
!     Jacobian, and the mean is Jacobian weighted. A mean at rounding level
!     above 1 is placed on the bound. A refused stage, also one refused
!     after an element that needs a contraction, writes nothing. A valid
!     stage shrinks only the concentration of the element that needs it,
!     and the committed concentration equals a direct call of the kernel
!     with the default options.
!
      SUBROUTINE testBPStageEvaluation
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE FTValueDictionaryClass  , ONLY: FTValueDictionary
         USE NodalStorageClass       , ONLY: NodalStorage
         USE PhysicsStorage          , ONLY: IMC, NCONS
         USE BoundPreservingBernstein, ONLY: bp_transform_t, bp_options_t, bp_result_t, init_bp_transform, apply_bp_cell, &
                                             BP_STATUS_INFEASIBLE_MEAN, BP_STATUS_INVALID_GEOMETRY
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         TYPE(FTValueDictionary)    :: control
         TYPE(BPStageConfig_t)      :: config
         TYPE(BPStageResult_t)      :: result
         TYPE(BPStageToken_t)       :: token
         TYPE(bp_transform_t)       :: transforms(3)
         TYPE(bp_options_t)         :: options
         TYPE(bp_result_t)          :: cell
         REAL(KIND=RP), ALLOCATABLE :: candidate(:,:,:)
         REAL(KIND=RP)              :: before(NCONS,0:NDEG,0:0,0:0,NELEM), expected(0:NDEG,0:0,0:0,NELEM), scale
         LOGICAL                    :: ok(3), kernelAgrees
         INTEGER                    :: e, v, trial
         CHARACTER(LEN=16)          :: label
!
!        -----
!        Setup
!        -----
!
         CALL setupFixture()
         config = stageConfig(FIXTURE_DT)
         CALL makeControl(control, limiter = '.true.', verbose = '.true.')
!
!        -----------------------------------------------------------------
!        Pure phases: c = 0 in element 1 and c = 1 in element 2, the other
!        components varying
!        -----------------------------------------------------------------
!
         DO e = 1, NELEM
            fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:) = REAL(e-1, KIND=RP)
            DO v = 1, NCONS
               IF (v == IMC) CYCLE
               fixtureMesh % elements(e) % storage % QNS(v,:,0,0) = REAL(v*e, KIND=RP)*[0.3_RP, -1.1_RP, 2.7_RP]
            END DO
         END DO
         CALL saveMeshState(before)
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'pure phases: configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 1, 1, result)
         CALL FTAssert(result % success, 'pure phases: stage accepted')
         CALL FTAssertEqual(NELEM, result % evaluated, 'pure phases: every element evaluated')
         CALL FTAssertEqual(NELEM, result % unchanged, 'pure phases: every element unchanged')
         CALL FTAssertEqual(0, result % scaled, 'pure phases: no element scaled')
         CALL FTAssertEqual(0, result % failed_element, 'pure phases: no failed element')
         token = result % token
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success, 'pure phases: commit accepted')
         CALL FTAssert(meshStateEquals(before), 'pure phases: the committed state is the input bitwise')
!
!        -------------------------------------------------------------------
!        Mean 1.25 in element 2 with a unit Jacobian and with the Jacobian
!        1e-20: the refusal does not depend on the size of the elements
!        -------------------------------------------------------------------
!
         DO trial = 1, 2
            IF (trial == 1) THEN
               scale = 1.0_RP
               label = 'unit Jacobian'
            ELSE
               scale = 1.0e-20_RP
               label = 'Jacobian 1e-20'
            END IF
            CALL setStageState()
            DO e = 1, NELEM
               fixtureMesh % elements(e) % geom % jacobian = scale
            END DO
            CALL setConstantConcentration(1, 0.25_RP)
            CALL setConstantConcentration(2, 1.25_RP)
            CALL saveMeshState(before)
            CALL configureLimiter(control, config, result)
            CALL FTAssert(result % success, 'infeasible mean, '//TRIM(label)//': configuration accepted')
            CALL bp_evaluate_all(fixtureMesh, 7, trial, result)
            CALL FTAssert(.NOT. result % success, 'infeasible mean, '//TRIM(label)//': stage refused')
            CALL FTAssert(result % failed_element == 2 .AND. result % status == BP_STATUS_INFEASIBLE_MEAN, &
                          'infeasible mean, '//TRIM(label)//': element 2 refused with INFEASIBLE_MEAN')
            CALL FTAssert(meshStateEquals(before), 'infeasible mean, '//TRIM(label)//': the evaluation writes nothing')
            token = result % token
            CALL bp_commit_all(fixtureMesh, token, result)
            CALL FTAssert(.NOT. result % success, 'infeasible mean, '//TRIM(label)//': the refused stage cannot be committed')
            CALL FTAssert(meshStateEquals(before), 'infeasible mean, '//TRIM(label)//': the refused commit writes nothing')
         END DO
!
!        ------------------------------------------------------------------
!        Jacobian-weighted mean: c = [1.6, 0.6, 0.6] with the Jacobian
!        [5, 1, 1] has the mean 11/10 (23/30 with a unit Jacobian)
!        ------------------------------------------------------------------
!
         CALL setStageState()
         fixtureMesh % elements(2) % storage % QNS(IMC,:,0,0) = [1.6_RP, 0.6_RP, 0.6_RP]
         fixtureMesh % elements(2) % geom % jacobian(:,0,0) = [5.0_RP, 1.0_RP, 1.0_RP]
         CALL saveMeshState(before)
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'Jacobian-weighted mean: configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 7, 3, result)
         CALL FTAssert(.NOT. result % success, 'Jacobian-weighted mean: the mean 11/10 is refused')
         CALL FTAssert(result % failed_element == 2 .AND. result % status == BP_STATUS_INFEASIBLE_MEAN, &
                       'Jacobian-weighted mean: element 2 refused with INFEASIBLE_MEAN')
         CALL FTAssert(meshStateEquals(before), 'Jacobian-weighted mean: the evaluation writes nothing')
!
!        ------------------------------------------------------------
!        Mean 1 + 1e-15 in element 2: placed on the bound and accepted
!        ------------------------------------------------------------
!
         CALL setStageState()
         CALL setConstantConcentration(2, 1.0_RP + 1.0e-15_RP)
         CALL saveMeshState(before)
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'mean 1e-15 above 1: configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 7, 4, result)
         CALL FTAssert(result % success, 'mean 1e-15 above 1: stage accepted')
         CALL FTAssertEqual(0, result % failed_element, 'mean 1e-15 above 1: no failed element')
         CALL FTAssert(meshStateEquals(before), 'mean 1e-15 above 1: the evaluation writes nothing')
         token = result % token
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success, 'mean 1e-15 above 1: commit accepted')
         CALL FTAssert(otherComponentsEqual(before), 'mean 1e-15 above 1: the other components are untouched')
!
!        ------------------------------------------------------------------
!        Element 1 needs a contraction and element 2 has the mean 1.4: the
!        stage is refused at element 2 and neither element is written
!        ------------------------------------------------------------------
!
         CALL setStageState()
         CALL setConstantConcentration(2, 1.4_RP)
         CALL saveMeshState(before)
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'late failure: configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 0, 0, result)
         CALL FTAssert(.NOT. result % success .AND. result % failed_element == 2, 'late failure: stage refused at element 2')
         CALL FTAssert(meshStateEquals(before), 'late failure: neither element is written')
!
!        ----------------------------------------------------------
!        Negative Jacobian in element 2: refused by the kernel with
!        INVALID_GEOMETRY, neither element is written
!        ----------------------------------------------------------
!
         CALL setStageState()
         CALL setConstantConcentration(2, 0.5_RP)
         fixtureMesh % elements(2) % geom % jacobian = -1.0_RP
         CALL saveMeshState(before)
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'negative Jacobian: configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 0, 0, result)
         CALL FTAssert(.NOT. result % success .AND. result % failed_element == 2 .AND. &
                       result % status == BP_STATUS_INVALID_GEOMETRY, 'negative Jacobian: element 2 refused with INVALID_GEOMETRY')
         CALL FTAssert(meshStateEquals(before), 'negative Jacobian: neither element is written')
!
!        ------------------------------------------------------------------
!        Mixed failure: element 1 has an infeasible mean (1.4) and element 2
!        has a negative Jacobian. Non-mean failure outranks INFEASIBLE_MEAN
!        so step retry cannot mask it.
!        ------------------------------------------------------------------
!
         CALL setStageState()
         CALL setConstantConcentration(1, 1.4_RP)
         CALL setConstantConcentration(2, 0.5_RP)
         fixtureMesh % elements(2) % geom % jacobian = -1.0_RP
         CALL saveMeshState(before)
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'mixed failure: configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 0, 0, result)
         CALL FTAssert(.NOT. result % success .AND. result % failed_element == 2 .AND. &
                       result % status == BP_STATUS_INVALID_GEOMETRY, &
                       'mixed failure: non-mean failure in element 2 outranks infeasible mean in element 1')
         CALL FTAssert(meshStateEquals(before), 'mixed failure: neither element is written')
!
!        ------------------------------------------------------------------
!        Valid stage: element 1 needs a contraction, element 2 is constant.
!        The expected concentrations come from the kernel itself, with the
!        transforms of the fixture nodes and the default options.
!        ------------------------------------------------------------------
!
         CALL setStageState()
         CALL setConstantConcentration(2, 0.5_RP)
         CALL saveMeshState(before)
         CALL init_bp_transform(0.5_RP*(NodalStorage(NDEG) % x + 1.0_RP), transforms(1), ok(1))
         CALL init_bp_transform(0.5_RP*(NodalStorage(0) % x + 1.0_RP), transforms(2), ok(2))
         CALL init_bp_transform(0.5_RP*(NodalStorage(0) % x + 1.0_RP), transforms(3), ok(3))
         kernelAgrees = ALL(ok)
         expected = 0.0_RP
         DO e = 1, NELEM
            CALL apply_bp_cell(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:), fixtureMesh % elements(e) % geom % jacobian, &
                               NodalStorage(NDEG) % w, NodalStorage(0) % w, NodalStorage(0) % w, transforms, options, &
                               cell, candidate)
            IF (cell % success .AND. ALLOCATED(candidate)) THEN
               expected(:,:,:,e) = candidate
            ELSE
               kernelAgrees = .FALSE.
            END IF
         END DO
         CALL configureLimiter(control, config, result)
         CALL FTAssert(result % success, 'valid stage: configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 0, 0, result)
         CALL FTAssert(result % success .AND. result % failed_element == 0, 'valid stage: stage accepted')
         CALL FTAssert(result % scaled == 1 .AND. result % unchanged == 1, &
                       'valid stage: element 1 contracted, the constant element 2 unchanged')
         token = result % token
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_COMMITTED, 'valid stage: commit accepted')
         CALL FTAssert(ANY(fixtureMesh % elements(1) % storage % QNS(IMC,:,:,:) /= before(IMC,:,:,:,1)), &
                       'valid stage: the concentration of element 1 is contracted')
         CALL FTAssert(MAXVAL(fixtureMesh % elements(1) % storage % QNS(IMC,:,:,:)) <= 1.0_RP + 1.0e-13_RP, &
                       'valid stage: the concentration of element 1 is not above 1')
         CALL FTAssert(otherComponentsEqual(before), 'valid stage: the other components are untouched')
         CALL FTAssert(ALL(fixtureMesh % elements(2) % storage % QNS(IMC,:,:,:) == 0.5_RP), &
                       'valid stage: the constant element is unchanged')
         DO e = 1, NELEM
            IF (ANY(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:) /= expected(:,:,:,e))) kernelAgrees = .FALSE.
         END DO
         CALL FTAssert(kernelAgrees, 'valid stage: the committed concentration equals a direct call of the kernel')
         CALL bp_destruct()
         CALL control % destruct()

      END SUBROUTINE testBPStageEvaluation
!
!////////////////////////////////////////////////////////////////////////
!
!     Refresh check after a commit. The time derivative of the solver
!     writes c, the mixture density and the chemical potential in one pass
!     from QNS(IMC); the fixture stands in for it. The limiter accepts the
!     refresh of the committed stage when c equals the committed
!     concentration, refuses a stale c and keeps the stage awaiting its
!     refresh, and accepts each committed stage once, only with its token,
!     on the configured mesh and storage layout.
!
      SUBROUTINE testBPRefreshAfterCommit
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE HexMeshClass          , ONLY: HexMesh
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
         TYPE(BPStageToken_t)    :: token, wrong
         TYPE(HexMesh)           :: emptyMesh
         LOGICAL                 :: cMatches, rhoMatches, muMatches
!
!        ---------------------------------------------
!        Setup: stage 1 evaluated, committed, refreshed
!        ---------------------------------------------
!
         CALL setupFixture()
         CALL setConstantConcentration(2, 0.5_RP)
         CALL makeControl(control, limiter = '.true.', verbose = '.true.')
         CALL configureLimiter(control, stageConfig(FIXTURE_DT), result)
         CALL FTAssert(result % success, 'configuration accepted')
         CALL bp_evaluate_all(fixtureMesh, 1, 1, result)
         CALL FTAssert(result % success, 'stage 1 evaluated')
         token = result % token
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success, 'stage 1 committed')
         CALL refreshAuxiliaryFields(fixtureMesh)
!
!        ------------------------------------------------------------------
!        The refreshed fields are those of the committed concentration: c,
!        the clamped mixture density and the chemical potential formed as
!        -1.5*eps*sigma*cDot plus the derivative of the free energy
!        ------------------------------------------------------------------
!
         CALL compareAuxiliaryFields(fixtureMesh, cMatches, rhoMatches, muMatches)
         CALL FTAssert(cMatches, 'refreshed c equals the committed concentration')
         CALL FTAssert(rhoMatches, 'refreshed density is the clamped mixture density of the committed concentration')
         CALL FTAssert(muMatches, 'refreshed chemical potential is that of the committed concentration')
!
!        -------------------------------------------------------------
!        A stale c is refused and the stage still awaits its refresh
!        -------------------------------------------------------------
!
         fixtureMesh % elements(2) % storage % c = fixtureMesh % elements(2) % storage % c + 0.1_RP
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(.NOT. result % success, 'stale concentration refused')
         CALL FTAssertEqual(BP_STAGE_INVALID_REFRESH, result % status, 'stale concentration: status INVALID_REFRESH')
         CALL FTAssert(INDEX(result % reason, 'stale concentration') > 0, 'stale concentration: reason')
         CALL bp_evaluate_all(fixtureMesh, 1, 2, result)
         CALL FTAssert(.NOT. result % success .AND. result % status == BP_STAGE_INVALID_STATE, &
                       'after a refused refresh check the stage still awaits its refresh')
!
!        -------------------------------------------------------
!        The corrected refresh is accepted, and only once
!        -------------------------------------------------------
!
         CALL refreshAuxiliaryFields(fixtureMesh)
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_REFRESHED, 'corrected refresh accepted')
         CALL FTAssert(result % consistency == 0.0_RP, 'consistency of the accepted refresh is 0')
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(.NOT. result % success .AND. result % status == BP_STAGE_INVALID_STATE, &
                       'second refresh check of the same stage refused')
!
!        ------------------------------------------------------------------
!        Stage 2: a refresh check on another mesh, with changed orders, with
!        shifted bounds of c or with the token of another stage is refused
!        and keeps the stage awaiting its refresh
!        ------------------------------------------------------------------
!
         CALL bp_evaluate_all(fixtureMesh, 1, 2, result)
         token = result % token
         CALL bp_commit_all(fixtureMesh, token, result)
         CALL FTAssert(result % success, 'stage 2 evaluated and committed')
         CALL refreshAuxiliaryFields(fixtureMesh)
         ALLOCATE(emptyMesh % elements(0))
         CALL bp_verify_refresh(emptyMesh, token, result)
         CALL FTAssert(.NOT. result % success .AND. result % status == BP_STAGE_INVALID_REFRESH, &
                       'refresh check of an empty mesh refused')
         fixtureMesh % elements(2) % Nxyz = [1, 0, 0]
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(.NOT. result % success .AND. result % status == BP_STAGE_INVALID_REFRESH, &
                       'refresh check with changed orders refused')
         fixtureMesh % elements(2) % Nxyz = [NDEG, 0, 0]
         CALL shiftConcentrationBounds(2, .TRUE.)
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(.NOT. result % success .AND. result % status == BP_STAGE_INVALID_REFRESH, &
                       'refresh check with shifted bounds of c refused')
         CALL shiftConcentrationBounds(2, .FALSE.)
         wrong = token
         wrong % stage = 3
         CALL bp_verify_refresh(fixtureMesh, wrong, result)
         CALL FTAssert(.NOT. result % success .AND. result % status == BP_STAGE_INVALID_STATE, &
                       'refresh check with the token of another stage refused')
         CALL bp_evaluate_all(fixtureMesh, 1, 3, result)
         CALL FTAssert(.NOT. result % success, 'the refused refresh checks keep the stage awaiting its refresh')
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(result % success .AND. result % status == BP_STAGE_REFRESHED, &
                       'refresh check with the token of the committed stage accepted')
         CALL bp_verify_refresh(fixtureMesh, token, result)
         CALL FTAssert(.NOT. result % success, 'second refresh check of stage 2 refused')
         CALL bp_destruct()
         CALL control % destruct()

      END SUBROUTINE testBPRefreshAfterCommit
!
!////////////////////////////////////////////////////////////////////////
!
!
!////////////////////////////////////////////////////////////////////////
!
!     Records and names. The record of a refused configuration or step size
!     and the record of a refused stage are those bp_require_success prints
!     before it stops the run. Every status code of the stage interface has
!     its word, the codes lie above the kernel codes, and a kernel code
!     keeps the kernel's word. The failure records write reals with the edit
!     descriptor ES26.17E3, which reads back the nodes, weights,
!     concentration and Jacobian of the fixture unchanged.
!
      SUBROUTINE testBPRecordsAndNames
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE FTValueDictionaryClass  , ONLY: FTValueDictionary
         USE NodalStorageClass       , ONLY: NodalStorage
         USE BoundPreservingBernstein, ONLY: bp_status_name, &
                                             BP_STATUS_INVALID_INPUT, BP_STATUS_INVALID_GEOMETRY, &
                                             BP_STATUS_UNRELIABLE_TRANSFORM, BP_STATUS_INFEASIBLE_MEAN, &
                                             BP_STATUS_UNCERTIFIED, BP_STATUS_UNCERTIFIED_AFTER_SCALING, &
                                             BP_STATUS_PASS_UNCHANGED, BP_STATUS_PASS_SCALED, BP_STATUS_NODAL_UNCHANGED, &
                                             BP_STATUS_NODAL_SCALED, BP_STATUS_NODAL_VIOLATED, &
                                             BP_STATUS_NODAL_FAILED_AFTER_SCALING
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         INTEGER, PARAMETER :: STAGE_CODES(16) = [BP_STAGE_INVALID_STATE, BP_STAGE_INVALID_CONFIG, BP_STAGE_UNSUPPORTED_BUILD, &
                                                  BP_STAGE_INVALID_MESH, BP_STAGE_INVALID_TRANSFORM, BP_STAGE_ALLOCATION_FAILED, &
                                                  BP_STAGE_DIAGNOSTIC_FAILURE, BP_STAGE_READY, BP_STAGE_DISABLED, &
                                                  BP_STAGE_VALID_STEP, BP_STAGE_INVALID_STEP, BP_STAGE_PASS, &
                                                  BP_STAGE_INVALID_RESULT, BP_STAGE_COMMITTED, BP_STAGE_REFRESHED, &
                                                  BP_STAGE_INVALID_REFRESH]
         CHARACTER(LEN=18), PARAMETER :: STAGE_WORDS(16) = [CHARACTER(LEN=18) :: 'INVALID_STATE', 'INVALID_CONFIG', &
                                                  'UNSUPPORTED_BUILD', 'INVALID_MESH', 'INVALID_TRANSFORM', 'ALLOCATION_FAILED', &
                                                  'DIAGNOSTIC_FAILURE', 'READY', 'DISABLED', 'VALID_STEP', 'INVALID_STEP', 'PASS', &
                                                  'INVALID_RESULT', 'COMMITTED', 'REFRESHED', 'INVALID_REFRESH']
         INTEGER, PARAMETER :: KERNEL_CODES(12) = [BP_STATUS_INVALID_INPUT, BP_STATUS_INVALID_GEOMETRY, &
                                                   BP_STATUS_UNRELIABLE_TRANSFORM, BP_STATUS_INFEASIBLE_MEAN, &
                                                   BP_STATUS_UNCERTIFIED, BP_STATUS_UNCERTIFIED_AFTER_SCALING, &
                                                   BP_STATUS_PASS_UNCHANGED, BP_STATUS_PASS_SCALED, BP_STATUS_NODAL_UNCHANGED, &
                                                   BP_STATUS_NODAL_SCALED, BP_STATUS_NODAL_VIOLATED, &
                                                   BP_STATUS_NODAL_FAILED_AFTER_SCALING]
         TYPE(FTValueDictionary)       :: control
         TYPE(BPStageConfig_t)         :: config
         TYPE(BPStageResult_t)         :: result
         CHARACTER(LEN=:), ALLOCATABLE :: line
         LOGICAL                       :: distinct, delegated
         INTEGER                       :: i, j, k
!
!        -----
!        Setup
!        -----
!
         CALL setupFixture()
         config = stageConfig(FIXTURE_DT)
!
!        -------------------------------------------
!        Record of a refused configuration
!        -------------------------------------------
!
         CALL makeControl(control, limiter = 'perhaps')
         CALL configureLimiter(control, config, result)
         line = bp_stage_record(result, 'BP_CONFIG')
         CALL FTAssertEqual('BP_CONFIG rejected status=INVALID_CONFIG reason=invalid logical key=multiphase bp limiter: '// &
                            'write .true. or .false.', TRIM(line), 'record of a refused configuration')
!
!        -------------------------------------------
!        Record of a refused step size
!        -------------------------------------------
!
         CALL setControlKey(control, 'multiphase bp limiter', '.true.')
         CALL configureLimiter(control, config, result)
         CALL bp_validate_step(2.0_RP*FIXTURE_DT, .FALSE., .FALSE., .FALSE., result)
         line = bp_stage_record(result, 'BP_CONFIG')
         CALL FTAssertEqual('BP_CONFIG rejected status=INVALID_STEP reason=timestep must be positive and no larger than '// &
                            'configured dt', TRIM(line), 'record of a refused step size')
!
!        -----------------------------------------------------------------
!        Record of a stage refused by the kernel: the mean 1.4 of element 2
!        at iteration 4, stage 2. The evaluation prints the BP_STAGE record
!        and the failure records of the element.
!        -----------------------------------------------------------------
!
         CALL setConstantConcentration(2, 1.4_RP)
         CALL bp_evaluate_all(fixtureMesh, 4, 2, result)
         line = bp_stage_record(result, 'BP_FAILURE')
         CALL FTAssertEqual('BP_FAILURE iter=4 stage=2 element=2 status=INFEASIBLE_MEAN reason=INFEASIBLE_MEAN: '// &
                            'MEAN_OUTSIDE_UNCERTAINTY_BAND', TRIM(line), 'record of a stage refused for its element mean')
!
!        ---------------------------------------------------------------
!        Record of a refusal the step retry does not handle
!        ---------------------------------------------------------------
!
         result = BPStageResult_t()
         result % status         = BP_STATUS_UNRELIABLE_TRANSFORM
         result % reason         = 'intentional non-retryable stage failure'
         result % failed_element = 2
         result % token          = BPStageToken_t(7, 2)
         line = bp_stage_record(result, 'BP_FAILURE')
         CALL FTAssertEqual('BP_FAILURE iter=7 stage=2 element=2 status=UNRELIABLE_TRANSFORM reason=intentional '// &
                            'non-retryable stage failure', TRIM(line), 'record of a stage refused with UNRELIABLE_TRANSFORM')
!
!        ----------------------------------------
!        Words of the status codes
!        ----------------------------------------
!
         DO k = 1, SIZE(STAGE_CODES)
            CALL FTAssertEqual(TRIM(STAGE_WORDS(k)), bp_stage_status_name(STAGE_CODES(k)), &
                               'word of the stage status '//TRIM(STAGE_WORDS(k)))
         END DO
         distinct = .TRUE.
         DO i = 1, SIZE(STAGE_CODES)
            DO j = i + 1, SIZE(STAGE_CODES)
               IF (STAGE_CODES(i) == STAGE_CODES(j)) distinct = .FALSE.
            END DO
         END DO
         CALL FTAssert(distinct, 'the stage status codes are distinct')
         CALL FTAssert(MINVAL(STAGE_CODES) > MAXVAL(KERNEL_CODES), 'the stage status codes lie above the kernel status codes')
         delegated = .TRUE.
         DO k = 1, SIZE(KERNEL_CODES)
            IF (bp_stage_status_name(KERNEL_CODES(k)) /= bp_status_name(KERNEL_CODES(k))) delegated = .FALSE.
         END DO
         CALL FTAssert(delegated, 'a kernel status code keeps the word of the kernel')
         CALL FTAssertEqual('UNKNOWN', bp_stage_status_name(0), 'word of an unknown status code')
!
!        ---------------------------------------------------------
!        ES26.17E3 reads back the values of the failure records
!        ---------------------------------------------------------
!
         CALL FTAssert(roundTripsES26([0.5_RP*(NodalStorage(NDEG) % x + 1.0_RP), 0.5_RP*(NodalStorage(0) % x + 1.0_RP)]), &
                       'ES26.17E3 reads back the nodes on [0,1]')
         CALL FTAssert(roundTripsES26([NodalStorage(NDEG) % w, NodalStorage(0) % w]), 'ES26.17E3 reads back the quadrature weights')
         CALL FTAssert(roundTripsES26([1.4_RP]), 'ES26.17E3 reads back the concentration 1.4')
         CALL FTAssert(roundTripsES26([fixtureMesh % elements(2) % geom % jacobian(0,0,0)]), 'ES26.17E3 reads back the Jacobian')
         CALL bp_destruct()
         CALL control % destruct()

      END SUBROUTINE testBPRecordsAndNames
!
!////////////////////////////////////////////////////////////////////////
!
!     TakeSSPRK33Step without a configured limiter is the SSPRK33 step: four
!     time-derivative calls at the times of the three stages and of the end
!     of the step, the first stage sees the initial state, the update equals
!     an independently written SSPRK33 step, G_NS keeps the initial state
!     and dt is not changed. The step calls no procedure of the limiter, so
!     the limiter stays unconstructed and a configuration after the step is
!     accepted.
!
      SUBROUTINE testBPStepWithoutLimiter
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE HexMeshClass          , ONLY: HexMesh
         USE ParticlesClass        , ONLY: Particles_t
         USE PhysicsStorage        , ONLY: NCONS
         USE ExplicitMethods       , ONLY: TakeSSPRK33Step, Enable_CTD_AFTER_STEPS
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         REAL(KIND=RP), PARAMETER :: RK_A(3) = [1.0_RP, 3.0_RP/4.0_RP, 1.0_RP/3.0_RP]
         REAL(KIND=RP), PARAMETER :: RK_B(3) = [0.0_RP, 1.0_RP/4.0_RP, 2.0_RP/3.0_RP]
         REAL(KIND=RP), PARAMETER :: RK_C(3) = [1.0_RP, 1.0_RP/4.0_RP, 2.0_RP/3.0_RP]
         REAL(KIND=RP), PARAMETER :: RK_D(3) = [0.0_RP, 1.0_RP, 0.5_RP]
         TYPE(HexMesh)           :: mesh
         TYPE(Particles_t)       :: particles
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
         REAL(KIND=RP)           :: initial(NCONS,0:1,NELEM), expected(NCONS,0:1,NELEM), q(NCONS), g(NCONS)
         REAL(KIND=RP)           :: t, dt, deviation
         LOGICAL                 :: startKept
         INTEGER                 :: e, i, k
!
!        -----------------------------------------------------------
!        Two elements of two nodes, a state that depends on both,
!        and a time derivative set apart from it
!        -----------------------------------------------------------
!
         CALL bp_destruct()
         CALL FTAssert(.NOT. bp_enabled, 'no limiter configured before the step')
         ALLOCATE(mesh % elements(NELEM))
         mesh % no_of_elements = NELEM
         DO e = 1, NELEM
            ALLOCATE(mesh % elements(e) % storage)
            ALLOCATE(mesh % elements(e) % storage % Q(NCONS,0:1,0:0,0:0))
            ALLOCATE(mesh % elements(e) % storage % QDot(NCONS,0:1,0:0,0:0))
            ALLOCATE(mesh % elements(e) % storage % G_NS(NCONS,0:1,0:0,0:0))
            DO i = 0, 1
               DO k = 1, NCONS
                  mesh % elements(e) % storage % Q(k,i,0,0) = 0.1_RP*(k+1) + 0.1_RP*e + 0.03_RP*i
               END DO
            END DO
            mesh % elements(e) % storage % QDot = -77.0_RP
            mesh % elements(e) % storage % G_NS = -88.0_RP
            initial(:,:,e) = mesh % elements(e) % storage % Q(:,:,0,0)
         END DO
!
!        --------------------------------------------------
!        The SSPRK33 step written out with the same right-
!        hand side, from t = 2 with dt = 0.25
!        --------------------------------------------------
!
         DO e = 1, NELEM
            DO i = 0, 1
               g = initial(:,i,e)
               q = g
               DO k = 1, 3
                  q = RK_A(k)*g + RK_B(k)*q + RK_C(k)*0.25_RP*wiringRhs(q, 2.0_RP + RK_D(k)*0.25_RP)
               END DO
               expected(:,i,e) = q
            END DO
         END DO
!
!        ---------------
!        The step itself
!        ---------------
!
         CALL Enable_CTD_AFTER_STEPS()
         CALL resetWiringRecord()
         t  = 2.0_RP
         dt = 0.25_RP
         CALL TakeSSPRK33Step(mesh, particles, t, dt, wiringTimeDerivative, iter = 7)
         CALL FTAssertEqual(4, wiringCalls, 'four time-derivative calls: three stages and the end of the step')
         CALL FTAssert(ALL(wiringTimes(1:4) == [2.0_RP, 2.25_RP, 2.125_RP, 2.25_RP]), 'times of the four calls')
         CALL FTAssert(ALL(wiringStates(:,:,:,1) == initial), 'the first stage sees the initial state')
         deviation = 0.0_RP
         startKept = .TRUE.
         DO e = 1, NELEM
            deviation = MAX(deviation, MAXVAL(ABS(mesh % elements(e) % storage % Q(:,:,0,0) - expected(:,:,e))))
            IF (ANY(mesh % elements(e) % storage % G_NS(:,:,0,0) /= initial(:,:,e))) startKept = .FALSE.
         END DO
         CALL FTAssert(deviation <= 1.0e-14_RP, 'the update equals the SSPRK33 step written out, within 1e-14')
         CALL FTAssert(startKept, 'G_NS keeps the initial state')
         CALL FTAssert(dt == 0.25_RP, 'the step returns dt unchanged')
!
!        ---------------------------------------------------------------
!        The limiter was not called: it is still unconstructed and a
!        configuration after the step is accepted
!        ---------------------------------------------------------------
!
         CALL bp_evaluate_all(mesh, 7, 1, result)
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, 'after the step the limiter is still unconstructed')
         CALL setupFixture()
         CALL makeControl(control, limiter = '.true.')
         CALL configureLimiter(control, stageConfig(FIXTURE_DT), result)
         CALL FTAssert(result % success .AND. bp_enabled, 'the first configuration after the step is accepted')
         CALL bp_destruct()
         CALL control % destruct()
         DO e = 1, NELEM
            DEALLOCATE(mesh % elements(e) % storage % Q, mesh % elements(e) % storage % QDot, &
                       mesh % elements(e) % storage % G_NS)
            NULLIFY(mesh % elements(e) % storage % Q, mesh % elements(e) % storage % QDot)
            DEALLOCATE(mesh % elements(e) % storage)
         END DO
         DEALLOCATE(mesh % elements)

      END SUBROUTINE testBPStepWithoutLimiter
!
!////////////////////////////////////////////////////////////////////////
!
!     TakeRK3Step without a configured limiter is the Williamson step: four
!     time-derivative calls at the times of the three stages and of the end
!     of the step, the first stage sees the initial state, the update and
!     the accumulator G_NS equal an independently written Williamson step,
!     the final G_NS is the accumulator rather than the initial state, and
!     dt is not changed. The step calls no procedure of the limiter, so the
!     limiter stays unconstructed and a configuration after the step is
!     accepted.
!
      SUBROUTINE testBPRK3StepWithoutLimiter
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE HexMeshClass          , ONLY: HexMesh
         USE ParticlesClass        , ONLY: Particles_t
         USE PhysicsStorage        , ONLY: NCONS
         USE ExplicitMethods       , ONLY: TakeRK3Step, Enable_CTD_AFTER_STEPS
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         REAL(KIND=RP), PARAMETER :: RK_A(3) = [0.0_RP, -5.0_RP/9.0_RP, -153.0_RP/128.0_RP]
         REAL(KIND=RP), PARAMETER :: RK_B(3) = [0.0_RP, 1.0_RP/3.0_RP, 3.0_RP/4.0_RP]
         REAL(KIND=RP), PARAMETER :: RK_C(3) = [1.0_RP/3.0_RP, 15.0_RP/16.0_RP, 8.0_RP/15.0_RP]
         TYPE(HexMesh)           :: mesh
         TYPE(Particles_t)       :: particles
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
         REAL(KIND=RP)           :: initial(NCONS,0:1,NELEM), accumulator(NCONS,0:1,NELEM)
         REAL(KIND=RP)           :: expected(NCONS,0:1,NELEM), gStart(NCONS,0:1,NELEM)
         REAL(KIND=RP)           :: q(NCONS), g(NCONS), t, dt, deviation, accumulatorDeviation
         LOGICAL                 :: gnsIsAccumulator
         INTEGER                 :: e, i, k
!
!        -----------------------------------------------------------
!        Two elements of two nodes, a state that depends on both,
!        a time derivative set apart from it and a G_NS that is
!        neither zero nor the state
!        -----------------------------------------------------------
!
         CALL bp_destruct()
         CALL FTAssert(.NOT. bp_enabled, 'no limiter configured before the step')
         ALLOCATE(mesh % elements(NELEM))
         mesh % no_of_elements = NELEM
         DO e = 1, NELEM
            ALLOCATE(mesh % elements(e) % storage)
            ALLOCATE(mesh % elements(e) % storage % Q(NCONS,0:1,0:0,0:0))
            ALLOCATE(mesh % elements(e) % storage % QDot(NCONS,0:1,0:0,0:0))
            ALLOCATE(mesh % elements(e) % storage % G_NS(NCONS,0:1,0:0,0:0))
            DO i = 0, 1
               DO k = 1, NCONS
                  mesh % elements(e) % storage % Q(k,i,0,0) = 0.1_RP*(k+1) + 0.1_RP*e + 0.03_RP*i
               END DO
            END DO
            mesh % elements(e) % storage % QDot = -77.0_RP
            mesh % elements(e) % storage % G_NS = -88.0_RP
            initial(:,:,e) = mesh % elements(e) % storage % Q(:,:,0,0)
            gStart(:,:,e)  = mesh % elements(e) % storage % G_NS(:,:,0,0)
         END DO
!
!        ---------------------------------------------------------------
!        The Williamson step written out with the same right-hand side,
!        from t = 2 with dt = 0.25: G_NS accumulates the derivative and
!        Q is updated with the accumulated value
!        ---------------------------------------------------------------
!
         DO e = 1, NELEM
            DO i = 0, 1
               q = initial(:,i,e)
               g = gStart(:,i,e)
               DO k = 1, 3
                  g = RK_A(k)*g + wiringRhs(q, 2.0_RP + RK_B(k)*0.25_RP)
                  q = q + RK_C(k)*0.25_RP*g
               END DO
               expected(:,i,e)    = q
               accumulator(:,i,e) = g
            END DO
         END DO
!
!        ---------------
!        The step itself
!        ---------------
!
         CALL Enable_CTD_AFTER_STEPS()
         CALL resetWiringRecord()
         t  = 2.0_RP
         dt = 0.25_RP
         CALL TakeRK3Step(mesh, particles, t, dt, wiringTimeDerivative, iter = 7)
         CALL FTAssertEqual(4, wiringCalls, 'four time-derivative calls: three stages and the end of the step')
         CALL FTAssert(ALL(wiringTimes(1:4) == [2.0_RP, 2.0_RP + RK_B(2)*0.25_RP, 2.0_RP + RK_B(3)*0.25_RP, 2.25_RP]), &
                       'times of the four calls: t, t+dt/3, t+3dt/4 and t+dt')
         CALL FTAssert(ALL(wiringStates(:,:,:,1) == initial), 'the first stage sees the initial state')
         deviation = 0.0_RP
         accumulatorDeviation = 0.0_RP
         gnsIsAccumulator = .FALSE.
         DO e = 1, NELEM
            deviation = MAX(deviation, MAXVAL(ABS(mesh % elements(e) % storage % Q(:,:,0,0) - expected(:,:,e))))
            accumulatorDeviation = MAX(accumulatorDeviation, &
                                       MAXVAL(ABS(mesh % elements(e) % storage % G_NS(:,:,0,0) - accumulator(:,:,e))))
            IF (ANY(mesh % elements(e) % storage % G_NS(:,:,0,0) /= initial(:,:,e))) gnsIsAccumulator = .TRUE.
         END DO
         CALL FTAssert(deviation <= 1.0e-14_RP, 'the update equals the Williamson step written out, within 1e-14')
         CALL FTAssert(accumulatorDeviation <= 1.0e-14_RP, &
                       'G_NS equals the accumulator of the Williamson step written out, within 1e-14')
         CALL FTAssert(gnsIsAccumulator, 'the final G_NS is the accumulator, not the initial state')
         CALL FTAssert(dt == 0.25_RP, 'the step returns dt unchanged')
!
!        ---------------------------------------------------------------
!        The limiter was not called: it is still unconstructed and a
!        configuration after the step is accepted
!        ---------------------------------------------------------------
!
         CALL bp_evaluate_all(mesh, 7, 1, result)
         CALL FTAssertEqual(BP_STAGE_INVALID_STATE, result % status, 'after the step the limiter is still unconstructed')
         CALL setupFixture()
         CALL makeControl(control, limiter = '.true.')
         CALL configureLimiter(control, stageConfig(FIXTURE_DT), result)
         CALL FTAssert(result % success .AND. bp_enabled, 'the first configuration after the step is accepted')
         CALL bp_destruct()
         CALL control % destruct()
         DO e = 1, NELEM
            DEALLOCATE(mesh % elements(e) % storage % Q, mesh % elements(e) % storage % QDot, &
                       mesh % elements(e) % storage % G_NS)
            NULLIFY(mesh % elements(e) % storage % Q, mesh % elements(e) % storage % QDot)
            DEALLOCATE(mesh % elements(e) % storage)
         END DO
         DEALLOCATE(mesh % elements)

      END SUBROUTINE testBPRK3StepWithoutLimiter
!
!////////////////////////////////////////////////////////////////////////
!
!     TakeSSPRK33Step with the limiter, a step accepted at the first try.
!     The time derivative is zero and the concentration of both elements is
!     [0, 1.2, 0] (mean 0.8, middle node above 1), so the limiter contracts
!     both elements at each of the three stages. The step is compared with
!     the same step without the limiter: only the concentration differs,
!     it is inside [0,1] with the element means kept, and the refresh at
!     the end of the step was computed from the committed state. The step
!     table has one row for the step.
!
      SUBROUTINE testBPAcceptedStep
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE ParticlesClass        , ONLY: Particles_t
         USE PhysicsStorage        , ONLY: IMC, NCONS
         USE ExplicitMethods       , ONLY: TakeSSPRK33Step, Enable_CTD_AFTER_STEPS
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         CHARACTER(LEN=*), PARAMETER :: TABLE = './build/BPAcceptedStep.bplimiter'
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
         TYPE(Particles_t)       :: particles
         REAL(KIND=RP)           :: unlimited(NCONS,0:NDEG,0:0,0:0,NELEM), entryMean(NELEM)
         REAL(KIND=RP)           :: column(MAX_ROWS), other(MAX_ROWS), t, dt
         LOGICAL                 :: bounded, meanKept, cChanged, othersKept, startKept, cMatches, rhoMatches, muMatches, tableOk
         INTEGER                 :: e, v, nRows, nOther
!
!        -------------------------------------------------
!        Reference: the same step without the limiter
!        -------------------------------------------------
!
         CALL requireBuildDirectory('testBPAcceptedStep')
         CALL setupFixture()
         CALL Enable_CTD_AFTER_STEPS()
         CALL bp_destruct()
         CALL setStepState()
         CALL resetStepRecord(0, 0.0_RP)
         t  = 0.0_RP
         dt = STEP_DT
         CALL TakeSSPRK33Step(fixtureMesh, particles, t, dt, stepTimeDerivative, iter = 7)
         CALL saveMeshState(unlimited)
!
!        -------------------------
!        The step with the limiter
!        -------------------------
!
         CALL makeControl(control, limiter = '.true.', verbose = '.true.', solutionFile = './build/BPAcceptedStep.hsol')
         CALL configureLimiter(control, stageConfig(STEP_DT), result)
         CALL FTAssert(result % success .AND. bp_enabled, 'configuration accepted')
         CALL setStepState()
         DO e = 1, NELEM
            entryMean(e) = elementMean(fixtureMesh, e)
         END DO
         CALL resetStepRecord(0, 0.0_RP)
         dt = STEP_DT
         CALL TakeSSPRK33Step(fixtureMesh, particles, t, dt, stepTimeDerivative, iter = 7)
         CALL FTAssertEqual(4, ctdCalls, 'four time-derivative calls: three stages and the end of the step')
         CALL FTAssert(ALL(ctdTimes(1:4) == [0.0_RP, 0.25_RP, 0.125_RP, 0.25_RP]), 'times of the four calls')
         CALL FTAssert(dt == STEP_DT, 'the accepted step returns dt unchanged')
         bounded    = .TRUE.
         meanKept   = .TRUE.
         cChanged   = .TRUE.
         othersKept = .TRUE.
         startKept  = .TRUE.
         DO e = 1, NELEM
            IF (MAXVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) > 1.0_RP + 1.0e-13_RP .OR. &
                MINVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) < -1.0e-13_RP) bounded = .FALSE.
            IF (ABS(elementMean(fixtureMesh, e) - entryMean(e)) > 1.0e-13_RP) meanKept = .FALSE.
            IF (ALL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:) == unlimited(IMC,:,:,:,e))) cChanged = .FALSE.
            DO v = 1, NCONS
               IF (v == IMC) CYCLE
               IF (ANY(fixtureMesh % elements(e) % storage % QNS(v,:,:,:) /= unlimited(v,:,:,:,e))) othersKept = .FALSE.
            END DO
            IF (ANY(fixtureMesh % elements(e) % storage % G_NS /= entryState(:,:,:,:,e))) startKept = .FALSE.
         END DO
         CALL FTAssert(bounded, 'the concentration is inside [0,1] within 1e-13')
         CALL FTAssert(meanKept, 'the element means are kept within 1e-13')
         CALL FTAssert(cChanged, 'the concentration differs from the step without the limiter')
         CALL FTAssert(othersKept, 'the other components equal the step without the limiter bitwise')
         CALL FTAssert(startKept, 'G_NS keeps the state at the start of the step')
         CALL compareAuxiliaryFields(fixtureMesh, cMatches, rhoMatches, muMatches)
         CALL FTAssert(cMatches, 'end of the step: refreshed c equals the committed concentration')
         CALL FTAssert(rhoMatches, 'end of the step: refreshed density is that of the committed concentration')
         CALL FTAssert(muMatches, 'end of the step: refreshed chemical potential is that of the committed concentration')
!
!        ------------------------------------------------------------------
!        One row of the step table, read by column name after bp_finalize
!        has closed the table
!        ------------------------------------------------------------------
!
         CALL bp_finalize()
         CALL bp_destruct()
         CALL stepTableColumn(TABLE, 'Iteration', column, nRows)
         CALL FTAssertEqual(1, nRows, 'step table: one row')
         tableOk = .FALSE.
         IF (nRows >= 1) tableOk = (column(1) == 7.0_RP)
         CALL FTAssert(tableOk, 'step table: iteration 7')
         CALL stepTableColumn(TABLE, 'Time', column, nRows)
         CALL stepTableColumn(TABLE, 'dt', other, nOther)
         tableOk = .FALSE.
         IF (nRows == 1 .AND. nOther == 1) tableOk = (column(1) == 0.25_RP .AND. other(1) == 0.25_RP)
         CALL FTAssert(tableOk, 'step table: time and dt of the step')
         CALL stepTableColumn(TABLE, 'scaled-cell-stages', column, nRows)
         tableOk = .FALSE.
         IF (nRows == 1) tableOk = (column(1) == 6.0_RP)
         CALL FTAssert(tableOk, 'step table: both elements contracted at each of the three stages')
         CALL stepTableColumn(TABLE, 'min-c-node', column, nRows)
         CALL stepTableColumn(TABLE, 'max-c-node', other, nOther)
         tableOk = .FALSE.
         IF (nRows == 1 .AND. nOther == 1) tableOk = (column(1) >= -1.0e-13_RP .AND. other(1) <= 1.0_RP + 1.0e-13_RP)
         CALL FTAssert(tableOk, 'step table: nodal concentration inside [0,1] within 1e-13')
         CALL stepTableColumn(TABLE, 'max-integral-ratio', column, nRows)
         CALL stepTableColumn(TABLE, 'max-coefficient-ratio', other, nOther)
         tableOk = .FALSE.
         IF (nRows == 1 .AND. nOther == 1) tableOk = (column(1) <= 1.0_RP .AND. other(1) <= 1.0_RP)
         CALL FTAssert(tableOk, 'step table: integral and coefficient ratios at most 1')
         CALL control % destruct()

      END SUBROUTINE testBPAcceptedStep
!
!////////////////////////////////////////////////////////////////////////
!
!     TakeRK3Step with the limiter, a step accepted at the first try. The
!     time derivative is zero and the concentration of both elements is
!     [0, 1.2, 0] (mean 0.8, middle node above 1), so the limiter contracts
!     both elements at the first stage and evaluates the committed state at
!     the other stages. Only the concentration is written: the other
!     components keep the values at the start of the step bitwise and the
!     final G_NS is the zero accumulator, not the state at the start of the
!     step. The refresh at the end of the step was computed from the
!     committed state, and the step table has one row for the step.
!
      SUBROUTINE testBPRK3AcceptedStep
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE ParticlesClass        , ONLY: Particles_t
         USE PhysicsStorage        , ONLY: IMC
         USE ExplicitMethods       , ONLY: TakeRK3Step, Enable_CTD_AFTER_STEPS
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         CHARACTER(LEN=*), PARAMETER :: TABLE = './build/BPRK3AcceptedStep.bplimiter'
         REAL(KIND=RP), PARAMETER :: RK_B(3) = [0.0_RP, 1.0_RP/3.0_RP, 3.0_RP/4.0_RP]
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
         TYPE(Particles_t)       :: particles
         REAL(KIND=RP)           :: entryMean(NELEM)
         REAL(KIND=RP)           :: column(MAX_ROWS), other(MAX_ROWS), t, dt
         LOGICAL                 :: bounded, meanKept, gnsZero, cMatches, rhoMatches, muMatches, tableOk
         INTEGER                 :: e, nRows, nOther
!
!        -----
!        Setup
!        -----
!
         CALL requireBuildDirectory('testBPRK3AcceptedStep')
         CALL setupFixture()
         CALL Enable_CTD_AFTER_STEPS()
         CALL makeControl(control, limiter = '.true.', verbose = '.true.', solutionFile = './build/BPRK3AcceptedStep.hsol')
         CALL configureLimiter(control, stageConfig(STEP_DT, 'rk3'), result)
         CALL FTAssert(result % success .AND. bp_enabled, 'RK3 configuration accepted')
!
!        -------------------------
!        The step with the limiter
!        -------------------------
!
         CALL setStepState()
         DO e = 1, NELEM
            entryMean(e) = elementMean(fixtureMesh, e)
         END DO
         CALL resetStepRecord(0, 0.0_RP)
         t  = 0.0_RP
         dt = STEP_DT
         CALL TakeRK3Step(fixtureMesh, particles, t, dt, stepTimeDerivative, iter = 7)
         CALL FTAssertEqual(4, ctdCalls, 'four time-derivative calls: three stages and the end of the step')
         CALL FTAssert(ALL(ctdTimes(1:4) == [0.0_RP, RK_B(2)*STEP_DT, RK_B(3)*STEP_DT, STEP_DT]), &
                       'times of the four calls: t, t+dt/3, t+3dt/4 and t+dt')
         CALL FTAssert(dt == STEP_DT, 'the accepted step returns dt unchanged')
         CALL FTAssertEqual(1, bp_step_attempt(), 'the accepted step was taken at attempt 1')
         bounded  = .TRUE.
         meanKept = .TRUE.
         gnsZero  = .TRUE.
         DO e = 1, NELEM
            IF (MAXVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) > 1.0_RP + 1.0e-13_RP .OR. &
                MINVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) < -1.0e-13_RP) bounded = .FALSE.
            IF (ABS(elementMean(fixtureMesh, e) - entryMean(e)) > 1.0e-13_RP) meanKept = .FALSE.
            IF (ANY(fixtureMesh % elements(e) % storage % G_NS /= 0.0_RP)) gnsZero = .FALSE.
         END DO
         CALL FTAssert(bounded, 'the concentration is inside [0,1] within 1e-13')
         CALL FTAssert(meanKept, 'the element means are kept within 1e-13')
         CALL FTAssert(otherComponentsEqual(entryState), 'only the concentration is written: the other components are unchanged')
         CALL FTAssert(gnsZero, 'the final G_NS is the zero accumulator, not the state at the start of the step')
         CALL compareAuxiliaryFields(fixtureMesh, cMatches, rhoMatches, muMatches)
         CALL FTAssert(cMatches, 'end of the step: refreshed c equals the committed concentration')
         CALL FTAssert(rhoMatches, 'end of the step: refreshed density is that of the committed concentration')
         CALL FTAssert(muMatches, 'end of the step: refreshed chemical potential is that of the committed concentration')
!
!        ------------------------------------------------------------------
!        One row of the step table, read by column name after bp_finalize
!        has closed the table
!        ------------------------------------------------------------------
!
         CALL bp_finalize()
         CALL bp_destruct()
         CALL stepTableColumn(TABLE, 'Iteration', column, nRows)
         CALL FTAssertEqual(1, nRows, 'step table: one row')
         tableOk = .FALSE.
         IF (nRows >= 1) tableOk = (column(1) == 7.0_RP)
         CALL FTAssert(tableOk, 'step table: iteration 7')
         CALL stepTableColumn(TABLE, 'Time', column, nRows)
         CALL stepTableColumn(TABLE, 'dt', other, nOther)
         tableOk = .FALSE.
         IF (nRows == 1 .AND. nOther == 1) tableOk = (column(1) == STEP_DT .AND. other(1) == STEP_DT)
         CALL FTAssert(tableOk, 'step table: time and dt of the step')
         CALL stepTableColumn(TABLE, 'attempts', column, nRows)
         tableOk = .FALSE.
         IF (nRows == 1) tableOk = (column(1) == 1.0_RP)
         CALL FTAssert(tableOk, 'step table: one attempt')
         CALL stepTableColumn(TABLE, 'rejected-total', column, nRows)
         tableOk = .FALSE.
         IF (nRows == 1) tableOk = (column(1) == 0.0_RP)
         CALL FTAssert(tableOk, 'step table: no rejected attempt')
         CALL stepTableColumn(TABLE, 'min-c-node', column, nRows)
         CALL stepTableColumn(TABLE, 'max-c-node', other, nOther)
         tableOk = .FALSE.
         IF (nRows == 1 .AND. nOther == 1) tableOk = (column(1) >= -1.0e-13_RP .AND. other(1) <= 1.0_RP + 1.0e-13_RP)
         CALL FTAssert(tableOk, 'step table: nodal concentration inside [0,1] within 1e-13')
         CALL control % destruct()

      END SUBROUTINE testBPRK3AcceptedStep
!
!////////////////////////////////////////////////////////////////////////
!
!     Step retry policy of bp_reduce_step. It is off after a destruct. With
!     the retry on, only a failed result with INFEASIBLE_MEAN is retried:
!     dt is halved in place and the rejection counted, while dt stays at or
!     above the floor (by default 1e-6 times the dt of the first step).
!     UNRELIABLE_TRANSFORM, like every other kernel refusal, is not
!     retried.
!
      SUBROUTINE testBPStepRetryPolicy
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE BoundPreservingBernstein, ONLY: BP_STATUS_INFEASIBLE_MEAN, BP_STATUS_INVALID_GEOMETRY, BP_STATUS_UNRELIABLE_TRANSFORM
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         IMPLICIT NONE
         TYPE(BPStageResult_t) :: rejection
         REAL(KIND=RP)         :: dt
         LOGICAL               :: again
!
!        ---------------------------
!        Off after a destruct
!        ---------------------------
!
         CALL bp_destruct()
         CALL FTAssert(.NOT. bp_enabled .AND. .NOT. bp_retry_enabled .AND. bp_rejected_steps == 0, &
                       'after a destruct the retry is off and no rejection is counted')
         rejection = BPStageResult_t()
         rejection % status = BP_STATUS_INFEASIBLE_MEAN
         dt = 0.25_RP
         again = bp_reduce_step(dt, rejection)
         CALL FTAssert(.NOT. again .AND. dt == 0.25_RP .AND. bp_rejected_steps == 0, 'no retry while the retry is off')
!
!        -----------------------------------------------
!        Retry on: the default floor, then the floor 1/2
!        -----------------------------------------------
!
         CALL bp_set_retry_policy(.TRUE., 0.25_RP)
         CALL FTAssert(bp_retry_enabled .AND. bp_retry_min_fraction == 1.0e-6_RP, 'default floor: 1e-6 of the first dt')
         CALL bp_set_retry_policy(.TRUE., 0.25_RP, 0.5_RP)
         rejection % status = BP_STATUS_INVALID_GEOMETRY
         again = bp_reduce_step(dt, rejection)
         CALL FTAssert(.NOT. again .AND. dt == 0.25_RP .AND. bp_rejected_steps == 0, 'INVALID_GEOMETRY is not retried')
         rejection % status  = BP_STATUS_INFEASIBLE_MEAN
         rejection % success = .TRUE.
         again = bp_reduce_step(dt, rejection)
         CALL FTAssert(.NOT. again .AND. dt == 0.25_RP, 'a successful result is not retried')
         rejection % success = .FALSE.
         again = bp_reduce_step(dt, rejection)
         CALL FTAssert(again .AND. dt == 0.125_RP .AND. bp_rejected_steps == 1, &
                       'INFEASIBLE_MEAN halves dt and counts the rejection')
         again = bp_reduce_step(dt, rejection)
         CALL FTAssert(.NOT. again .AND. dt == 0.125_RP .AND. bp_rejected_steps == 1, 'no halving below the floor')
!
!        ---------------------------------------------
!        A refusal the step retry does not handle
!        ---------------------------------------------
!
         CALL bp_destruct()
         CALL bp_set_retry_policy(.TRUE., 0.25_RP)
         rejection = BPStageResult_t()
         rejection % status         = BP_STATUS_UNRELIABLE_TRANSFORM
         rejection % reason         = 'intentional non-retryable stage failure'
         rejection % failed_element = 2
         rejection % token          = BPStageToken_t(7, 2)
         dt = 0.25_RP
         again = bp_reduce_step(dt, rejection)
         CALL FTAssert(.NOT. again .AND. dt == 0.25_RP .AND. bp_rejected_steps == 0, 'UNRELIABLE_TRANSFORM is not retried')
         CALL bp_destruct()
         CALL FTAssert(.NOT. bp_retry_enabled .AND. bp_rejected_steps == 0, 'a destruct resets the step retry')

      END SUBROUTINE testBPStepRetryPolicy
!
!////////////////////////////////////////////////////////////////////////
!
!     TakeSSPRK33Step with the limiter and the step retry. Iteration 7 is
!     accepted at the first attempt. In iteration 8 the time derivative
!     that feeds stage 2 moves the mean of element 2 to 1.3: the stage is
!     refused, the state of the start of the step is restored from G_NS,
!     and the step is recomputed with dt/2 and accepted at the second
!     attempt. The step table has one row per accepted step.
!
      SUBROUTINE testBPRetriedStep
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE ParticlesClass        , ONLY: Particles_t
         USE PhysicsStorage        , ONLY: IMC
         USE ExplicitMethods       , ONLY: TakeSSPRK33Step, Enable_CTD_AFTER_STEPS
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         CHARACTER(LEN=*), PARAMETER :: TABLE = './build/BPRetriedStep.bplimiter'
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
         TYPE(Particles_t)       :: particles
         REAL(KIND=RP)           :: column(MAX_ROWS), t, dt
         LOGICAL                 :: bounded, startKept, tableOk
         INTEGER                 :: e, nRows
!
!        -----
!        Setup
!        -----
!
         CALL requireBuildDirectory('testBPRetriedStep')
         CALL setupFixture()
         CALL Enable_CTD_AFTER_STEPS()
         CALL makeControl(control, limiter = '.true.', verbose = '.true.', solutionFile = './build/BPRetriedStep.hsol')
         CALL configureLimiter(control, stageConfig(STEP_DT), result)
         CALL FTAssert(result % success .AND. bp_retry_enabled, 'configuration accepted with the step retry on')
!
!        ------------------------------------------------
!        Iteration 7: accepted at the first attempt
!        ------------------------------------------------
!
         CALL setStepState()
         CALL resetStepRecord(0, 0.0_RP)
         CALL resetRetryRecord()
         t  = 0.0_RP
         dt = STEP_DT
         CALL TakeSSPRK33Step(fixtureMesh, particles, t, dt, retryTimeDerivative, iter = 7)
         CALL FTAssertEqual(0, bp_rejected_steps, 'iteration 7: no rejected attempt')
         CALL FTAssertEqual(1, bp_step_attempt(), 'iteration 7: accepted at attempt 1')
         CALL FTAssert(ctdCalls == 4 .AND. ALL(ctdAttempts(1:4) == 1), 'iteration 7: four calls, all in attempt 1')
!
!        ------------------------------------------------------------------
!        Iteration 8: the derivative of call 2 is 2/dt in the concentration
!        of element 2, so its stage-2 mean is 0.8 + 0.25*dt*(2/dt) = 1.3
!        ------------------------------------------------------------------
!
         CALL setStepState()
         CALL resetStepRecord(2, 2.0_RP/STEP_DT)
         CALL resetRetryRecord()
         dt = STEP_DT
         CALL TakeSSPRK33Step(fixtureMesh, particles, t, dt, retryTimeDerivative, iter = 8)
         CALL FTAssert(restoreSeen, 'iteration 8: a second attempt started')
         CALL FTAssert(restoreMatchesEntry, 'iteration 8: the second attempt starts from the state at the start of the step')
         CALL FTAssert(restoreMatchesGNS, 'iteration 8: G_NS holds the state at the start of the step during the retry')
         CALL FTAssertEqual(1, bp_rejected_steps, 'iteration 8: one rejected attempt')
         CALL FTAssertEqual(2, bp_step_attempt(), 'iteration 8: accepted at attempt 2')
         CALL FTAssertEqual(6, ctdCalls, 'iteration 8: six time-derivative calls')
         CALL FTAssert(ALL(ctdTimes(1:6) == [0.0_RP, 0.25_RP, 0.0_RP, 0.125_RP, 0.0625_RP, 0.125_RP]), &
                       'iteration 8: times of the calls, the second attempt with dt/2')
         CALL FTAssert(ALL(ctdAttempts(1:6) == [1, 1, 2, 2, 2, 2]), 'iteration 8: attempt of each call')
         CALL FTAssert(dt == 0.5_RP*STEP_DT, 'iteration 8: the step returns the accepted dt')
         bounded   = .TRUE.
         startKept = .TRUE.
         DO e = 1, NELEM
            IF (MAXVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) > 1.0_RP + 1.0e-13_RP .OR. &
                MINVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) < -1.0e-13_RP) bounded = .FALSE.
            IF (ANY(fixtureMesh % elements(e) % storage % G_NS /= entryState(:,:,:,:,e))) startKept = .FALSE.
         END DO
         CALL FTAssert(bounded, 'iteration 8: the concentration is inside [0,1] within 1e-13')
         CALL FTAssert(startKept, 'iteration 8: G_NS keeps the state at the start of the step')
!
!        ---------------------------------------------------------------
!        Two rows: (iteration, attempts, rejected-total) (7,1,0), (8,2,1)
!        ---------------------------------------------------------------
!
         CALL bp_finalize()
         CALL bp_destruct()
         CALL stepTableColumn(TABLE, 'Iteration', column, nRows)
         CALL FTAssertEqual(2, nRows, 'step table: two rows')
         tableOk = .FALSE.
         IF (nRows >= 2) tableOk = (column(1) == 7.0_RP .AND. column(2) == 8.0_RP)
         CALL FTAssert(tableOk, 'step table: iterations 7 and 8')
         CALL stepTableColumn(TABLE, 'attempts', column, nRows)
         tableOk = .FALSE.
         IF (nRows == 2) tableOk = (column(1) == 1.0_RP .AND. column(2) == 2.0_RP)
         CALL FTAssert(tableOk, 'step table: attempts 1 and 2')
         CALL stepTableColumn(TABLE, 'rejected-total', column, nRows)
         tableOk = .FALSE.
         IF (nRows == 2) tableOk = (column(1) == 0.0_RP .AND. column(2) == 1.0_RP)
         CALL FTAssert(tableOk, 'step table: rejected attempts 0 and 1')
         CALL control % destruct()

      END SUBROUTINE testBPRetriedStep
!
!////////////////////////////////////////////////////////////////////////
!
!     TakeRK3Step with the limiter and the step retry. The construction
!     makes the mean of the second RK3 stage infeasible in the first two
!     attempts: relative to the state at the start of the step that mean is
!     the entry mean minus 3/16 times dt times the first stage derivative
!     plus 15/16 times dt times the second stage derivative. The first
!     stage derivative is zero and the second one is 8 in the first two
!     attempts, so the mean is 0.8 + 7.5*dt, which is 2.675 at dt = 0.25
!     and 1.7375 at dt = 0.125. The third attempt, at dt = 0.0625, carries
!     no perturbation and is accepted. At the first derivative call of
!     every new attempt all components equal the state at the start of the
!     step while G_NS does not, so the restoration came from the private
!     copy, not from G_NS.
!
      SUBROUTINE testBPRK3RetriedStep
         USE FTAssertions
         USE SMConstants           , ONLY: RP
         USE FTValueDictionaryClass, ONLY: FTValueDictionary
         USE ParticlesClass        , ONLY: Particles_t
         USE PhysicsStorage        , ONLY: IMC
         USE ExplicitMethods       , ONLY: TakeRK3Step, Enable_CTD_AFTER_STEPS
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         USE BoundPreservingMultiphaseFixtures
         IMPLICIT NONE
         CHARACTER(LEN=*), PARAMETER :: TABLE = './build/BPRK3RetriedStep.bplimiter'
         REAL(KIND=RP), PARAMETER :: RK_B(3) = [0.0_RP, 1.0_RP/3.0_RP, 3.0_RP/4.0_RP]
         REAL(KIND=RP), PARAMETER :: POISON_RATE = 8.0_RP
         TYPE(FTValueDictionary) :: control
         TYPE(BPStageResult_t)   :: result
         TYPE(Particles_t)       :: particles
         REAL(KIND=RP)           :: entryMean(NELEM)
         REAL(KIND=RP)           :: column(MAX_ROWS), other(MAX_ROWS), t, dt
         LOGICAL                 :: bounded, meanKept, gnsZero, tableOk
         INTEGER                 :: e, nRows, nOther
!
!        -----
!        Setup
!        -----
!
         CALL requireBuildDirectory('testBPRK3RetriedStep')
         CALL setupFixture()
         CALL Enable_CTD_AFTER_STEPS()
         CALL makeControl(control, limiter = '.true.', verbose = '.true.', solutionFile = './build/BPRK3RetriedStep.hsol')
         CALL configureLimiter(control, stageConfig(STEP_DT, 'rk3'), result)
         CALL FTAssert(result % success .AND. bp_retry_enabled, 'RK3 configuration accepted with the step retry on')
         CALL setStepState()
         DO e = 1, NELEM
            entryMean(e) = elementMean(fixtureMesh, e)
         END DO
!
!        ---------------------------------------------------------------
!        Iteration 8: attempts 1 and 2 are rejected at the second
!        stage, attempt 3 is accepted
!        ---------------------------------------------------------------
!
         CALL resetStepRecord(0, 0.0_RP)
         CALL resetRk3RetryRecord(POISON_RATE)
         t  = 0.0_RP
         dt = STEP_DT
         CALL TakeRK3Step(fixtureMesh, particles, t, dt, rk3RetryTimeDerivative, iter = 8)
         CALL FTAssertEqual(2, bp_rejected_steps, 'two rejected attempts')
         CALL FTAssertEqual(3, bp_step_attempt(), 'accepted at attempt 3')
         CALL FTAssertEqual(8, ctdCalls, &
                            'eight time-derivative calls: two per rejected attempt and four in the accepted one')
         CALL FTAssert(ALL(ctdTimes(1:8) == [0.0_RP, RK_B(2)*STEP_DT, &
                                             0.0_RP, RK_B(2)*(0.5_RP*STEP_DT), &
                                             0.0_RP, RK_B(2)*(0.25_RP*STEP_DT), &
                                             RK_B(3)*(0.25_RP*STEP_DT), 0.25_RP*STEP_DT]), &
                       'times of the eight calls follow RK3 with dt, dt/2 and dt/4')
         CALL FTAssert(ALL(ctdAttempts(1:8) == [1, 1, 2, 2, 3, 3, 3, 3]), 'attempt of each call')
         CALL FTAssert(dt == 0.25_RP*STEP_DT, 'dt is halved at each rejection')
!
!        ------------------------------------------------------------------
!        Every new attempt starts from the private copy of the start of the
!        step: all components equal that state while G_NS does not
!        ------------------------------------------------------------------
!
         CALL FTAssert(rk3StartSeen(1) .AND. rk3StartSeen(2) .AND. rk3StartSeen(3), &
                       'the first derivative call of every attempt was seen')
         CALL FTAssert(rk3StartMatchesEntry(1), 'attempt 1: the first stage sees the state at the start of the step')
         CALL FTAssert(rk3StartMatchesEntry(2), 'attempt 2: all components equal the state at the start of the step')
         CALL FTAssert(rk3StartMatchesEntry(3), 'attempt 3: all components equal the state at the start of the step')
         CALL FTAssert(rk3StartGNSDiffers(2), 'attempt 2: G_NS does not hold the state at the start of the step')
         CALL FTAssert(rk3StartGNSDiffers(3), 'attempt 3: G_NS does not hold the state at the start of the step')
!
!        ---------------------------------------------
!        The accepted state: bounded, mean kept, only
!        the concentration changed
!        ---------------------------------------------
!
         bounded  = .TRUE.
         meanKept = .TRUE.
         gnsZero  = .TRUE.
         DO e = 1, NELEM
            IF (MAXVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) > 1.0_RP + 1.0e-13_RP .OR. &
                MINVAL(fixtureMesh % elements(e) % storage % QNS(IMC,:,:,:)) < -1.0e-13_RP) bounded = .FALSE.
            IF (ABS(elementMean(fixtureMesh, e) - entryMean(e)) > 1.0e-13_RP) meanKept = .FALSE.
            IF (ANY(fixtureMesh % elements(e) % storage % G_NS /= 0.0_RP)) gnsZero = .FALSE.
         END DO
         CALL FTAssert(bounded, 'the concentration is inside [0,1] within 1e-13')
         CALL FTAssert(meanKept, 'the element means are kept within 1e-13')
         CALL FTAssert(otherComponentsEqual(entryState), 'only the concentration differs from the state at the start of the step')
         CALL FTAssert(gnsZero, 'the final G_NS is the zero accumulator')
!
!        ---------------------------------------------------------------
!        One row: (iteration, attempts, rejected-total) = (8, 3, 2)
!        ---------------------------------------------------------------
!
         CALL bp_finalize()
         CALL bp_destruct()
         CALL stepTableColumn(TABLE, 'Iteration', column, nRows)
         CALL FTAssertEqual(1, nRows, 'step table: one row')
         tableOk = .FALSE.
         IF (nRows >= 1) tableOk = (column(1) == 8.0_RP)
         CALL FTAssert(tableOk, 'step table: iteration 8')
         CALL stepTableColumn(TABLE, 'Time', column, nRows)
         CALL stepTableColumn(TABLE, 'dt', other, nOther)
         tableOk = .FALSE.
         IF (nRows == 1 .AND. nOther == 1) tableOk = (column(1) == 0.25_RP*STEP_DT .AND. other(1) == 0.25_RP*STEP_DT)
         CALL FTAssert(tableOk, 'step table: time and dt of the accepted step')
         CALL stepTableColumn(TABLE, 'attempts', column, nRows)
         tableOk = .FALSE.
         IF (nRows == 1) tableOk = (column(1) == 3.0_RP)
         CALL FTAssert(tableOk, 'step table: attempt 3')
         CALL stepTableColumn(TABLE, 'rejected-total', column, nRows)
         tableOk = .FALSE.
         IF (nRows == 1) tableOk = (column(1) == 2.0_RP)
         CALL FTAssert(tableOk, 'step table: two rejected attempts')
         CALL stepTableColumn(TABLE, 'min-c-node', column, nRows)
         CALL stepTableColumn(TABLE, 'max-c-node', other, nOther)
         tableOk = .FALSE.
         IF (nRows == 1 .AND. nOther == 1) tableOk = (column(1) >= -1.0e-13_RP .AND. other(1) <= 1.0_RP + 1.0e-13_RP)
         CALL FTAssert(tableOk, 'step table: nodal concentration inside [0,1] within 1e-13')
         CALL control % destruct()

      END SUBROUTINE testBPRK3RetriedStep
!
!////////////////////////////////////////////////////////////////////////
!
!     Scheduled events of a step taken with the step retry. Before such a
!     step the time integrator only previews the events (CorrectDt with
!     commit = .FALSE.); CommitBPStep consumes them for the accepted step.
!     After a rejection the accepted dt becomes the base step and no event
!     is performed early; an event clip alone keeps the base step; a step
!     ending exactly on events performs all of them once. Without commit,
!     CorrectDt keeps the strict comparison of the integrator. Only the
!     scheduling fields of the integrator are set.
!
      SUBROUTINE testBPScheduledEventsOfRetriedStep
         USE FTAssertions
         USE SMConstants             , ONLY: RP
         USE TimeIntegratorClass     , ONLY: TimeIntegrator_t, TIME_ACCURATE
         USE pAdaptationClassTE      , ONLY: pAdaptationTE_t
         USE pAdaptationClass        , ONLY: ADAPT_DYNAMIC_TIME
         USE AutosaveClass           , ONLY: AUTOSAVE_BY_TIME
         USE SurfaceMesh             , ONLY: surfacesMesh
         USE BoundPreservingBernstein, ONLY: BP_STATUS_INFEASIBLE_MEAN
         USE BoundPreservingStage
         USE MUBoundPreservingLimiter
         IMPLICIT NONE
         TYPE(TimeIntegrator_t), SAVE :: integrator
         TYPE(BPStageResult_t)        :: failure
         REAL(KIND=RP)                :: actual
         LOGICAL                      :: reduced
!
!        ------------------------------------------------------------------
!        Autosave, p-adaptation, surface save and Lamb save every 0.5, next
!        at 0.125 (0.1875 for the Lamb save), base step 0.25, step retry on
!        ------------------------------------------------------------------
!
         IF (.NOT. ALLOCATED(integrator % pAdaptator)) ALLOCATE(pAdaptationTE_t :: integrator % pAdaptator)
         CALL bp_destruct()
         CALL bp_set_retry_policy(.TRUE., 0.25_RP)
         integrator % integratorType                  = TIME_ACCURATE
         integrator % tFinal                          = 10.0_RP
         integrator % dt                              = 0.25_RP
         integrator % autosave % mode                 = AUTOSAVE_BY_TIME
         integrator % autosave % time_interval        = 0.5_RP
         integrator % pAdaptator % adaptation_mode    = ADAPT_DYNAMIC_TIME
         integrator % pAdaptator % time_interval      = 0.5_RP
         surfacesMesh % autosave % mode               = AUTOSAVE_BY_TIME
         surfacesMesh % autosave % time_interval      = 0.5_RP
         integrator % LambVectorSave % mode                 = AUTOSAVE_BY_TIME
         integrator % LambVectorSave % time_interval        = 0.5_RP
         integrator % autosave % nextAutosaveTime     = 0.125_RP
         integrator % pAdaptator % nextAdaptationTime = 0.125_RP
         surfacesMesh % autosave % nextAutosaveTime   = 0.125_RP
         integrator % LambVectorSave % nextAutosaveTime     = 0.1875_RP
         integrator % autosave % performAutosave      = .TRUE.
         integrator % pAdaptator % performPAdaptationT = .TRUE.
         surfacesMesh % autosave % performAutosave    = .TRUE.
         integrator % LambVectorSave % performAutosave      = .TRUE.
!
!        -----------------------------------------------
!        The preview clips the step and consumes nothing
!        -----------------------------------------------
!
         actual = integrator % CorrectDt(0.0_RP, integrator % dt, commit = .FALSE.)
         CALL FTAssert(actual == 0.125_RP, 'preview: the step is clipped to the first event')
         CALL FTAssert(integrator % autosave % nextAutosaveTime == 0.125_RP .AND. &
                       integrator % pAdaptator % nextAdaptationTime == 0.125_RP .AND. &
                       surfacesMesh % autosave % nextAutosaveTime == 0.125_RP .AND. &
                       integrator % LambVectorSave % nextAutosaveTime == 0.1875_RP, 'preview: no event time consumed')
         CALL FTAssert(integrator % autosave % performAutosave .AND. integrator % pAdaptator % performPAdaptationT .AND. &
                       surfacesMesh % autosave % performAutosave .AND. integrator % LambVectorSave % performAutosave, &
                       'preview: the event flags are kept')
         integrator % autosave % nextAutosaveTime     = 0.5_RP
         integrator % pAdaptator % nextAdaptationTime = 0.5_RP
         actual = integrator % CorrectDt(0.0_RP, integrator % dt, commit = .FALSE.)
         CALL FTAssert(actual == 0.125_RP, 'preview: the selector of the next event is restored')
         integrator % autosave % nextAutosaveTime     = 0.125_RP
         integrator % pAdaptator % nextAdaptationTime = 0.125_RP
!
!        ---------------------------------------------------------------
!        A rejected attempt: the accepted dt becomes the base step and
!        no event is performed at the end of the shortened step
!        ---------------------------------------------------------------
!
         failure % success = .FALSE.
         failure % status  = BP_STATUS_INFEASIBLE_MEAN
         actual = 0.125_RP
         reduced = bp_reduce_step(actual, failure)
         CALL FTAssert(reduced .AND. actual == 0.0625_RP, 'rejection: the step is halved')
         CALL integrator % CommitBPStep(0.0_RP, actual, 0)
         CALL FTAssert(integrator % dt == 0.0625_RP, 'rejection: the accepted dt becomes the base step')
         CALL FTAssert(.NOT. (integrator % autosave % performAutosave .OR. integrator % pAdaptator % performPAdaptationT .OR. &
                              surfacesMesh % autosave % performAutosave .OR. integrator % LambVectorSave % performAutosave), &
                       'rejection: no event performed at the end of the shortened step')
         CALL FTAssert(integrator % autosave % nextAutosaveTime == 0.125_RP .AND. &
                       surfacesMesh % autosave % nextAutosaveTime == 0.125_RP, 'rejection: the events stay scheduled')
!
!        -----------------------------------------------------------
!        Steps ending exactly on events perform them, once
!        -----------------------------------------------------------
!
         actual = integrator % CorrectDt(0.0625_RP, integrator % dt, commit = .FALSE.)
         CALL integrator % CommitBPStep(0.0625_RP, actual, 1)
         CALL FTAssert(actual == 0.0625_RP .AND. integrator % autosave % performAutosave .AND. &
                       surfacesMesh % autosave % performAutosave .AND. integrator % pAdaptator % performPAdaptationT, &
                       'a step ending exactly on coincident events performs them')
         CALL FTAssert(integrator % autosave % nextAutosaveTime == 0.625_RP, 'the performed event advances by one interval')
         actual = integrator % CorrectDt(0.125_RP, integrator % dt, commit = .FALSE.)
         CALL integrator % CommitBPStep(0.125_RP, actual, 1)
         CALL FTAssert(actual == 0.0625_RP .AND. integrator % LambVectorSave % performAutosave, &
                       'a step ending exactly on the Lamb save performs it')
         actual = integrator % CorrectDt(0.1875_RP, integrator % dt, commit = .FALSE.)
         CALL FTAssert(actual == 0.0625_RP, 'the step after a performed event is not zero')
!
!        -----------------------------------------------------
!        A clip by an event alone keeps the base step
!        -----------------------------------------------------
!
         integrator % dt                              = 0.25_RP
         integrator % autosave % nextAutosaveTime     = 0.5_RP
         integrator % pAdaptator % nextAdaptationTime = HUGE(1.0_RP)
         surfacesMesh % autosave % nextAutosaveTime   = HUGE(1.0_RP)
         integrator % LambVectorSave % nextAutosaveTime     = HUGE(1.0_RP)
         actual = integrator % CorrectDt(0.375_RP, integrator % dt, commit = .FALSE.)
         CALL FTAssert(actual == 0.125_RP, 'an event clips the step')
         CALL integrator % CommitBPStep(0.375_RP, actual, 1)
         CALL FTAssert(integrator % dt == 0.25_RP .AND. integrator % autosave % performAutosave, &
                       'a clip by an event alone keeps the base step and performs the event')
         actual = integrator % CorrectDt(0.5_RP, integrator % dt, commit = .FALSE.)
         CALL FTAssert(actual == 0.25_RP, 'the base step returns after a clip by an event')
!
!        ---------------------------------------------------------------
!        Without commit: an event exactly at the end of the step waits,
!        an event inside the step clips it
!        ---------------------------------------------------------------
!
         actual = integrator % CorrectDt(0.75_RP, 0.25_RP)
         CALL FTAssert(actual == 0.25_RP .AND. .NOT. integrator % autosave % performAutosave, &
                       'without commit: an event at the end of the step is not performed')
         actual = integrator % CorrectDt(0.75_RP, 0.5_RP)
         CALL FTAssert(actual == 0.25_RP .AND. integrator % autosave % performAutosave, &
                       'without commit: an event inside the step clips it')
!
!        ---------------------------------------------------------------
!        Coincident output events and Lamb save at the end of a step are
!        all performed, and the next step is not zero
!        ---------------------------------------------------------------
!
         integrator % autosave % nextAutosaveTime     = 2.0_RP
         integrator % pAdaptator % nextAdaptationTime = 2.0_RP
         surfacesMesh % autosave % nextAutosaveTime   = 2.0_RP
         integrator % LambVectorSave % nextAutosaveTime     = 2.0_RP
         actual = integrator % CorrectDt(1.875_RP, integrator % dt, commit = .FALSE.)
         CALL integrator % CommitBPStep(1.875_RP, actual, 1)
         CALL FTAssert(integrator % autosave % performAutosave .AND. integrator % pAdaptator % performPAdaptationT .AND. &
                       surfacesMesh % autosave % performAutosave .AND. integrator % LambVectorSave % performAutosave, &
                       'coincident events at the end of a step are all performed')
         actual = integrator % CorrectDt(2.0_RP, integrator % dt, commit = .FALSE.)
         CALL FTAssert(actual == 0.25_RP, 'the step after coincident events is not zero')
!
!        ---------------------------------------------------------------
!        Binary64 rounding endpoint: t = 0.2, dt = 0.1 has t + dt rounded
!        up so (t + dt) - t > dt. An event exactly at t + dt must keep
!        dt unchanged rather than enlarging it past configured_dt.
!        ---------------------------------------------------------------
!
         integrator % dt                              = 0.1_RP
         integrator % autosave % time_interval        = 0.1_RP
         integrator % autosave % nextAutosaveTime     = 0.2_RP + 0.1_RP
         integrator % pAdaptator % nextAdaptationTime = HUGE(1.0_RP)
         surfacesMesh % autosave % nextAutosaveTime   = HUGE(1.0_RP)
         integrator % LambVectorSave % nextAutosaveTime     = HUGE(1.0_RP)
         actual = integrator % CorrectDt(0.2_RP, integrator % dt, commit = .FALSE.)
         CALL FTAssert(actual == 0.1_RP .AND. actual <= integrator % dt, &
                       'binary64 endpoint: preview keeps dt unchanged instead of enlarging to (t+dt)-t')
         CALL integrator % CommitBPStep(0.2_RP, actual, bp_rejected_steps)
         CALL FTAssert(integrator % dt == 0.1_RP .AND. integrator % autosave % performAutosave, &
                       'binary64 endpoint: commit keeps base dt and performs the endpoint event once')
         CALL bp_destruct()

      END SUBROUTINE testBPScheduledEventsOfRetriedStep
!
!////////////////////////////////////////////////////////////////////////
!
!     Verifies that ./build exists and is writable before opening step
!     tables under ./build/. Running the executable from outside the
!     component test directory fails here with an explicit message
!     instead of reporting a generic DIAGNOSTIC_FAILURE status.
!
      SUBROUTINE requireBuildDirectory(testName)
         IMPLICIT NONE
         CHARACTER(LEN=*), INTENT(IN) :: testName
         INTEGER                      :: unitNo, ios

         OPEN(NEWUNIT=unitNo, FILE='./build/.bp_build_dir_check', &
              STATUS='REPLACE', ACTION='WRITE', IOSTAT=ios)
         IF (ios /= 0) THEN
            WRITE(*, '(A)') 'BoundPreservingMultiphase: '//TRIM(testName)// &
               ' requires a writable ./build directory; run ./bin/BoundPreservingMultiphase' &
               //' from Solver/test/Components/BoundPreservingMultiphase.'
            ERROR STOP 'Missing ./build working directory for BoundPreservingMultiphase'
         END IF
         CLOSE(unitNo, STATUS='DELETE')

      END SUBROUTINE requireBuildDirectory
