!*************************************************************************
!*                                                                       *
!*     Initialization of parameters for InexactLMBM with                 *
!*     Ferrier polynomials                                               *
!*                                                                       *
!*************************************************************************

MODULE initializat  ! Initialization of parameters and x for InexactLMBM

  USE r_precision, ONLY : prec  ! Precision for reals.
  IMPLICIT NONE

! Parameters 
  INTEGER, PARAMETER :: &
    n      =    10, &       ! Number of the variables.
    na     =    MIN(n+3,100), &  ! Size of the bundle na >= 2.
                            ! Note that the aggregation procedure needs only three elements 
                            ! (two in the bundle). The larger bundle is only used for step 
                            ! size selection
    mcu    =    15, &       ! Upper limit for maximum number of stored corrections, mcu >= 3.
    mcinit =    7, &        ! Initial maximum number of stored corrections, mcu >= mcinit >= 3.
                            ! If mcinit <= 0, the default value mcinit = 3 will be used. 
                            ! However, the value mcinit = 7 is recommented.
    inma   = 1, &           ! Selection of line search method:
                            !   inma = 0, Serious / null step selection, no line search, 
                            !   inma = 1, Nonmonotone serious / null step selection (default).
    mnma    = 3, &          ! Maximum number of function values used in nonmonotone line search.
    maxnin  = 0             ! Maximum number of interpolations, maxnin >= 0.
                            ! maxnin == 0 with inma = 0 and inma = 1.
                            ! For example:
                            !   inma = 0, maxnin = 0.
                            !   inma = 1, mnma = 10, maxin = 0.
                            !   inma = 2, maxnin = 200.
                            !   inma = 3, mnma=10, maxnin = 20.

  REAL, PARAMETER :: &
    time =  1800.0          !  Maximum CPU-time in seconds. If time <= 0.0 the maximum time 
                            !  is ignored. REAL argument.

! Real parameters (if parameter value <= 0.0 the default value of the parameter will be used).
  REAL(KIND=prec), SAVE :: &
    tolf  = 1.0E-8_prec, &  ! Tolerance for change of function values (default = 1.0E-8).
    tolf2 = 1.0E-6_prec, &  ! Tolerance for change of gradient norms in null steps.
                            !   - If tolf2 < 0 the the parameter and the corresponding termination 
                            !   criterion will be ignored.
                            !   - If tolf2 = 0 the default value 1.0E-6 will be used 
                            !     (with inma=0, 1.0E-08 is recommented). 
    tolb  =    0.0_prec, &  ! Tolerance for the function value (default = -large).
    tolg  = 1.0E-5_prec, &  ! Tolerance for the first termination criterion (default = 1.0E-5).
    tolg2 = 1.0E-3_prec, &  ! Tolerance for the second termination criterion (default = 1.0E-3).
    eta   =    0.50_prec, & ! Distance measure parameter, eta >= 0. 
                            !   - If eta < 0  the default value 0.5 will be used. 
    epsl  =    0.01_prec, & ! Line search parameter, 0 < epsl < 0.25 (default = 1.0E-4).
                            ! Smaller epsl means easier acceptance of the step.
    xmax  =    0.0_prec     ! Maximum stepsize, 1 < XMAX (default = 1.5).


! Integer parameters (if value <= 0 the default value of the parameter will be used).
  INTEGER, SAVE :: &
    mit    = 10000, &       ! Maximun number of iterations (default = 10000).
    mfe    = 50000, &       ! Maximun number of function evaluations (default = n*mit).
    mtesf  = MAX(mnma+5,10), & ! Maximum number of iterations with changes of
                            ! function values smaller than tolf (default = 10).
    iprint =      0, &      ! Printout specification:
                            !    -1  - No printout.
                            !     0  - Only the error messages.
                            !     1  - The final values of the objective function 
                            !          (default used if iprint < -1).
                            !     2  - The final values of the objective function and the 
                            !          most serious warning messages.
                            !     3  - The whole final solution. 
                            !     4  - At each iteration values of the objective function.
                            !     5  - At each iteration the whole solution
    iscale =      0, &      ! Selection of the scaling:
                            !     0  - Scaling at every iteration with STU/UTU (default).
                            !     1  - Scaling at every iteration with STS/STU.
                            !     2  - Interval scaling with STU/UTU.
                            !     3  - Interval scaling with STS/STU.
                            !     4  - Preliminary scaling with STU/UTU.
                            !     5  - Preliminary scaling with STS/STU.
                            !     6  - No scaling.
    noise_type = 0          ! Type of added noise (0-4):
                            !     0  - No noise (default).
                            !     1  - Constant noise in both function and gradient.
                            !     2  - Vanishing noise in both function and gradient.
                            !     3  - Constant noise in gradient only.
                            !     4  - Vanishing noise in gradient only.

! Real parameters for noise (used when noise_type > 0).
  REAL(KIND=prec), SAVE :: &
    noise_level = 0.01_prec ! Noise level parameter (default = 0.01).

  REAL(KIND=prec), DIMENSION(n), SAVE :: x   ! Vector of variables (initialize x in subroutine init_x)


CONTAINS

  SUBROUTINE defaults()  ! Default values for parameters.

    USE param, ONLY: small, large, zero, one, half
    IMPLICIT NONE

    IF (iprint < -1) iprint  = 1               ! Printout specification.
    IF (mit   <= 0) mit      = 10000           ! Maximum number of iterations.
    IF (mfe   <= 0) mfe      = n*mit           ! Maximum number of function evaluations.
    IF (tolf  <= zero) tolf  = 1.0E-08_prec    ! Tolerance for change of function values.
    IF (tolf2 == zero) tolf2 = 1.0E-06_prec    ! Tolerance for change of gradient norms values.
    IF (tolb  == zero) tolb  = -large + small  ! Tolerance for the function value.
    IF (tolg  <= zero) tolg  = 1.0E-05_prec    ! Tolerance for the termination criterion.
    IF (tolg2 <= zero) tolg2 = 1.0E-03_prec    ! Tolerance for the second termination criterion.
    IF (xmax  <= zero) xmax  = 1.5_prec        ! Maximum stepsize.
    IF (eta   <  zero) eta   = half            ! Distance measure parameter
    IF (epsl  <= zero) epsl  = 1.0E-02_prec    ! Line search parameter,
    IF (mtesf <= 0) mtesf    = 10              ! Maximum number of iterations with changes
                                               ! of function values smaller than tolf.
    IF (iscale > 6 .OR. iscale < 0) iscale = 0 ! Selection of the scaling.
    IF (noise_type < 0) noise_type = 0         ! No noise
    IF (noise_level < zero) noise_level = 1.0E-02_prec ! Maximum noise level
    

  END SUBROUTINE defaults

  SUBROUTINE init_x()  ! User supplied subroutine for initialization of vector x(n).
                       ! Use your own initialization here. Now, large-scale test problems in tnsunc.
    USE ferrier_polynomials, ONLY : generate_initial_point
    IMPLICIT NONE

    ! Generate initial point x1 = [1, 1/4, 1/9, ..., 1/n²] for Ferrier polynomials
    call generate_initial_point(n, x)
    
  END SUBROUTINE init_x

  SUBROUTINE init_par()  ! User supplied subroutine for further initialization of parameters (when needed).
                         ! This subroutine may be useful if you want to run some test problems in loop.

    USE noise_utils, ONLY : &
         use_fixed_seed, noise_seed_value, &  ! Random seed parameters
         init_random_seed, set_random_seed    ! Random seed functions
    IMPLICIT NONE

    ! Set function type (1-5)
    !func_type = 1  ! Choose your default function type (now set in runinexactlmbm loop)

    ! Set noise type (0-4)
    ! 0: No noise
    ! 1: Constant noise in both function and gradient
    ! 2: Vanishing noise in both function and gradient
    ! 3: Constant noise in gradient only
    ! 4: Vanishing noise in gradient only
    noise_type = 0  ! Default: no noise

    ! Set noise level (default 0.01)
    noise_level = 0.01_prec


    ! Random Seed Configuration 
    ! Set this to .TRUE. for reproducible results or .FALSE. for different results each run
    use_fixed_seed = .TRUE.  ! Control whether to use fixed seed
    
    ! If use_fixed_seed is .TRUE., this value will be used
    noise_seed_value = 12345 ! Set your desired seed value here (or uncomment loop in runinexactlmbm)

    ! Uncomment for debugging/verification
    ! write(*,*) "Function type:", func_type
    ! write(*,*) "Noise type:", noise_type
    ! write(*,*) "Noise level:", noise_level
    

    ! Initialize random seed based on configuration
    if (use_fixed_seed) then
        call set_random_seed(noise_seed_value)
        ! Uncomment to verify seed was set
        ! write(*,*) "Using fixed random seed:", noise_seed_value
    else
        call init_random_seed()
        ! write(*,*) "Using random seed from system clock"
    end if
    
  END SUBROUTINE init_par

END MODULE initializat
