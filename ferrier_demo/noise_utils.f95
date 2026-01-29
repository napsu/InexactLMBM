!*************************************************************************
!*                                                                       
!*     Noise utilities for testing inexact optimization algorithms       
!*                      
!*     by Napsu Karmitsa (2026) with assistance from Anthropic's 
!*     Claude 3 Sonnet
!*                                                                       
!*************************************************************************
!*
!*     MODULE noise_utils provides utilities for adding controlled noise 
!*     to function values and/or gradients during optimization algorithm 
!*     testing.
!*
!*     Noise types supported:
!*       0: No noise
!*       1: Constant noise in both function and gradient
!*       2: Vanishing noise in both function and gradient
!*       3: Constant gradient noise only
!*       4: Vanishing gradient noise only
!*
!*     The noise configuration parameters (noise_type, noise_level) are
!*     defined in MODULE initializat (initialization.f95).
!*     The random seed parameters (use_fixed_seed, noise_seed_value) are
!*     defined in this module.
!*
!*************************************************************************

MODULE noise_utils  ! Noise utilities for testing optimization algorithms

  USE r_precision, ONLY : prec  ! Precision for reals.
  IMPLICIT NONE

  ! Random seed parameters (for reproducible noise generation)
  LOGICAL, SAVE :: use_fixed_seed = .FALSE.            ! Whether to use fixed random seed
  INTEGER, SAVE :: noise_seed_value = 12345            ! Fixed seed value (if use_fixed_seed=.TRUE.)

  PUBLIC :: &
       use_fixed_seed, noise_seed_value, &  ! Random seed parameters
       add_noise, &           ! Add noise to both function and gradient
       add_function_noise, &  ! Add noise to function value
       add_gradient_noise, &  ! Add noise to gradient
       init_random_seed, &    ! Initialize random seed with system clock
       set_random_seed        ! Initialize random seed with specific value

CONTAINS

!************************************************************************
!*                                                                      *
!*     * SUBROUTINE add_noise *                                        *
!*                                                                      *
!*     Add noise to both function value and gradient                   *
!*                                                                      *
!************************************************************************

  SUBROUTINE add_noise(x, f_value, gradient, noise_type_in, noise_level_in, iteration_x_norm)
    IMPLICIT NONE
    REAL(KIND=prec), INTENT(IN) :: x(:)
    REAL(KIND=prec), INTENT(INOUT) :: f_value
    REAL(KIND=prec), INTENT(INOUT) :: gradient(:)
    INTEGER, INTENT(IN) :: noise_type_in  ! 0-4 for N0, Nf,g_c, Nf,g_v, Ng_c, Ng_v
    REAL(KIND=prec), INTENT(IN) :: noise_level_in  ! Noise level parameter
    REAL(KIND=prec), INTENT(IN) :: iteration_x_norm  ! |x_k| norm for vanishing noise

    REAL(KIND=prec) :: sigma, theta, f_noise, g_noise_norm, rand_num
    REAL(KIND=prec), DIMENSION(:), ALLOCATABLE :: g_noise
    INTEGER :: n, i

    n = SIZE(x)
    ALLOCATE(g_noise(n))

    ! Set sigma and theta based on noise type
    SELECT CASE(noise_type_in)
        CASE(0)  ! N0: No noise
            sigma = 0.0_prec
            theta = 0.0_prec

        CASE(1)  ! Nf,g_c: Constant noise
            sigma = noise_level_in
            theta = noise_level_in

        CASE(2)  ! Nf,g_v: Vanishing noise
            sigma = MIN(noise_level_in, iteration_x_norm/100.0_prec)
            theta = MIN(noise_level_in, iteration_x_norm**2/100.0_prec)

        CASE(3)  ! Ng_c: Constant Gradient noise
            sigma = 0.0_prec
            theta = noise_level_in

        CASE(4)  ! Ng_v: Vanishing Gradient noise
            sigma = 0.0_prec
            theta = MIN(noise_level_in, iteration_x_norm**2/100.0_prec)

        CASE DEFAULT ! No noise
            sigma = 0.0_prec
            theta = 0.0_prec
    END SELECT

    ! Add noise to function value if sigma > 0
    IF (sigma > 0.0_prec) THEN
        CALL random_number(rand_num)
        f_noise = sigma * (2.0_prec * rand_num - 1.0_prec) ! generate random noise in the range [-sigma, sigma]
        f_value = f_value + f_noise
    END IF

    ! Add noise to gradient if theta > 0
    IF (theta > 0.0_prec) THEN
        DO i = 1, n
            CALL random_number(rand_num)
            g_noise(i) = (2.0_prec * rand_num - 1.0_prec)
        END DO

        g_noise_norm = SQRT(SUM(g_noise**2))
        IF (g_noise_norm > 1.0E-10_prec) THEN
            g_noise = theta * g_noise / g_noise_norm
        END IF

        gradient = gradient + g_noise
    END IF

    DEALLOCATE(g_noise)
  END SUBROUTINE add_noise

!************************************************************************
!*                                                                      *
!*     * SUBROUTINE add_function_noise *                               *
!*                                                                      *
!*     Add noise to function value only                                *
!*                                                                      *
!************************************************************************

  SUBROUTINE add_function_noise(f_value, noise_type_in, noise_level_in, iteration_x_norm)
    IMPLICIT NONE
    REAL(KIND=prec), INTENT(INOUT) :: f_value
    INTEGER, INTENT(IN) :: noise_type_in  ! 0-4 for N0, Nf,g_c, Nf,g_v, Ng_c, Ng_v
    REAL(KIND=prec), INTENT(IN) :: noise_level_in  ! Noise level parameter
    REAL(KIND=prec), INTENT(IN) :: iteration_x_norm  ! |x_k| norm for vanishing noise

    REAL(KIND=prec) :: sigma, f_noise, rand_num

    ! Set sigma based on noise type
    SELECT CASE(noise_type_in)
        CASE(0)  ! N0: No noise
            sigma = 0.0_prec

        CASE(1)  ! Nf,g_c: Constant noise
            sigma = noise_level_in

        CASE(2)  ! Nf,g_v: Vanishing noise
            sigma = MIN(noise_level_in, iteration_x_norm/100.0_prec)

        CASE(3)  ! Ng_c: Constant Gradient noise (no function noise)
            sigma = 0.0_prec

        CASE(4)  ! Ng_v: Vanishing Gradient noise (no function noise)
            sigma = 0.0_prec

        CASE DEFAULT ! No noise
            sigma = 0.0_prec
    END SELECT

    ! Add noise to function value if sigma > 0
    IF (sigma > 0.0_prec) THEN
        CALL random_number(rand_num)
        f_noise = sigma * (2.0_prec * rand_num - 1.0_prec) ! generate random noise in the range [-sigma, sigma]
        f_value = f_value + f_noise
    END IF
  END SUBROUTINE add_function_noise

!************************************************************************
!*                                                                      *
!*     * SUBROUTINE add_gradient_noise *                               *
!*                                                                      *
!*     Add noise to gradient only                                      *
!*                                                                      *
!************************************************************************

  SUBROUTINE add_gradient_noise(gradient, noise_type_in, noise_level_in, iteration_x_norm)
    IMPLICIT NONE
    REAL(KIND=prec), DIMENSION(:), INTENT(INOUT) :: gradient
    INTEGER, INTENT(IN) :: noise_type_in  ! 0-4 for N0, Nf,g_c, Nf,g_v, Ng_c, Ng_v
    REAL(KIND=prec), INTENT(IN) :: noise_level_in  ! Noise level parameter
    REAL(KIND=prec), INTENT(IN) :: iteration_x_norm  ! |x_k| norm for vanishing noise

    REAL(KIND=prec) :: theta, g_noise_norm, rand_num
    REAL(KIND=prec), DIMENSION(:), ALLOCATABLE :: g_noise
    INTEGER :: n, i

    n = SIZE(gradient)
    ALLOCATE(g_noise(n))

    ! Set theta based on noise type
    SELECT CASE(noise_type_in)
        CASE(0)  ! N0: No noise
            theta = 0.0_prec

        CASE(1)  ! Nf,g_c: Constant noise
            theta = noise_level_in

        CASE(2)  ! Nf,g_v: Vanishing noise
            theta = MIN(noise_level_in, iteration_x_norm**2/100.0_prec)

        CASE(3)  ! Ng_c: Constant Gradient noise
            theta = noise_level_in

        CASE(4)  ! Ng_v: Vanishing Gradient noise
            theta = MIN(noise_level_in, iteration_x_norm**2/100.0_prec)

        CASE DEFAULT ! No noise
            theta = 0.0_prec
    END SELECT

    ! Add noise to gradient if theta > 0
    IF (theta > 0.0_prec) THEN
        DO i = 1, n
            CALL random_number(rand_num)
            g_noise(i) = (2.0_prec * rand_num - 1.0_prec)
        END DO

        g_noise_norm = SQRT(SUM(g_noise**2))
        IF (g_noise_norm > 1.0E-10_prec) THEN
            g_noise = theta * g_noise / g_noise_norm
        END IF

        gradient = gradient + g_noise
    END IF

    DEALLOCATE(g_noise)
  END SUBROUTINE add_gradient_noise

!************************************************************************
!*                                                                      *
!*     * SUBROUTINE init_random_seed *                                 *
!*                                                                      *
!*     Initialize random seed using system clock                       *
!*                                                                      *
!************************************************************************

  SUBROUTINE init_random_seed()
    IMPLICIT NONE
    INTEGER :: i, n, clock
    INTEGER, DIMENSION(:), ALLOCATABLE :: seed

    CALL random_seed(size = n)
    ALLOCATE(seed(n))

    ! Use system clock for seed
    CALL system_clock(count=clock)
    seed = clock + 37 * (/ (i - 1, i = 1, n) /)
    CALL random_seed(put = seed)

    DEALLOCATE(seed)
  END SUBROUTINE init_random_seed

!************************************************************************
!*                                                                      *
!*     * SUBROUTINE set_random_seed *                                  *
!*                                                                      *
!*     Initialize random seed with a specific seed value               *
!*                                                                      *
!************************************************************************

  SUBROUTINE set_random_seed(seed_value)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: seed_value
    INTEGER :: i, n
    INTEGER, DIMENSION(:), ALLOCATABLE :: seed

    CALL random_seed(size = n)
    ALLOCATE(seed(n))

    ! Use the provided seed_value
    seed = seed_value + 37 * (/ (i - 1, i = 1, n) /)
    CALL random_seed(put = seed)

    DEALLOCATE(seed)
  END SUBROUTINE set_random_seed

END MODULE noise_utils
