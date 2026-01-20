!*************************************************************************
!*                                                                       *
!*     Computation of the value of the objective function and the        *
!*     correponding subgradients (last modified 2025).                   *
!*                                                                       *
!*************************************************************************
!*
!*     Modules included:
!*
!*     obj_fun         !

MODULE obj_fun  ! Computation of the value and the subgradient of the 
                ! objective function (supplied by the user).

  USE r_precision, ONLY : prec  ! Precision for reals.
  USE initializat, ONLY : noise_type, noise_level  ! Import noise parameters
  USE noise_utils, ONLY : add_noise,add_function_noise, add_gradient_noise  ! Import noise utilities
  IMPLICIT NONE

  PUBLIC :: &
      myfg, &  ! Computation of the value and the subgradient of the objective. 
               ! User specified function. 
      myf, &   ! Computation of the value of the objective.
               ! User specified function (not needed). 
      myg      ! Computation of the subgradient of the objective.
               ! User specified function (not needed). 

CONTAINS
!************************************************************************
!*                                                                      *
!*     * SUBROUTINE myfg *                                              *
!*                                                                      *
!*     Computation of the value and the subgradient of the objective.   *
!*     User spesified function.                                         *
!*                                                                      *
!************************************************************************
     
SUBROUTINE myfg(n,x,f,g,iterm)

    USE problem_data, ONLY : &
        next      ! Data module for large scale nonsmooth 
                  ! test problems: Number of the problem.
    USE large_problems, ONLY : &
        func, &   ! Large-scale nonsmooth test problems:
                  ! Computation of the value for problem next.
        subgra    ! Large-scale nonsmooth test problems:
                  ! Computation of the subgradient for problem next.

    IMPLICIT NONE

! Array Arguments
    REAL(KIND=prec), DIMENSION(n), INTENT(IN) :: &
        x         ! Vector of variables.
    REAL(KIND=prec), DIMENSION(n), INTENT(OUT) :: &
        g         ! Subgradient.

! Scalar Arguments
    REAL(KIND=prec), INTENT(OUT) :: f  ! Value of the objective function. 
    INTEGER, INTENT(IN) :: n           ! Number of variables.
    INTEGER, INTENT(OUT) :: iterm      ! Cause of termination:
                                       !   0  - Everything is ok.
                                       !  -3  - Failure in function calculations 
                                       !        (assigned by the user).


    iterm = 0

! Function evaluation (give your function here).

    CALL func(n,x,f)         ! The value of the objective
    !CALL add_function_noise(f, noise_type, noise_level, NORM2(x))  ! Add noise to function value

! Subgradient evaluation (give your function here).

    CALL subgra(n,x,g)        ! The subgradient
    !CALL add_gradient_noise(g, noise_type, noise_level, NORM2(x))  ! Add noise to gradient
    
    CALL add_noise(x, f, g, noise_type, noise_level, NORM2(x))  ! Add noise to gradient and function value
    IF (next < 1) iterm = -3  ! Error checking. 
    

END SUBROUTINE myfg

!************************************************************************
!*                                                                      *
!*     * SUBROUTINE myf *                                               *
!*                                                                      *
!*     Computation of the value of the objective. User spesified        *
!*     function.                                                        *
!*                                                                      *
!*     This separate subroutine is not longer used!                                                                       *
!*                                                                      *
!************************************************************************
     
  SUBROUTINE myf(n,x,f,iterm)

    USE problem_data, ONLY : next    ! Data module for large scale nonsmooth 
                                     ! test problems: Number of the problem.
    USE large_problems, ONLY : func  ! Large-scale nonsmooth test problems:
                                     ! Computation of the value for problem next.
    IMPLICIT NONE

! Array Arguments
    REAL(KIND=prec), DIMENSION(n), INTENT(IN) :: &
         x  ! Vector of variables.

! Scalar Arguments
    REAL(KIND=prec), INTENT(OUT) :: f  ! Value of the objective function. 
    INTEGER, INTENT(IN) :: n           ! Number of variables.
    INTEGER, INTENT(OUT) :: iterm      ! Cause of termination:
                                       !   0  - Everything is ok.
                                       !  -3  - Failure in function calculations 
                                       !        (assigned by the user).

    iterm = 0

! Function evaluation (give your function here).

    CALL func(n,x,f)         ! Only the value of the objective
    CALL add_function_noise(f, noise_type, noise_level, NORM2(x))  ! Add noise to function value
    IF (next < 1) iterm = -3 ! Error checking. 
      
  END SUBROUTINE myf

!************************************************************************
!*                                                                      
!*     * SUBROUTINE myg *                                               
!*                                                                      
!*     Computation of the subgradient of the objective function. User   
!*     spesified function. 
!*                                                                      
!*     This separate subroutine is not longer used!                                                                       *
!*                                                                      
!************************************************************************
     
  SUBROUTINE myg(n,x,g,iterm)

    USE problem_data, ONLY : next      ! Data module for large scale nonsmooth 
                                       ! test problems: Number of the problem.
    USE large_problems, ONLY : subgra  ! Large-scale nonsmooth test problems:
                                       ! Computation of the subgradient for problem next.
    IMPLICIT NONE

! Array Arguments
    REAL(KIND=prec), DIMENSION(n), INTENT(IN) :: x  ! Vector of variables.
    REAL(KIND=prec), DIMENSION(n), INTENT(OUT) :: g ! Subgradient.

! Scalar Arguments
    INTEGER, INTENT(IN) :: n                        ! Number of variables.
    INTEGER, INTENT(OUT) :: iterm                   ! Cause of termination:
                                                    !   0  - Everything is ok.
                                                    !  -3  - Failure in subgradient calculations 
                                                    !        (assigned by the user).

    iterm = 0

! Subgradient evaluation (give your function here).

    CALL subgra(n,x,g)        ! Only the subgradient
    CALL add_gradient_noise(g, noise_type, noise_level, NORM2(x))  ! Add noise to gradient
    IF (next < 1) iterm = -3  ! Error checking. 
      
  END SUBROUTINE myg

END MODULE obj_fun
