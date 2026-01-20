!*************************************************************************
!*                                                                       *
!*     Computation of the value of the objective function and the        *
!*     corresponding subgradients for Ferrier polynomials with noise     *
!*     (last modified 2026).                                             *
!*                                                                       *
!*     This demo implements Ferrier test problems with configurable      *
!*     noise levels to demonstrate the performance of optimization       *
!*     algorithms under inexact function evaluations.                    *
!*                                                                       *
!*************************************************************************!*
!*     Modules included:
!*
!*     obj_fun         !

MODULE obj_fun  ! Computation of the value and the subgradient of the 
                ! objective function (supplied by the user).

  USE r_precision, ONLY : prec  ! Precision for reals.
  USE initializat, ONLY : noise_type, noise_level  ! Import noise parameters
  USE noise_utils, ONLY : add_noise, add_function_noise, add_gradient_noise  ! Import noise utilities
  IMPLICIT NONE

  PUBLIC :: &
      myfg, & ! Computation of the value and the subgradient.
              ! Ferrier polynomials with noise.
      myf, &  ! Computation of the value of the objective (not used).
      myg     ! Computation of the subgradient of the objective (not used).

CONTAINS

  SUBROUTINE myfg(n,x,f,g,iterm)

    USE problem_data, ONLY : func_type  ! Number of the ferrier polynomial
    USE ferrier_polynomials, ONLY : compute_ferrier_with_gradient  ! Ferrier polynomials:
                                          ! Computation of both value and gradient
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

! Compute both function and gradient
    CALL compute_ferrier_with_gradient(x, func_type, f, g)
    
! Add noise to both simultaneously
    CALL add_noise(x, f, g, noise_type, noise_level, NORM2(x))
    
    IF (func_type < 1) iterm = -3  ! Error checking.

  END SUBROUTINE myfg

!************************************************************************
!*                                                                      
!*     * SUBROUTINE myf *                                               
!*                                                                      
!*     Computation of the value of the objective. 
!*     An example of calling Ferrier polynomials with only function 
!*     value. Not used in current implementation.
!*                                                                      
!************************************************************************
     
  SUBROUTINE myf(n,x,f,iterm)

    USE problem_data, ONLY : func_type  ! Number of the ferrier polynomial
    USE ferrier_polynomials, ONLY : compute_ferrier  ! Ferrier polynomials:
                                            ! Computation of the value for func_type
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

! Function evaluation. Ferrier polynomial.

    CALL compute_ferrier(x, func_type, f)  ! Only the value of the objective
    CALL add_function_noise(f, noise_type, noise_level, NORM2(x))
    IF (func_type < 1) iterm = -3 ! Error checking. 
      
  END SUBROUTINE myf

!************************************************************************
!*                                                                      *
!*     * SUBROUTINE myg *                                               *
!*                                                                      *
!*     Computation of the subgradient of the objective function. 
!*     An example of calling subgradient computation for Ferrier 
!*     polynomials. Not used in current implementation.
!*                                                                      *
!************************************************************************
     
  SUBROUTINE myg(n,x,g,iterm)

    USE problem_data, ONLY : func_type  ! Number of the ferrier polynomial
    USE ferrier_polynomials, ONLY : compute_ferrier_gradient  ! Subgradient of Ferrier polynomials:
                                            ! Computation of the value for func_type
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

! Subgradient evaluation. Ferrier polynomial:
!    call compute_ferrier_gradient(x, func_type, g, h_values_in) ! 
    CALL compute_ferrier_gradient(x, func_type, g) ! no h_values available
    CALL add_gradient_noise(g, noise_type, noise_level, NORM2(x))
    
    IF (func_type < 1) iterm = -3 ! Error checking. 
      
  END SUBROUTINE myg

END MODULE obj_fun
