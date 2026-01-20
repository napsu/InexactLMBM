!*************************************************************************
!*                                                                       *
!*     InexactLMBM - Inexact Limited Memory Bundle Method                *
!*             for Nonsmooth Nonconvex Optimization                      *
!*                                                                       *                     
!*     Demo file with Ferrier polynomials and noise                      *
!*                                                                       *
!*     by Napsu Karmitsa 2025 (last modified 2026)                       *
!*                                                                       *
!*************************************************************************
!*     
!*
!*     Codes included in InexactLMBM:
!* 
!*     runinexactlmbm.f95   - mainprogram for InexactLMBM (this file).
!*     initialization.f95   - user-specified initial values for parameters 
!*                            and starting point x.
!*     objfun.f95           - user-specified computation of the objective.
!*                            function value (and the subgradient).
!*     parameters.f95       - parameters.
!*     inexactlmbm.f95      - inexact limited memory bundle method.
!*     subpro.f95           - subprograms for limited memory bundle method.
!*     Makefile             - makefile.
!*
!*     ferrier.f95          - Ferrier polynomials 
!*     noise_utils.f95      - Added noise for test problems.
!*
!*     To use the software modify runinexactlmbm.f95, initialization.f95 and 
!*     objfun.f95 as needed.
!*
!*
!*     References:
!*
!*     For InexactLMBM:
!*
!*     Jenni Lampainen, Kaisa Joki, Napsu Karmitsa, and Marko M. Mäkelä:
!*
!*
!*     For original LMBM:
!*
!*     M.Haarala, K.Miettinen and M.M.Mäkelä: "New Limited Memory 
!*     Bundle Method for Large-Scale Nonsmooth Optimization". 
!*     Optimization Methods and Software 19(6): 673-692, 2004.
!*
!*     N.Haarala, K.Miettinen and M.M.Mäkelä: "Globally Convergent 
!*     Limited Memory Bundle Method for Large-Scale Nonsmooth 
!*     Optimization". Mathematical Programming, Vol. 109, No. 1, 
!*     pp. 181-205, 2007.
!*
!*
!*************************************************************************
!*
!*     * PROGRAM runinexactlmbm *
!*
!*     Main program for inexact limited memory bundle subroutine for 
!*     large-scale unconstrained nonsmooth optimization.
!*
!*************************************************************************

PROGRAM runinexactlmbm

  USE r_precision, ONLY : prec      ! Precision for reals.
  USE initializat, ONLY : init_x,init_par,mcu,mcinit,n  ! Initialization of x and parameters.
  USE exe_time, ONLY : getime       ! Execution time.
  USE inexactlmbm_mod, ONLY : init_inexactlmbm,inexactlmbm  ! InexactLMBM.
  USE problem_data, ONLY : func_type ! Function type.
  USE noise_utils, ONLY : noise_seed_value ! Seed for random numbers.
                                    ! (remove this when you use your own problem).
  IMPLICIT NONE

! Scalar Arguments
  INTEGER :: &
       mc                           ! Number of corrections.
  REAL(KIND=prec) :: f              ! Value of the objective function.

! Array Arguments
  INTEGER, DIMENSION(4) :: iout     ! Output integer parameters.
                                    !   iout(1)   Number of used iterations.
                                    !   iout(2)   Number of used function evaluations.
                                    !   iout(3)   Number of used subgradient evaluations (LMBM)
                                    !               or number of outer iterations (LDGBM).
                                    !   iout(4)   Cause of termination:
                                    !               1  - The problem has been solved
                                    !                    with desired accuracy.
                                    !               2  - Changes in function values < tolf in mtesf
                                    !                    subsequent iterations.
                                    !               3  - Changes in function value < 
                                    !                    tolf*small*MAX(|f_k|,|f_(k-1)|,1),
                                    !                    where small is the smallest positive number
                                    !                    such that 1.0 + small > 1.0.
                                    !               4  - Number of function calls > mfe.
                                    !               5  - Number of iterations > mit.
                                    !               6  - Time limit exceeded. 
                                    !               7  - f < tolb.
                                    !              -1  - Two consecutive restarts.
                                    !              -2  - Number of restarts > maximum number
                                    !                    of restarts.
                                    !              -3  - Failure in function or subgradient
                                    !                    calculations (assigned by the user).
                                    !              -4  - Failure in attaining the demanded
                                    !                    accuracy.
                                    !              -5  - Invalid input parameters.
                                    !              -6  - Unspecified error.

! Local Scalars
  INTEGER :: i,j
  REAL :: start,fini 
      
  DO j = 1,5 ! Loop for Ferrier test problems 
             ! (remove this if you use your own problem).

     func_type = j  ! Number of the test problem in tnsunc 
             ! (remove this if you use your own problem).
     !DO i = 1,10 ! Loop for different random seeds
       ! noise_seed_value = 12345*i  
     
       ! Initiation

       mc = mcinit     ! Initial maximum number of stored corrections
       CALL init_x()   
       CALL init_par()
       CALL init_inexactlmbm(mc,iout(4))  ! 
       IF (iout(4) /= 0) STOP 'Something wrong with the initial parameters.'
     
       ! CPU-time
       CALL getime(start)
     
       ! Solution
       CALL inexactlmbm(mc,f,iout(1),iout(2),iout(3),iout(4),start)

       ! CPU-time
       CALL getime(fini)


     ! Result (additional printout, remove ONLY -statement from USE initializat)
      
     !     PRINT*
     !     PRINT*,'next    = ',next
     !     PRINT*,'iterm   = ',iout(4)
     !     PRINT*
     !     PRINT*,'f(x)    = ',f
     !     PRINT*,'n       = ',n
     !     PRINT*,'na      = ',na
     !     PRINT*,'mcinit  = ',mcinit
     !     PRINT*,'mc      = ',mc
     !     PRINT*,'mcu     = ',mcu
     !     PRINT*,'nit     = ',iout(1)
     !     PRINT*,'nfe     = ',iout(2)
     !     PRINT*,'nge     = ',iout(3)
     !     PRINT*,'xmax    = ',xmax
     !     PRINT*,'gam     = ',eta
     !     PRINT*,'epsl    = ',epsl
     !     PRINT*,'eps     = ',tolg
     !     PRINT*,'scaling = ',iscale

      
     !     PRINT* 
     !     PRINT*,'Used time = ',fini - start
     !     PRINT* 

       WRITE (6,FMT='(''InexactLMBM_'',I2,''_''I1,1X,''n='',I4,2X, &
             ''Ni='',I7,1X,''Nf='', &
             I7,1X,''Ng='',I7,1X,''Nfg='',I7,1X,''f='',G15.8,2X, &
             ''Term='',I3,2X,''cpu='',F9.4,2X)') &
             mcu,mcinit,n,iout(1),iout(2),iout(3),iout(2)+iout(3) &
             ,f,iout(4),fini - start
       PRINT* 
     !END DO     
  END DO

  STOP

END PROGRAM runinexactlmbm
      
