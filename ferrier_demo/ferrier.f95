!***********************************************************************************
!*
!*
!*     * Ferrier test problems *
!*
!*     by Napsu Karmitsa (2025) with assistance from Anthropic's Claude 3 Sonnet
!*
!*
!***********************************************************************************
!*
!*
!*     File ferrier.f95 includes functions for computation of five different
!*     Ferrier polynomials and their subgradients. The module also provides
!*     separate functions to add controlled noise to function values and/or
!*     gradients with customizable noise levels, useful for testing optimization 
!*     algorithms under different noisy conditions.
!*     
!*     MODULE ferrier_polynomials includes the following functions and 
!*     subroutines:
!*
!*     S   compute_ferrier                 Computation of the value of the Ferrier
!*                                           function.
!*     S   compute_ferrier_with_gradient   Computation of the value and the subgradient
!*                                           of the Ferrier function.
!*     S   compute_ferrier_gradient        Computation of only the subgradient
!*                                           of the Ferrier function.
!*     F   h_i                             Computation of h_i(x) = (i*x_i^2 - 2*x_i) 
!*                                           + sum(x_j) for j=1 to n
!*     S   compute_h_values                Computation of all h_i values for i=1 to n
!*     S   generate_initial_point          Generate a standard initial point
!*     S   init_random_seed                Initialization of random seed with system clock
!*     S   set_random_seed                 Initialization of random seed with a specific seed value  
!*
!*     In addition to these modules, this file requires MODULE r_precision
!*     which is defined in parameters.f95 (alternatively, you may uncomment 
!*     MODULE r_precision from below if you do not have it elsewhere).
!*

!MODULE r_precision ! 
!  IMPLICIT NONE
!  INTEGER, PARAMETER, PUBLIC :: prec = SELECTED_REAL_KIND(2*PRECISION(1.0))  ! old DOUBLE PRECISION
!!  INTEGER, PARAMETER, PUBLIC :: prec = SELECTED_REAL_KIND(12) 
!!  INTEGER, PARAMETER, PUBLIC :: prec = SELECTED_REAL_KIND(6) 
!END MODULE r_precision

MODULE problem_data
    USE r_precision, ONLY : prec 
    IMPLICIT NONE
    INTEGER, SAVE :: func_type  ! Number of the ferrier polynomial
END MODULE problem_data

module ferrier_polynomials
    USE r_precision, ONLY : prec  ! Precision for reals.
    implicit none
   
    private
    public :: compute_ferrier, compute_ferrier_with_gradient, compute_ferrier_gradient, &
    compute_h_values, generate_initial_point   
   
contains


    ! Computes h_i(x) = (i*x_i^2 - 2*x_i) + sum(x_j) for j=1 to n
    function h_i(x, i) result(hi_val)
        real(kind=prec), intent(in) :: x(:)
        integer, intent(in) :: i
        real(kind=prec) :: hi_val
       
        hi_val = (i * x(i)**2 - 2.0d0 * x(i)) + sum(x)
    end function h_i
   
    ! Computes all h_i values for i=1 to n
    subroutine compute_h_values(x, h_values)
       real(kind=prec), intent(in) :: x(:)
       real(kind=prec), intent(out) :: h_values(:)
       integer :: i, n
       
       n = size(x)
       
       do i = 1, n
           h_values(i) = h_i(x, i)
       end do
    end subroutine compute_h_values
   
    ! Main function to compute Ferrier polynomials
    subroutine compute_ferrier(x, func_type, f_value)
       real(kind=prec), intent(in) :: x(:)
       integer, intent(in) :: func_type  ! 1-5 corresponding to f1-f5
       real(kind=prec), intent(out) :: f_value
       
       real(kind=prec), allocatable :: h_values(:)
       integer :: n, i
       real(kind=prec) :: max_h, norm_x
       
       n = size(x)
       allocate(h_values(n))
       
       call compute_h_values(x, h_values)
       
       select case(func_type)
           case(1)
               ! f1(x) = sum(|h_i(x)|) for i=1 to n
               f_value = 0.0d0
               do i = 1, n
                   f_value = f_value + abs(h_values(i))
               end do
               
           case(2)
               ! f2(x) = sum((h_i(x))^2) for i=1 to n
               f_value = 0.0d0
               do i = 1, n
                   f_value = f_value + h_values(i)**2
               end do
               
           case(3)
               ! f3(x) = max(|h_i(x)|) for i=1 to n
               max_h = abs(h_values(1))
               do i = 2, n
                   if (abs(h_values(i)) > max_h) then
                       max_h = abs(h_values(i))
                   end if
               end do
               f_value = max_h
               
           case(4)
               ! f4(x) = sum(|h_i(x)|) + 0.5*|x|^2
               f_value = 0.0d0
               do i = 1, n
                   f_value = f_value + abs(h_values(i))
               end do
               !norm_x = sqrt(sum(x**2))
               !f_value = f_value + 0.5d0 * norm_x**2 ! Täällä lienee turhaa otetaan ensin neliöjuuri ja sitten korotetaan toiseen
               f_value = f_value + 0.5d0 * sum(x**2)
               
           case(5)
               ! f5(x) = sum(|h_i(x)|) + 0.5*|x|
               f_value = 0.0d0
               do i = 1, n
                   f_value = f_value + abs(h_values(i))
               end do
               norm_x = sqrt(sum(x**2))
               f_value = f_value + 0.5d0 * norm_x
               
           case default
               f_value = 0.0d0
               print *, "Error: Invalid function type. Must be 1-5."
       end select
       
       deallocate(h_values)
    end subroutine compute_ferrier
   

    ! Compute only the subgradient of a Ferrier polynomial
    subroutine compute_ferrier_gradient(x, func_type, gradient, h_values_in)
        real(kind=prec), intent(in) :: x(:)
        integer, intent(in) :: func_type  ! 1-5 corresponding to f1-f5
        real(kind=prec), intent(out) :: gradient(:)
        real(kind=prec), intent(in), optional :: h_values_in(:)  ! Optional pre-computed h-values
        
        real(kind=prec), allocatable :: h_values(:)
        real(kind=prec) :: norm_x, h_sign, max_h
        integer :: n, i, j, max_idx
        
        n = size(x)
        
        allocate(h_values(n))
        
        if (present(h_values_in)) then
            h_values = h_values_in  ! Copy the provided h_values
        else
            call compute_h_values(x, h_values)
        end if
        
        gradient = 0.0d0  ! Initialize with zeros
        
        select case(func_type)
            case(1)
                ! f1(x) = sum(|h_i(x)|) for i=1 to n
                do i = 1, n
                    ! Gradient contribution from h_i
                    h_sign = sign(1.0d0, h_values(i))
                    if (h_values(i) == 0.0d0) h_sign = 0.0d0
                    
                    ! Add sign(h_i) to all components (from the sum in h_i)
                    gradient = gradient + h_sign
                    
                    ! Extra term for the diagonal component
                    gradient(i) = gradient(i) + h_sign * (2.0d0 * i * x(i) - 2.0d0)
                end do
                
            case(2)
                ! f2(x) = sum((h_i(x))^2) for i=1 to n
                do i = 1, n
                    ! For each h_i term, calculate its contribution to the gradient
                    do j = 1, n
                        ! Derivative of h_i with respect to x_j
                        if (j == i) then
                            ! For diagonal case: d(h_i)/d(x_i) = (2*i*x_i - 2) + 1
                            gradient(j) = gradient(j) + 2.0d0 * h_values(i) * (2.0d0 * i * x(i) - 2.0d0 + 1.0d0)
                        else
                            ! For off-diagonal: d(h_i)/d(x_j) = 1 (from the sum term)
                            gradient(j) = gradient(j) + 2.0d0 * h_values(i)
                        end if
                    end do
                end do
                
            case(3)
                ! f3(x) = max(|h_i(x)|) for i=1 to n
                max_idx = 1
                max_h = abs(h_values(1))
                
                ! Find the index with max |h_i|
                do i = 2, n
                    if (abs(h_values(i)) > max_h) then
                        max_h = abs(h_values(i))
                        max_idx = i
                    end if
                end do
                
                ! Subgradient of max function
                h_sign = sign(1.0d0, h_values(max_idx))
                if (h_values(max_idx) == 0.0d0) h_sign = 0.0d0
                
                ! Add contribution to all components (from the sum in h_max_idx)
                gradient = gradient + h_sign
                
                ! Extra term for the max index component
                gradient(max_idx) = gradient(max_idx) + h_sign * (2.0d0 * max_idx * x(max_idx) - 2.0d0)
                
            case(4)
                ! f4(x) = sum(|h_i(x)|) + 0.5*|x|^2
                do i = 1, n
                    ! Gradient contribution from h_i
                    h_sign = sign(1.0d0, h_values(i))
                    if (h_values(i) == 0.0d0) h_sign = 0.0d0
                    
                    ! Add sign(h_i) to all components (from the sum in h_i)
                    gradient = gradient + h_sign
                    
                    ! Extra term for the diagonal component
                    gradient(i) = gradient(i) + h_sign * (2.0d0 * i * x(i) - 2.0d0)
                end do
                
                ! Gradient of 0.5*|x|^2 is x
                gradient = gradient + x
                
            case(5)
                ! f5(x) = sum(|h_i(x)|) + 0.5*|x|
                do i = 1, n
                    ! Gradient contribution from h_i
                    h_sign = sign(1.0d0, h_values(i))
                    if (h_values(i) == 0.0d0) h_sign = 0.0d0
                    
                    ! Add sign(h_i) to all components (from the sum in h_i)
                    gradient = gradient + h_sign
                    
                    ! Extra term for the diagonal component
                    gradient(i) = gradient(i) + h_sign * (2.0d0 * i * x(i) - 2.0d0)
                end do
                
                ! Gradient of 0.5*|x| is 0.5*x/|x|
                norm_x = sqrt(sum(x**2))
                if (norm_x > 1.0d-10) then
                    gradient = gradient + 0.5d0 * x / norm_x
                end if
                
            case default
                gradient = 0.0d0
                print *, "Error: Invalid function type. Must be 1-5."
        end select
        
        deallocate(h_values)
    end subroutine compute_ferrier_gradient

   ! Computes a Ferrier polynomial and its gradient/subgradient
   subroutine compute_ferrier_with_gradient(x, func_type, f_value, gradient)
       real(kind=prec), intent(in) :: x(:)
       integer, intent(in) :: func_type  ! 1-5 corresponding to f1-f5
       real(kind=prec), intent(out) :: f_value
       real(kind=prec), intent(out) :: gradient(:)
       
       real(kind=prec), allocatable :: h_values(:)
       real(kind=prec) :: norm_x, h_sign, max_h
       integer :: n, i, j, max_idx
       
       n = size(x)
       allocate(h_values(n))
       
       call compute_h_values(x, h_values)
       gradient = 1.0d0  ! Initialize with 1 (for sum term in h_i)
       
       select case(func_type)
          case(1)
            ! f1(x) = sum(|h_i(x)|) for i=1 to n
            f_value = 0.0d0
         
            ! Initialize gradient with zeros
            gradient = 0.0d0
         
            do i = 1, n
                f_value = f_value + abs(h_values(i))
             
               ! Gradient contribution from h_i
               h_sign = sign(1.0d0, h_values(i))
               if (h_values(i) == 0.0d0) h_sign = 0.0d0
             
               ! Add sign(h_i) to all components (from the sum in h_i)
               gradient = gradient + h_sign
             
               ! Extra term for the diagonal component
               gradient(i) = gradient(i) + h_sign * (2.0d0 * i * x(i) - 2.0d0)
            end do
               
            case(2)
               ! f2(x) = sum((h_i(x))^2) for i=1 to n
               f_value = 0.0d0
               gradient = 0.0d0
               
               do i = 1, n
                   f_value = f_value + h_values(i)**2
                   
                   ! For each h_i term, calculate its contribution to the gradient
                   do j = 1, n
                       ! Derivative of h_i with respect to x_j
                       if (j == i) then
                           ! For diagonal case: d(h_i)/d(x_i) = (2*i*x_i - 2) + 1
                           gradient(j) = gradient(j) + 2.0d0 * h_values(i) * (2.0d0 * i * x(i) - 2.0d0 + 1.0d0)
                       else
                           ! For off-diagonal: d(h_i)/d(x_j) = 1 (from the sum term)
                           gradient(j) = gradient(j) + 2.0d0 * h_values(i)
                       end if
                   end do
               end do               
               
           case(3)
               ! f3(x) = max(|h_i(x)|) for i=1 to n
               max_idx = 1
               max_h = abs(h_values(1))
               
               do i = 2, n
                   if (abs(h_values(i)) > max_h) then
                       max_h = abs(h_values(i))
                       max_idx = i
                   end if
               end do
               
               f_value = max_h
               
               ! Subgradient of max function
               gradient = 0.0d0  ! Start with zeros
               h_sign = sign(1.0d0, h_values(max_idx))
               if (h_values(max_idx) == 0.0d0) h_sign = 0.0d0

               ! Add contribution to all components (from the sum in h_max_idx)
               gradient = gradient + h_sign
    
               gradient(max_idx) = gradient(max_idx) + h_sign * (2.0d0 * max_idx * x(max_idx) - 2.0d0)
               
            case(4)
               ! f4(x) = sum(|h_i(x)|) + 0.5*|x|^2
               f_value = 0.0d0
               
               ! Initialize gradient with zeros
               gradient = 0.0d0
               
               do i = 1, n
                   f_value = f_value + abs(h_values(i))
                   
                   ! Gradient contribution from h_i
                   h_sign = sign(1.0d0, h_values(i))
                   if (h_values(i) == 0.0d0) h_sign = 0.0d0
                   
                   ! Add sign(h_i) to all components (from the sum in h_i)
                   gradient = gradient + h_sign
                   
                   ! Extra term for the diagonal component
                   gradient(i) = gradient(i) + h_sign * (2.0d0 * i * x(i) - 2.0d0)
               end do
               
               ! Add contribution from 0.5*|x|^2
               f_value = f_value + 0.5d0 * sum(x**2)
               
               ! Gradient of 0.5*|x|^2 is x
               gradient = gradient + x
           
           case(5)
               ! f5(x) = sum(|h_i(x)|) + 0.5*|x|
               f_value = 0.0d0
               
               ! Initialize gradient with zeros
               gradient = 0.0d0
               
               do i = 1, n
                   f_value = f_value + abs(h_values(i))
                   
                   ! Gradient contribution from h_i
                   h_sign = sign(1.0d0, h_values(i))
                   if (h_values(i) == 0.0d0) h_sign = 0.0d0
                   
                   ! Add sign(h_i) to all components (from the sum in h_i)
                   gradient = gradient + h_sign
                   
                   ! Extra term for the diagonal component
                   gradient(i) = gradient(i) + h_sign * (2.0d0 * i * x(i) - 2.0d0)
               end do
               
               ! Add contribution from 0.5*|x|
               norm_x = sqrt(sum(x**2))
               f_value = f_value + 0.5d0 * norm_x
               
               ! Gradient of 0.5*|x| is 0.5*x/|x|
               if (norm_x > 1.0d-10) then
                   gradient = gradient + 0.5d0 * x / norm_x
               else
                   ! For x near zero, the subgradient can be any vector with norm <= 0.5
                   ! We'll use the zero vector as a safe choice
               end if
               
           case default
               f_value = 0.0d0
               gradient = 0.0d0
               print *, "Error: Invalid function type. Must be 1-5."
       end select
       
       deallocate(h_values)
   end subroutine compute_ferrier_with_gradient
   
   ! Generate initial point x1 = [1, 1/4, 1/9, ..., 1/n²]
   subroutine generate_initial_point(n, x)
       integer, intent(in) :: n
       real(kind=prec), intent(out) :: x(n)
       integer :: i
       
       do i = 1, n
           x(i) = 1.0d0 / (i*i)
       end do
   end subroutine generate_initial_point
   
   ! Add noise to function and gradient values
end module ferrier_polynomials