# InexactLMBM - A Limited Memory Bundle Method for Nonsmooth Optimization with Inexact Information

__InexactLMBM__ is a robust optimization algorithm designed for solving challenging large-scale nonsmooth optimization problems where exact function values and subgradient information are unavailable or prohibitively expensive to compute.
The method extends the [Limited Memory Bundle Method (LMBM)](https://napsu.karmitsa.fi/lmbm/) 
 to explicitly handle inexact information, while preserving LMBM’s strengths for nonsmooth, potentially nonconvex, large-scale problems.

Therefore, __InexactLMBM__ provides:
* __Nonsmooth and nonconvex optimization:__ no convexity assumptions required;
* __Large-scale efficiency:__ limited memory design for high-dimensional problems;
* __Inexact information handling:__ tolerant of noise in function values and subgradients.


## Files included

* runinexactlmbm.f95	
  - Mainprogram for inexactLMBM.
* inexactlmbm.f95	
  - Inexact limited memory bundle method.
* initialization.f95  
  - User-specified initial values for parameters and starting point x. Default values included.
* objfun.f95           
  - User-specified computation of the objective function value and the subgradient.
* subpro.f95	
  - Subprograms for inexactLMBM.
* parameters.f95        
  - Parameters. Inludes modules:
    + r_precision - Precision for reals,
    + param - Parameters,
    + exe_time - Execution time.
* Makefile	
  - makefile.

* tnsunc.f	
  - Large-scale nonsmooth test problems. Includes modules:
    + problem_data - storing global data,
    + large_problems - initialization and computation of test problems and their subgradients.
* noise_utils.f95      
  - Random noise for test problems.

Additionally, the [ferrier_demo](./ferrier_demo) folder contains a complete demonstration of the method applied to Ferrier polynomials with configurable noise levels.


## Installation and usage

The source requires a Fortran compiler (gfortran by default) to be installed. 
To use the software 

1) Modify runinexactlmbm.f95, initialization.f95 and objfun.f95 as needed.
2) Run Makefile (by typing "make").
3) Finally, just type "./runinexactlmbm".

By default, the algorithm returns the final objective function values, the number of used iterations, function and subgradient evaluations, the cause of termination, and the CPU time used. 


## References:

* InexactLMBM:
  - Jenni Lampainen, Kaisa Joki, Napsu Karmitsa, M.M. Mäkelä, "[Inexact Limited Memory Bundle Method](https://arxiv.org/abs/2604.08067)", 2026.


* LMBM:
  - N. Haarala, K. Miettinen, M.M. Mäkelä, "[Globally Convergent Limited Memory Bundle Method for Large-Scale Nonsmooth Optimization](https://link.springer.com/article/10.1007/s10107-006-0728-2)", Mathematical Programming, Vol. 109, No. 1, pp. 181-205, 2007.
  - M. Haarala, K. Miettinen, M.M. Mäkelä, "[New Limited Memory Bundle Method for Large-Scale Nonsmooth Optimization](https://www.tandfonline.com/doi/abs/10.1080/10556780410001689225)", Optimization Methods and Software, Vol. 19, No. 6, pp. 673-692, 2004.

* Nonsmooth Optimization:
  - A. Bagirov, N. Karmitsa, M.M. Mäkelä, "[Introduction to Nonsmooth Optimization: Theory, Practice and Software](https://link.springer.com/book/10.1007/978-3-319-08114-4)", Springer, 2014.

## Acknowledgements
This work was supported by the Research Council of Finland, Projects No. #340182 and #340140, and the [PRIVIDEMA](https://prividema.eu/) project (Privacy Preserving Identity Management for
Digital Wallet and Secure Data Sharing and Processing for Cyber Threat
Intelligence Data) funded by the European Union under Grant Agreement No. 101167964.
Views and opinions expressed are, however, those of the author(s) only and do
not necessarily reflect those of the European Union or the European Cybersecurity Competence Centre. Neither the European Union nor the European
Cybersecurity Competence Centre can be held responsible for them.

   

   
