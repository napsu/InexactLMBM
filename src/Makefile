#*************************************************************************
#* 
#* 	  Makefile for InexactLMBM
#* 
#*    Remove problem specific entries (tnsunc.o, problem_data.mod, and 
#*    large_problems.mod) if using your own problem.
#*************************************************************************

FF = gfortran -O3
OBJ = parameters.o tnsunc.o initialization.o objfun.o subpro.o inexactlmbm.o runinexactlmbm.o

all:	runInexactLMBM


parameters.o: parameters.f95
	$(FF) -c parameters.f95

tnsunc.o: r_precision.mod tnsunc.f95
	$(FF) -c tnsunc.f95

initialization.o: r_precision.mod param.mod problem_data.mod large_problems.mod initialization.f95
	$(FF) -c initialization.f95

objfun.o: r_precision.mod problem_data.mod large_problems.mod objfun.f95
	$(FF) -c objfun.f95

subpro.o: r_precision.mod param.mod subpro.f95
	$(FF) -c subpro.f95

inexactlmbm.o: r_precision.mod param.mod initializat.mod exe_time.mod obj_fun.mod subpro.mod inexactlmbm.f95
	$(FF) -c inexactlmbm.f95

runinexactlmbm.o: r_precision.mod initializat.mod exe_time.mod inexactlmbm_mod.mod problem_data.mod runinexactlmbm.f95
	$(FF) -c runinexactlmbm.f95

runInexactLMBM: $(OBJ)
	$(FF) -o runInexactLMBM $(OBJ)

clean:	
	rm runInexactLMBM $(OBJ) *.mod
	echo Clean done	