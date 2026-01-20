#*************************************************************************
#* 
#* 	  Makefile for InexactLMBM
#* 
#*    Remove problem specific entries (tnsunc.o, problem_data.mod, and 
#*    large_problems.mod) if using your own problem.
#*
#*************************************************************************

FF = gfortran -O3
OBJ = parameters.o tnsunc.o initialization.o noise_utils.o objfun.o subpro.o inexactlmbm.o runinexactlmbm.o

all:	runInexactLMBM


parameters.o: parameters.f95
	$(FF) -c parameters.f95

# Module files created by parameters.o
r_precision.mod param.mod exe_time.mod: parameters.o

tnsunc.o: r_precision.mod tnsunc.f95
	$(FF) -c tnsunc.f95

# Module files created by tnsunc.o
problem_data.mod large_problems.mod: tnsunc.o

noise_utils.o: r_precision.mod noise_utils.f95
	$(FF) -c noise_utils.f95

# Module file created by noise_utils.o
noise_utils.mod: noise_utils.o

initialization.o: r_precision.mod param.mod problem_data.mod large_problems.mod noise_utils.mod initialization.f95
	$(FF) -c initialization.f95

# Module file created by initialization.o
initializat.mod: initialization.o

objfun.o: r_precision.mod problem_data.mod large_problems.mod initializat.mod noise_utils.mod objfun.f95
	$(FF) -c objfun.f95

# Module file created by objfun.o
obj_fun.mod: objfun.o

subpro.o: r_precision.mod param.mod subpro.f95
	$(FF) -c subpro.f95

# Module file created by subpro.o
subpro.mod: subpro.o

inexactlmbm.o: r_precision.mod param.mod initializat.mod exe_time.mod obj_fun.mod subpro.mod inexactlmbm.f95
	$(FF) -c inexactlmbm.f95

# Module file created by inexactlmbm.o
inexactlmbm_mod.mod: inexactlmbm.o

runinexactlmbm.o: r_precision.mod initializat.mod exe_time.mod inexactlmbm_mod.mod problem_data.mod noise_utils.mod runinexactlmbm.f95
	$(FF) -c runinexactlmbm.f95

runInexactLMBM: $(OBJ)
	$(FF) -o runInexactLMBM $(OBJ)

clean:	
	rm runInexactLMBM $(OBJ) *.mod
	echo Clean done	