## Builds the tomography inversion and posterior postprocessor.
## Reference: https://doi.org/10.26443/seismica.v5i2.3245
FC = gfortran
FFLAGS ?= -O3 -fbacktrace -fcheck=all -fopenmp

OBJECTS = mod_env.o Inversion_utils.o

.PHONY: all clean

all: trans_D_tomo_profile grid_models

trans_D_tomo_profile: trans_D_tomo_profile.f90 $(OBJECTS)
	$(FC) $(FFLAGS) -o $@ $< $(OBJECTS)

grid_models: grid_models.f90 $(OBJECTS)
	$(FC) $(FFLAGS) -o $@ $< $(OBJECTS)

mod_env.o: mod_env.f90
	$(FC) $(FFLAGS) -c $<

Inversion_utils.o: Inversion_utils.f90 mod_env.o
	$(FC) $(FFLAGS) -c $<

clean:
	rm -f *.o *.mod *.exe trans_D_tomo_profile trans_D_tomo grid_models

