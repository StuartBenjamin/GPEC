
include ../install/DEFAULTS.inc

IFLAGS = -I../equil -I$(MATHINC)
F90 = $(FC) $(FFLAGS) $(OMPFLAG) $(IFLAGS)
export FFLAGS # for sub-makes

.f.o:
	$(F90) -c $*.f

.F.o:
	$(F90) -c $*.F

LIBDIR = ../lib

LIBS = \
	-llsode \
	-lequil \
	-lvac \

OBJS = \
	debug.o \
	dcon_mod.o \
	mercier.o \
	bal.o \
	fourfit.o \
	sing.o \
	ode_output.o \
	free.o \
	ode.o \
	resist.o \
	dcon.o

# targets

all: lsode equil vacuum dcon

lsode:
	cd ../lsode; make

equil:
	cd ../equil; make

vacuum:
	cd ../vacuum; make


# note we explicitly make pentrc to force sync the compile-time version variable
dcon: $(OBJS)
	$(F90) -o dcon $(OBJS) -L$(LIBDIR) $(LIBS) -L$(MATHDIR) $(MATHLIBS)
	mkdir -p ../bin
	cp -f dcon ../bin

clean:
	rm -f *.o *.mod *.out *.bin sum.dat *~ *.diff dcon

# dependencies

dcon_mod.o: ../equil/spline_mod.mod ../equil/global_mod.mod \
	../equil/equil_mod.mod ../equil/equil_out_mod.mod
mercier.o: dcon_mod.o
bal.o: dcon_mod.o
fourfit.o: ../equil/fspline_mod.mod ../equil/global_mod.mod \
	dcon_mod.o
sing.o: fourfit.o
debug.o: ../equil/local_mod.mod
ode_output.o: dcon_mod.o sing.o debug.o
ode.o: ode_output.o free.o
free.o: ../equil/global_mod.mod ode_output.o
resist.o: dcon_mod.o
dcon.o: ../equil/equil_mod.mod ../equil/equil_out_mod.mod \
	bal.o mercier.o ode.o free.o resist.o
