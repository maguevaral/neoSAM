SHELL = /bin/sh

TARGET = ext2fvm # name of executable

SRCDIR := src

SRCS := m_constants.f90 \
        m_countdown.f90 \
	phys_const.f90 \
	m_mesh.f90 \
	GENEPAR.f90 \
	MESH.f90 \
        m_poly.f90 \
        m_gtopo30.f90 \
        m_usgs.f90 \
        m_glc2000.f90 \
        m_cdf.f90 \
        m_interpol.f90 \
        utilities.f90 \
        grid.f90 \
        topography.f90 \
        landuse.f90 \
        boundary.f90 \
        main.f90

DEPF := .depend

############## EDITABLE SECTION ENDS HERE ##############

# create object file list
TMP := $(SRCS:.f90=.o)
OBJS := $(TMP:.f=.o)

# default flags
F90  := f90
F77  := $(F90)
FDBG := -g -C
FOPT := -O
FINC := 
FLD  := 

# machine dependent section
OS:= $(shell uname -s)
ifeq ($(OS),Darwin)
  FNAME := absoft
  F90 := /Applications/Development/Absoft/bin/f95
endif
ifeq ($(OS),Linux)
  FNAME := intel
  F90 := ifort
endif
ifndef F90
  $(error No default compiler present for $(OS) platform!)
endif

# compiler dependent section
ifeq ($(FNAME),absoft)
  F90  := /Applications/Development/Absoft/bin/f95
  F77  := $(F90)
  #FDBG := -g -Rb -Rc -Rs -Rp -N11 -N113
  FDBG := -B18 -et -g -N6 -Rb -Rs
  FOPT := -O
  FINC :=
  FLD  := -lU77
endif
ifeq ($(FNAME),intel)
  F90  := ifort
  F77  := $(F90)
  FDBG := -O0 -mp -fp-stack-check -g -debug extended -ftrapuv -check bounds -check overflow -check power -check args -check pointer -check uninit -fpe0 -debug-parameters all -traceback
  FOPT := -fast -Ob2
  FINC := 
  FLD  := 
endif

# choose compiler options
ifdef DEBUG
  FFLAGS = $(FDBG)
else
  FFLAGS = $(FOPT)
endif

# NetCDF section
  NINC := /usr/local/netcdf/netcdf-3.6.1.ifort/include # lpaspc84
  FINC := $(FINC) -I$(NINC)
  FLD  := $(FLD) -L/usr/local/netcdf/netcdf-3.6.1.ifort/lib -lnetcdf # lpaspc84


# definition of phony targets

.PHONY : opt debug test clean backup depend

debug : 
	$(MAKE) -C $(SRCDIR) $(DEPF)
	$(MAKE) -C $(SRCDIR) DEBUG=debug ../$(TARGET)

opt : 
	$(MAKE) -C $(SRCDIR) $(DEPF)
	$(MAKE) -C $(SRCDIR) ../$(TARGET)

test : 
	( cd test/; ./clean_all.sh; ./run_all.sh )

clean : 
	-$(RM) *~ *.nc *.par *.jnl $(SRCDIR)/$(DEPF)* $(SRCDIR)/*.o $(SRCDIR)/*.mod $(SRCDIR)/*.MOD $(SRCDIR)/*~
#	(cd test; ./clean_all.sh)

backup : clean
	tar cvf `date +"bkp/bkp_%d.%m.%Y_%H:%M:%S.tar"` `ls | grep -v bkp`

depend : 
	$(MAKE) -C $(SRCDIR) $(DEPF)

# definition of targets and rules

../$(TARGET) : $(DEPF) $(OBJS)
	$(F90) $(FFLAGS) $(FINC) $(OBJS) $(FLD) -o ../$(TARGET)

$(DEPF) : $(SRCS)
	-$(RM) $(DEPF)*
	./sfmakedepend.pl -f $(DEPF) $(SRCS)
	ln -s $(DEPF) $(DEPF).inc

netcdf.mod : $(NINC)/netcdf.mod
	ln -s $(NINC)/netcdf.mod .

%.o : %.f90
	$(F90) $(FFLAGS) $(FINC) -c $*.f90

%.o : %.f
	$(F77) $(FFLAGS) $(FINC) -c $*.f

# include dependency file

-include $(DEPF).inc

# DO NOT DELETE THIS LINE - used by make depend
