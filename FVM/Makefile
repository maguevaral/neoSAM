PROGRAM = fvm

opt: $(PROGRAM).opt

debug: $(PROGRAM).dbx

$(PROGRAM).opt: FFLAGS = -O2 -fdefault-real-8
$(PROGRAM).opt: OBJDIR = opt/

$(PROGRAM).dbx: FFLAGS = -g -O0 -fdefault-real-8 -Wall -fcheck=all
$(PROGRAM).dbx: OBJDIR = dbx/

VPATH = code

FOBJS = ?m_constants.o \
        ?m_cdf.o \
        ?MAIN.o \
        ?GENEPAR.o \
        ?FORCING.o \
        ?TRACER.o \
        ?MESH.o \
        ?ADVECTION.o \
        ?DYNAMIC.o \
        ?RADIATION.o \
        ?BCCOLUMN.o \
	?TURBULENCE.o \
	?SURF_FLU.o \
	?DIFFUSION.o \
        ?PRINTRES.o \
	?urban.o \
	?bem.o \
	?bep_new.o \
        ?centerface.o \
        ?date.o \
        ?fortest.o \
        ?gradient.o \
        ?matrixsolver.o \
        ?rural.o \
        ?transfer.o \
	
#FOBJS = ?m_constants.o \
        ?m_cdf.o \
        ?MAIN.o \
        ?GENEPAR.o \
        ?FORCING.o \
        ?TRACER.o \
        ?MESH.o \
        ?ADVECTION.o \
        ?DYNAMIC.o \
        ?RADIATION.o \
	?BCCOLUMN.o \
	?TURBULENCE.o \
	?SURF_FLU.o \
	?DIFFUSION.o \
        ?PRINTRES.o \
	?bep.o \
        ?centerface.o \
        ?date.o \
        ?fortest.o \
        ?gradient.o \
        ?matrixsolver.o \
        ?rural.o \
	?transfer.o \
        	

DEPFILE = make.depend

#----------
# FC   : FORTRAN compiler 
  FC=gfortran



# LIBS = -L$(NETCDF)/lib -lnetcdf # Maine
LIBS = -lnetcdf -lnetcdff # Portable P_CLAPPIER2

# INCLUDE = -I$(NETCDF)/include # Maine
INCLUDE = -I/usr/include # Portable P_CLAPPIER2

#----------

$(PROGRAM).opt $(PROGRAM).dbx : $(PROGRAM).% : $(subst ?,%/,$(FOBJS))
				$(FC) $(FFLAGS) $(subst ?,$(OBJDIR),$(FOBJS)) $(INCLUDE) $(LIBS) -o $@

dbx/%.o opt/%.o: 	%.f
			$(FC) $(FFLAGS) $(INCLUDE) -c $^ -o $@

dbx/%.o opt/%.o: 	%.f90
			$(FC) $(FFLAGS) $(INCLUDE) -c $^ -o $@

#  include $(DEPFILE)

clean_opt:		
	rm -f core $(PROGRAM).opt $(subst ?,$(OBJDIR),$(FOBJS))
clean_dbx:      
	rm -f core $(PROGRAM).dbx $(subst ?,$(OBJDIR),$(FOBJS))
