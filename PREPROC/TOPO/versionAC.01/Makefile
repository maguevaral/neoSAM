PROGRAM = pretopo


debug: $(PROGRAM).dbx

opt: $(PROGRAM).opt

$(PROGRAM).opt: FFLAGS = -O -r8
$(PROGRAM).opt: OBJDIR = opt/

$(PROGRAM).dbx: FFLAGS = -O0 -mp -fpstkchk -g -debug extended -ftrapuv -check bounds -check overflow -check power -check args -check pointer -check uninit -fpe0 -debug-parameters all -traceback -r8
$(PROGRAM).dbx: OBJDIR = dbx/

VPATH = code

FOBJS = ?MAIN.o \
        ?GENEPAR.o \
        ?MESH.o \
        ?PREINP.o \
        ?transfer.o \
	?date.o \
	?preinpNCEP.o \
	?INTERP.o\
	?PRINTRES.o\
	?PRINTINP.o\
	
	

DEPFILE = make.depend

#----------
# FC   : FORTRAN compiler 
 FC=ifort


LIBS = -L/usr/local/netcdf-3.6.2_ifort/lib -lnetcdf          # lpaspc5
# LIBS = -L/usr/local/netcdf/netcdf-3.6.1.ifort/lib -lnetcdf   # lpaspc84

INCLUDE = -I/usr/local/netcdf-3.6.2_ifort/include           # lpaspc5
# INCLUDE = -I/usr/local/netcdf/netcdf-3.6.1.ifort/include    # lpaspc84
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
