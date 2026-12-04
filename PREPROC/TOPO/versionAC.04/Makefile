PROGRAM = pretopo


opt: $(PROGRAM).opt

debug: $(PROGRAM).dbx


$(PROGRAM).opt: FFLAGS = -O
$(PROGRAM).opt: OBJDIR = opt/

$(PROGRAM).dbx: FFLAGS = -O0 -mp -fpstkchk -g -debug extended -ftrapuv -check bounds -check overflow -check power -check args -check pointer -check uninit -fpe0 -debug-parameters all -traceback
$(PROGRAM).dbx: OBJDIR = dbx/

VPATH = code

FOBJS = ?m_constants.o\
        ?utilities.o\
	?m_cdf.o\
	?m_poly.o \
	?m_gtopo30.o \
        ?MAIN.o \
        ?GENEPAR.o \
        ?MESH.o \
	?transfer.o \
	?date.o \
        ?PREINP.o \
	?preinpGTOPO30.o \
	?PRINTINP.o \
	?INTERP.o \
	?PRINTRES.o \

DEPFILE = make.depend

#----------
# FC   : FORTRAN compiler 
 FC=ifort


# LIBS  : libraries required
# LIBS = -L/usr/local/netcdf/netcdf-3.6.1/lib -lnetcdf       # lpaspc84
# LIBS = -L/usr/local/lib/ -lnetcdf                          # lpaspc5
# LIBS = -L/usr/local/netcdf/netcdf-3.6.1.ifort/lib -lnetcdf # lpaspc84
# LIBS = -L/usr/local/netcdf-3.6.1.ifort/lib -lnetcdf        # lpaspc83
# LIBS = -L/usr/local/lib -lnetcdf                           # lpaspc76
# LIBS = -L/opt/netcdf-3.6.2-ifort/lib -lnetcdf # Portable Nadege
LIBS = -L/opt/netcdf-4.0-ifort/lib -lnetcdf # Portable Alain

# INCLUDE : search path for includes
# INCLUDE = -I/usr/local/netcdf/netcdf-3.6.1/include  # lpaspc84
# INCLUDE = -I/usr/local/include                      # lpaspc5
# INCLUDE = -I/usr/local/netcdf-3.6.1.ifort/include   # lpaspc83
# INCLUDE = -I/usr/local/netcdf-3.6.1.ifort/include   # lpaspc83
# INCLUDE = -I/usr/local/include                      # lpaspc76
# INCLUDE = -I/opt/netcdf-3.6.2-ifort/include # Portable Nadege
INCLUDE = -I/opt/netcdf-4.0-ifort/include # Portable Alain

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
