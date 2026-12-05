PROGRAM = pretopo

opt: $(PROGRAM).opt

debug: $(PROGRAM).dbx

# Global settings
FC = gfortran
VPATH = code
INCLUDE = -I/usr/include
LIBS = -lnetcdf -lnetcdff

# Object files (without directory)
FOBJS = m_constants.o \
        utilities.o \
        m_cdf.o \
        m_poly.o \
        m_gtopo30.o \
        MAIN.o \
        GENEPAR.o \
        MESH.o \
        transfer.o \
        date.o \
        PREINP.o \
        preinpGTOPO30.o \
        PRINTINP.o \
        INTERP.o \
        PRINTRES.o

# Optimized build
OPT_FFLAGS = -O2 -fdefault-real-8 -fallow-argument-mismatch
OPT_OBJDIR = opt/
OPT_OBJS = $(addprefix $(OPT_OBJDIR),$(FOBJS))

$(PROGRAM).opt: $(OPT_OBJS)
	$(FC) $(OPT_FFLAGS) $(OPT_OBJS) $(INCLUDE) $(LIBS) -o $@

# Debug build
DBX_FFLAGS = -g -O0 -fdefault-real-8 -Wall -fcheck=all
DBX_OBJDIR = dbx/
DBX_OBJS = $(addprefix $(DBX_OBJDIR),$(FOBJS))

$(PROGRAM).dbx: $(DBX_OBJS)
	$(FC) $(DBX_FFLAGS) $(DBX_OBJS) $(INCLUDE) $(LIBS) -o $@

# Compile rules
$(OPT_OBJDIR)%.o: %.f
	@mkdir -p $(OPT_OBJDIR)
	$(FC) $(OPT_FFLAGS) $(INCLUDE) -c $< -o $@

$(OPT_OBJDIR)%.o: %.f90
	@mkdir -p $(OPT_OBJDIR)
	$(FC) $(OPT_FFLAGS) $(INCLUDE) -c $< -o $@

$(DBX_OBJDIR)%.o: %.f
	@mkdir -p $(DBX_OBJDIR)
	$(FC) $(DBX_FFLAGS) $(INCLUDE) -c $< -o $@

$(DBX_OBJDIR)%.o: %.f90
	@mkdir -p $(DBX_OBJDIR)
	$(FC) $(DBX_FFLAGS) $(INCLUDE) -c $< -o $@

clean_opt:
	rm -rf $(OPT_OBJDIR) $(PROGRAM).opt core

clean_dbx:
	rm -rf $(DBX_OBJDIR) $(PROGRAM).dbx core
