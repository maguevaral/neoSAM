PROGRAM = TAPOM

opt: $(PROGRAM).opt

debug: $(PROGRAM).dbx

$(PROGRAM).opt: FFLAGS = -O2 -fallow-argument-mismatch
$(PROGRAM).opt: OBJDIR = opt/

$(PROGRAM).dbx: FFLAGS = -g -O0
$(PROGRAM).dbx: OBJDIR = dbx/

VPATH = aerosols:aerosols/private:gaschem:gaschem/private:main:meteo:\
	radiation:radiation/private:drydep:drydep/private:mesh:transport \
	transport/private

FOBJS = ?t_main.o ?t_toolbox.o ?t_print.o ?t_mesh.o ?t_trp.o ?ppm.o \
        ?trpX.o ?trpY.o ?trpZ.o ?delt3D.o ?delt1D.o ?unilim.o ?crowley.o \
	?t_diff.o ?t_chem.o ?t_rad.o ?t_meteo.o ?t_dyna.o ?t_icchem.o \
	?t_emis.o ?t_bcond.o ?t_util.o ?t_stock.o \
        ?gridw.o ?sundis.o ?wspec1.o ?gongcho.o ?aeroaq.o ?subtuv.o ?isocom.o \
        ?calcaerod.o ?o2spec.o ?zenith.o ?setno2.o ?zero1.o ?zero2.o \
        ?spline_sti.o ?matrix.o ?gridck.o ?setalb.o ?setso2.o ?racm.o ?phorat.o \
        ?jspec1_racm.o ?sphers.o ?sto2xs.o ?setcld.o ?seto2.o ?setaer.o \
        ?setair.o ?rtlink.o ?teeq.o ?t_aero3d.o ?settmp.o ?setozo.o ?getsq.o \
        ?ps2str.o ?fsum.o ?fchap.o ?addpnt.o ?inter2.o ?schu.o ?inter1.o \
        ?inter3.o ?isorev.o ?isofwd.o ?t_restart.o ?blkdta00.o \
	?t_printcdf.o ?t_trpchem.o ?t_landuse.o ?t_remet.o ?drydep.o \
	?t_drydep.o ?findit.o ?m_constants.o ?m_cdf.o ?remetfile_new.o \

DEPFILE = make.depend

#----------
# FC   : FORTRAN compiler 
FC = gfortran
# FFLAGS = -g -C
# option -xsb for source browsing
#essayer -r8 et -Xlist
#FFLAGS = -g -C -ftrap=invalid
#FFLAGS = -xparallel -Zlp
#FFLAGS = -O -fast

# LIBS  : libraries required 
#LIBS = -L/usr/local/netcdf/netcdf-3.6.1.ifort/lib -lnetcdf # lpaspc84
LIBS = -lnetcdf -lnetcdff # lpaspc83

# INCLUDE : search path for includes
# INCLUDE = -I/usr/local/netcdf/netcdf-3.6.1.ifort/include # lpaspc84
 INCLUDE = -I. -I/usr/include # lpaspc83
#----------

$(PROGRAM).opt $(PROGRAM).dbx : $(PROGRAM).% : $(subst ?,%/,$(FOBJS))
				$(FC) $(FFLAGS) $(subst ?,$(OBJDIR),$(FOBJS)) $(INCLUDE) $(LIBS) -o $@

dbx/%.o opt/%.o: 	%.f
			$(FC) $(FFLAGS) $(INCLUDE) -c $(filter %.f,$^) -o $@

dbx/%.o opt/%.o: 	%.f90
			$(FC) $(FFLAGS) $(INCLUDE) -c $(filter %.f90,$^) -o $@

# ---------------------------------------------------------------------
# Header dependency safety net (added while debugging the Paris smoke run):
# the pattern rules above do NOT track included headers, so editing dim.h
# (or any other shared .h/.inc file) used to leave stale .o files compiled
# with the OLD array layout. Because dim.h fixes the declared dimensions of
# the global arrays, a stale object silently mismatches the ABI of every
# other unit (wrong strides, unwritten array elements full of garbage),
# which showed up as phantom NaNs and zero cell volumes. Making every
# existing object file depend on every header forces a correct rebuild
# whenever any of them changes. Over-rebuild is cheap; silent ABI
# mismatch is not.
# ---------------------------------------------------------------------
ALL_HEADERS := $(shell find . -name '*.h' 2>/dev/null) \
               $(shell find . -name '*.inc' 2>/dev/null)
ALL_OBJS := $(shell find . -name '*.o' 2>/dev/null)
$(ALL_OBJS): $(ALL_HEADERS)

#  include $(DEPFILE)

clean_opt:		
	rm -f core $(PROGRAM).opt $(subst ?,$(OBJDIR),$(FOBJS))
clean_dbx:      
	rm -f core $(PROGRAM).dbx $(subst ?,$(OBJDIR),$(FOBJS))
