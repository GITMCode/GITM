comma := ,

ABDIR   = ${UADIR}/srcSphereAB
IODIR   = ${DATAREADINDICESDIR}
GLDIR   = ${UADIR}/srcGlow
SAMIDIR = ${UADIR}/srcSAMI
EIEDIR   = ${IEDIR}/lib

include ../Makefile.conf
include ../Makefile.def

include Makefile.DEPEND
include Makefile.RULES


# Auto-detect pnetcdf via pnetcdf-config on PATH. No effect if not installed.
# Keep in sync with CON/Control/src/Makefile in the SWMF tree (if possible).
# := so pnetcdf-config runs once at parse time, not on every expansion.
# Hardcode -lpnetcdf rather than `pnetcdf-config --libs`: some installs
# drop -lpnetcdf from --libs.
PNETCDF_INCDIR := $(shell pnetcdf-config --includedir 2>/dev/null)
PNETCDF_LIBDIR := $(shell pnetcdf-config --libdir     2>/dev/null)
PNETCDF_LINK   := $(if $(PNETCDF_LIBDIR),-L$(PNETCDF_LIBDIR) -lpnetcdf -Wl$(comma)-rpath$(comma)$(PNETCDF_LIBDIR),)
PNETCDF_DEFS   := $(if $(PNETCDF_LIBDIR),-DHavePNetCDF,)
# Lflag1 is GITM's link-flag accumulator; consumed by every ${LINK.f90} below.
Lflag1         += $(PNETCDF_LINK)
# INCL_EXTRA feeds into CFLAG -> Cflag{OPT} (compile-time include search path).
INCL_EXTRA     += $(if $(PNETCDF_INCDIR),-I$(PNETCDF_INCDIR),)
# CFLAG carries -DHavePNetCDF into all compilation units (harmless to non-NetCDF files).
CFLAG          += $(PNETCDF_DEFS)


SEARCH_EXTRA =  -I${ABDIR} \
	 	-I${IODIR} \
		-I${EMPIRICALUADIR} \
		-I${EIEDIR}

MODULES = \
	apexsh.o\
	ModApex.o\
	ModChemistry.o\
	ModConstants.o\
	ModEUV.o\
	ModElectrodynamics.o\
	ModGITM.o\
	ModGITMImplicit.o\
	ModHwm14.o\
	ModInputs.o\
	ModLimiter.o\
	ModMagTrace.o\
	ModOrbital.o\
	ModPlanet.o\
	ModRates.o\
	ModRCMR.o \
	ModReadGitm3d.o\
	ModSami.o\
	ModSatellites.o\
	ModOutputVarRegistry.o\
	ModOutputContainer.o\
	ModOutputProducers.o\
	ModOutputBackend.o\
	ModOutputMPIIO.o\
	ModOutputNetCDF.o\
	ModSize.o\
	ModSources.o\
	ModSphereInterface.o\
	ModTides.o\
	ModTime.o\
	ModTimingGITM.o\
	ModUser.o \
	ModVertical.o\
	ModHmeModel.o\
	ModCO2Fomichev.o\
	ModB107.o\
	ModSolarWindMean.o\
	ModGITMVersion.o


OBJECTS = \
	add_sources.o\
	advance.o\
	advance_horizontal.o\
	advance_vertical.o\
	apex_more.o\
	apex_routines.o\
	aurora.o\
	calc_avesza.o\
	calc_chemistry.o\
	calc_conduction.o\
	calc_efield.o\
	calc_electrodynamics.o\
	calc_electron_temperature.o\
	calc_euv.o\
	calc_ion_drag.o\
	calc_ion_v.o\
	calc_ir_heating.o\
	calc_neutral_friction.o\
	calc_physics.o\
	calc_pressure.o\
	calc_rates.o\
	calc_sources.o\
	calc_tec.o \
	calc_timestep.o\
	calc_viscosity.o\
	chapman.o\
	check_for_nans.o\
	divergence.o\
	exchange_messages_sphere.o\
	finalize.o\
	get_glow.o\
	get_location.o \
	get_potential.o\
	gradient.o\
	initialize.o\
	init_altitude.o\
	init_b0.o\
	init_grid.o\
	init_iri.o\
	init_mpi.o\
	init_msis.o\
	library.o\
	logfile.o\
	lubksb.o\
	ludcmp.o\
	output.o\
	output_common.o\
	overwrite.o\
	planet.o\
	RCMR_routines.o \
	read_inputs.o\
	read_ACE_data.o\
	read_f107.o\
	read_MHDIMF_Indices_new.o\
	read_NGDC_Indices_new.o\
	read_NOAAHPI_Indices_new.o\
	read_OMNIWEB_Ap_Indices_new.o\
	read_sme.o\
	restart.o\
	satellites.o\
	set_inputs.o\
	set_horizontal_bcs.o\
	set_vertical_bcs.o\
	stop_file.o\
	stretch_grid.o\
	tides.o\
	time_routines.o\
	timing.o\
	user.o \
	vertical_solver_ausm.o\
	vertical_solver_rusanov.o\
	write_output.o

SAMI_EXTRAS = \
	ModSamiInterp.o \
	ModCoupSAMI3.o \
	init_mpi_w_sami.o \
	main_w_sami.o 

OBJECTS_EXE  = main.o ${OBJECTS} ${MODULES}
OBJECTS_SAMI = ${OBJECTS} ${MODULES} ${SAMI_EXTRAS}

DEPEND:
	@perl ${SCRIPTDIR}/depend.pl ${SEARCH} ${SEARCH_EXTRA} ${OBJECTS_EXE}

DEPENDSAMI:
	@perl ${SCRIPTDIR}/depend.pl ${SEARCH} ${SEARCH_EXTRA} ${OBJECTS_EXE}

EXE = ${BINDIR}/GITM.exe

SAMIEXE = ${BINDIR}/GITMSAMI.exe

GITM:	DEPEND
	@rm -f GITM.exe
	@make ${EXE}
	@echo
	@echo "${EXE} has been created"
	@echo

${EXE}:	${OBJECTS_EXE}
	${LINK.f90} -o ${EXE} ${OBJECTS_EXE} \
		-L${ABDIR} -lSphere \
		-L${LIBDIR} -lEMPIRICALUA -lINDICES -lSHARE \
		-L${EIEDIR} -lIE \
		-L${GLDIR} -lGLOW ${LBLAS} ${Lflag1}

SAMI:	DEPENDSAMI
	@make ${SAMIEXE}
	@echo "${SAMIEXE} has been created"

${SAMIEXE}:	${OBJECTS_SAMI}
		${LINK.f90} -o ${SAMIEXE} ${OBJECTS_SAMI} \
		-L${ABDIR} -lSphere \
		-L${IEDIR} -lIE \
		-L${LIBDIR} -lEMPIRICALUA -lINDICES -lSHARE \
		-L${GLDIR} -lGLOW ${LBLAS} \
		-L${SAMIDIR}/src -lSAMI3 \
		${Lflag1}

POST:	PostProcess.o
	${LINK.f90} ${Lflag2} -o PostGITM.exe PostProcess.o

MY_LIB = libGITM.a

LIB:	DEPEND
	make ${MY_LIB}
	@echo
	@echo ${MY_LIB} has been brought up to date.
	@echo

${MY_LIB}: ${LIBPREV} ${MF} ${MODULES} ${OBJECTS}
	mv -f ${LIBPREV} ${MY_LIB}
	${AR} ${MY_LIB} ${OBJECTS} ${MODULES}


distclean: clean
	rm -f 	ModSize.f90 \
		ModPlanet.f90 \
		ModChemistry.f90 \
		ModRates.f90 \
		aurora.f90 \
		calc_chemistry.f90 \
		calc_electron_temperature.f90 \
		calc_ion_density.f90 \
		calc_neutral_density.f90 \
		calc_rates.f90 \
		init_iri.f90 \
		init_msis.f90 \
		output.f90 \
		planet.f90 \
		set_vertical_bcs.f90
