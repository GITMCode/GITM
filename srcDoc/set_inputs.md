# All Inputs

When running, GITM looks for a file called `UAM.in` in the same directory as the
executable. This is where all of the settings for a run are read from.

This plain-text file can contain comments and other notes which will not be used. Only
sections that begin with a `#` and match one of the GITM's settings are actually read.
GITM will print a message if it finds a line that begins with `#` that was not used.

For example, in the following snippet, only the first block of text will be recognized
as a valid setting:

```
#LOGFILE
10.0

# LOGFILE
10.0       not read, space after # in first line

#LOG_FILE
10.0       not read, key does not match

#LOGFILE
 10.0      will cause error, space before value!

```

This allows us to add comments or descriptors, if we wish.

## General Configuration

### STARTTIME

This sets the starting time of the simulation. Even when you restart,
the starttime should be to the real start time, not the restart time.

    #STARTTIME
    iYear    (integer)
    iMonth   (integer)
    iDay     (integer)
    iHour    (integer)
    iMinute  (integer)
    iSecond  (integer)

### ENDTIME

This sets the ending time of the simulation.

    #ENDTIME
    iYear    (integer)
    iMonth   (integer)
    iDay     (integer)
    iHour    (integer)
    iMinute  (integer)
    iSecond  (integer)


### ALTITUDE

With a stretched grid (`UseStretchedAltitude = T`), altitudes are spaced
`dHFactor` times the scale height reported by MSIS at the equator, starting
from AltMin. AltMax is a maximum allowed altitude, not a target: if the grid
built at `dHFactor` fits below it that spacing is used, and if it overshoots
`dHFactor` is reduced until the top level fits. `dHFactor` is never raised,
so a grid that cannot reach AltMax stops short of it. Give a negative AltMax
to ask for no ceiling, leaving `AltMaxLimit` (`ModInputs.f90`, 1100 km on
Earth) as the only one.

With `UseStretchedAltitude = F` the grid is uniform between AltMin and
AltMax, `dHFactor` is unused, and AltMax must be given.

    #ALTITUDE
    AltMin                (real, km)
    AltMax                (real, km)
    UseStretchedAltitude  (logical)


### DHFACTOR

This sets the vertical spacing, in units of scale height. The altitudes
are spaced this many scale heights apart, using MSIS (on Earth) near the
subsolar point.

Left unset, `dHFactor` starts at 0.3, the coarsest spacing GITM is tested
at, and is reduced as far as needed to keep the top of the grid under AltMax
(see `#ALTITUDE`). Setting it here caps that search at your value instead;
setting it alongside AltMax skips the search and uses both as given, which
is how to run coarser than 0.3 or above `AltMaxLimit`.

The spacing and top that were actually used are echoed to
`run_information.txt`, so those record the grid that ran rather than the
request. A run reporting a `dHFactor` below 0.3 was limited by AltMax, and
the startup message names the `nAlts` to recompile with to get the spacing
back.

    #DHFACTOR
    dHFactor              (real, scale-heights)


### GRID

If LatStart and LatEnd are set to < -90 and > 90, respectively, then
GITM does a whole sphere. If not, it models between the two. If you want
to do 1-D, set nLons=1, nLats=1 in ModSizeGitm.f90, then recompile, then
set LatStart and LonStart to the point on the Globe you want to model.

    #GRID
    nBlocksLon   (integer)
    nBlocksLat   (integer)
    LatStart     (real)
    LatEnd       (real)
    LonStart     (real)
    LonEnd       (real)


### RESTART

    #RESTART
    DoRestart   (logical)

When doing a restart, GITM will look for "restart files" in `UA/restartIN/`. These files
are automatically created when running, so you do not have to move anything to restart
a failed run.

A common use case for restarts is where we stop a run after initializing and then
restart it with different settings. 
For example, maybe we scheduled a run to stop at 12:00 after 36 hours of 
initialization, but now want it to continue with some different settings. To do this:

- Create new run directories for each of the different settings. Since GITM outputs are
  named with the output time, the subsequest runs may overwrite existing files. It is
  up to you on how you want to do this.
- Copy the restart files from the initial runs so the new runs can find them. We need
  all of the files in UA/restartOUT/, so one way to do this is to run
  `cp run_initial/UA/restartOUT/* run_setting01/UA/restartIN/`.
- Copy all of the input files (UAM.in, IMF, SME, etc) from the initial run directory to
  the new one: 
  `cp run_initial/*.dat run_initial/UAM.in run_initial/*.txt run_setting01/`
- Modify the new UAM file however you want. Take note of the important notes below
- Run `GITM.exe` from the new directory

!!! note "Some important notes on restarts"
    - Do not change the start time when restarting! The start time in the original and
      "restart" UAM.in file must be the same. This is because of how GITM handles
      temperature and altitude.
    - The end time can be increased in the new UAM.in file. 
    - If you do not specify the `#RESTART` flag GITM will not know to restart, even if the
      files are present.

### SAVEPLOT

The DtRestart variable sets the time in between writing full restart
files to the UA/restartOUT directory. This sets the output files. The most common
type is 3DALL, which outputs all primary state variables. 

Other types include : 3DALL, 3DNEU, 3DION, 3DTHM, 3DCHM, 3DLST, 3DGLO,
3DMAG, 3DMOH, 3DMOV, 3DEMI, 3DHME, 3DUSR, 2DGEL, 2DMEL, 2DTEC, 2DANC, 2DHME,
2DUSR, 1DALL, 1DGLO, 1DTHM, 1DNEW, 1DCHM, 1DEMI, 1DUSR, 0DALL, 0DUSR. DtPlot sets
the frequency of output

    #SAVEPLOT
    DtRestart     (real, seconds)
    nOutputTypes  (integer)
    Outputtype    (string; 5-character type code, e.g. 3DALL, matched exactly)
    DtPlot        (real, seconds)

!!! warning "`3DGLO` and `1DGLO` stop the run"
    Both are valid type codes. GLOW itself runs when `#GLOW` is on
    (`get_glow.f90` fills `vEmissionRate`), but neither output type is
    wired to it: their fills put placeholder zeros, which would look like
    real measurements. GITM therefore halts if either appears in
    `#SAVEPLOT`. Remove the type to continue, or point the fills at
    `vEmissionRate`.

### PLOTTIMECHANGE

This allows you to change the output cadence of the files for a limited
time. If you have an event then you can output much more often during
that event.

Specify the start and end time the new cadence will be used for, followed by the new Dt
for each output type. This example would be for two output types:

    #PLOTTIMECHANGE
    yyyy mm dd hh mm ss ms  (start)
    yyyy mm dd hh mm ss ms  (end)
    DtOutputType1           (real, seconds)
    DtOutputType2           (real, seconds)


### LOGFILE

You really want a log file. They are very important. It is output in
UA/data/log\*.dat. You can output the log file at whatever frequency you
would like, but if you set dt to some very small value, you will get an
output every iteration, which is probably a good thing.

    #LOGFILE
    DtLogFile   (real, seconds)

### CCMCFILENAME

Typicaly file is named (e.g.) 1DALL_yymmdd_hhmmss.bin With this it will
be named 1DALL_GITM_yyyy-mm-ddThh-mm-ss.bin

    #CCMCFILENAME
    UseCCMCFileName    (logical)


### SAVEHIMEPLOT

    #SAVEHIMEPLOT
    HIMEPlotLonStart  (real)
    HIMEPlotLonEnd    (real)
    HIMEPlotLatStart  (real)
    HIMEPlotLatEnd    (real)

### SATELLITES

See [this page](common_inputs.md#satellite-section) for more details.

    #SATELLITES
    nSats           (integer - max = 115)
    SatFile1        (string)
    SatOutputtype1  (string, 0DUSR or 1DUSR; anything else gives 1DALL)
    DtPlot1         (real, seconds)
    etc...


### APPENDFILES

For satellite files, you can have one single file per satellite, instead
of one for every output. This makes GITM output significantly less
files. It only works for satellite files now.

    #APPENDFILES
    DoAppendFiles    (logical)

### OUTPUTBACKEND

Selects the I/O backend used to write output files. Three backends are available:

- `legacy`: per-block binary files (default; backwards-compatible with all existing tools)
- `mpiio`: single shared binary file written collectively via MPI-IO
- `netcdf`: single self-describing NetCDF file per output type per timestep (requires PnetCDF)

    #OUTPUTBACKEND
    BackendName    (string: legacy | mpiio | netcdf)

If this block is absent, the `legacy` backend is used. See the
[Output Backends](outputs/output_backends.md) page for a full description and
build requirements.

### NETCDFOPTIONS

Options for the `netcdf` backend. The block itself is optional; when present,
`netCDFAppendMethod` is required and `netCDFFileName` is optional.

`netCDFAppendMethod` sets how often files are created:

- `none` (default): one file per output type per outputDt, like the other
  backends (e.g. `3DALL_t021221_235000.nc`).
- `single`: all outputDt in one file per output type (e.g. `3DALL.nc`). Such a
  file can reach hundreds of GB, but some find that easier to manage than many
  small files.
- `daily`: a blend of the two, a new file per day per output type
  (e.g. `3DALL_2002-12-21.nc`).

`single` and `daily` enable multi-time mode: data variables gain an unlimited
time dimension (the first axis in numpy/xarray order), making files directly
usable with xarray and other time-series tools.

`netCDFFileName`, when given, is a run name inserted into every netcdf
filename (e.g. `3DALL_storm1.nc`), letting several runs share one directory.
An unnamed `single`/`daily` run continues the previous leg's file when it is
restarted. Restarted runs with a name write one file per leg (a
`restart_yymmdd_hhmmss` stamp is appended), and named `single`/`daily` runs
refuse to overwrite an existing target file and stop. See
[Output Backends](outputs/output_backends.md) for details.

Has no effect when `#OUTPUTBACKEND` is `legacy` or `mpiio`.

    #NETCDFOPTIONS
    netCDFAppendMethod    (string: single | daily | none)
    netCDFFileName        (string, optional run name)


### DIRECTORIES

This tells GITM where to write output files to, including the log, all outputs and `run_information.txt`.
Without this block GITM uses the directories that `make rundir` creates.

    #DIRECTORIES
    outputDir      (string [UA/data])
    logDir         (string [UA/data])
    restartOutDir  (string [UA/restartOUT])
    restartInDir   (string [UA/restartIN])

- `outputDir` gets the output files, the satellite files and `output_schema.csv`.
- `logDir` gets the log file and `run_information.txt`.
- `restartOutDir` is where restart files are written, and `restartInDir` is where a restart reads them from.

All four lines are needed. The paths are relative to the run directory (or absolute), and cannot contain spaces.
GITM does not create the directories: it stops at startup if it cannot write to `outputDir`, `logDir` or `restartOutDir`.

`post_process.py` reads this block from `UAM.in`, so it finds the output and log files wherever they are.
A run coupled through the SWMF should leave the directories alone: the SWMF interface writes to `UA/data` and `UA/restartOUT` regardless.


## Drivers

### F107

Sets the F10.7 and 81 day average F10.7. This is used to set the initial
altitude grid, and drive the lower boundary conditions.

    #F107
    f107  (real)
    f107a (real - 81 day average of f107)

### NGDC_INDICES

Reads time-varying drivers from a file in the NGDC/SPIDR text format. This
is the usual way to give GITM a time-varying F10.7: `UA/DataIn/f107.txt`.

    #NGDC_INDICES
    filename  (string)

The reader takes whichever of these blocks the file contains:

- F10.7: `#Element: observed`, `adjusted` or `flux`
- Kp, Ap and Dst: `#Element: kp`, `ap`, `dst`
- IMF Bx, By and Bz (only from an `#Table: IMFMin` table), and solar wind
  speed (`flow`, `swVelX`, `swVelY`, `swVelZ`). If the header mentions GSE,
  the IMF is rotated to GSM.
- Hemispheric power: `#Element: power`

F10.7a is not read from the file: GITM computes it as needed.

### ELECTRODYNAMICS

Sets the sources for, and the time for updating, the high-latitude (and low-latitude)
electrodynamic drivers, such as the potential and the aurora.

See [the electrodynamics page](internals/electrodynamics.md) for more details

    #ELECTRODYNAMICS
    AuroralModel     [fta], fre, pem, ovation, hpi/ihp, amie, zero, etc.
    DtAurora         (real, seconds [60.0])
    PotentialModel   [weimer05], weimer05x, hepmay, amie, zero, etc.
    DtPotential      (real, seconds [60.0])

### WEIMER05X

Settings for the `weimer05x` potential model, which extends Weimer05 past the
edge of its data for extreme solar-wind driving. Only used when the
PotentialModel in `#ELECTRODYNAMICS` is `weimer05x`; the defaults below apply if
the command is left out. See [the electrodynamics page](internals/electrodynamics.md#weimer05x).

    #WEIMER05X
    AmpLaw      [ridley], hillsiscoe, or none (potential growth past the edge)
    AvgWindow   (real, optional) seconds, > 0 [2100.0], trailing mean of the inputs
    Delay       (real, optional) seconds, >= 0 [600.0], the window ends this long before
                the time the drivers are sampled
    EdgeB       (real, optional) nT, > 0 [34.0], cap on |(By,Bz)|, as a vector
    EdgeV       (real, optional) km/s, > 0 [750.0], cap on |V|

### IEREFERENCEALT

The altitude (km) where the high-latitude drivers meet the grid. The aurora is
mapped from the magnetic grid at this altitude, and the hemispheric power is
integrated over cells at this altitude. The nearest model level is used, 
and it is printed at startup.

    #IEREFERENCEALT
    IEReferenceAlt   (real, km [120.0])


### HPI

This sets the hemispheric power of the aurora. Typical it ranges from
1-1000, although 20 is a nominal, quiet time value.

    #HPI
    HemisphericPower  (real)

### NOAAHPI_INDICES

Reads a time-varying hemispheric power (GW) from a NOAA POES hemispheric
power file. Both NOAA layouts are accepted.
The hemispheric power drives the `fre`/`ihp`/`hpi` and `pem` auroral models,
and `NormalizeAuroraToHP` in `#AURORAMODS` scales the aurora to it.

    #NOAAHPI_INDICES
    filename       (string)
    doSeparateHPI  (logical [F], optional)

The file holds a value for each hemisphere, tagged `(N)` or `(S)`. With
`doSeparateHPI = F` the two are merged into one time series used for both
hemispheres. With `T` each hemisphere gets its own power, and GITM stops if
the file does not have enough points in each hemisphere.

The hemispheric power can only be set once: GITM stops if `#SME_INDICES` also sets it.

### KP

GITM will not use this unless the Foster electric
field model is used.

    #KP
    kp  (real)


### SOLARWIND

This sets the driving conditions for the high-latitude electric field
models. This is static for the whole run, though. It is better to use
the MHD_INDICES command to have dynamic driving conditions.

    #SOLARWIND
    bx  (real)
    by  (real)
    bz  (real)
    vx  (real)
    swn (real)

### SME_INDICES

Reads the auroral electrojet indices (AE, AL and AU) from an OMNI/SuperMAG
file. The `fta` auroral model needs AU and AL. Optionally, the
hemispheric power can be derived from AE as well.

    #SME_INDICES
    SMEFile        (string)
    OnsetFile      (string, 'none' usually)
    doUseAeForHp   (logical [F])
    doSeparateHPI  (logical [F])

- `SMEFile`: rows of `year month day hour minute second AE AL AU`. If the
  first line starts with `File` (a SuperMAG download header), everything up
  to the `<year>` column-name line is skipped. Rows with any value of 90000
  or more in magnitude (fill values) are skipped.
- `OnsetFile`: a substorm onset list, `year month day hour minute mlat mlt`
  per row, or `none`. Nothing in GITM currently uses the onset list, so
  `none` is the normal choice.
- `doUseAeForHp`: if `T`, the hemispheric power is set from AE as
  HP = 0.102 AE + 8.953 GW
  ([Wu et al., 2021](https://doi.org/10.1029/2020SW002629)). The hemispheric
  power can only be set once: GITM stops if `#NOAAHPI_INDICES` also sets it.
- `doSeparateHPI`: only used when `doUseAeForHp = T`. If `T`, the
  hemispheric power is split between the hemispheres with a 10% seasonal
  factor: HP_N = (1 + 0.1 cos(DoY)) HP and
  HP_S = (1 − 0.1 cos(DoY)) HP.

### SMESINGLE

Sets one AU and one AL value (nT) for the whole run, instead of reading
them from a file with `#SME_INDICES`. This is enough to drive the `fta`
auroral model with steady conditions. Only AU and AL are set: AE and the
hemispheric power are not derived from them.

    #SMESINGLE
    au  (real, nT)
    al  (real, nT, normally negative)

### MHD_INDICES

Use this for dynamic IMF and solar wind conditions. The exact format of
the file is discussed further in the manual.

    #MHD_INDICES
    filename  (string)

### EUV_DATA

This is for a FISM or some other solar spectrum file.

    #EUV_DATA
    UseEUVData            (logical)
    cEUVFile              (string)
    EUV_Ratio_Empirical   (real, optional)

`EUV_Ratio_Empirical` mixes the empirical spectrum into the FISM data:
0 is all FISM, 1 is all empirical. FISM is less energetic than EUVAC and
Tobiska, so blending is a way to sit between them.

**Blending is off by default.** Omit the fourth line and the ratio follows
`UseEUVData` alone — 0 when it is T, 1 when it is F — so the spectrum is
whichever source you picked, unmixed. A value below 1 requires
`UseEUVData` to be T, since with no FISM flux to blend in it would scale
the whole spectrum towards zero; GITM stops rather than run that.

Note that [`#EUVSCALE`](#euvscale) multiplies only the FISM term, so a
blend scales in proportion to how much FISM is in it.

To leave blending off, omit the fourth line entirely. GITM reads it only
when the line after the filename parses as a number, so a stray value
sitting there — say an argument whose own `#COMMAND` header was commented
out — is silently taken as the ratio.

### B107

Use B10.7 in place of F10.7, via an F10.7 -> B10.7 lookup table, for the
empirical EUV models (EUVAC, Tobiska, Ridley), MSIS (the initial state and
the lower boundary) and the NO photodissociation rate. IRI, RCMR and the
`F107`/`F107A` log columns keep raw F10.7; the log header says which index
was used. B10.7 and FISM are mutually exclusive: GITM stops if `#B107 T` is
combined with `#EUV_DATA T`.

    #B107
    UseB107      (logical [F])
    cB107File    (string, optional [UA/DataIn/B107.dat])


### EUVMODEL

Chooses the empirical solar spectrum. EUVAC and Tobiska cover different
wavelength ranges; when both are true they are averaged together over the
overlap. `UseAboveHigh` and `UseBelowLow` extend the spectrum to longer and
shorter wavelengths respectively, filling the bins the two models do not
reach.

    #EUVMODEL
    UseEUVAC       (logical)
    UseTobiska     (logical)
    UseAboveHigh   (logical)
    UseBelowLow    (logical)

All four default to true. Setting all four to false selects the Ridley EUV
model instead, which is the only way to reach it — there is no separate
command for it.

### AURORAMODS

This is for modifying the aurora a bit. The NormalizeAuroraToHP variable
calculates the modeled hemispheric power and then normalizes it the
hemispheric power read in. AveEFactor - changes the aveE of the aurora
by factor IsKappaAurora - use a kappa instead of Maxwellian
AuroraKappa - kappa to use in the distribution.
AllowAurWODiffuse - if T, the mono and wave aurora are applied even where
there is no diffuse electron or ion aurora (by default they are only added
where one of those is present).
MaxAveEAurora - aurora with an average energy at or above this (keV) is
ignored.

    #AURORAMODS
    NormalizeAuroraToHP    (logical)
    AveEFactor             (real [1.0])
    IsKappaAurora          (logical)
    AuroraKappa            (real)
    AllowAurWODiffuse      (logical [F])
    MaxAveEAurora          (real, keV [80.0])

### AURORATYPES

This is for using different types of aurora. Currently this is supported by Ovation & 
AMIE. The first three options (diffuse, mono, wave) are for electrons only.

    #AURORATYPES
    UseDiffuseAurora   (logical)
    UseMonoAurora      (logical)
    UseWaveAurora      (logical)
    UseIonAurora       (logical)

### HEAURORA

This sets the He auroral ionization cross-section ratio. Default is 0.14 (on), set 
to 0.0 to disable.

    #HEAURORA
    HeAuroraFactor       (real)

### USECUSP

This is for specifying a cusp.

    #USECUSP
    UseCusp        (logical)
    CuspAveE       (real)
    CuspEFlux      (real)

### AMIEFILES

    #AMIEFILES
    cAMIEFileNorth  (string)
    cAMIEFileSouth  (string)

### AMIENORTH

There have been issues with some filesystems (Lustre) not allowing large files to be
read across large numbers of processors simultaneously. To deal with this, AMIE files
can be split when they reach a certain size when they are created using the Python
routines in Electrodynamics. 

For these to be read by GITM, we first say how many files there are and then specify
the names of these files. This option, and the option below, are replacements for
#AMIEFILES (above) - #AMIENORTH/#AMIESOUTH should not be used at the same time as 
#AMIEFILES.

    #AMIENORTH
    nAMIENorth         (int)
    cAMIEFileNorth1    (string)
    ...                (string)
    cAMIEFileNorth(n)  (string)


### AMIESOUTH

See above...

    #AMIESOUTH
    nAMIESouth         (int)
    cAMIEFileSouth1    (string)
    ...                (string)
    cAMIEFileSouth(n)  (string)


### USEREGIONALAMIE

This is to set up a local region with specified potential from AMIE
files. Use Weimer potential elsewhere. AMIEBoundaryWidth is padded
outside of the region with the geographic lon and lat boundaries set
below.

    #USEREGIONALAMIE
    UseRegionalAMIE      (logical)
    UseTwoAMIEPotentials (logical)
    AMIETimeStart        (yyyy mm dd hh mm ss)
    AMIETimeEnd          (yyyy mm dd hh mm ss)
    AMIELonStart         (real)
    AMIELonEnd           (real)
    AMIELatStart         (real)
    AMIELatEnd           (real)
    AMIEBoundaryWidth    (real)

### INPUTTIMEDELAY

Sets the time delay for the high latitude drivers and solar EUV inputs.

    #INPUTTIMEDELAY
    TimeDelayHighLat (real, seconds)
    TimeDelayEUV     (real, seconds)


## Boundary and Initial Conditions

### INITIAL

This specifies the initial conditions and the lower boundary conditions.
For Earth, we typically just use MSIS and IRI for initial conditions.
For other planets, the vertical BCs can be set here.

    #INITIAL
    UseMSIS        (logical)
    UseIRI         (logical)
    If UseMSIS is .false. then :
    TempMin        (real, bottom temperature)
    TempMax        (real, top initial temperature)
    TempHeight     (real, Height of the middle of temp gradient)
    TempWidth      (real, Width of the temperature gradient)

### TIDALMODEL

Selects the tides imposed at the lower boundary. The setting is
case-insensitive.

    #TIDALMODEL
    cTidalModel   (string [MSIS_ALL on Earth])

- `MSIS_NONE`: MSIS with no tides
- `MSIS_ALL` or `MSIS_DST`: MSIS diurnal, semidiurnal and terdiurnal tides
  (the Earth default)
- `MSIS_DS`: MSIS diurnal and semidiurnal tides
- `MSIS_D`, `MSIS_S`, `MSIS_T`: a single MSIS component (diurnal,
  semidiurnal or terdiurnal)
- `HME`: TIDI Hough Mode Extension tides, from `UA/DataIn/Hme/`
- `FILE`: tides from GITM 3D output files in the `#GITMBCS` directory
- `zero`: the default on every planet except Earth. It leaves the MSIS tide
  settings as they are, so on Earth all three MSIS tides stay on. Use
  `MSIS_NONE` to turn them off.

`HME` and `FILE` turn the MSIS tides off. Any other value stops GITM.

### MSISOBC

UseOBCExperiment - use MSIS \[O\] BC shifted by 6 months Only applicable
for MSIS00! MsisOblateFactor - alt = alt \* (1.0-f/2 + f\*cos(lat)) -
Earth defaults are T / -0.1

    #MSISOBC
    UseOBCExperiment        (logical)
    MsisOblateFactor           (real)

### MSIS21

This toggles between using MSIS00 (false) and MSIS-2.1 (true)

    #MSIS21
    UseMsis21       (logical)


### GSWMCOMP

If you selected to use GSWM tides above, you can specify which
components to use. This has not been used in a while.

    #GSWMCOMP
    GSWMdiurnal(1)        (logical)
    GSWMdiurnal(2)        (logical)
    GSWMsemidiurnal(1)    (logical)
    GSWMsemidiurnal(2)    (logical)

### USEPERTURBATION

    #USEPERTURBATION
    UsePerturbation        (logical)

### USEBCPERTURBATION

Use Boundary Condition Perturbation are a set of arguments for running WP-GITM.

    #USEBCPERTURBATION
    UseBcPerturbation        (logical)
    If UseBcPerturbation = .true. then:
    iTypeBcPerturb         (int) 
    perturbation characteristics ...

### GITMBCS

This allows the use of a lower resolution GITM run to be used as horizontal
boundary conditions within a regional GITM simulation. In order to do this,
you need to do a full global simulation at whatever resolution you want, 
post process the 3DALL files, move those files into a directory, set up the
regional run, and point the UAM.in file to the directory where you put the 
global 3DALL files.

    #GITMBCS
    UseGitmBCs
    GitmBCsDir

## Numerics


### STATISTICALMODELSONLY

This command will skip pretty much all of the physics of GITM, and
will reinitialize the model with the MSIS, IRI, APEX, and Electrodynamics values at
the interval set in the second variable. If you want to compare a run to MSIS and
IRI, you can run GITM with this command and get output at exactly the
same cadence and locations, thereby allowing easier comparisons. The dt
can be set as low as needed, so you can run satellites through MSIS and
IRI.

    #STATISTICALMODELSONLY
    UseStatisticalModelsOnly    (logical)
    DtStatisticalModels         (real)

### CFL

The CFL condition sets how close to the maximum time step that GITM will
take. 1.0 is the maximum value. A value of about 0.75 is typical. If
instabilities form, a lower value is probably needed.

    #CFL
    cfl  (real)



### LIMITER

The limiter is quite important. It is a value between 1.0 and 2.0, with
1.0 being more diffuse and robust, and 2.0 being less diffuse and less
robust.

    #LIMITER
    TypeLimiter  (string)
    BetaLimiter  (real between 1.0-minmod and 2.0-mc)

### NANCHECK

This will turn on all of the NaN checks in the code!  This potentially
slows the code down, so having it be false is good for a normal run.  If the
code crashes for some reason, this flag allows you to figure out where the
crash is occuring (in time and space), which helps with debugging.

    #NANCHECK
    DoCheckForNans (logical)

### DEBUG

This will set how much information the code screams at you - set to 0 to
get minimal, set to 10 to get EVERYTHING. You can also change which
processor is shouting the information - PE 0 is the first one. If you
set the iDebugLevel to 0, you can set the dt of the reporting. If you
set it to a big value, you wont get very many outputs. If you set it to
a tiny value, you will get a LOT of outputs. UseBarriers will force the
code to sync up a LOT (which slows down the code). 

    #DEBUG
    iDebugLevel   (integer)
    iDebugProc    (integer)
    DtReport      (real)
    UseBarriers   (logical)

### IONLIMITS

These set floors or ceilings on values. These values can been tightened or
loosened if instabilities form or if there are extreme cases.  Most of the
time, these values don't matter, since they should be set to values that are
far outside of expectations.

    #IONLIMITS
    MaxVParallel          (real, default=100 m/s)
    MaxEField             (real, default=0.1 V/m)
    MinIonDensity         (real, default=10 m^-3)
    MinIonDensityAdvect   (real, default=10 m^-3)

### NEUTRALLIMITS

Neutral limits only get applied if the density of the species drops below zero.
This is very rare and only occurs a few times when simulating extreme event. This 
likely does not need to be changed.

As with the ion limits, the lower limit for advected vs non-advected species can be set
differently.

    #NEUTRALLIMITS
    MinNeutralDensity          (real, default=100 m^-3)
    MinNeutralDensityAdvect    (real, default=1e5 m^-3)

### PHOTOELECTRON

This sets how much indirect EUV heating there may be through photoelectrons. Most of
the time, this is set to zero, allowing chemistry and direct heating to account for
the EUV heating, but it is here incase you want to play with it.

    #PHOTOELECTRON
    PhotoElectronHeatingEfficiency   (real)

### NEUTRALHEATING

This sets how much direct EUV heating there is in the thermosphere.  Most of the 
EUV heating comes from Chemistry, so this typically is set to about 0.05 (5%).

    #NEUTRALHEATING
    NeutralHeatingEfficiency   (real)

### EUVSCALE

Flat scaling of the EUV spectrum, optionally varying with the driven 81-day
mean F10.7. The multiplier is `EuvScaleBase + EuvScaleSlope*(F107a -
EuvScaleF107aRef)`, floored at zero.

    #EUVSCALE
    EuvScaleBase           (real)
    EuvScaleSlope          (real)
    EuvScaleF107aRef       (real)

**This scales the FISM flux only.** It was fit against FISM, so it does not
touch the empirical models (EUVAC, Tobiska, Ridley). A run without
[`#EUV_DATA`](#euv_data) is unaffected no matter what you set here, and a run
that blends the two is scaled in proportion to its FISM fraction.

The non-Earth defaults (1.0, 0.0, 150.0) leave the flux untouched. Earth
overrides the first two to 1.075 and 0.0019.

### DON4SHACK

In MSIS, there seems to be an altitude, below which N(4S) is not physical.  So, this 
allows a hack to get a physically realistic value of N(4S).  This is only needed if
GITM is run with a lower altitude below something like 90 km.

    #DON4SHACK
    DoN4SHack       (logical)

### VERTICALSOURCES

This is meant to limit the maximum vertical velocity on the neutrals.  In extreme cases,
this could help with instabilities.

    #VERTICALSOURCES
    MaximumVerticalVelocity      (real)

### AUSMSOLVER

This dictates whether to use the AUSM solver (T) or the Rusanov solver (F). The AUSM
solver has significantly less diffusion for advected minor species.  So, that means
that it is sharper but more unstable.

    #AUSMSOLVER
    Use AUSM Solver      (logical)


### USEIMPLICITIONMOMENTUM

This is for the ion momentum equation.  It determines whether the ion momentum 
equation is solved in steady-state or using a time-accurate, but semi-implicit 
time-stepping scheme.  It should be true.

    #USEIMPLICITIONMOMENTUM
    UseImplicitFieldAlignedMomentum      (logical)

### USEIMPROVEDIONADVECTION

The improved ion momentum should be used.  The nighttime ion BCs are for Earth
and are meant to try to have a downward flux on the nightside in the mid-latitude
region.  The MinTEC is set to 2 TECU, which may be too low, but this needs to
be explored more.

    #USEIMPROVEDIONADVECTION
    UseImprovedIonAdvection      (logical)
    UseNighttimeIonBCs           (logical)
    MinTEC                       (real)

### USETESTVISCOSITY

If you want to artificially increase or decrease viscosity, you can do that here. The
default value is 1.0, so increasing would be larger than 1 and decreasing would be smaller
than one.  This multiplies the normal viscosity.

    #USETESTVISCOSITY
    TestViscosityFactor      (real)

### FIXEDDT

If you would like to force GITM to take a fixed dt you can use this. It
will try to take that fixed dt, unless the CFL condition is violated.

    #FIXEDDT
    FixedDt  (real)

## Physics

### THERMALCONDUCTION

These are the most important terms for controlling the temperature of the
thermosphere.  If you set these values higher, the temperature will go down.
If you set them lower, the temperature will go up.

    #THERMALCONDUCTION
    ThermalConduction_AO2 (Conduction A(O2): 3.6e-4, real)
    ThermalConduction_AO  (Conduction A(O): 5.6e-4, real)
    ThermalConduction_s   (Conduction s: 0.72 on Earth, 0.69 otherwise, real)

### THERMALDIFFUSION

    #THERMALDIFFUSION
    KappaTemp0    (thermal conductivity, real)

### DYNAMOSOLVER

Selects the linear solver used for the dynamo. False (the default) uses
bicgstab, which is faster; true selects gmres.

    #DYNAMOSOLVER
    UseGmres      (logical)

### DYNAMO

The dynamo controls the ion vertical velocities at the equator, and is therefore
quite important.  So, the dynamo should alway be on (TRUE).  The different parameters
can set how the solver works and the extent of the solution.  For normal conditions, the
defaults are fine.

    #DYNAMO
    UseDynamo              (logical)
    DynamoHighLatBoundary  (real)
    nItersMax              (integer)
    MaxResidual            (V,real)
    IncludeCowling         (logical)
    DynamoLonAverage       (real)

A number of additional, experimental options are also available. These do not need 
to be included. After the above options:

    DynamoFracPotentialCutoff        (real, default 0.0)
    doDynamoHemisphericMirror        (logical, default T)
    doUseMagnetoPotentialBCs         (logical, default T)
    doDynamoLatBlend                 (logical, default T)
    doDynamoSubtractEquatorialAvg    (logical, default T)

In order:

- **DynamoFracPotentialCutoff** allows the DynamoHighLatBoundary to move with the
  high-latitude potential pattern. The default value of `0.0` keeps the boundary fixed at
  `DynamoHighLatBoundary`. For values between (0-1], the dynamo boundary is placed where
  the high-latitude potential falls below this percent of its maximum. In other words, if
  `DynamoFracPotentialCutoff=0.05`, the dynamo is only solved in the region equatorward of
  where the high-latitude potential is 5% of its maximum.
- **doDynamoHemisphericMirror** toggles the hemispheric mirroring of the dynamo potential
  after the solve.
- **doUseMagnetoPotentialBCs** changes the boundary conditions used in the dynamo solve,
  when True the high-latitude/magnetospheric potential is used as the boundary conditions.
- **doDynamoLatBlend** toggles whether the high-latitude and dynamo potentials are
  "blended" in a 20 degree latitude window. When False, the two are added together without
  any transition region.
- **doDynamoSubtractEquatorialAvg** by default, the equatorial average of the dynamo
  potential is subteracted. Change this to False to not do that.


### DIFFUSION

If you use eddy diffusion, you must specify two pressure levels - under
the first, the eddy diffusion is constant. Between the first and the
second, there is a linear drop-off. Therefore The first pressure must be
larger than the second!

    #DIFFUSION
    UseDiffusion (logical)
    EddyDiffusionCoef (real)
    EddyDiffusionPressure0 (real)
    EddyDiffusionPressure1 (real)

### THERMO

This is to turn different heating terms off explicitly.  These have not been used
in a while, so it would be good to check them in the code.

    #THERMO
    UseSolarHeating   (logical)
    UseJouleHeating   (logical)
    UseNOCooling      (logical)
    UseOCooling       (logical)
    UseConduction     (logical)
    UseTurbulentCond  (logical)
    UseIRHeating      (logical)

### CO2FOMICHEV

Turns on CO2 15 µm radiative cooling, using the Fomichev, Blanchet & Turner (1998, JGR 103(D10))
parameterization and the tables in `UA/DataIn/Earth/Fomichev_Tables.txt`.
This is the only CO2 cooling scheme for Earth, and it is off by default. It
is only implemented for Earth: on other planets GITM prints a warning and
does nothing.

    #CO2FOMICHEV
    UseCO2FomichevCooling  (logical [F])
    CO2ppm                 (real, ppm [400.0])

`CO2ppm` is used even when the cooling is off: it sets the CO2 mixing ratio
at the lower boundary, and so the initial CO2 profile. The cooling tables
cover 150 to 720 ppm; values outside that range use the nearest table.

### FORCING

This is to turn different momentum terms off explicitly.  These have not been used
in a while, so it would be good to check them in the code.

    #FORCING
    UsePressureGradient (logical)
    UseIonDrag          (logical)
    UseNeutralFriction  (logical)
    UseViscosity        (logical)
    UseCoriolis         (logical)
    UseGravity          (logical)

### IONFORCING

This is to turn different ion momentum terms off explicitly.  These have not been used
in a while, so it would be good to check them in the code.

    #IONFORCING
    UseExB                 (logical)
    UseIonPressureGradient (logical)
    UseIonGravity          (logical)
    UseNeutralDrag         (logical)

### MODIFYPLANET

You can play with planetary characteristics with this.  You can modify the rotation
rate, the length of a year and the tilt of the planet.

    #MODIFYPLANET
    RotationPeriodInput        (real, seconds)
    DaysPerYearInput           (real)
    PlanetTiltInput            (real, degrees)

### FIXTILT

This may be to fix the tilt of the planet to allow conditions to be set and stay fixed.

    #FIXTILT
    IsFixedTilt   (logical)

### APEX

Sets whether to use a realistic magnetic field (T) or a dipole (F). This is for Earth.

    #APEX
    UseApex    (logical)

### DIPOLE

Overrides the tilted, offset dipole when `#APEX` is F.

    #DIPOLE
    MagneticPoleRotation   (real)  east longitude of the dipole north pole, degrees
    MagneticPoleTilt       (real)  colatitude of the dipole north pole, degrees
    xDipoleCenter          (real)  dipole center offset, km
    yDipoleCenter          (real)  (same, km)
    zDipoleCenter          (real)  (same, km)

The Earth defaults are the IGRF values: rotation 287.30, tilt 9.41, center
(-398.3, 371.8, 227.5) km. 

Setting all five values to zero gives a centered, untilted dipole whose axis is the
geographic rotation axis, which aligns the magnetic and geographic grids. That is
what the `2DGEL` magnetic-grid recipe under
[`#STATISTICALMODELSONLY`](#statisticalmodelsonly) relies on.

## Misc

### CPUTIMEMAX

This sets the maximum CPU time that the code should run before it starts
to write a restart file and end the simulation. It is very useful on
systems that have a queueing system and has limited time runs.
Typically, set it for a couple of minutes short of the max wall clock,
since it needs some time to write the restart files.

    #CPUTIMEMAX
    CPUTimeMax    (real)

### PAUSETIME

This will set a time for the code to just pause. Really, this should
never be used.

    #PAUSETIME
    iYear iMonth iDay iHour iMinute iSecond

### ISTEP

This is typically only specified in a restart header. If you specify it
in a start UAM.in it will start the counter to whatever you specify.

    #ISTEP
    iStep     (integer)

### TSIMULATION

This is typically only specified in a restart header. It sets the offset
from the starttime to the currenttime. Should really only be used with
caution.

    #TSIMULATION
    tsimulation    (real)

### DUSTDATA

This is for Mars.

    #DUSTDATA
    UseDustDistribution  (logical)
    cDustFile            (string)
    cConrathFile         (string)

### DUST

This is for Mars.

    #DUST
    TauTot
    Conrnu

### OVERWRITEIONOSPHERE

This is for coupling with SAMI - it can overwrite the ionosphere computed within GITM.

    #OVERWRITEIONOSPHERE
    DoOverwriteIonosphere
    DoOverwriteWithIRI
    DoOverwriteWithSami
    SamiInFile

### DAMPING

This is probably for damping vertical wind oscillations that can occur
in the lower atmosphere.

    #DAMPING
    UseDamping        (logical)

### GRAVITYWAVE

    #GRAVITYWAVE
    UseGravityWave        (logical)


### NEWSTRETCH

Poleward Edge of Stretch Region (real, degrees)
StretchWidth  (real, 1.0-20.0, deg)
StretchingPercentage  (real, 0-1)

Example is provided here (this is not the default!):

    #NEWSTRETCH
    65.0        (real) location of minimum grid spacing
    5.0         (real) Width of stretched region
    0.6         (real) Amount of stretch 0 (none) to 1 (lots)

### STRETCH

Old method of stretching with the same inputs as the new.

ConcentrationLatitude (real, degrees)
StretchingPercentage  (real, 0-1)
StretchingFactor      (real)

    Example (no stretching):

    #STRETCH
    65.0        (real) location of minimum grid spacing
    0.0         (real) Amount of stretch 0 (none) to 1 (lots)
    1.0         (real) Amount of stretch

### TOPOGRAPHY

This is for Mars.

    #TOPOGRAPHY
    UseTopography (logical)
    AltMinUniform (real)

### RCMR

This is for adaptive control of different parameters within GITM.  It 
reads in data and tries to force GITM to match those satellites.

    #RCMR
    Input data type to assimilate (RHO/VTEC)
    Output variable to drive (F107/PHOTOELECTRON)
    Initial output estimate
    Number satellites to assimilate
    1st satellite index to assimilate
    2nd satellite index to assimilate
    etc...

### DART

DART is the data assimilation research testbed.

    #DART
    useDART (integer, {default 0=no}, 1=master ensemble member, 2=slave ens.)

### LTERadiation

This is for Mars and Venus.

    #LTERadiation
    DtLTERadiation (real)


