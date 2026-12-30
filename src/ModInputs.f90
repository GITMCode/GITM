! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

module ModInputs

  use ModConstants
  use ModPlanet
  use ModIoUnit, only: UnitTmp_
  use ModKind, only: Real8_

  implicit none

  ! Which values to output in the LST files - 3DLST can optionally include a few fields.
  logical :: iRhoOutputList = .true.
  logical :: iNeutralDensityOutputList(nSpeciesTotal) = .true.
  logical :: iNeutralWindOutputList(3) = .true.
  logical :: iIonDensityOutputList(nIons) = .true.
  logical :: iIonWindOutputList(3) = .true.
  logical :: iTemperatureOutputList(3) = .true.

  integer                   :: useDART = 0 !alexey, default is to not use DART

  ! Max characters per line. In component mode, must match
  ! share/Library/src/ModReadParam.f90 :: lStringLine
  integer, parameter        :: iCharLen_ = 600

  character(len=iCharLen_) :: outputDir = "UA/data"
  character(len=iCharLen_) :: logDir = "UA/data"
  character(len=iCharLen_) :: restartOutDir = "UA/restartOUT"
  character(len=iCharLen_) :: restartInDir = "UA/restartIN"

  integer                   :: iOutputUnit_ = UnitTmp_
  integer                   :: iInputUnit_ = UnitTmp_
  integer                   :: iRestartUnit_ = UnitTmp_

  integer                   :: iLogFileUnit_ = 92
  integer                   :: iCodeInfoFileUnit_ = 93
  logical                   :: IsOpenLogFile = .false.
  real                      :: DtLogFile = 1.0

  integer, parameter        :: nInputMaxLines = 10000
  integer                   :: nInputLines
  character(len=iCharLen_) :: cInputText(nInputMaxLines) = ''

  character(len=iCharLen_) :: cInputFile = "UAM.in"
  character(len=iCharLen_) :: cAMIEFileSouth = "none"
  character(len=iCharLen_) :: cAMIEFileNorth = "none"

  character(len=iCharLen_), allocatable :: cAMIEListSouth(:)
  character(len=iCharLen_), allocatable :: cAMIEListNorth(:)
  integer :: nAMIENorth = 0
  integer :: nAMIESouth = 0

  ! Set to zero because planets other than earth exist.
  character(len=iCharLen_) :: cAuroralModel = "zero"

  ! Weimer05x (Weimer05 extension to more extreme IMF/SW) settings
  ! The inputs are means over the window
  ! (t + TimeDelayHighLat - Delay - AvgWindow, t + TimeDelayHighLat - Delay]:
  real :: Weimer05xAvgWindow = 2100.0 !  length of the window (s)
  real :: Weimer05xDelayPeriod = 600.0 !  shifts the window this much earlier (s)
  ! Largest B_t (nT) and V_sw (km/s) in the data Weimer05 was fit to:
  real :: Weimer05xEdgeB = 34.0
  real :: Weimer05xEdgeV = 750.0
  ! How the potential grows past that edge (hillsiscoe, ridley or none):
  character(len=iCharLen_) :: cWeimer05xAmpLaw = "ridley"

  character(len=iCharLen_) :: cPotentialModel = "zero"

  logical :: UseCCMCFileName = .false.

  logical :: UseSecondsInFilename = .false.

  !!! Xing Meng Nov 2018 to use ISR E field in a local region + Weimer elsewhere
  ! This is currently not working with the new Electrodynamics setup.
  logical :: UseRegionalAMIE = .false.
  logical :: UseTwoAMIEPotentials = .false.
  real(Real8_) :: AMIETimeStart, AMIETimeEnd
  real    :: AMIELonStart = 208.0
  real    :: AMIELonEnd = 216.0
  real    :: AMIELatStart = 65.0
  real    :: AMIELatEnd = 70.0
  real    :: AMIEBoundaryWidth = 4.0  ! lat and lon width to transit to Weimer solution

  logical :: UseDiffuseAurora = .true.
  logical :: UseMonoAurora = .false.
  logical :: UseWaveAurora = .false.
  logical :: UseIonAurora = .false.

  logical :: doStopIfNoAurora = .false.
  logical :: doStopIfNoPotential = .false.

  ! logical :: UseOvationSMEMono = .false.
  ! logical :: UseOvationSMEWave = .false.
  ! logical :: UseOvationSMEIon = .false.

  logical :: IsKappaAurora = .false.
  real :: AuroraKappa = 3
  real :: AveEFactor = 1.0
  ! This is False because FR&E is not default.
  logical :: NormalizeAuroraToHP = .false.
  logical :: DoSeparateHPI = .false.
  logical::AllowAurWODiffuse = .false.
  real :: MaxAveEAurora = 80.0

  real :: HeAuroraFactor = 0.14

  logical :: UseCusp = .false.
  real :: CuspAveE = 0.1
  real :: CuspEFlux = 2.0
  real :: CuspMltHalfWidth = 1.5
  real :: CuspLatHalfWidth = 1.0

  logical :: UsePolarRain = .false.
  real :: polarRainEFlux = 0.1 ! 0.1 ergs/cm2/s is a small value
  real :: polarRainAveE = 0.3 ! 300 eV is a nominal polar rain value

  logical :: DoOverwriteIonosphere = .false.
  logical :: DoOverwriteWithIRI = .true.
  logical :: DoOverwriteWithSami = .false.
  character(len=iCharLen_) :: SamiInFile

  character(len=iCharLen_) :: TypeLimiter = "mc"
  real :: BetaLimiter = 2.0

  integer, dimension(7) :: iStartTime

  real :: CPUTimeMax = 1.0e32

  logical :: UseVariableInputs = .false.
  logical :: IsFramework = .false.

  logical :: DoRestart = .false.

  integer :: iAltTest = -1
  integer :: iDebugLevel = 0
  logical :: UseBarriers = .false.
  logical :: DoCheckForNans = .false.
  integer :: nSteps = 10

  logical :: UsePerturbation = .false., DuringPerturb = .false.

  real :: CFL = 0.75
  real :: FixedDt = 1.0e32

  integer :: nOutputTypes = 0
  integer, parameter :: nMaxOutputTypes = 50
  character(len=iCharLen_), dimension(nMaxOutputTypes) :: OutputType
  logical :: UseNetcdfMultiTime = .false.
  character(iCharLen_) :: NetCdfAppendOption = 'none'
  ! Optional run name inserted into netcdf filenames (#NETCDFOPTIONS flag 2).
  ! Empty = bare cType names. A named single/daily run refuses to overwrite an
  ! existing target file; see ModOutputNetCDF.
  character(iCharLen_) :: NetCdfFileName = ''

  real :: DtPlot(nMaxOutputTypes)
  real :: DtPlotSave(nMaxOutputTypes)
  real :: PlotTimeChangeDt(nMaxOutputTypes)
  real(Real8_) :: PlotTimeChangeStart = 0.0, PlotTimeChangeEnd = 0.0

  logical :: DoAppendFiles = .false.

  ! Xing Meng March 2020 -- Save HIME type output in a user-specified region
  real    :: HIMEPlotLonStart = 208.0
  real    :: HIMEPlotLonEnd = 216.0
  real    :: HIMEPlotLatStart = 65.0
  real    :: HIMEPlotLatEnd = 70.0

  real :: DtRestart = -1.0
  real :: DtReport = 1.0*60.0
  real :: DtAurora = 120.0
  real :: DtEUV = 60.0*1.0
  real :: DtPotential = 60.0*1.0
  real :: DtGlow = 60.0
  real :: TimeDelayHighLat = 0.0
  real :: TimeDelayEUV = 0.0

  real :: f107 = 150.0
  real :: f107a = 150.0
  integer :: iModelSolar = 0

  real :: dHFactor = 0.3

  real :: AltMin = 100.0*1000.0
  real :: AltMax = -1

  ! Coarsest spacing and highest top GITM is tested at
  real, parameter :: dHFactorLimit = 0.3
  real, parameter :: AltMaxLimit = 1100.0*1000.0

  ! Whether the user set these, or they are still at their defaults
  logical :: IsDHFactorSet = .false.
  logical :: IsAltMaxSet = .false.

  real :: ConcentrationLatitude = 45.0
  real :: StretchingPercentage = 0.0
  real :: StretchingFactor = 1.0
  logical :: NewStretchedGrid = .false.
  real :: StretchWidth = 10.0

  logical :: UseTopography = .false.
  real :: AltMinUniform = 0.0
  real :: AltMinIono = 80.0 ! in km
  real :: IEReferenceAlt = 120.0 ! in km, mapped to nearest grid cell (AltIERef)

  real :: TempMax = 1000.0
  real :: TempMin = 200.0
  real :: TempWidth = 25.0*1e3
  real :: TempHeight = 150.0*1e3

  real :: LogRho0

  integer :: nBlocksLon = 2
  integer :: nBlocksLat = 2

  logical :: Is1D = .false.
  logical :: IsFullSphere = .false.
  logical :: UseGlow = .false.

  real    :: LonStart = 0.0
  real    :: LonEnd = 0.0
  real    :: LatStart = -pi/4.0
  real    :: LatEnd = pi/4.0

  logical :: UseStretchedAltitude = .true.

  ! Apex, MSIS and IRI switches are Earth-only and live in ModPlanet.

  ! Planet-dependent: set in set_planet_defaults (planet.f90)
  character(len=iCharLen_) :: cTidalModel

  logical :: UseHmeTides = .false.
  logical :: UseFileTides = .false.
  ! We are not going to support these things anymore:
  !logical :: UseWACCMTides = .false.
  !logical :: UseGSWMTides = .false.
  logical :: UseStatisticalModelsOnly = .false.
  real    :: DtStatisticalModels = 3600.0

  logical :: UseGswmComp(4) = .true.

  logical :: IsFixedTilt = .false.

  !\
  ! These are things for the ion precipitation
  !/

  ! logical :: UseIonAurora = .false.

  logical :: UseDamping = .false.

!! EddyVelocity Terms
  real    :: MaximumVerticalVelocity = 1000.0

  !\
  ! These are logicals to turn off and on forcing terms:
  !/

  logical :: UsePressureGradient = .true.
  logical :: UseGravity = .true.
  logical :: UseIonDrag = .true.
  logical :: UseViscosity = .true.
  real    :: TestViscosityFactor = 0.5
  logical :: UseCoriolis = .true.
  logical :: UseGravityWave = .false.

  logical :: UseHorAdvection = .true.
  logical :: UseVerAdvection = .true.
  logical :: UseNeutralFriction = .true.

  ! AUSM+-up solver is ON by default
  logical :: UseAUSMSolver = .true.

  logical :: UseIonPressureGradient = .true.
  logical :: UseIonGravity = .true.
  logical :: UseNeutralDrag = .true.
  logical :: UseExB = .true.
  logical :: UseImplicitChemistry = .false.
  logical :: IsAsymmetric = .false.
  Real :: BetaPointImpl = 1.0

  logical :: UseDynamo = .false.
  real    :: DynamoHighLatBoundary = 65.0
  integer :: nItersMax = 500
  real    :: MaxResidual = 1.0
  logical :: IncludeCowling = .false.
  real    :: DynamoLonAverage = 10.0
  real    :: DynamoFracPotentialCutoff = 0.0
  logical :: UseGmres = .false.
  logical :: doDynamoHemisphericMirror = .true.
  logical :: doUseMagnetoPotentialBCs = .true.
  logical :: doDynamoLatBlend = .true.
  ! Was .true. to hide the net equatorial source of the old K_lambda fill;
  ! with the fill tapered to 0 at the equator it is not needed.
  logical :: doDynamoSubtractEquatorialAvg = .false.

  logical :: UseImprovedIonAdvection = .true.
  logical :: UseNighttimeIonBCs = .true.
  real :: MinTEC = 2.0
  logical :: UseImplicitFieldAlignedMomentum = .true.
  real :: DivIonVelCoef = 1.0

  logical :: UseGitmBCs = .false.
  character(len=iCharLen_) :: GitmBCsDir

  logical :: UseSolarHeating = .true.
  logical :: UseJouleHeating = .true.
  logical :: UseNOCooling = .true.
  logical :: UseOCooling = .true.
  logical :: UseConduction = .true.
  logical :: UseTurbulentCond = .true.
  logical :: UseIRHeating = .false.

  logical :: UseDiffusion = .false.
  logical :: UseVerAdvectionT = .true.

  logical :: UseCO2FomichevCooling = .false.
  real    :: CO2ppm = 400.0

  logical :: DoN4SHack = .true.

  ! Allow the user to change the planet's characteristics:
  real :: RotationPeriodInput = Rotation_Period
  real :: OmegaBodyInput = 2.0*pi/Rotation_Period
  real :: HoursPerDayInput = Rotation_Period/3600.0
  real :: DaysPerYearInput = DaysPerYear
  real :: PlanetTiltInput = Tilt

  ! Planet-dependent: set in set_planet_defaults (planet.f90)
  real :: PhotoElectronHeatingEfficiency
  real :: NeutralHeatingEfficiency = 0.05

  ! EUV scaling, base + slope*(F107a - ref) against the driven 81-day mean.
  ! Base and slope are planet-dependent: set in set_planet_defaults.
  real :: EuvScaleBase
  real :: EuvScaleSlope
  real :: EuvScaleF107aRef = 150.0

  real :: KappaTemp0 = 5.6e-4
  real :: ThermalConduction_AO2 = 3.6e-4
  real :: ThermalConduction_AO = 5.6e-4
  real :: ThermalConduction_s ! planet-dependent: set in set_planet_defaults
  !! Pawlowski says AO2 = 3.6e-4 - 5.6e-4
  !!                AO  = 5.6e-4 - 7.6e-4
  !!                s   = 0.69 - 0.75

  real :: EddyDiffusionCoef = 50.0
  real :: EddyDiffusionPressure0 = 0.01
  real :: EddyDiffusionPressure1 = 0.005
  real :: Kappa1DCorrectionFactor = 45.0
  real :: Kappa1DCorrectionPower = 1.75
  logical :: UseKappa1DCorrection = .false.

  logical :: UseIonChemistry = .true.
  logical :: UseNeutralChemistry = .true.
  logical :: UseIonAdvection = .true.

  logical :: DoCheckStopFile = .true.

  ! AGB: Setting physical limits for ionospheric dynamics
  real :: MaxVParallel = 100.0
  real :: MaxEField = 0.1
  ! Lower limit on ion density
  real :: MinIonDensity = 10.0
  real :: MinIonDensityAdvect = 10.0
  !Lower limits on neutral density
  real :: MinNeutralDensity = 200.0
  real :: MinNeutralDensityAdvect = 1e5

  !\
  ! Methods for completing chemistry
  !/

  integer, parameter :: cSteadyStateChemType_ = 1
  integer, parameter :: cImplicitChemType_ = 2
  integer, parameter :: cSubCycleChemType_ = 3
  integer, parameter :: nChemTypes_ = 3

  character(len=100), dimension(nChemTypes_) :: sChemType

  character(len=100)                         :: sInputIonChemType
  character(len=100)                         :: sInputNeutralChemType
  integer :: iInputIonChemType, iInputNeutralChemType

  real :: LogNS0(nSpecies)

  logical                   :: UseEUVAC = .true.
  logical                   :: UseTobiska = .true.
  logical                   :: UseAboveHigh = .true.
  logical                   :: UseBelowLow = .true.

  logical                   :: UseRidleyEUV = .false.

  logical                   :: UseEUVData = .false.
  ! #B107: use the F10.7 -> B10.7 table (ModB107) for the empirical EUV,
  ! MSIS and NO photodissociation. Not allowed with FISM.
  logical                   :: UseB107 = .false.
  character(len=iCharLen_)  :: cB107File = "UA/DataIn/B107.dat"
  character(len=iCharLen_) :: cEUVFile
  real :: EUV_Ratio_Empirical = 1.0

  !\
  ! Eclipse Information
  !/
  logical :: IncludeEclipse = .false.
  real(Real8_) :: EclipseStartTime = 0.0
  real(Real8_) :: EclipseEndTime = 0.0
  real :: EclipseStartY, EclipseEndY
  real :: EclipseStartZ, EclipseEndZ
  real :: EclipsePeak, EclipseMaxDistance
  real :: EclipseExpAmp, EclipseExpWidth

  ! These are Mars Specific, but ignored by other codes:
  ! Some are modified in Planet.f90 (set_planet_defaults)
  real :: DtLTERadiation = 100.0*Rotation_Period

  !!!!!!!!!!!!!!! DUST
  Logical :: UseDustDistribution = .False.
  ! Setting the depth to which dust is mixed based on a reference dust opacity
  !This can now be read in as a horizontal distribution, or as a constant value
  !using UAM.in
  character(len=iCharLen_) :: cDustFile = "NotSet"
  character(len=iCharLen_) :: cConrathFile = "NotSet"
  real :: CONRNU_temp = 0.03    ! Standard value  ~25km half-height
  !     real :: CONRNU = 0.003   ! ~50 km half-height
  !     real  :: CONRNU = 0.5     ! ~10 km half-height
  ! Global mean dust opacity
  real :: TAUTOT_temp = 0.3 !do not set to 0.0 or less

  real :: dtDust
  character(len=iCharLen_) :: DustFileType

  !!!!!!!!!!!!!!!!!!!!!!

  !   RPTAU   :  Reference Pressure optical depth;  6.1 mbar for now
  real, parameter :: RPTAU = 6.1

  ! Top of the shortwave calculation for lower atmosphere radiation code(mbars)
  real, parameter :: PRAD = 1.0E-6 !mb (~115 km)

  ! Top of the longwave calculation for lower atmosphere radiation code(PASCALS)
  ! and where radcool begins
  real, parameter :: PLONG = 4.0E-1 ! Pa  (also 4.0  ubar)

  ! Ls Variables
  real, dimension(7) :: Ls_a
  real, dimension(7) :: Ls_tau
  real, dimension(7) :: Ls_phi

  DATA Ls_a/0.007, 0.006, 0.004, 0.004, 0.002, 0.002, 0.002/
  DATA Ls_tau/2.2353, 2.7543, 1.1177, 15.7866, 2.1354, 2.4694, 32.8493/
  DATA Ls_phi/49.409, 168.173, 191.837, 21.736, 15.704, 95.528, 49.095/

  !\
  ! Variables for Wave Perturbation (WP) model (in user.f90)
  ! to characterize surface motions during tsunamis or earthquakes
  !/
  logical :: UseBcPerturbation = .false.
  integer :: iTypeBcPerturb
  real    :: RefLon, RefLat, EpicenterLon, EpicenterLat
  real    :: PerturbTimeDelay, PerturbDuration, SeisWaveTimeDelay   ! in sec
  real    :: PerturbWaveDirection       ! in deg counter-clockwise to east
  real    :: PerturbWaveSpeed           ! in m/sec
  real    :: PerturbWaveHeight          ! in m
  real    :: PerturbWavePeriod          ! in sec
  real    :: EpiDistance                ! in m
  character(len=iCharLen_) :: cSurfacePerturbFileName
  integer, parameter :: nMaxPerturbFreq = 100
  real    :: FFTReal(nMaxPerturbFreq), FFTImag(nMaxPerturbFreq), &
             PerturbWaveFreq(nMaxPerturbFreq)
  integer :: nPerturbFreq

contains

  ! -------------------------------------------------------------
  ! set_strings
  !     Here we initialize all of the strings which need to be
  !     initialized in the code.
  ! -------------------------------------------------------------

  subroutine set_strings

    sChemType(cSteadyStateChemType_) = "steady"
    sChemType(cImplicitChemType_) = "implicit"
    sChemType(cSubCycleChemType_) = "subcycle"

  end subroutine set_strings

  ! -------------------------------------------------------------
  ! set_defaults
  ! -------------------------------------------------------------

  subroutine set_defaults

    use ModTime

    call set_strings

    sInputIonChemType = sChemType(cSubCycleChemType_)
    sInputNeutralChemType = sChemType(cSubCycleChemType_)
    iInputIonChemType = cSubCycleChemType_
    iInputNeutralChemType = cSubCycleChemType_

    tSimulation = 0.0

    iStartTime(1) = 1999
    iStartTime(2) = 3
    iStartTime(3) = 21
    iStartTime(4) = 0
    iStartTime(5) = 0
    iStartTime(6) = 0
    iStartTime(7) = 0

    iTimeArray = iStartTime

    call time_int_to_real(iStartTime, CurrentTime)

    DtPlot = -1.0

    call set_planet_defaults

  end subroutine set_defaults

end module ModInputs

