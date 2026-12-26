! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

!-----------------------------------------------------------------------------
! $Id: set_inputs.f90,v 1.84 2017/10/30 14:05:36 ridley Exp $
!
! Author: Aaron Ridley, UMichigan
!
! Comments: Routine to read  input options from the UAM.in file.
!
! AGB 3/31/13: Added flags for data assimilation to adjust F10.7
! AGB 10/23/13: Changed RCMR input to allow driving of photoelectron heating
!               efficiency
! AGB 12/20/13: Added input options for efield and ion diff. vel. limits
!-----------------------------------------------------------------------------

subroutine set_inputs

  use ModInputs
  use ModSizeGitm
  use ModGITM, only: iProc, f107_est, f107a_est, f107_msis, f107a_msis, &
                     PhotoElectronHeatingEfficiency_est, EDC_est
  use ModTime
  use ModPlanet
  use ModSatellites
  use ModRCMR
  use ModIE
  use ModErrors
  use ModIoUnit, only: UnitTmp_
  use ModOutputBackend, only: requestedBackendName
  use ModOutputProducers, only: print_output_types

  implicit none

  integer, external :: bad_outputtype
  integer, external :: jday

  logical :: IsDone, IsStartFound, doUseAeForHp, didDeclareHP = .false.
  logical :: WasGiven, AllGiven
  integer :: iDebugProc = 0
  character(len=iCharLen_) :: cLine
  integer :: iLine, iSpecies, iSat
  integer :: i, iError, iOutputTypes, iBadType, iErrorFile, iFreq, iFile
  integer, dimension(7) :: iTimeEnd
  integer :: iUnitFile = UnitTmp_

  character(len=iCharLen_)                 :: cTempLine
  character(len=iCharLen_)                 :: sIonChemistry, sNeutralChemistry
  character(len=iCharlen_), dimension(100) :: cTempLines

  real :: Vx, Bx, Bz, By, Kp, HemisphericPower, tsim_temp, swN, au_val, al_val
  real :: EDC_est_tmp
  real*8 :: DTime
  logical :: HasSetAuroraMods = .false.

  call report("set_inputs", 1)

  iError = 0
  IsDone = .false.
  iLine = 1

  call IO_set_ap_single(10.0)

  do while (.not. IsDone)

    cLine = cInputText(iLine)

    ! If in framework, echo lines to stdout:
    if (IsFramework .and. iProc == 0 .and. len(trim(cLine)) > 0) &
      write(*, '(a)') "UA: "//trim(cline)

    if (cLine(1:1) == "#") then

      ! Remove anything after a space or TAB
      i = index(cLine, ' '); if (i > 0) cLine(i:len(cLine)) = ' '
      i = index(cLine, char(9)); if (i > 0) cLine(i:len(cLine)) = ' '

      ! If debug level is high, echo lines to stdout:
      if (iDebugLevel > 3) write(*, *) "====> cLine : ", cLine(1:40)

      select case (cLine)

      case ("#TIMESTART", "#STARTTIME")

        if (IsFramework) then

          if (iDebugLevel > 0) then
            write(*, *) "----------------------------------"
            write(*, *) "-   UAM trying to set STARTTIME  -"
            write(*, *) "-          Ignoring              -"
            write(*, *) "----------------------------------"
          endif

        else

          iStartTime = 0
          do i = 1, 6
            call read_in_int(iStartTime(i), iError)
          enddo

          if (iError /= 0) then
            write(*, *) 'Incorrect format for #STARTTIME:'
            write(*, *) 'This sets the starting time of the simulation.'
            write(*, *) 'Even when you restart, the starttime should be'
            write(*, *) 'to the real start time, not the restart time.'
            write(*, *) '#STARTTIME'
            write(*, *) 'iYear    (integer)'
            write(*, *) 'iMonth   (integer)'
            write(*, *) 'iDay     (integer)'
            write(*, *) 'iHour    (integer)'
            write(*, *) 'iMinute  (integer)'
            write(*, *) 'iSecond  (integer)'
            IsDone = .true.
          else

            iTimeArray = iStartTime
            call time_int_to_real(iStartTime, CurrentTime)
            StartTime = CurrentTime
            if (tSimulation > 0) then
              CurrentTime = CurrentTime + tSimulation
              call time_real_to_int(CurrentTime, iTimeArray)
            endif

            call fix_vernal_time

          endif

        endif

      case ("#TIMEEND", "#ENDTIME")

        if (IsFramework) then
          if (iDebugLevel > 0) then
            write(*, *) "--------------------------------"
            write(*, *) "-   UAM trying to set ENDTIME  -"
            write(*, *) "-          Ignoring            -"
            write(*, *) "--------------------------------"
          endif
        else

          iTimeEnd = 0
          do i = 1, 6
            call read_in_int(iTimeEnd(i), iError)
          enddo

          if (iError /= 0) then
            write(*, *) 'Incorrect format for #ENDTIME:'
            write(*, *) 'This sets the ending time of the simulation.'
            write(*, *) '#ENDTIME'
            write(*, *) 'iYear    (integer)'
            write(*, *) 'iMonth   (integer)'
            write(*, *) 'iDay     (integer)'
            write(*, *) 'iHour    (integer)'
            write(*, *) 'iMinute  (integer)'
            write(*, *) 'iSecond  (integer)'
            IsDone = .true.
          else
            call time_int_to_real(iTimeEnd, EndTime)
            PauseTime = EndTime + 1.0
          endif

        endif

      case ("#PAUSETIME")
        call read_in_time(PauseTime, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #PAUSE:'
          write(*, *) 'This will set a time for the code to just pause.'
          write(*, *) 'Really, this should never be used.'
          write(*, *) '#PAUSETIME'
          write(*, *) 'iYear iMonth iDay iHour iMinute iSecond'
          IsDone = .true.
        endif

      case ("#ISTEP")
        call read_in_int(iStep, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #ISTEP:'
          write(*, *) 'This is typically only specified in a'
          write(*, *) 'restart header.  If you specify it in a start UAM.in'
          write(*, *) 'it will start the counter to whatever you specify.'
          write(*, *) '#ISTEP'
          write(*, *) 'iStep     (integer)'
          IsDone = .true.
        endif

      case ("#CPUTIMEMAX")
        call read_in_real(CPUTIMEMAX, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #CPUTIMEMAX:'
          write(*, *) 'This sets the maximum CPU time that the code should'
          write(*, *) 'run before it starts to write a restart file and end'
          write(*, *) 'the simulation.  It is very useful on systems that'
          write(*, *) 'have a queueing system and has limited time runs.'
          write(*, *) 'Typically, set it for a couple of minutes short of'
          write(*, *) 'the max wall clock, since it needs some time to write'
          write(*, *) 'the restart files.'
          write(*, *) '#CPUTIMEMAX'
          write(*, *) 'CPUTimeMax    (real)'
        endif

      case ("#STATISTICALMODELSONLY")
        call read_in_logical(UseStatisticalModelsOnly, iError)
        if (UseStatisticalModelsOnly .and. iError == 0) &
          call read_in_real(DtStatisticalModels, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #STATISTICALMODELSONLY:'
          write(*, *) 'This command will skip pretty much all of the '
          write(*, *) 'physics of GITM, and will reinitialize the model '
          write(*, *) 'with MSIS, IRI & ELECTRODYNAMICS values at the interval set in '
          write(*, *) 'the second variable. '
          write(*, *) ' > If you want to compare a run to MSIS and IRI, you can run '
          write(*, *) '   GITM with this command and get output at exactly the same '
          write(*, *) '   cadence and locations, thereby allowing easier comparisons. '
          write(*, *) ' > For running electrodynamics, the outputs will, by default, be'
          write(*, *) '   on a geographic grid. To get the outputs on a magnetic grid,'
          write(*, *) '   use #DIPOLE and set all the values to zero, forcing the '
          write(*, *) '   magnetic & geographics grid to align. Use 2DGEL outputs.'
          write(*, *) ''
          write(*, *) '#STATISTICALMODELSONLY'
          write(*, *) 'UseStatisticalModelsOnly    (logical)'
          write(*, *) 'DtStatisticalModels         (real)'
        endif

      case ("#TSIMULATION")

        if (IsFramework) then
          if (iDebugLevel > 0) then
            write(*, *) "------------------------------------"
            write(*, *) "-   UAM trying to set tsimulation  -"
            write(*, *) "-          Ignoring                -"
            write(*, *) "------------------------------------"
          endif
        else
          call read_in_real(tSim_temp, iError)
          tSimulation = tSim_temp
          if (iError /= 0) then
            write(*, *) 'Incorrect format for #TSIMULATION:'
            write(*, *) 'This is typically only specified in a'
            write(*, *) 'restart header.'
            write(*, *) 'It sets the offset from the starttime to the'
            write(*, *) 'currenttime. Should really only be used with caution.'
            write(*, *) '#TSIMULATION'
            write(*, *) 'tsimulation    (real)'
            IsDone = .true.
          else
            CurrentTime = CurrentTime + tsimulation
            call time_real_to_int(CurrentTime, iTimeArray)
          endif
        endif

      case ("#F107")
        if (RCMROutType == "F107") then
          call read_in_real(f107_msis, iError)
          call read_in_real(f107a_msis, iError)
        else
          call read_in_real(f107, iError)
          call read_in_real(f107a, iError)
        endif

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #F107:'
          write(*, *) 'Sets the F10.7 and 81 day average F10.7.  This is'
          write(*, *) 'used to set the initial altitude grid, and drive the'
          write(*, *) 'lower boundary conditions.'
          write(*, *) '#F107'
          write(*, *) 'f107  (real)'
          write(*, *) 'f107a (real - 81 day average of f107)'
          if (RCMROutType == "F107") then
            f107_msis = 150.0
            f107a_msis = 150.0
          else
            f107 = 150.0
            f107a = 150.0
          endif
          IsDone = .true.
        endif

        ! AGB: Added switch for initializing the GITM f107 depending on
        !      the data assimilation (RCMR) flags

        if (RCMROutType /= "F107") then
          call IO_set_f107_single(f107)
          call IO_set_f107a_single(f107a)
        endif

      case ("#INITIAL")

        call read_in_logical(UseMSIS, iError)
        call read_in_logical(UseIRI, iError)
        if (.not. UseMSIS) then
          call read_in_real(TempMin, iError)
          call read_in_real(TempMax, iError)
          call read_in_real(TempHeight, iError)
          call read_in_real(TempWidth, iError)
          do i = 1, nSpecies
            call read_in_real(LogNS0(i), iError)
            if (iError == 0) LogNS0(i) = alog(LogNS0(i))
          enddo
          LogRho0 = 0.0
          do iSpecies = 1, nSpecies
            LogRho0 = LogRho0 + &
                      exp(LogNS0(iSpecies))*Mass(iSpecies)
          enddo
          LogRho0 = alog(LogRho0)
        endif
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #INITIAL:'
          write(*, *) 'This specifies the initial conditions and the'
          write(*, *) 'lower boundary conditions.  For Earth, we typically'
          write(*, *) 'just use MSIS and IRI for initial conditions.'
          write(*, *) 'For other planets, the vertical BCs can be set here.'
          write(*, *) '#INITIAL'
          write(*, *) 'UseMSIS        (logical)'
          write(*, *) 'UseIRI         (logical)'
          write(*, *) 'If UseMSIS is .false. then :'
          write(*, *) 'TempMin        (real, bottom temperature)'
          write(*, *) 'TempMax        (real, top initial temperature)'
          write(*, *) 'TempHeight     (real, Height of the middle of temp gradient)'
          write(*, *) 'TempWidth      (real, Width of the temperature gradient)'
          do i = 1, nSpecies
            write(*, *) 'Bottom N Density (real), species', i
          enddo
        endif

      case ('#TIDALMODEL')
        call read_in_string(cTidalModel, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #TIDALMODEL:'
          write(*, *) '#TIDALMODEL'
          write(*, *) 'cTidalModel        (string)'
          write(*, *) ''
          write(*, *) 'options include:'
          ! These set flags in set_tidal_flags (in tides.f90)
          write(*, *) 'MSIS_NONE - use MSIS with NO tides'
          write(*, *) 'MSIS_ALL - use MSIS diurnal, semi-diurnal, and terdiurnal tides (Earth default)'
          write(*, *) 'MSIS_D - use MSIS diurnal only'
          write(*, *) 'MSIS_S - use MSIS semi-diurnal only'
          write(*, *) 'MSIS_T - use MSIS terdiurnal only'
          write(*, *) 'MSIS_DS - use MSIS diurnal and semi-diurnal only'
          write(*, *) 'MSIS_DST - use MSIS diurnal, semi-diurnal, and terdiurnal tides'
          write(*, *) 'HME - Use TIDI Hough Mode Extension tides'
          write(*, *) 'FILE - Use GITM-style 3D files to specify tides'
        endif

      case ("#MSISOBC")
        call read_in_logical(UseOBCExperiment, iError)
        call read_in_real(MsisOblateFactor, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #MSISOBC:'
          write(*, *) 'UseOBCExperiment - use MSIS [O] BC shifted by 6 months'
          write(*, *) '                   Only applicable for MSIS00!'
          write(*, *) 'MsisOblateFactor - alt = alt * (1.0-f/2 + f*cos(lat))'
          write(*, *) '                 - Earth default -0.1'
          write(*, *) '#MSISOBC'
          write(*, *) 'UseOBCExperiment        (logical)'
          write(*, *) 'MsisOblateFactor           (real)'
        endif

      case ("#MSIS21")
        call read_in_logical(UseMsis21, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #MSIS21:'
          write(*, *) 'This toggles between using MSIS00 (false)'
          write(*, *) 'and MSIS-2.1 (true)'
          write(*, *) '#MSIS21'
          write(*, *) 'UseMsis21       (logical)'
        endif

      case ("#USESECONDSINFILENAME")
        call read_in_logical(UseSecondsInFilename, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USESECONDSINFILENAME:'
          write(*, *) 'This says whether you want seconds in output file'
          write(*, *) 'name. F means no seconds in output file name.'
        endif

      case ("#DUSTDATA")
        call read_in_logical(UseDustDistribution, iError)
        call read_in_string(cDustFile, iError)
        call read_in_string(cConrathFile, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DUSTDATA'
          write(*, *) '#DUSTDATA'
          write(*, *) 'UseDustDistribution  (logical)'
          write(*, *) 'cDustFile            (string)'
          write(*, *) 'cConrathFile         (string)'
        endif

      case ("#OVERWRITEIONOSPHERE")
        call read_in_logical(DoOverwriteIonosphere, iError)
        call read_in_logical(DoOverwriteWithIRI, iError)
        call read_in_logical(DoOverwriteWithSami, iError)
        if (DoOverwriteWithSami) &
          call read_in_string(SamiInFile, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #OVERWRITEIONOSPHERE'
          write(*, *) '#OVERWRITEIONOSPHERE'
          write(*, *) 'DoOverwriteIonosphere'
          write(*, *) 'DoOverwriteWithIRI'
          write(*, *) 'DoOverwriteWithSami'
          write(*, *) 'SamiInFile'
        endif

      case ("#DIRECTORIES")
        call read_in_string(outputDir, iError)
        call read_in_string(logDir, iError)
        call read_in_string(restartOutDir, iError)
        call read_in_string(restartInDir, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DIRECTORIES'
          write(*, *) 'This sets where GITM writes its files. All four lines'
          write(*, *) 'are needed, and the directories have to exist already.'
          write(*, *) '#DIRECTORIES'
          write(*, *) 'outputDir      (string [UA/data])'
          write(*, *) 'logDir         (string [UA/data])'
          write(*, *) 'restartOutDir  (string [UA/restartOUT])'
          write(*, *) 'restartInDir   (string [UA/restartIN])'
        endif

      case ("#GITMBCS")
        call read_in_logical(UseGitmBCs, iError)
        call read_in_string(GitmBCsDir, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #GITMBCS'
          write(*, *) '#GITMBCS'
          write(*, *) 'UseGitmBCs'
          write(*, *) 'GitmBCsDir'
        endif

      case ("#DUST")
        call read_in_real(tautot_temp, iError)
        call read_in_real(Conrnu_temp, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DUST'
          write(*, *) '#DUST'
          write(*, *) 'TauTot'
          write(*, *) 'Conrnu'
        endif

      CASE ("#GSWMCOMP")
        DO i = 1, 4
          CALL read_in_logical(UseGswmComp(i), iError)
        enddo
        IF (iError /= 0) then
          write(*, *) 'Incorrect format for #GSWMCOMP:'
          write(*, *) 'If you selected to use GSWM tides above, you'
          write(*, *) 'can specify which components to use.'
          write(*, *) '#GSWMCOMP'
          write(*, *) 'GSWMdiurnal(1)        (logical)'
          write(*, *) 'GSWMdiurnal(2)        (logical)'
          write(*, *) 'GSWMsemidiurnal(1)    (logical)'
          write(*, *) 'GSWMsemidiurnal(2)    (logical)'
        ENDIF

      case ("#USEPERTURBATION")
        call read_in_logical(UsePerturbation, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USEPERTURBATION:'
          write(*, *) ''
          write(*, *) ''
          write(*, *) '#USEPERTURBATION'
          write(*, *) 'UsePerturbation        (logical)'
          IsDone = .true.
        endif

        ! For WP-GITM
      case ("#USEBCPERTURBATION")
        call read_in_logical(UseBcPerturbation, iError)
        if (UseBcPerturbation) then
          call read_in_int(iTypeBcPerturb, iError)
          call read_in_real(PerturbTimeDelay, iError)
          call read_in_real(RefLon, iError)
          call read_in_real(RefLat, iError)
          call read_in_real(PerturbDuration, iError)
          if (iTypeBcPerturb == 0) then
            ! single-frequency plane wave to represent a tsunami
            call read_in_real(PerturbWaveSpeed, iError)
            call read_in_real(PerturbWaveDirection, iError)
            call read_in_real(PerturbWaveHeight, iError)
            call read_in_real(PerturbWavePeriod, iError)
          else if (iTypeBcPerturb == 1) then
            ! multi-frequency plane wave to represent a tsunami
            call read_in_real(PerturbWaveSpeed, iError)
            call read_in_real(PerturbWaveDirection, iError)
            call read_in_string(cSurfacePerturbFileName, iError)
          else if (iTypeBcPerturb == 2) then
            ! multi-frequency and point-source spherical waves to
            ! represent epicentral movement during an earthquake
            call read_in_real(EpicenterLon, iError)
            call read_in_real(EpicenterLat, iError)
            call read_in_real(SeisWaveTimeDelay, iError)
            call read_in_real(EpiDistance, iError)
            call read_in_string(cSurfacePerturbFileName, iError)
          endif
        endif
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USEBCPERTURBATION":'
          write(*, *) ''
          write(*, *) ''
          write(*, *) '#USEBCPERTURBATION'
          write(*, *) 'UseBcPerturbation        (logical)'
          write(*, *) 'If UseBcPerturbation = .true. then:'
          write(*, *) 'iTypeBcPerturb         (int) '
          write(*, *) 'perturbation characteristics ...'
          IsDone = .true.
        else if (iTypeBcPerturb == 0) then
          nPerturbFreq = 1
          PerturbWaveFreq(nPerturbFreq) = 2*pi/PerturbWavePeriod
          FFTReal(nPerturbFreq) = 0.0
          FFTImag(nPerturbFreq) = PerturbWaveHeight/2.
        else if (iTypeBcPerturb == 1 .or. iTypeBcPerturb == 2) then
          open(unit=iUnitFile, file=cSurfacePerturbFileName, status="old")
          IsStartFound = .false.
          do while (.not. IsStartFound)
            cLine = ""
            read(iUnitFile, *, iostat=iErrorFile) cLine
            if (iErrorFile /= 0) IsStartFound = .true.
            if (index(cline, "#START") > 0) IsStartFound = .true.
          enddo
          if (iErrorFile /= 0) then
            write(*, *) "Error finding #START in surface perturbation file: ", &
              cSurfacePerturbFileName
            call stop_gitm("Must Stop!")
          endif
          iFreq = 0
          do while (iErrorFile == 0)
            iFreq = iFreq + 1
            read(iUnitFile, *, iostat=iErrorFile) &
              PerturbWaveFreq(iFreq), FFTReal(iFreq), FFTImag(iFreq)
            ! the frequencies are ordered from low to high in the file
            ! include frequencies up to 0.1Hz
            if (PerturbWaveFreq(iFreq) > 0.1) exit
            if (iFreq == nMaxPerturbFreq .and. iProc == 0) then
              write(*, *) "For WP: Number of frequencies reaching the limit: ", &
                nMaxPerturbFreq
              write(*, *) "Increase nMaxPerturbFreq in ModInputs.f90 !!!"
              call stop_gitm("Must Stop!")
            endif
          enddo
          close(iUnitFile)
          ! the number of frequecies to use
          nPerturbFreq = iFreq - 1
          ! convert to angular frequency
          PerturbWaveFreq(1:nPerturbFreq) = 2*pi*PerturbWaveFreq(1:nPerturbFreq)
          if (iDebugLevel > 0 .and. iProc == 0) &
            write(*, *) 'For WP: nPerturbFreq = ', &
            nPerturbFreq, 'PerturbWaveFreq(1:nPerturbFreq) = ', &
            PerturbWaveFreq(1:nPerturbFreq)
        endif

      case ("#DAMPING")
        call read_in_logical(UseDamping, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DAMPING:'
          write(*, *) 'This is probably for damping vertical wind'
          write(*, *) 'oscillations that can occur in the lower atmosphere.'
          write(*, *) '#DAMPING'
          write(*, *) 'UseDamping        (logical)'
          IsDone = .true.
        endif

      case ("#GRAVITYWAVE")
        call read_in_logical(UseGravityWave, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #GRAVITYWAVE:'
          write(*, *) 'I dont know what this is for...'
          write(*, *) ''
          write(*, *) '#GRAVITYWAVE'
          write(*, *) 'UseGravityWave        (logical)'
          IsDone = .true.
        endif

      case ("#HPI")
        call read_in_real(HemisphericPower, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #HPI:'
          write(*, *) 'This sets the hemispheric power of the aurora.'
          write(*, *) 'Typical it ranges from 1-1000, although 20 is a'
          write(*, *) 'nominal, quiet time value.'
          write(*, *) '#HPI'
          write(*, *) 'HemisphericPower  (real)'
          IsDone = .true.
        else
          call IO_set_hpi_single(HemisphericPower)
        endif

      case ("#KP")
        call read_in_real(kp, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #KP:'
          write(*, *) 'I dont think that GITM actually uses this unless'
          write(*, *) 'the Foster electric field model is used.'
          write(*, *) '#KP'
          write(*, *) 'kp  (real)'
          IsDone = .true.
        else
          call IO_set_kp_single(kp)
        endif

      case ("#CFL")
        call read_in_real(cfl, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #cfl:'
          write(*, *) 'The CFL condition sets how close to the maximum time'
          write(*, *) 'step that GITM will take.  1.0 is the maximum value.'
          write(*, *) 'A value of about 0.75 is typical.  If instabilities'
          write(*, *) 'form, a lower value is probably needed.'
          write(*, *) '#CFL'
          write(*, *) 'cfl  (real)'
          IsDone = .true.
        endif

      case ("#FIXEDDT")
        call read_in_real(fixeddt, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #FIXEDDT:'
          write(*, *) 'If you would like to force GITM to take a fixed dt'
          write(*, *) 'you can use this.  It will try to take that fixed dt,'
          write(*, *) 'unless the CFL condition is violated.'
          write(*, *) '#FIXEDDT'
          write(*, *) 'FixedDt  (real)'
          IsDone = .true.
        endif

      case ("#SOLARWIND")
        call read_in_real(bx, iError)
        call read_in_real(by, iError)
        call read_in_real(bz, iError)
        call read_in_real(vx, iError)
        call read_in_real(swN, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #SOLARWIND:'
          write(*, *) 'This sets the driving conditions for the high-latitude'
          write(*, *) 'electric field models.  This is static for the whole'
          write(*, *) 'run, though.  It is better to use the MHD\_INDICES'
          write(*, *) 'command to have dynamic driving conditions.'
          write(*, *) '#SOLARWIND'
          write(*, *) 'bx  (real)'
          write(*, *) 'by  (real)'
          write(*, *) 'bz  (real)'
          write(*, *) 'vx  (real)'
          write(*, *) 'swn  (real)'
          IsDone = .true.
        else
          call IO_set_imf_by_single(by)
          call IO_set_imf_bz_single(bz)
          call IO_set_sw_v_single(abs(vx))
          call IO_set_sw_n_single(swN)
        endif

      case ("#MHD_INDICES")

        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #MHD_INDICES:'
          write(*, *) 'Use this for dynamic IMF and solar wind conditions.'
          write(*, *) 'The exact format of the file is discussed further'
          write(*, *) 'in the manual.'
          write(*, *) '#MHD_INDICES'
          write(*, *) 'filename  (string)'
          IsDone = .true.
        else

          cTempLines(2) = cTempLine
          cTempLines(3) = " "
          cTempLines(4) = "#END"

          iError = 0
          call IO_set_inputs(cTempLines)

          if (IsFramework) then ! SWMF_TIME_NOT_AVAILABLE
            call read_MHDIMF_Indices(iError)
          else
            call read_MHDIMF_Indices_new(iError, CurrentTime, EndTime)
          endif
          if (iError /= 0) then
            write(*, *) "read indices was NOT successful (imf file)"
            IsDone = .true.
          else
            UseVariableInputs = .true.
          endif

        endif

      case ("#DTEUV")
        call read_in_real(dTEUV, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DTEUV'
          write(*, *) 'Sets the time for updating the EUV drivers'
          write(*, *) '#DTEUV'
          write(*, *) 'dtEUV      (real, seconds, 60 default)'
          IsDone = .true.
        endif

      case ("#IEREFERENCEALT")
        call read_in_real(IEReferenceAlt, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #IEREFERENCEALT'
          write(*, *) 'Altitude (km) where the aurora is mapped from the'
          write(*, *) 'magnetic grid, the hemispheric power is integrated,'
          write(*, *) 'and the dynamo grid is placed. The nearest altitude'
          write(*, *) 'is used'
          write(*, *) '#IEREFERENCEALT'
          write(*, *) 'IEReferenceAlt   (real, km [120.0])'
          IsDone = .true.
        endif

      case ("#ELECTRODYNAMICS")
        call read_in_string(cAuroralModel, iError)
        call read_in_real(dTAurora, iError)
        call read_in_string(cPotentialModel, iError)
        call read_in_real(dTPotential, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #ELECTRODYNAMICS'
          write(*, *) 'Sets the time for updating the high-latitude'
          write(*, *) '(and low-latitude) electrodynamic drivers, such as'
          write(*, *) 'the potential and the aurora.'
          write(*, *) '#ELECTRODYNAMICS'
          write(*, *) 'AuroralModel     [fta], fre, pem, ovation, hpi/ihp, amie, zero, etc.'
          write(*, *) 'DtAurora         (real, seconds [60.0])'
          write(*, *) 'PotentialModel   [weimer05], weimer05x, hepmay, amie, zero, etc.'
          write(*, *) 'DtPotential      (real, seconds [60.0])'
          IsDone = .true.
        endif

        call lower_case(cAuroralModel)
        call lower_case(cPotentialModel)

        ! This is saying if auroral model is NOT zero, then stop if there is no aurora
        if (index(cAuroralModel, 'zero') == 0) &
          doStopIfNoAurora = .true.
        ! This is saying if potential model is NOT zero, then stop if there is no potential
        if (index(cPotentialModel, 'zero') == 0) &
          doStopIfNoPotential = .true.

      case ("#WEIMER05X")
        call read_in_string(cWeimer05xAmpLaw, iError)
        call read_in_real(Weimer05xAvgWindow, iError, IsOptional=.true.)
        call read_in_real(Weimer05xDelayPeriod, iError, IsOptional=.true.)
        call read_in_real(Weimer05xEdgeB, iError, IsOptional=.true.)
        call read_in_real(Weimer05xEdgeV, iError, IsOptional=.true.)

        call lower_case(cWeimer05xAmpLaw)

        if (iError == 0) then
          if (Weimer05xAvgWindow <= 0.0 .or. Weimer05xDelayPeriod < 0.0 .or. &
              Weimer05xEdgeB <= 0.0 .or. Weimer05xEdgeV <= 0.0) iError = 1
          if (trim(cWeimer05xAmpLaw) /= "hillsiscoe" .and. &
              trim(cWeimer05xAmpLaw) /= "ridley" .and. &
              trim(cWeimer05xAmpLaw) /= "none") iError = 1
        endif

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #WEIMER05X'
          write(*, *) 'Settings for the weimer05x potential model (Weimer05 extended'
          write(*, *) 'past the edge of its data for extreme driving). Only used'
          write(*, *) 'when the PotentialModel in #ELECTRODYNAMICS is weimer05x.'
          write(*, *) '#WEIMER05X'
          write(*, *) 'AmpLaw      [ridley], hillsiscoe, or none (potential growth past the edge)'
          write(*, *) 'AvgWindow   (real (optional), seconds, > 0 [2100.0], trailing mean of the inputs)'
          write(*, *) 'Delay       (real (optional), seconds, >= 0 [600.0], delay in seconds before trailing mean)'
          write(*, *) 'EdgeB       (real (optional), nT, > 0 [34.0], cap on |(By,Bz)|, as a vector)'
          write(*, *) 'EdgeV       (real (optional), km/s, > 0 [750.0], cap on |V|)'
          IsDone = .true.
        endif

      case ("#AMIEFILES")
        call read_in_string(cAMIEFileNorth, iError)
        call read_in_string(cAMIEFileSouth, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #AMIEFILES:'
          write(*, *) ''
          write(*, *) '#AMIEFILES'
          write(*, *) 'cAMIEFileNorth  (string)'
          write(*, *) 'cAMIEFileSouth  (string)'
          IsDone = .true.
        else
          if (index(cAMIEFileNorth, "none") == 0 .and. &
              .not. HasSetAuroraMods) &
            NormalizeAuroraToHP = .false.
        endif

      case ("#AMIENORTH")
        nAMIENorth = 0
        call read_in_int(nAMIENorth, iError)
        if (iError == 0 .and. nAMIENorth > 0) then
          allocate(cAMIEListNorth(nAMIENorth))
          do iFile = 1, nAMIENorth
            call read_in_string(cAMIEListNorth(iFile), iError)
          enddo
        else
          iError = 1
        endif
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #AMIENORTH:'
          write(*, *) ''
          write(*, *) '#AMIENORTH'
          write(*, *) 'nAMIENorth       (int)'
          write(*, *) 'cAMIEFileNorth1  (string)'
          write(*, *) '...              (string)s'
          write(*, *) 'cAMIEFileNorth(n)  (string)'
          IsDone = .true.
        endif

      case ("#AMIESOUTH")
        nAMIESouth = 0
        call read_in_int(nAMIESouth, iError)
        if (iError == 0 .and. nAMIESouth > 0) then
          allocate(cAMIEListSouth(nAMIESouth))
          do iFile = 1, nAMIESouth
            call read_in_string(cAMIEListSouth(iFile), iError)
          enddo
        else
          iError = 1
        endif
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #AMIESOUTH:'
          write(*, *) ''
          write(*, *) '#AMIESOUTH'
          write(*, *) 'nAMIESouth       (int)'
          write(*, *) 'cAMIEFileSouth1  (string)'
          write(*, *) '...              (string)s'
          write(*, *) 'cAMIEFileSouth(n)  (string)'
          IsDone = .true.
        endif

      case ("#AURORAMODS")
        HasSetAuroraMods = .true.
        call read_in_logical(NormalizeAuroraToHP, iError)
        call read_in_real(AveEFactor, iError)
        call read_in_logical(IsKappaAurora, iError)
        call read_in_real(AuroraKappa, iError)
        call read_in_logical(AllowAurWODiffuse, iError)
        call read_in_real(MaxAveEAurora, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #AURORAMODS'
          write(*, *) 'This is for modifying the aurora a bit.  The'
          write(*, *) 'NormalizeAuroraToHP variable calculates the '
          write(*, *) 'modeled hemispheric power and then normalizes it'
          write(*, *) 'the hemispheric power read in. '
          write(*, *) 'AveEFactor - changes the aveE of the aurora by factor'
          write(*, *) 'IsKappaAurora - use a kappa instead of Maxwellian'
          write(*, *) 'AuroraKappa - kappa to use in the distribution'
          write(*, *) 'AllowAurWODiffuse: allow other aurora if diffuse is zero? [F]'
          write(*, *) 'MaxAveEAurora - Maximum allowed value of AvgE'
          write(*, *) ''
          write(*, *) '#AURORAMODS'
          write(*, *) 'NormalizeAuroraToHP     (logical)'
          write(*, *) 'AveEFactor    (real)'
          write(*, *) 'IsKappaAurora     (logical)'
          write(*, *) 'AuroraKappa    (real)'
          write(*, *) 'AllowAurWODiffuse (logical)'
          write(*, *) 'MaxAveEAurora    (real)'
        endif

      case ("#AURORATYPES")
        call read_in_logical(UseDiffuseAurora, iError)
        call read_in_logical(UseMonoAurora, iError)
        call read_in_logical(UseWaveAurora, iError)
        call read_in_logical(UseIonAurora, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #AURORATYPES'
          write(*, *) 'This is for setting aurora types from Electrodynamics.'
          write(*, *) 'At time of writing, this only works for Newell/OvationPrime.'
          write(*, *) 'These are all False by default, using only diffuse:'
          write(*, *) ''
          write(*, *) '#AURORATYPES'
          write(*, *) 'UseDiffuseAurora (logical) - True by default'
          write(*, *) 'UseMonoAurora (logical)'
          write(*, *) 'UseWaveAurora (logical)'
          write(*, *) 'UseIonAurora (logical)'
          IsDone = .true.
        endif

      case ("#HEAURORA")
        call read_in_real(HeAuroraFactor, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #HEAURORA'
          write(*, *) 'This toggles He auroral ionization.'
          write(*, *) '0.14 is the default, set to 0.0 to disable'
          write(*, *) ''
          write(*, *) '#HEAURORA'
          write(*, *) 'HeAuroraFactor (real)'
          IsDone = .true.
        endif

      case ("#USECUSP")
        call read_in_logical(UseCusp, iError)
        call read_in_real(CuspAveE, iError)
        call read_in_real(CuspEFlux, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USECUSP'
          write(*, *) 'This is for specifying a cusp.'
          write(*, *) ''
          write(*, *) '#USECUSP'
          write(*, *) 'UseCusp        (logical)'
          write(*, *) 'CuspAveE       (real)'
          write(*, *) 'CuspEFlux      (real)'
          IsDone = .true.
        endif

      case ("#USEPOLARRAIN")
        call read_in_logical(UsePolarRain, iError)
        call read_in_real(polarRainAveE, iError)
        call read_in_real(polarRainEFlux, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USECUSP'
          write(*, *) 'This is for specifying a cusp.'
          write(*, *) ''
          write(*, *) '#USEPOLARRAIN'
          write(*, *) 'UsePolarRain        (logical)'
          write(*, *) 'PolarRainAveE       (real)'
          write(*, *) 'PolarRainEFlux      (real)'
          IsDone = .true.
        endif

      case ("#USEREGIONALAMIE")
        call read_in_logical(UseRegionalAMIE, iError)
        call read_in_logical(UseTwoAMIEPotentials, iError)
        call read_in_time(AMIETimeStart, iError)
        call read_in_time(AMIETimeEnd, iError)
        call read_in_real(AMIELonStart, iError)
        call read_in_real(AMIELonEnd, iError)
        call read_in_real(AMIELatStart, iError)
        call read_in_real(AMIELatEnd, iError)
        call read_in_real(AMIEBoundaryWidth, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USEREGIONALAMIE:'
          write(*, *) 'This is to set up a local region with specified potential'
          write(*, *) 'from AMIE files. Use Weimer potential elsewhere.'
          write(*, *) 'AMIEBoundaryWidth is padded outside of the region with '
          write(*, *) 'the geographic lon and lat boundaries set below.'
          write(*, *) ''
          write(*, *) '#USEREGIONALAMIE'
          write(*, *) 'UseRegionalAMIE      (logical)'
          write(*, *) 'UseTwoAMIEPotentials (logical)'
          write(*, *) 'AMIETimeStart        (yyyy mm dd hh mm ss)'
          write(*, *) 'AMIETimeEnd          (yyyy mm dd hh mm ss)'
          write(*, *) 'AMIELonStart         (real)'
          write(*, *) 'AMIELonEnd           (real)'
          write(*, *) 'AMIELatStart         (real)'
          write(*, *) 'AMIELatEnd           (real)'
          write(*, *) 'AMIEBoundaryWidth    (real)'
          IsDone = .true.
        endif

      case ("#LIMITER")
        call read_in_string(TypeLimiter, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #LIMITER:'
          write(*, *) 'The limiter is quite important.  It is a value'
          write(*, *) 'between 1.0 and 2.0, with 1.0 being more diffuse and'
          write(*, *) 'robust, and 2.0 being less diffuse, but less robust.'
          write(*, *) '#LIMITER'
          write(*, *) 'TypeLimiter  (string)'
          write(*, *) 'BetaLimiter  (real between 1.0-minmod and 2.0-mc)'
          IsDone = .true.
        endif

        BetaLimiter = 1.6
        if (TypeLimiter == "minmod") BetaLimiter = 1.0
        call read_in_real(BetaLimiter, iError, IsOptional=.true., WasGiven=WasGiven)
        if (.not. WasGiven) then
          if (iProc == 0 .and. iError == 0) then
            write(*, *) "You can now set the limiter value yourself!"
            write(*, *) '#LIMITER'
            write(*, *) 'TypeLimiter  (string)'
            write(*, *) 'BetaLimiter  (real between 1.0-minmod and 2.0-mc)'
          endif
        else
          if (BetaLimiter < 1.0) BetaLimiter = 1.0
          if (BetaLimiter > 2.0) BetaLimiter = 2.0
          if (iDebugLevel > 2) &
            write(*, *) "===>Beta Limiter set to ", BetaLimiter
        endif

      case ("#NANCHECK")
        call read_in_logical(DoCheckForNans, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #NANCHECK:'
          write(*, *) 'This will turn on all of the NaN checks in the code!'
          write(*, *) '#NANCHECK'
          write(*, *) 'DoCheckForNans (logical)'
          IsDone = .true.
        endif

      case ("#DEBUG")
        call read_in_int(iDebugLevel, iError)
        call read_in_int(iDebugProc, iError)
        call read_in_real(DtReport, iError)
        call read_in_logical(UseBarriers, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DEBUG:'
          write(*, *) 'This will set how much information the code screams'
          write(*, *) 'at you - set to 0 to get minimal, set to 10 to get'
          write(*, *) 'EVERYTHING.  You can also change which processor is'
          write(*, *) 'shouting the information - PE 0 is the first one.'
          write(*, *) 'If you set the iDebugLevel to 0, you can set the dt'
          write(*, *) 'of the reporting.  If you set it to a big value,'
          write(*, *) 'you wont get very many outputs.  If you set it to a'
          write(*, *) 'tiny value, you will get a LOT of outputs.'
          write(*, *) 'UseBarriers will force the code to sync up a LOT.'
          write(*, *) '#DEBUG'
          write(*, *) 'iDebugLevel (integer)'
          write(*, *) 'iDebugProc  (integer)'
          write(*, *) 'DtReport    (real)'
          write(*, *) 'UseBarriers (logical)'
          IsDone = .true.
        endif

      case ("#IONLIMITS")
        call read_in_real(MaxVParallel, iError)
        call read_in_real(MaxEField, iError)
        call read_in_real(MinIonDensity, iError)
        call read_in_real(MinIonDensityAdvect, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #IONLIMITS:'
          write(*, *) ''
          write(*, *) '#IONLIMITS'
          write(*, *) "MaxVParallel     (real, default=100 m/s)"
          write(*, *) "MaxEField        (real, default=0.1 V/m)"
          write(*, *) "MinIonDensity    (real, default=10 m^-3)"
          write(*, *) "MinIonDensityAdvect    (real, default=10 m^-3)"
          IsDone = .true.
        endif

      case ("#NEUTRALLIMITS")
        call read_in_real(MinNeutralDensity, iError)
        call read_in_real(MinNeutralDensityAdvect, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #NEUTRALLIMITS:'
          write(*, *) ''
          write(*, *) '#NEUTRALLIMITS'
          write(*, *) "MinNeutralDensity    (real, default=100 m^-3)"
          write(*, *) "MinNeutralDensityAdvect    (real, default=1e5 m^-3)"
          IsDone = .true.
        endif

      case ("#PHOTOELECTRON")
        if (RCMROutType /= 'PHOTOELECTRON') then
          call read_in_real(PhotoElectronHeatingEfficiency, iError)
          if (iError /= 0) then
            write(*, *) 'Incorrect format for #PHOTOELECTRON:'
            write(*, *) ''
            write(*, *) '#PHOTOELECTRON'
            write(*, *) "PhotoElectronHeatingEfficiency   (real)"
            IsDone = .true.
          endif
        endif

      case ("#NEUTRALHEATING")
        call read_in_real(NeutralHeatingEfficiency, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #NEUTRALHEATING:'
          write(*, *) ''
          write(*, *) '#NEUTRALHEATING'
          write(*, *) "NeutralHeatingEfficiency   (real)"
          IsDone = .true.
        endif

      case ("#EUVSCALE")
        call read_in_real(EuvScaleBase, iError)
        call read_in_real(EuvScaleSlope, iError)
        call read_in_real(EuvScaleF107aRef, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #EUVSCALE:'
          write(*, *) ''
          write(*, *) '#EUVSCALE'
          write(*, *) "EuvScaleBase       (real) multiplier on the whole EUV spectrum at F107a = ref"
          write(*, *) "EuvScaleSlope      (real) change in that multiplier per unit F107a"
          write(*, *) "EuvScaleF107aRef   (real) reference F107a"
          IsDone = .true.
        endif

      case ("#DON4SHACK")
        call read_in_logical(DoN4SHack, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DON4SHACK:'
          write(*, *) ''
          write(*, *) '#DON4SHACK'
          write(*, *) "DoN4SHack       (logical)"
          IsDone = .true.
        endif

      case ("#CO2FOMICHEV")
        call read_in_logical(UseCO2FomichevCooling, iError)
        call read_in_real(CO2ppm, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #CO2FOMICHEV:'
          write(*, *) ''
          write(*, *) '#CO2FOMICHEV'
          write(*, *) "UseCO2FomichevCooling   (logical)"
          write(*, *) "CO2ppm   (real)"
          IsDone = .true.
        endif

      case ("#THERMO")
        call read_in_logical(UseSolarHeating, iError)
        call read_in_logical(UseJouleHeating, iError)
        call read_in_logical(UseNOCooling, iError)
        call read_in_logical(UseOCooling, iError)
        call read_in_logical(UseConduction, iError)
        call read_in_logical(UseTurbulentCond, iError)
        call read_in_logical(UseIRHeating, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #THERMO:'
          write(*, *) ''
          write(*, *) '#THERMO'
          write(*, *) "UseSolarHeating   (logical)"
          write(*, *) "UseJouleHeating   (logical)"
          write(*, *) "UseNOCooling      (logical)"
          write(*, *) "UseOCooling       (logical)"
          write(*, *) "UseConduction     (logical)"
          write(*, *) "UseTurbulentCond  (logical)"
          write(*, *) "UseIRHeating      (logical)"
          IsDone = .true.
        endif

      case ("#THERMALDIFFUSION")
        call read_in_real(KappaTemp0, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #THERMALDIFFUSION:'
          write(*, *) ''
          write(*, *) '#THERMALDIFFUSION'
          write(*, *) "KappaTemp0    (thermal conductivity, real)"
        endif

      case ("#THERMALCONDUCTION")
        call read_in_real(ThermalConduction_AO2, iError)
        call read_in_real(ThermalConduction_AO, iError)
        call read_in_real(ThermalConduction_s, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #THERMALCONDUCTION:'
          write(*, *) ''
          write(*, *) '#THERMALCONDUCTION'
          write(*, *) "ThermalConduction_AO2 (Conduction A(O2): 3.6e-4, real)"
          write(*, *) "ThermalConduction_AO  (Conduction A(O): 5.6e-4, real)"
          write(*, *) "ThermalConduction_s   (Conduction s: 0.75, real)"
        endif

      case ("#VERTICALSOURCES")
        call read_in_real(MaximumVerticalVelocity, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #VERTICALSOURCES:'
          write(*, *) ''
          write(*, *) '#VERTICALSOURCES'
          write(*, *) "MaximumVerticalVelocity      (real)"
        endif

      case ("#AUSMSOLVER")
        call read_in_logical(UseAUSMSolver, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #VERTICALSOURCES:'
          write(*, *) ''
          write(*, *) '#AUSMSOLVER'
          write(*, *) "Use AUSM Solver      (logical)"
        endif

      case ("#DIFFUSION")
        call read_in_logical(UseDiffusion, iError)
        if (UseDiffusion .and. iError == 0) then
          call read_in_real(EddyDiffusionCoef, iError)
          call read_in_real(EddyDiffusionPressure0, iError)
          call read_in_real(EddyDiffusionPressure1, iError)
        endif

        if (EddyDiffusionPressure0 < EddyDiffusionPressure1) then
          iError = 1
        endif

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DIFFUSION:'
          write(*, *) ''
          write(*, *) "If you use eddy diffusion, you must specify two pressure"
          write(*, *) "levels - under the first, the eddy diffusion is constant."
          write(*, *) "Between the first and the second, there is a linear drop-off."
          write(*, *) "Therefore The first pressure must be larger than the second!"
          write(*, *) '#DIFFUSION'
          write(*, *) "UseDiffusion (logical)"
          write(*, *) "EddyDiffusionCoef (real)"
          write(*, *) "EddyDiffusionPressure0 (real)"
          write(*, *) "EddyDiffusionPressure1 (real)"
        endif

      case ("#FORCING")
        call read_in_logical(UsePressureGradient, iError)
        call read_in_logical(UseIonDrag, iError)
        call read_in_logical(UseNeutralFriction, iError)
        call read_in_logical(UseViscosity, iError)
        call read_in_logical(UseCoriolis, iError)
        call read_in_logical(UseGravity, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #THERMO:'
          write(*, *) ''
          write(*, *) '#FORCING'
          write(*, *) "UsePressureGradient (logical)"
          write(*, *) "UseIonDrag          (logical)"
          write(*, *) "UseNeutralFriction  (logical)"
          write(*, *) "UseViscosity        (logical)"
          write(*, *) "UseCoriolis         (logical)"
          write(*, *) "UseGravity          (logical)"
          IsDone = .true.
        endif

      case ("#MODIFYPLANET")
        call read_in_real(RotationPeriodInput, iError)
        call read_in_real(DaysPerYearInput, iError)
        call read_in_real(PlanetTiltInput, iError)
        OmegaBodyInput = 2.0*pi/RotationPeriodInput
        HoursPerDayInput = RotationPeriodInput/3600.0
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #MODIFYPLANET:'
          write(*, *) ''
          write(*, *) '#MODIFYPLANET'
          write(*, *) "RotationPeriodInput        (real)"
          write(*, *) "DaysPerYearInput           (real)"
          write(*, *) "PlanetTiltInput            (real)"
        endif

      case ("#USEIMPLICITIONMOMENTUM")
        call read_in_logical(UseImplicitFieldAlignedMomentum, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USEIMPLICITIONMOMENTUM:'
          write(*, *) ''
          write(*, *) '#USEIMPLICITIONMOMENTUM'
          write(*, *) "UseImplicitFieldAlignedMomentum      (logical)"
        endif

      case ("#USEIMPROVEDIONADVECTION")
        call read_in_logical(UseImprovedIonAdvection, iError)
        call read_in_logical(UseNighttimeIonBCs, iError)
        call read_in_real(MinTEC, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USEIMPROVEDIONADVECTION:'
          write(*, *) ''
          write(*, *) '#USEIMPROVEDIONADVECTION'
          write(*, *) "UseImprovedIonAdvection      (logical)"
          write(*, *) "UseNighttimeIonBCs           (logical)"
          write(*, *) "MinTEC                       (real)"
        endif

      case ("#USETESTVISCOSITY")
        call read_in_real(TestViscosityFactor, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #USETESTVISCOSITY:'
          write(*, *) ''
          write(*, *) '#USETESTVISCOSITY'
          write(*, *) "TestViscosityFactor      (real)"
        endif

      case ("#DYNAMOSOLVER")
        call read_in_logical(UseGmres, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DYNAMOSOLVER:'
          write(*, *) ''
          write(*, *) '#DYNAMOSOLVER'
          write(*, *) "UseGmres      (logical) T = gmres, F = bicgstab"
          IsDone = .true.
        endif

      case ("#DYNAMO")
        call read_in_logical(UseDynamo, iError)
        if (UseDynamo) then
          call read_in_real(DynamoHighLatBoundary, iError)
          call read_in_int(nItersMax, iError)
          call read_in_real(MaxResidual, iError)
          call read_in_logical(IncludeCowling, iError)
          call read_in_real(DynamoLonAverage, iError)
        endif
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DYNAMO:'
          write(*, *) ''
          write(*, *) '#DYNAMO'
          write(*, *) "UseDynamo              (logical)"
          write(*, *) "DynamoHighLatBoundary  (real)"
          write(*, *) "nItersMax              (integer)"
          write(*, *) "MaxResidual            (V,real)"
          write(*, *) "IncludeCowling         (logical)"
          write(*, *) "DynamoLonAverage       (real)"
          write(*, *) "DynamoFracPotentialCutoff   (optional, real <= 1.0)"
          write(*, *) "doDynamoHemisphericMirror   (optional, logical)"
          write(*, *) "doUseMagnetoPotentialBCs    (optional, logical)"
          write(*, *) "doDynamoLatBlend            (optional, logical)"
          write(*, *) "doDynamoSubtractEquatorialAvg (optional, logical)"
        else if (UseDynamo) then
          ! These settings are optional, code will not complain if they aren't
          ! included.
          call read_in_real(DynamoFracPotentialCutoff, iError, IsOptional=.true., WasGiven=AllGiven)
          call read_in_logical(doDynamoHemisphericMirror, iError, IsOptional=.true., WasGiven=WasGiven)
          AllGiven = AllGiven .and. WasGiven
          call read_in_logical(doUseMagnetoPotentialBCs, iError, IsOptional=.true., WasGiven=WasGiven)
          AllGiven = AllGiven .and. WasGiven
          call read_in_logical(doDynamoLatBlend, iError, IsOptional=.true., WasGiven=WasGiven)
          AllGiven = AllGiven .and. WasGiven
          call read_in_logical(doDynamoSubtractEquatorialAvg, iError, IsOptional=.true., WasGiven=WasGiven)
          AllGiven = AllGiven .and. WasGiven
          if (.not. AllGiven .and. iError == 0 .and. iProc == 0) write(*, *) &
            " >> NOT all experimental Dynamo options were set. Be careful!!!"
        endif

      case ("#IONFORCING")
        call read_in_logical(UseExB, iError)
        call read_in_logical(UseIonPressureGradient, iError)
        call read_in_logical(UseIonGravity, iError)
        call read_in_logical(UseNeutralDrag, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #IONFORCING:'
          write(*, *) ''
          write(*, *) '#IONFORCING'
          write(*, *) "UseExB                 (logical)"
          write(*, *) "UseIonPressureGradient (logical)"
          write(*, *) "UseIonGravity          (logical)"
          write(*, *) "UseNeutralDrag         (logical)"
          IsDone = .true.
        endif

      case ("#CHEMISTRY")

        call read_in_logical(UseIonChemistry, iError)
        call read_in_logical(UseIonAdvection, iError)
        call read_in_logical(UseNeutralChemistry, iError)

      case ("#FIXTILT")

        call read_in_logical(IsFixedTilt, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #FIXTILT:'
          write(*, *) ''
          write(*, *) '#FIXTILT'
          write(*, *) 'IsFixedTilt   (logical)'
          IsDone = .true.
        endif

      case ("#DIPOLE")

        call read_in_real(MagneticPoleRotation, iError)
        call read_in_real(MagneticPoleTilt, iError)
        call read_in_real(xDipoleCenter, iError)
        call read_in_real(yDipoleCenter, iError)
        call read_in_real(zDipoleCenter, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DIPOLE:'
          write(*, *) "For #USESTATISTICALMODELSONLY's electrodynamics outputs (2DGEL),"
          write(*, *) ' set all 5 values to zero to align magnetic & geographic grids.'
          write(*, *) ''
          write(*, *) '#DIPOLE'
          write(*, *) 'MagneticPoleRotation   (real)'
          write(*, *) 'MagneticPoleTilt       (real)'
          write(*, *) 'xDipoleCenter          (real)'
          write(*, *) 'yDipoleCenter          (real)'
          write(*, *) 'zDipoleCenter          (real)'
          IsDone = .true.

        else

          MagneticPoleRotation = MagneticPoleRotation*pi/180.0
          MagneticPoleTilt = MagneticPoleTilt*pi/180.0
          xDipoleCenter = xDipoleCenter*1000.0
          yDipoleCenter = yDipoleCenter*1000.0
          zDipoleCenter = zDipoleCenter*1000.0

        endif

      case ("#APEX")

        if (IsFramework .and. UseApex) then
          if (iDebugLevel >= 0) then
            write(*, *) "---------------------------------------"
            write(*, *) "-  While using Framework, you can not -"
            write(*, *) "-   use APEX coordinates, sorry.      -"
            write(*, *) "-          Ignoring                   -"
            write(*, *) "---------------------------------------"
          endif
          UseApex = .false.
        else

          call read_in_logical(UseApex, iError)

          if (iError /= 0) then
            write(*, *) 'Incorrect format for #APEX:'
            write(*, *) ''
            write(*, *) '#APEX'
            write(*, *) 'UseApex (logical)'
            write(*, *) '        Sets whether to use a realistic magnetic'
            write(*, *) '        field (T) or a dipole (F)'
            IsDone = .true.
          endif

        endif

      case ("#ALTITUDE")
        call read_in_real(AltMin, iError)
        call read_in_real(AltMax, iError)
        call read_in_logical(UseStretchedAltitude, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #ALTITUDE'
          write(*, *) 'On a stretched grid, levels are spaced dHFactor times the'
          write(*, *) 'scale height MSIS reports at the equator, and AltMax is a'
          write(*, *) 'ceiling: dHFactor is reduced until the top level falls'
          write(*, *) 'under it.  Give a negative AltMax for no ceiling.'
          write(*, *) 'On a uniform grid (UseStretchedAltitude F) AltMax is the'
          write(*, *) 'top of the grid and must be given.'
          write(*, *) '#ALTITUDE'
          write(*, *) 'AltMin                (real, km)'
          write(*, *) 'AltMax                (real, km)'
          write(*, *) 'UseStretchedAltitude  (logical)'
        else
          AltMin = AltMin*1000.0
          AltMax = AltMax*1000.0
          ! Only a positive AltMax is a ceiling init_altitude has to honour
          IsAltMaxSet = AltMax > 0.0
          if (.not. UseStretchedAltitude .and. AltMax <= 0.0) then
            write(*, *) 'A uniform grid needs a positive AltMax to span.'
            write(*, *) 'AltMin, AltMax (km) : ', AltMin/1000.0, AltMax/1000.0
            call stop_gitm('AltMax must be positive when UseStretchedAltitude is F')
          endif
        endif

      case ("#DHFACTOR")
        call read_in_real(dHFactor, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DHFACTOR'
          write(*, *) 'This sets the vertical spacing in units of scale height'
          write(*, *) 'at localtime=Noon on the equator.  0.3 is the coarsest'
          write(*, *) 'spacing GITM is tested at.  Left unset, dHFactor is'
          write(*, *) 'reduced as far as needed to keep the top of the grid'
          write(*, *) 'under AltMax.  Setting it alongside AltMax uses both.'
          write(*, *) '#DHFACTOR'
          write(*, *) 'dHFactor              (real, scale-height)'
        else
          IsDHFactorSet = .true.
        endif

      case ("#GRID")
        if (nLats == 1 .and. nLons == 1) Is1D = .true.
        call read_in_int(nBlocksLon, iError)
        call read_in_int(nBlocksLat, iError)
        call read_in_real(LatStart, iError)
        call read_in_real(LatEnd, iError)
        call read_in_real(LonStart, iError)
        LonEnd = LonStart
        call read_in_real(LonEnd, iError, IsOptional=.true., WasGiven=WasGiven)
        if (.not. WasGiven .and. iError == 0) then
          write(*, *) "You can now model part of the globe in"
          write(*, *) "longitude.  Include a LonEnd after the LonStart"
          write(*, *) "variable in #GRID."
        endif

        if (LonStart < 0) LonStart = LonStart + 360.0
        if (LonEnd < 0) LonEnd = LonEnd + 360.0
        if (LonEnd == 360) LonEnd = 0.0

        if (nLats > 1 .and. LatEnd - LatStart < 0) iError = 1
        if (nLons > 1 .and. LonEnd - LonStart < 0) iError = 1

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #GRID:'
          write(*, *) ''
          write(*, *) 'If LatStart and LatEnd are set to < -90 and'
          write(*, *) '> 90, respectively, then GITM does a whole'
          write(*, *) 'sphere.  If not, it models between the two.'
          write(*, *) 'If you want to do 1-D, set nLons=1, nLats=1 in'
          write(*, *) 'ModSizeGitm.f90, then recompile, then set LatStart'
          write(*, *) 'and LonStart to the point on the Globe you want'
          write(*, *) 'to model.'
          write(*, *) '#GRID'
          write(*, *) 'nBlocksLon   (integer)'
          write(*, *) 'nBlocksLat   (integer)'
          write(*, *) 'LatStart     (real)'
          write(*, *) 'LatEnd       (real)'
          write(*, *) 'LonStart     (real)'
          write(*, *) 'LonEnd       (real)'
          IsDone = .true.
        else

          if (LatStart <= -90.0 .and. LatEnd >= 90.0) then
            IsFullSphere = .true.
          else
            IsFullSphere = .false.
            LatStart = LatStart*pi/180.0
            LatEnd = LatEnd*pi/180.0
          endif

          LonStart = LonStart*pi/180.0
          LonEnd = LonEnd*pi/180.0

        endif

      case ("#NEWSTRETCH")
        NewStretchedGrid = .true.
        call read_in_real(ConcentrationLatitude, iError)
        call read_in_real(StretchWidth, iError)
        call read_in_real(StretchingPercentage, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #NEWSTRETCH:'
          write(*, *) ''
          write(*, *) '#NEWSTRETCH'
          write(*, *) 'Poleward Edge of Stretch Region (real, degrees)'
          write(*, *) 'StretchWidth  (real, 1.0-20.0, deg)'
          write(*, *) 'StretchingPercentage  (real, 0-1)'
          write(*, *) 'Example (auroral zone):'
          write(*, *) '#NEWSTRETCH'
          write(*, *) '65.0 ! location of minimum grid spacing'
          write(*, *) '5.0         ! Width of stretched region'
          write(*, *) '0.6         ! Amount of stretch 0 (none) to 1 (lots)'
          IsDone = .true.
        endif

      case ("#STRETCH")
        call read_in_real(ConcentrationLatitude, iError)
        call read_in_real(StretchingPercentage, iError)
        call read_in_real(StretchingFactor, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #STRETCH:'
          write(*, *) ''
          write(*, *) '#STRETCH'
          write(*, *) 'ConcentrationLatitude (real, degrees)'
          write(*, *) 'StretchingPercentage  (real, 0-1)'
          write(*, *) 'StretchingFactor      (real)'
          write(*, *) 'Example (no stretching):'
          write(*, *) '#STRETCH'
          write(*, *) '65.0 ! location of minimum grid spacing'
          write(*, *) '0.0         ! Amount of stretch 0 (none) to 1 (lots)'
          write(*, *) '1.0  '// &
            '! More control of stretch ( > 1 stretch less '// &
            '< 1 stretch more)'
          IsDone = .true.
        endif

      case ("#TOPOGRAPHY")
        call read_in_logical(UseTopography, iError)
        call read_in_real(AltMinUniform, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #TOPOGRAPHY:'
          write(*, *) '#TOPOGRAPHY'
          write(*, *) 'UseTopography (logical)'
          write(*, *) 'AltMinUniform (real)'
          IsDone = .true.
        endif
        AltMinUniform = AltMinUniform*1000.0

      case ("#RESTART")
        call read_in_logical(DoRestart, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #RESTART:'
          write(*, *) ''
          write(*, *) '#RESTART'
          write(*, *) 'DoRestart (logical)'
          IsDone = .true.
        endif

      case ("#PLOTTIMECHANGE")
        call read_in_time(PlotTimeChangeStart, iError)
        call read_in_time(PlotTimeChangeEnd, iError)
        do iOutputTypes = 1, nOutputTypes
          call read_in_real(PlotTimeChangeDt(iOutputTypes), iError)
        enddo
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #PLOTTIMECHANGE:'
          write(*, *) 'This allows you to change the output cadence of the '
          write(*, *) 'files for a limited time.  If you have an event then '
          write(*, *) 'you can output much more often during that event.'
          write(*, *) '#PLOTTIMECHANGE'
          write(*, *) 'yyyy mm dd hh mm ss ms (start)'
          write(*, *) 'yyyy mm dd hh mm ss ms (end)'
          do iOutputTypes = 1, nOutputTypes
            write(*, *) 'dt (real)'
          enddo
          IsDone = .true.
        endif

      case ("#APPENDFILES")
        call read_in_logical(DoAppendFiles, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #APPENDFILES:'
          write(*, *) 'For satellite files, you can have one single file'
          write(*, *) 'per satellite, instead of one for every output.'
          write(*, *) 'This makes GITM output significantly less files.'
          write(*, *) 'It only works for satellite files now.'
          write(*, *) '#APPENDFILES'
          write(*, *) 'DoAppendFiles    (logical)'
        endif

      case ("#CCMCFILENAME")
        call read_in_logical(UseCCMCFileName, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #CCMCFILENAME:'
          write(*, *) 'Typicaly file is named (e.g.) 1DALL_yymmdd_hhmmss.bin'
          write(*, *) 'With this it will be named'
          write(*, *) '1DALL_GITM_yyyy-mm-ddThh-mm-ss.bin'
          write(*, *) '#CCMCFILENAME'
          write(*, *) 'UseCCMCFileName    (logical)'
        endif

      case ('#OUTPUTBACKEND')
        call read_in_string(requestedBackendName, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #OUTPUTBACKEND'
          write(*, *) 'Must be a string!'
        endif

      case ('#NETCDFOPTIONS')
        ! Sequential flags. More can be appended later.
        ! Flag 1 (required): append method 'single'/'daily'/'none'.
        ! Flag 2 (optional): run name inserted into netcdf filenames.
        call read_in_string(NetCdfAppendOption, iError)
        if ((trim(NetCdfAppendOption) == 'single') &
            .or. (trim(NetCdfAppendOption) == 'daily')) then
          UseNetcdfMultiTime = .true.
        elseif (trim(NetCdfAppendOption) == 'none') then
          ! This is default, but set it anyways...
          UseNetcdfMultiTime = .false.
        else
          iError = iError + 1
        endif

        call read_in_string(NetCdfFileName, iError, IsOptional=.true.)

        if (iError /= 0) then
          write(*, *) ""
          write(*, *) "Incorrect format for #NETCDFOPTIONS"
          write(*, *) "> Received:  ", trim(NetCdfAppendOption)
          write(*, *) ""
          write(*, *) "#NETCDFOPTIONS"
          write(*, *) "netCDFAppendMethod (string: 'single'/'daily'/'none')"
          write(*, *) "netCDFFileName     (string, optional run name)"
          write(*, *) ""
          write(*, *) "netCDFAppendMethod must be one of:"
          write(*, *) " - 'none' makes one file per outputDt"
          write(*, *) " - 'daily' creates a new file each day"
          write(*, *) " - 'single' uses the same file for the whole run"
          write(*, *) "netCDFFileName is inserted into every netcdf filename"
          write(*, *) "(e.g. 3DALL_storm1.nc); restarted single/daily runs"
          write(*, *) "with a name get a restart_yymmdd_hhmmss stamp so each"
          write(*, *) "leg writes its own file. Without a name, a restarted"
          write(*, *) "single/daily run continues the previous leg's file."
          write(*, *) ""
        endif

      case ("#SAVEPLOTS", "#SAVEPLOT")
        call read_in_real(DtRestart, iError)
        call read_in_int(nOutputTypes, iError)

        if (iError == 0 .and. nOutputTypes > nMaxOutputTypes) then
          if (iProc .eq. iDebugProc) &
            write(*, *) 'Error in #SAVEPLOT: nOutputTypes is limited to ', nMaxOutputTypes
          iError = 1
        else
          if (iError == 0 .and. nOutputTypes == 0 .and. iProc == iDebugProc) &
            call raise_warning("No outputs requested (nOutputTypes=0 in #SAVEPLOTS)")

          do iOutputTypes = 1, nOutputTypes
            call read_in_string(OutputType(iOutputTypes), iError)
            call read_in_real(DtPlot(iOutputTypes), iError)
          enddo

          if (iError /= 0) then
            ! A line is missing or could not be read
            if (iProc .eq. iDebugProc) then
              write(*, *) 'Incorrect format for #SAVEPLOT. It should be:'
              write(*, *) '#SAVEPLOT'
              write(*, *) 'DtRestart     (real, seconds between restart files)'
              write(*, *) 'nOutputTypes  (integer)'
              write(*, *) 'OutputType    (string, e.g. 3DALL)'
              write(*, *) 'DtPlot        (real, seconds between outputs)'
              write(*, *) 'Repeat the last two lines for each output type.'
            endif
          else
            ! The format is fine, but a type may not exist
            iBadType = bad_outputtype()
            if (iBadType /= 0) then
              iError = 1
              if (iProc .eq. iDebugProc) then
                write(*, *) '>> Unknown output type in #SAVEPLOT: ', trim(OutputType(iBadType))
                write(*, *) ' The available types are:'
                call print_output_types()
              endif
            endif
          endif
          DtPlotSave = DtPlot
        endif

      case ("#SAVEHIMEPLOT")
        call read_in_real(HIMEPlotLonStart, iError)
        call read_in_real(HIMEPlotLonEnd, iError)
        call read_in_real(HIMEPlotLatStart, iError)
        call read_in_real(HIMEPlotLatEnd, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #SAVEHIMEPLOT'
          write(*, *) ''
          write(*, *) '#SAVEHIMEPLOT'
          write(*, *) 'HIMEPlotLonStart (real)'
          write(*, *) 'HIMEPlotLonEnd (real)'
          write(*, *) 'HIMEPlotLatStart (real)'
          write(*, *) 'HIMEPlotLatEnd (real)'
          IsDone = .true.
        endif

      case ("#SATELLITES")
        call read_in_int(nSats, iError)
        if (nSats > nMaxSats) then
          iError = 1
          write(*, *) "Too many satellites requested!!"
        else if (RCMRFlag .and. nRCMRSat > nSats) then
          iError = 1
          write(*, *) "Assimilation satellite index out of range"
        else
          do iSat = 1, nSats
            call read_in_string(cSatFileName(iSat), iError)
            ! Xing Meng 2021-03-09: SatOutputType only works for 0DUSR
            ! and 1DUSR. Setting SatOutputType to other string would
            ! just use the default: 0DALL for RCMR and 1DALL for the rest.
            call read_in_string(SatOutputType(iSat), iError)
            call read_in_real(SatDtPlot(iSat), iError)
            iSatCurrentIndex(iSat) = 0
          enddo
        endif
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #SATELLITES'
          write(*, *) ''
          write(*, *) '#SATELLITES'
          write(*, *) 'nSats     (integer - max = ', nMaxSats, ')'
          write(*, *) 'SatFile1  (string)'
          write(*, *) 'SatOutputtype1  (string, 0DUSR or 1DUSR or other)'
          write(*, *) 'DtPlot1   (real, seconds)'
          write(*, *) 'etc...'
          IsDone = .true.
        else
          call read_satellites(iError)
          if (iError /= 0) IsDone = .true.
        endif

      case ("#RCMR")
        ! Read in the data assimilation type
        call read_in_string(RCMRInType, iError)
        ! Read in the output driver type
        call read_in_string(RCMROutType, iError)

        if (iError == 0) then
          if (RCMROutType == 'F107') then
            RCMRFlag = .true.
            f107_est = 100
            call read_in_real(f107_est, iError, IsOptional=.true., WasGiven=WasGiven)

            if (.not. WasGiven .and. iError == 0) then
              write(*, *) 'No initial F10.7 estimate given,'
              write(*, *) 'running with 100.0, which is only appropriate '
              write(*, *) 'if the actual F10.7 is not close to 100'
            endif

            f107a_est = f107_est
            call IO_set_f107_single(f107_est)
            call IO_set_f107a_single(f107a_est)

          else if (RCMROutType == 'PHOTOELECTRON') then
            RCMRFlag = .true.
            PhotoElectronHeatingEfficiency_est = 0.1
            call read_in_real(PhotoElectronHeatingEfficiency_est, iError, &
                              IsOptional=.true., WasGiven=WasGiven)

            if (.not. WasGiven .and. iError == 0) then
              write(*, *) 'No initial photoelectron heating '
              write(*, *) 'efficiency given.  Running with 0.1, which is only '
              write(*, *) 'appropraite if the actual efficiency is not '
              write(*, *) 'close to 0.1'
            endif

            if (RCMROutType == 'PHOTOELECTRON') then
              PhotoElectronHeatingEfficiency = PhotoElectronHeatingEfficiency_est
            endif

                 !!ANKIT: TEC read
          else if (RCMROutType == 'EDC') then
            RCMRFlag = .true.
            call read_in_real(EDC_est_tmp, iError, IsOptional=.true., WasGiven=WasGiven)

            if (WasGiven) then
              EDC_est(1, 1) = EDC_est_tmp
            else if (iError == 0) then
              write(*, *) 'No initial eddy diffusion '
              write(*, *) 'coefficient given.  Running with 1750, which is only '
              write(*, *) 'appropraite if the actual coefficient is not '
              write(*, *) 'close to 1750'
              EDC_est = 1750
            endif

            if (RCMROutType == 'EDC') then
              EddyDiffusionCoef = EDC_est(1, 1)
            endif
          endif
          ! Quality check of the satellite indexes will occur when
          ! reading the satellite block.
          call read_in_int(nRCMRSat, iError)
          do iSat = 1, nRCMRSat
            call read_in_int(RCMRSat(iSat), iError)
          enddo
          call read_in_string(RCMRrun, iError)    !Ankit23May16: Truth or ID
          call read_in_int(Nc, iError)            !Ankit23May16: Controller Order.
          call read_in_int(RegZ, iError)          !Ankit23May16: Regressor Variable. 1=z, 0=y.
          call read_in_real(lambda1, iError)      !Ankit23May16: Forgetting factor.
          call read_in_real(W_Rtheta, iError)     !Ankit23May16: Rtheta. Or inv(P0).
          call read_in_real(Dts, iError)          !Ankit23May16: Time step used with RCMR
          call read_in_real(Measure_Dts, iError)  !Ankit23May16: Executes every Measure_Dts*Dts*steps steps.
          call read_in_int(C_on, iError)          !Ankit23May16: RCMR switches on after C_on steps.
          call read_in_int(uFiltLength, iError)   !Ankit23May16: Length of averaging filter.
        endif

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #RCMR'
          write(*, *) ''
          write(*, *) '#RCMR'
          write(*, *) 'Input data type to assimilate (RHO/VTEC)'
          write(*, *) 'Output variable to drive (F107/PHOTOELECTRON)'
          write(*, *) 'Initial output estimate'
          write(*, *) 'Number satellites to assimilate'
          write(*, *) '1st satellite index to assimilate'
          write(*, *) '2nd satellite index to assimilate'
          write(*, *) 'etc...'
          write(*, *) ''
          write(*, *) 'If driving F10.7, use #F10.7 input block to set'
          write(*, *) 'the MSIS F10.7 and F10.7a to realistic values'
          IsDone = .true.
        else
          if (RCMROutType == 'EDC') then
            call read_tec_locations
          endif
          call alloc_rcmr
          call init_markov_matrix
          call init_rcmr
        endif

      case ("#DART") !alexey
        call read_in_int(useDART, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #DART:'
          write(*, *) ''
          write(*, *) '#DART'
          write(*, *) "useDART (integer, {default 0=no}, 1=master ensemble member, 2=slave ens.)"
        endif

      case ("#INPUTTIMEDELAY")
        call read_in_real(TimeDelayHighLat, iError)
        call read_in_real(TimeDelayEUV, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #INPUTTIMEDELAY'
          write(*, *) 'Sets the time delay for the high latitude drivers'
          write(*, *) 'and solar EUV inputs.'
          write(*, *) '#INPUTTIMEDELAY'
          write(*, *) 'TimeDelayHighLat (real, seconds)'
          write(*, *) 'TimeDelayEUV     (real, seconds)'
          IsDone = .true.
        endif

      case ("#LTERadiation")
        call read_in_real(DtLTERadiation, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #LTERadiation:'
          write(*, *) ''
          write(*, *) '#LTERadiation'
          write(*, *) 'DtLTERadiation (real)'
          IsDone = .true.
        endif

      case ("#LOGFILE")
        call read_in_real(dTLogFile, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #LOGFILE'
          write(*, *) 'You really want a log file.  They are very important.'
          write(*, *) 'It is output in UA/data/log*.dat.'
          write(*, *) 'You can output the log file at whatever frequency'
          write(*, *) 'you would like, but if you set dt to some very small'
          write(*, *) 'value, you will get an output every iteration, which'
          write(*, *) 'is probably a good thing.'
          write(*, *) '#LOGFILE'
          write(*, *) 'DtLogFile   (real, seconds)'
          IsDone = .true.
        endif

      case ("#EUVMODEL")
        call read_in_logical(UseEUVAC, iError)
        call read_in_logical(UseTobiska, iError)
        call read_in_logical(UseAboveHigh, iError)
        call read_in_logical(UseBelowLow, iError)

        if (.not. UseEUVAC .and. &
            .not. UseTobiska .and. &
            .not. UseAboveHigh .and. &
            .not. UseBelowLow) UseRidleyEUV = .true.

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #EUVMODEL'
          write(*, *) 'If EUVAC   = true, use EUVAC Model'
          write(*, *) 'If Tobiska = true, use Tobiska91 Model'
          write(*, *) 'If both are true, average them together'
          write(*, *) 'If UseAboveHigh, then extend the spectrum to the longer wavelengths'
          write(*, *) 'If UseBelowLow, then extend the spectrum to the shorter wavelengths'
          write(*, *) '#EUVMODEL'
          write(*, *) 'UseEUVAC              (logical)'
          write(*, *) 'UseTobiska            (logical)'
          write(*, *) 'UseAboveHigh          (logical)'
          write(*, *) 'UseBelowLow           (logical)'
        endif

      case ("#B107")
        call read_in_logical(UseB107, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #B107'
          write(*, *) 'Use an F10.7 -> B10.7 lookup table for the empirical'
          write(*, *) 'EUV models, MSIS and NO photodissociation.'
          write(*, *) 'Cannot be used with #EUV_DATA T (FISM).'
          write(*, *) '#B107'
          write(*, *) 'UseB107    (logical [F])'
          write(*, *) 'cB107File  (string, optional [UA/DataIn/B107.dat])'
          IsDone = .true.
        else
          ! The file name is optional
          call read_in_string(cB107File, iError, IsOptional=.true.)
        endif

      case ("#EUV_DATA")
        call read_in_logical(UseEUVData, iError)
        call read_in_string(cEUVFile, iError)

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #EUV_DATA'
          write(*, *) 'This is for a FISM or some other solar spectrum file.'
          write(*, *) 'The blending ratio is optional and is off by default.'
          write(*, *) '#EUV_DATA'
          write(*, *) 'UseEUVData            (logical)'
          write(*, *) 'cEUVFile              (string)'
          write(*, *) 'EUV_Ratio_Empirical   (real, optional, 0-1)'
        else
          if (UseEUVData) call Set_Euv(iError, CurrentTime, EndTime)
          if (iError /= 0) then
            call stop_gitm("Stopping after set_euv in set_inputs. "// &
                           "Error in EUV data. Check times!")
          endif
        endif

        ! Optional blending of the empirical EUV models with the FISM data.
        ! FISM is less energetic than EUVAC/Tobiska, so a run can mix them.
        ! Blending is OFF by default
        if (UseEUVData) then
          EUV_Ratio_Empirical = 0.0
        else
          EUV_Ratio_Empirical = 1.0
        endif
        call read_in_real(EUV_Ratio_Empirical, iError, IsOptional=.true., WasGiven=WasGiven)
        if (WasGiven .and. (EUV_Ratio_Empirical < 0.0 .or. &
                            EUV_Ratio_Empirical > 1.0 .or. &
                            (.not. UseEUVData .and. EUV_Ratio_Empirical < 1.0))) then
          write(*, *) '#EUV_DATA: EUV_Ratio_Empirical must be 0-1, and'
          write(*, *) 'a value below 1 requires UseEUVData = T.'
          call stop_gitm("Must Stop!!")
        endif

      case ("#ECLIPSE")
        IncludeEclipse = .true.
        call read_in_time(EclipseStartTime, iError)
        call read_in_time(EclipseEndTime, iError)
        call read_in_real(EclipseStartY, iError)
        call read_in_real(EclipseStartZ, iError)
        call read_in_real(EclipseEndY, iError)
        call read_in_real(EclipseEndZ, iError)
        call read_in_real(EclipsePeak, iError)
        call read_in_real(EclipseMaxDistance, iError)
        call read_in_real(EclipseExpAmp, iError)
        call read_in_real(EclipseExpWidth, iError)

        EclipseStartY = EclipseStartY*1000.0
        EclipseStartZ = EclipseStartZ*1000.0
        EclipseEndY = EclipseEndY*1000.0
        EclipseEndZ = EclipseEndZ*1000.0
        EclipseMaxDistance = EclipseMaxDistance*1000.0
        EclipseExpWidth = EclipseExpWidth*1000.0

        if (iError /= 0) then
          write(*, *) 'Incorrect format for #ECLIPSE'
          write(*, *) '#ECLIPSE'
          write(*, *) 'start y m d h m s            (int x 6)'
          write(*, *) 'end   y m d h m s            (int x 6)'
          write(*, *) 'start-y-gse                  (real)'
          write(*, *) 'start-z-gse                  (real)'
          write(*, *) 'end-y-gse                    (real)'
          write(*, *) 'end-z-gse                    (real)'
          write(*, *) 'peak                         (real)'
          write(*, *) 'Max Distance                 (real)'
          write(*, *) 'ExpAmp                       (real)'
          write(*, *) 'ExpWidth                     (real)'
        endif

      case ("#GLOW")
        call read_in_logical(UseGlow, iError)
        call read_in_real(dTGlow, iError)

      case ("#NGDC_INDICES")
        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)
        cTempLines(2) = cTempLine
        cTempLines(3) = " "
        cTempLines(4) = "#END"

        call IO_set_inputs(cTempLines)
        if (IsFramework) then !SWMF_TIME_NOT_AVAILABLE
          call read_NGDC_Indices(iError)
        else
          call read_NGDC_Indices_new(iError, CurrentTime, EndTime)
        endif

        if (iError /= 0) then
          write(*, *) "read indices was NOT successful (NGDC file)"
          IsDone = .true.
        else
          UseVariableInputs = .true.
        endif

      case ("#F107_FILE")
        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)
        cTempLines(2) = cTempLine
        cTempLines(3) = " "
        cTempLines(4) = "#END"

        call IO_set_inputs(cTempLines)
        call read_f107(iError)

        if (iError /= 0) then
          write(*, *) "read indices was NOT successful (NOAA file)"
          IsDone = .true.
        else
          UseVariableInputs = .true.
        endif

      case ("#OMNIWEB_AP_INDICES")
        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)
        write(*, *) cTempLine
        cTempLines(2) = cTempLine
        cTempLines(3) = " "
        cTempLines(4) = "#END"

        call IO_set_inputs(cTempLines)
        if (IsFramework) then !SWMF_TIME_NOT_AVAILABLE
          call stop_gitm("OMNIWEB AP cannot be read by GITM in component mode")
        else
          call read_OMNIWEB_Ap_Indices_new(iError, CurrentTime, EndTime)
        endif

        if (iError /= 0) then
          write(*, *) "read indices was NOT successful (OMNIWEB Ap file)"
          IsDone = .true.
        else
          UseVariableInputs = .true.
        endif

      case ("#SME_INDICES")
        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)
        cTempLines(2) = cTempLine
        ! put "none" to ignore onset file
        call read_in_string(cTempLine, iError)
        cTempLines(3) = cTempLine

        doUseAeForHp = .false.
        call read_in_logical(doUseAeForHp, iError, IsOptional=.true., WasGiven=WasGiven)
        if (.not. WasGiven .and. iError == 0 .and. (iDebugProc == iProc)) then
          write(*, *) "----------------------------------------------"
          write(*, *) "GITM now allows you to use AE to set the HP"
          write(*, *) "just put a T after the two SME_INDICES files"
          write(*, *) "or put a F if you don't."
          write(*, *) "----------------------------------------------"
        endif

        call read_in_logical(doSeparateHPI, iError, IsOptional=.true., WasGiven=WasGiven)
        if (.not. WasGiven .and. iError == 0 .and. (iDebugProc == iProc) .and. doUseAeForHp) then
          write(*, *) "----------------------------------------------"
          write(*, *) "GITM allows the use of a 10% seasonal "
          write(*, *) "correction factor in the conversion of AE to HP"
          write(*, *) "Put another T after convert to HP if you want this,"
          write(*, *) "or put an F to silence this message."
          write(*, *) "----------------------------------------------"
        endif

        ! Check if HPI was read with SME, print warning if so:
        if (didDeclareHP .and. doUseAeForHp .and. (iDebugProc == iProc)) then
          call set_error("HPI defined twice. Using only one is supported.")
        endif
        if (doUseAeForHp) didDeclareHP = .true.

        cTempLines(4) = " "
        cTempLines(5) = "#END"

        call IO_set_inputs(cTempLines)
        if (IsFramework) then !SWMF_TIME_NOT_AVAILABLE
          call stop_gitm("SME cannot be read by GITM in component mode")
        else
          call read_sme(iError, &
                        CurrentTime + TimeDelayHighLat, &
                        EndTime + TimeDelayHighLat, &
                        doUseAeForHp, DoSeparateHPI)
        endif

        if (iError /= 0) then
          write(*, *) "read_sme was NOT successful (Check SME file!)"
          IsDone = .true.
        else

          ! If the onset file is called "none", then it will
          ! automatically ignore this:

          call read_al_onset_list(iError, & !TODO: Get this working in ieModel
                                  CurrentTime + TimeDelayHighLat, &
                                  EndTime + TimeDelayHighLat)

          if (iError /= 0) then
            write(*, *) "read indices was NOT successful (onset file)"
            IsDone = .true.
          else
            UseVariableInputs = .true.
          endif
        endif

      case ("#SMESINGLE")
        call read_in_real(au_val, iError)
        call read_in_real(al_val, iError)
        if (iError /= 0) then
          write(*, *) 'Incorrect format for #SMESINGLE:'
          write(*, *) 'This sets singular AU/SMU & AL/SML values for an entire run'
          write(*, *) '#SMESINGLE'
          write(*, *) 'au  (real)'
          write(*, *) 'al  (real)'
          IsDone = .true.
        else
          call IO_set_al_single(al_val)
          call IO_set_au_single(au_val)
        endif

      case ("#ACE_DATA")
        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)
        cTempLines(2) = cTempLine
        call read_in_string(cTempLine, iError)
        cTempLines(3) = cTempLine
        cTempLines(4) = " "
        cTempLines(5) = "#END"
        call IO_set_inputs(cTempLines)
        call read_ACE_data(iError)

        if (iError /= 0) then
          write(*, *) "read indices was NOT successful (ACE SC file)"
          IsDone = .true.
        else
          UseVariableInputs = .true.
        endif

      case ("#SWPC_INDICES")
        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)
        cTempLines(2) = cTempLine
        call read_in_string(cTempLine, iError)
        cTempLines(3) = cTempLine
        cTempLines(4) = " "
        cTempLines(5) = "#END"

        call IO_set_inputs(cTempLines)
        call read_SWPC_Indices(iError)

        if (iError /= 0) then
          write(*, *) "read indices was NOT successful (SWPC file)"
          IsDone = .true.
        else
          UseVariableInputs = .true.
        endif

      case ("#NOAAHPI_INDICES")
        cTempLines(1) = cLine
        call read_in_string(cTempLine, iError)

        cTempLines(2) = cTempLine

        call read_in_logical(doSeparateHPI, iError, IsOptional=.true., WasGiven=WasGiven)
        if (.not. WasGiven .and. iError == 0 .and. (iDebugProc == iProc)) then
          write(*, *) "----------------------------------------------"
          write(*, *) "GITM now allows you to scale the aurora by hemispheric"
          write(*, *) "power independently in each hemisphere. To enable this,"
          write(*, *) "put a T after your HPI file, or put a F to silence."
          write(*, *) "----------------------------------------------"
        endif

        cTempLines(3) = " "
        cTempLines(4) = "#END"

        call IO_set_inputs(cTempLines)
        if (IsFramework) then
          call read_NOAAHPI_Indices(iError)
        else
          call read_NOAAHPI_Indices_new(iError, StartTime, EndTime, DoSeparateHPI)
        endif

        if (iError /= 0) then
          write(*, *) "read indices was NOT successful (NOAA HPI file)"
          IsDone = .true.
        else
          UseVariableInputs = .true.
        endif

        ! Check if HPI was made from SME, print warning if so:
        if (didDeclareHP) call set_error("HPI defined twice. Using only one is supported.")
        didDeclareHP = .true.

      case ("#END")
        IsDone = .true.

      case default
        if (iDebugProc == iProc) then
          call raise_warning("Option found in UAM.in file without a matching key:")
          call raise_warning(cLine)
        endif

      end select

      if (iError /= 0) IsDone = .true.

    endif

    iLine = iLine + 1

    if (iLine >= nInputLines) IsDone = .true.

  enddo

  if (iDebugProc >= 0 .and. iProc /= iDebugProc) then
    iDebugLevel = -1
  endif

  if (iError /= 0) then
    call stop_gitm("Must Stop!!")
  endif

  if (UseB107 .and. UseEUVData) &
    call stop_gitm("#B107=T cannot be used with #EUV_DATA=T (FISM)")

  call set_tidal_flags

  ! We need to check to see if the current time and end time are
  ! larger than the last F107 time.  If that is the case, the code
  ! should stop

  ! NOTE: In component mode, start/end times are not passed in yet.
  ! -> So we cannot check these. A fix is in the works...
  if (.not. IsFramework) then !SWMF_TIME_NOT_AVAILABLE
    if (iDebugLevel > 0) write(*, *) 'testing indices.... ', currenttime
    call check_all_indices(CurrentTime, iError)
    if (iError == 0) then
      call check_all_indices(EndTime, iError)
      if (iError /= 0) &
        write(*, *) 'Error with End Time and check_all_indices'
    else
      write(*, *) 'Error with Current Time and check_all_indices'
    endif
    if (iError /= 0) then
      call stop_gitm("Issue with Indices! Check the file(s) times!")
    endif
  endif
  RestartTime = CurrentTime

contains

  logical function next_is_section()
    ! .true. if the current block has no more lines: the next line is past the
    ! end of the file, blank, or starts a new #block.
    next_is_section = .true.
    if (iline + 1 > nInputLines) return
    next_is_section = (len_trim(cInputText(iline + 1)) == 0 .or. &
                       cInputText(iline + 1) (1:1) == "#")
  end function next_is_section

  ! The read_in_* routines read the next line of the current block into
  ! variable. Nothing is read once iError is set.
  !
  ! For an optional value pass IsOptional=.true.. If the block ends first, the
  ! routine reads nothing, leaves variable (the caller's default) and iError
  ! unchanged, and does not consume the next block's #line. A value that is
  ! there but does not parse is an error, as for a required value, and the
  ! run stops. WasGiven reports whether a value was read.
  logical function skip_read(iError, IsOptional, WasGiven)
    integer, intent(in) :: iError
    logical, intent(in), optional :: IsOptional
    logical, intent(out), optional :: WasGiven
    if (present(WasGiven)) WasGiven = .false.
    skip_read = (iError /= 0)
    if (skip_read) return
    if (present(IsOptional)) then
      if (IsOptional) skip_read = next_is_section()
    endif
  end function skip_read

  subroutine finish_read(iError, WasGiven)
    integer, intent(in) :: iError
    logical, intent(out), optional :: WasGiven
    if (present(WasGiven)) WasGiven = (iError == 0)
    if (iError /= 0 .and. iProc == 0) then
      write(*, *) 'Could not read a value in ', trim(cLine), ', line ', iline, ':'
      write(*, *) '  "', trim(cInputText(iline)), '"'
    endif
  end subroutine finish_read

  subroutine read_in_int(variable, iError, IsOptional, WasGiven)
    integer, intent(inout) :: variable
    integer :: iError
    logical, intent(in), optional :: IsOptional
    logical, intent(out), optional :: WasGiven
    integer :: tmp
    if (skip_read(iError, IsOptional, WasGiven)) return
    iline = iline + 1
    read(cInputText(iline), *, iostat=iError) tmp
    if (iError == 0) variable = tmp
    call finish_read(iError, WasGiven)
  end subroutine read_in_int

  subroutine read_in_time(variable, iError, IsOptional, WasGiven)
    real(Real8_), intent(inout) :: variable
    integer :: iError
    logical, intent(in), optional :: IsOptional
    logical, intent(out), optional :: WasGiven
    integer :: iTimeReadIn(7)
    if (skip_read(iError, IsOptional, WasGiven)) return
    iline = iline + 1
    read(cInputText(iline), *, iostat=iError) iTimeReadIn(1:6)
    iTimeReadIn(7) = 0
    if (iError == 0) call time_int_to_real(iTimeReadIn, variable)
    call finish_read(iError, WasGiven)
  end subroutine read_in_time

  subroutine read_in_logical(variable, iError, IsOptional, WasGiven)
    logical, intent(inout) :: variable
    integer :: iError
    logical, intent(in), optional :: IsOptional
    logical, intent(out), optional :: WasGiven
    logical :: tmp
    if (skip_read(iError, IsOptional, WasGiven)) return
    iline = iline + 1
    read(cInputText(iline), *, iostat=iError) tmp
    if (iError == 0) variable = tmp
    call finish_read(iError, WasGiven)
  end subroutine read_in_logical

  subroutine read_in_string(variable, iError, IsOptional, WasGiven)
    character(len=iCharLen_), intent(inout) :: variable
    integer :: iError
    logical, intent(in), optional :: IsOptional
    logical, intent(out), optional :: WasGiven
    if (skip_read(iError, IsOptional, WasGiven)) return
    iline = iline + 1
    variable = cInputText(iline)
    ! Remove anything after a space or TAB
    i = index(variable, ' '); if (i > 0) variable(i:len(cLine)) = ' '
    i = index(variable, char(9)); if (i > 0) variable(i:len(cLine)) = ' '
    call finish_read(iError, WasGiven)
  end subroutine read_in_string

  subroutine read_in_real(variable, iError, IsOptional, WasGiven)
    real, intent(inout) :: variable
    integer :: iError
    logical, intent(in), optional :: IsOptional
    logical, intent(out), optional :: WasGiven
    real :: tmp
    if (skip_read(iError, IsOptional, WasGiven)) return
    iline = iline + 1
    read(cInputText(iline), *, iostat=iError) tmp
    if (iError == 0) variable = tmp
    call finish_read(iError, WasGiven)
  end subroutine read_in_real

end subroutine set_inputs

subroutine fix_vernal_time

  use ModTime
  use ModPlanet
  use ModInputs, only: DaysPerYearInput, RotationPeriodInput

  implicit none

  real*8 :: DTime
  integer :: n
  integer, external :: jday

  DTime = CurrentTime - VernalTime

  if (DTime < 0.0) then
    n = 0
    do while (CurrentTime < VernalTime)
      VernalTime = VernalTime - int(DaysPerYearInput)*RotationPeriodInput
      n = n + 1
      if (floor(n*(DaysPerYearInput - int(DaysPerYearInput))) > 0) then
        VernalTime = VernalTime - &
                     floor(n*(DaysPerYearInput - int(DaysPerYearInput)))* &
                     RotationPeriodInput
        n = 0
      endif
    enddo
    DTime = CurrentTime - VernalTime
  else
    n = 0
    do while (DTime > DaysPerYearInput*RotationPeriodInput)
      VernalTime = VernalTime + int(DaysPerYearInput)*RotationPeriodInput
      n = n + 1
      if (floor(n*(DaysPerYearInput - int(DaysPerYearInput))) > 0) then
        VernalTime = VernalTime + &
                     floor(n*(DaysPerYearInput - int(DaysPerYearInput)))* &
                     RotationPeriodInput
        n = 0
      endif
      DTime = CurrentTime - VernalTime
    enddo
  endif
  iDay = DTime/RotationPeriodInput
  uTime = (DTime/RotationPeriodInput - iDay)*RotationPeriodInput
  iJulianDay = jday( &
               iTimeArray(1), iTimeArray(2), iTimeArray(3))

end subroutine fix_vernal_time

