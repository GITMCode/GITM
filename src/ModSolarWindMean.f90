! Copyright 2021, the GITM Development Team (see srcDoc/dev_team.md for members)
! Full license can be found in LICENSE

! Trailing means of the IMF and solar wind.
!
! Weimer26 is driven by trailing means rather than instantaneous values.
! Originally built for W26 but equally applicable to W05 or other models.
! Functionally similar to pandas' rolling("20min") (left-open, right-closed),
! The value at time T is the linear interpolation of M between the rows that
! bracket T, which is also how GITM interpolates the raw
! inputs, data gaps included.
!
! read_MHDIMF_Indices_new keeps 'IMFBufferTime' of rows before start time;
! init_get_potential stops if the delay plus the window needs more than that.

module ModSolarWindMean

  use ModKind, only: Real8_

  implicit none

  private

  public :: sw_mean_get

  ! History (in seconds) the IMF reader keeps on either side of the times asked
  ! for. A variable, not a parameter: the reader raises it to 10x the row
  ! spacing for sparse files.
  real(Real8_), public :: IMFBufferTime = 7200.0

  logical :: IsWarnedShortWindow = .false.

contains

  !-------------------------------------------------------------------------
  ! Trailing means over the window (TimeIn - Window, TimeIn], interpolated
  ! to TimeIn.
  subroutine sw_mean_get(TimeIn, Window, by, bz, v, n, b2, iError)

    use ModInputs, only: iDebugLevel
    use ModIndices, only: nIndices_V, Indices_TV, IndexTimes_TV, &
                          imf_bx_, imf_by_, imf_bz_, sw_v_, sw_n_

    real(Real8_), intent(in) :: TimeIn, Window
    real, intent(out) :: by, bz, v, n, b2
    integer, intent(out) :: iError

    real(Real8_) :: m1(5), m2(5), w
    integer :: nRows, iLo, iHi, iMid, n1, n2

    by = 0.0
    bz = 0.0
    v = 0.0
    n = 0.0
    b2 = 0.0
    iError = 0

    ! Rows share an index across the IMF and solar-wind columns; the times
    ! are the IMF Bx times.
    nRows = min(nIndices_V(imf_bx_), nIndices_V(imf_by_), nIndices_V(imf_bz_), &
                nIndices_V(sw_v_), nIndices_V(sw_n_))
    if (nRows < 1) then
      iError = 1
      return
    endif

    if (TimeIn <= IndexTimes_TV(1, imf_bx_)) then
      call row_mean(1, m1, n1)
      m2 = m1
      w = 0.0
    else if (TimeIn >= IndexTimes_TV(nRows, imf_bx_)) then
      call row_mean(nRows, m1, n1)
      m2 = m1
      w = 0.0
    else
      ! Find iLo with t(iLo) <= TimeIn < t(iLo+1):
      iLo = 1
      iHi = nRows
      do while (iHi - iLo > 1)
        iMid = (iLo + iHi)/2
        if (IndexTimes_TV(iMid, imf_bx_) <= TimeIn) then
          iLo = iMid
        else
          iHi = iMid
        endif
      enddo
      call row_mean(iLo, m1, n1)
      call row_mean(iLo + 1, m2, n2)
      w = (TimeIn - IndexTimes_TV(iLo, imf_bx_))/ &
          (IndexTimes_TV(iLo + 1, imf_bx_) - IndexTimes_TV(iLo, imf_bx_))
    endif

    by = real(m1(1) + w*(m2(1) - m1(1)))
    bz = real(m1(2) + w*(m2(2) - m1(2)))
    v = real(m1(3) + w*(m2(3) - m1(3)))
    n = real(m1(4) + w*(m2(4) - m1(4)))
    b2 = real(m1(5) + w*(m2(5) - m1(5)))

    ! The window reaches back past the first row in memory:
    if (TimeIn - Window < IndexTimes_TV(1, imf_bx_) .and. &
        .not. IsWarnedShortWindow) then
      IsWarnedShortWindow = .true.
      if (iDebugLevel >= 0) write(*, *) "=> Weimer26: the IMF file starts less than Delay + AvgWindow ", &
        "before the run; the first means use the rows that exist."
    endif

  contains

    ! Mean of (By, Bz, |V|, n, |B|^2) over the window of row i:
    subroutine row_mean(i, m, nIn)
      integer, intent(in) :: i
      real(Real8_), intent(out) :: m(5)
      integer, intent(out) :: nIn
      integer :: j
      real(Real8_) :: bx8, by8, bz8

      m = 0.0
      nIn = 0
      j = i
      do while (j >= 1)
        if (IndexTimes_TV(j, imf_bx_) <= IndexTimes_TV(i, imf_bx_) - Window) exit
        bx8 = Indices_TV(j, imf_bx_)
        by8 = Indices_TV(j, imf_by_)
        bz8 = Indices_TV(j, imf_bz_)
        m(1) = m(1) + by8
        m(2) = m(2) + bz8
        m(3) = m(3) + Indices_TV(j, sw_v_)
        m(4) = m(4) + Indices_TV(j, sw_n_)
        m(5) = m(5) + bx8**2 + by8**2 + bz8**2
        nIn = nIn + 1
        j = j - 1
      enddo
      m = m/real(nIn, Real8_)
    end subroutine row_mean

  end subroutine sw_mean_get

end module ModSolarWindMean
