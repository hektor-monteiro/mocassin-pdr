! Copyright (C) 2026 Hektor Monteiro
! Part of MOCASSIN-PDR.
!
! This program is free software: you can redistribute it and/or modify it
! under the terms of the GNU General Public License as published by the Free
! Software Foundation, either version 3 of the License, or (at your option)
! any later version. It is distributed WITHOUT ANY WARRANTY; see the GNU
! General Public License (LICENSE) for details.
!
!===============================================================================
! H-057 (branch h2-model): H- in local balance and the H- chemistry of H2 by
! level, stage A. hmCell evaluates it in each cell of the finished model
! (pdr_mod's h2LevelModel, the calls with nSweepMax > 1) and h2Lines_mod
! writes it to output/h2Hminus.out; nothing here reaches the chemistry or the
! level populations.
! H-058: the photodetachment cross-section is McLaughlin et al. 2017's in place
! of Doughty, Fraser & McEachran 1966's.
! H-059: H+ + H2(v,J) -> H2+ + H by level, and the levels H2+ + H forms into,
! in the same diagnostic.
! H-060: handed to the model. hmLevels gives the level model each level's
! attachment, H- + H and H+ + H2 coefficients and the levels H- + H and
! H2+ + H form into, and hmBalance gives H- in local balance; the level model's
! own solution takes the sinks and the formation (pdr_mod's solveCell), and the
! chemistry takes the attachment net of the H- that returns and the H- + H
! formation through two rows (H2 + e- -> H + H-, H- + H -> H2 + e-) and
! H+ + H2 by level through row 154 (applyH2LevelRates). hmCell writes all of it
! on the finished model.
!
! The processes and their data (dataPDR/h2/README.md):
!   H- + photon -> H + e-     the cell's own field times the cross-section of
!                             McLaughlin et al. 2017 (hminus_photodetach.dat),
!                             linear between its points and averaged over each
!                             frequency bin (its resonances are far narrower)
!   H + e- -> H- + photon     the same cross-section by detailed balance
!                             (Milne), tabulated in T at start-up
!   H- + H -> H2(v,J) + e-    Launay, Le Dourneuf & Zeippen 1991 by level
!                             (hminus_deposit.dat), scaled at each T to the
!                             measured total of Kreckel et al. 2010
!   e- + H2(v,J) -> H + H-    its reverse by detailed balance, level by level;
!                             a level above the H + H- energy takes the value
!                             at that energy, and the exact reverse is written
!                             beside it
!   H- + H+ -> H + H          Stenrup, Larson & Elander 2009, eq. 48
!   H- + e- -> H + 2e-        Barklem & Amarsi 2024, eq. 14
!   H- + H -> 2H + e-         Janev et al. 1987, as Glover & Abel 2008 (k15)
!   H- + H+ -> H2+ + e-       Poulaert et al. 1978, as Glover & Abel 2008 (k16)
!   H- + He+ -> H + He        Peart & Hayton 1994, as Glover & Abel 2008 (k28)
!   H- + X+ -> H + X          C+, O+, Mg+: UMIST RATE22 (Harada & Herbst 2008)
!   H+ + H2(v,J) -> H2+ + H   by v (hplus_h2_cx.dat): Savin et al. 2004 for
!                             v = 0, Janev, Reiter & Samm 2003 for v >= 1;
!                             the network's thermal coefficient beside it
!   H + H2+ -> H2(v') + H+    the network's rate, into v' as Krstic's
!                             H2+(v = 0) cross-sections (Janev et al. 2003)
! Each fit is evaluated at T held within the range its source states, or
! 10 K - 1e4 K where it states none.
!===============================================================================
module hminus_mod
    use h2_mod, only : h2NX, h2E, h2G, h2Level, h2DissX, h2V
    implicit none
    private

    integer, parameter :: dp = kind(1.d0)
    integer, parameter, public :: hmNOut = 34           ! values per cell (output/h2Hminus.out)

    real(dp), parameter :: pi = 3.14159265358979324_dp
    real(dp), parameter :: kB = 1.380649e-16_dp          ! [erg K^-1]
    real(dp), parameter :: hP = 6.62607015e-27_dp        ! [erg s]
    real(dp), parameter :: cL = 2.99792458e10_dp         ! [cm s^-1]
    real(dp), parameter :: mE = 9.1093837015e-28_dp      ! [g]
    real(dp), parameter :: amu = 1.66053906660e-24_dp    ! [g]
    real(dp), parameter :: hcK = 1.4387769_dp            ! hc/k [cm K]
    real(dp), parameter :: hcRyd = 2.1799153e-11_dp      ! h c Ryd [erg], update_mod's value
    real(dp), parameter :: eVerg = 1.602176634e-12_dp      ! [erg]
    real(dp), parameter :: eaWN = 6082.99_dp             ! electron affinity of H [cm^-1]
    real(dp), parameter :: eaRyd = eaWN*hP*cL/hcRyd      ! [Ryd], in hcRyd as nuArray (H-058)
    ! masses [u]: H, H-, H2, the proton, the electron
    real(dp), parameter :: mHu = 1.007825_dp, mHmU = 1.008374_dp, mH2u = 2.015650_dp
    real(dp), parameter :: mPu = 1.007276_dp, mEu = 5.48579909e-4_dp
    real(dp) :: massF                                    ! (m_H m_H- / (m_H2 m_e))^1.5

    ! the photodetachment cross-section (McLaughlin et al. 2017): photon energy
    ! [Ryd], sigma [cm^2] (linear between the points) and its integral from the
    ! first point [cm^2 Ryd]
    integer :: nPd = 0
    real(dp), allocatable :: ePd(:), sPd(:), cPd(:)
    ! radiative attachment: log10 alpha [cm^3 s^-1] at log10 T = 1, 1.05, .., 5
    integer, parameter :: nRa = 81
    real(dp) :: lRa(nRa)
    ! Launay et al. 1991: log10 k [cm^3 s^-1] at log10 T = tLa, per level
    integer, parameter :: nLa = 7
    real(dp) :: tLa(nLa)
    real(dp), allocatable :: lLa(:,:)                    ! (temperature, level)
    logical, allocatable :: lgLa(:)
    ! H-059: H+ + H2(v) -> H2+ + H, log10 k [cm^3 s^-1] by v at log10 T = tCx
    ! (an even grid of step dtCx), and the shares of H + H2+ -> H2(v') + H+
    integer :: nCx = 0, nCxV = 0, nCxB = 0
    real(dp) :: dtCx = 0._dp
    real(dp), allocatable :: tCx(:), lCx(:,:), pCx(:,:)      ! (T), (v, T), (v', T)

    public :: hmRead, hmPhotoRate, hmCell, hmLevels, hmBalance, hmCxLevels, hmRA

contains

    !---------------------------------------------------------------------------
    ! The two data files, once, on every rank (h2LevelModel, after h2ReadX); a
    ! missing or malformed file stops the run. lgTalk: print the check values.
    !---------------------------------------------------------------------------
    subroutine hmRead(dir, lgTalk)
      character(len=*), intent(in) :: dir
      logical, intent(in) :: lgTalk
      character(len=512) :: line
      integer :: lu, ios, v, J, l, n, i, p
      real(dp) :: e, k7(nLa), s, t, th, x, f, fp
      real(dp), allocatable :: kCk(:), pCk(:)

      massF = ((mHu*mHmU)/(mH2u*mEu))**1.5_dp
      tLa = log10((/10._dp, 30._dp, 100._dp, 300._dp, 1000._dp, 3000._dp, 1.e4_dp/))

      ! (1) the photodetachment cross-section: photon energy [eV] and sigma
      ! [Mb] per line, '#' lines comments; the points are counted, then read
      open(newunit=lu, file=trim(dir)//'/hminus_photodetach.dat', status='old', action='read', iostat=ios)
      if (ios /= 0) then
         print*, '! hmRead: cannot open ', trim(dir)//'/hminus_photodetach.dat'; stop
      end if
      n = 0
      do
         read(lu, '(a)', iostat=ios) line
         if (ios /= 0) exit
         line = adjustl(line)
         if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
         n = n + 1
      end do
      if (n < 2) then
         print*, '! hmRead: hminus_photodetach.dat holds ', n, ' points'; stop
      end if
      nPd = n
      allocate(ePd(nPd), sPd(nPd), cPd(nPd))
      rewind(lu)
      n = 0
      do
         read(lu, '(a)', iostat=ios) line
         if (ios /= 0) exit
         line = adjustl(line)
         if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
         n = n + 1
         if (n > nPd) exit
         read(line, *, iostat=ios) ePd(n), sPd(n)
         if (ios /= 0) then
            print*, '! hmRead: bad line in hminus_photodetach.dat: ', trim(line); stop
         end if
      end do
      close(lu)
      if (n /= nPd) then
         print*, '! hmRead: hminus_photodetach.dat changed while it was read'; stop
      end if
      ePd = ePd*eVerg/hcRyd
      sPd = sPd*1.e-18_dp
      if (ePd(1) <= eaRyd) then
         print*, '! hmRead: hminus_photodetach.dat starts at or below the electron affinity'; stop
      end if
      if (minval(sPd) < 0._dp) then
         print*, '! hmRead: hminus_photodetach.dat has a negative cross-section'; stop
      end if
      cPd(1) = 0._dp
      do i = 2, nPd
         if (ePd(i) <= ePd(i-1)) then
            print*, '! hmRead: hminus_photodetach.dat: energies do not increase at point ', i; stop
         end if
         cPd(i) = cPd(i-1) + 0.5_dp*(sPd(i) + sPd(i-1))*(ePd(i) - ePd(i-1))
      end do

      ! (2) radiative attachment from it by detailed balance:
      ! alpha = (1/4) (h^2/(2 pi m_e k T))^1.5 (8 pi/c^2) int sigma nu^2
      ! exp(-(h nu - E_A)/kT) d nu, by trapezoids on the table's points (photon
      ! energy in Ryd); a point 600 kT above the threshold ends the sum
      do i = 1, nRa
         t = 10._dp**(1._dp + 0.05_dp*dble(i - 1))
         th = kB*t/hcRyd                                  ! kT [Ryd]
         s = 0._dp; fp = 0._dp
         do p = 1, nPd
            x = (ePd(p) - eaRyd)/th
            f = 0._dp
            if (x < 600._dp) f = sPd(p)*ePd(p)**2*exp(-x)
            if (p > 1) s = s + 0.5_dp*(f + fp)*(ePd(p) - ePd(p-1))
            fp = f
            if (x >= 600._dp) exit
         end do
         lRa(i) = log10(max(0.25_dp*(hP*hP/(2._dp*pi*mE*kB*t))**1.5_dp*(8._dp*pi/cL**2)*(hcRyd/hP)**3*s, &
              & 1.e-300_dp))
      end do

      ! (3) Launay et al. 1991 by level (Cloudy's file: a magic-number line,
      ! '#' comments, then v J E k(10 K) .. k(1e4 K) as -log10, ended by v < 0)
      allocate(lLa(nLa, h2NX), lgLa(h2NX))
      lLa = 0._dp; lgLa = .false.
      open(newunit=lu, file=trim(dir)//'/hminus_deposit.dat', status='old', action='read', iostat=ios)
      if (ios /= 0) then
         print*, '! hmRead: cannot open ', trim(dir)//'/hminus_deposit.dat'; stop
      end if
      read(lu, '(a)') line
      n = 0
      do
         read(lu, '(a)', iostat=ios) line
         if (ios /= 0) exit
         do p = 1, len(line)
            if (line(p:p) == char(9)) line(p:p) = ' '
         end do
         line = adjustl(line)
         if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
         read(line, *, iostat=ios) v, J
         if (ios /= 0) then
            print*, '! hmRead: bad line in hminus_deposit.dat: ', trim(line); stop
         end if
         if (v < 0) exit
         read(line, *, iostat=ios) v, J, e, k7
         if (ios /= 0) then
            print*, '! hmRead: bad line in hminus_deposit.dat: ', trim(line); stop
         end if
         l = h2Level(v, J)
         if (l == 0) cycle
         if (lgLa(l)) then
            print*, '! hmRead: hminus_deposit.dat gives level ', v, J, ' twice'; stop
         end if
         lLa(:, l) = -k7; lgLa(l) = .true.; n = n + 1
      end do
      close(lu)
      if (n == 0) then
         print*, '! hmRead: hminus_deposit.dat matches no level'; stop
      end if

      ! (4) H-059: H+ + H2(v) -> H2+ + H by v, and the shares of H + H2+ ->
      ! H2(v') + H+ ('#' lines comments; then nT nV nB, the nT values of
      ! log10 T on an even grid, nV rows 'v log10 k', nB rows "v' share")
      open(newunit=lu, file=trim(dir)//'/hplus_h2_cx.dat', status='old', action='read', iostat=ios)
      if (ios /= 0) then
         print*, '! hmRead: cannot open ', trim(dir)//'/hplus_h2_cx.dat'; stop
      end if
      do
         read(lu, '(a)', iostat=ios) line
         if (ios /= 0) then
            print*, '! hmRead: hplus_h2_cx.dat holds no data'; stop
         end if
         line = adjustl(line)
         if (len_trim(line) > 0 .and. line(1:1) /= '#') exit
      end do
      backspace(lu)
      read(lu, *, iostat=ios) nCx, nCxV, nCxB
      if (ios /= 0 .or. nCx < 2 .or. nCxB < 5) then
         print*, '! hmRead: hplus_h2_cx.dat: bad dimensions'; stop
      end if
      if (nCxV - 1 < maxval(h2V)) then
         print*, '! hmRead: hplus_h2_cx.dat stops at v = ', nCxV - 1, ', the levels reach v = ', maxval(h2V); stop
      end if
      allocate(tCx(nCx), lCx(0:nCxV-1, nCx), pCx(0:nCxB-1, nCx), kCk(0:nCxV-1), pCk(0:nCxB-1))
      read(lu, *, iostat=ios) tCx
      if (ios /= 0) then
         print*, '! hmRead: hplus_h2_cx.dat: bad temperature row'; stop
      end if
      dtCx = (tCx(nCx) - tCx(1))/dble(nCx - 1)
      do i = 1, nCx
         if (dtCx <= 0._dp .or. abs(tCx(i) - tCx(1) - dble(i - 1)*dtCx) > 1.e-6_dp) then
            print*, '! hmRead: hplus_h2_cx.dat: the temperatures are not an even grid'; stop
         end if
      end do
      do v = 0, nCxV - 1
         read(lu, *, iostat=ios) J, lCx(v, :)
         if (ios /= 0 .or. J /= v) then
            print*, '! hmRead: hplus_h2_cx.dat: bad rate row ', v; stop
         end if
      end do
      do v = 0, nCxB - 1
         read(lu, *, iostat=ios) J, pCx(v, :)
         if (ios /= 0 .or. J /= v) then
            print*, '! hmRead: hplus_h2_cx.dat: bad share row ', v; stop
         end if
      end do
      close(lu)
      if (minval(pCx) < 0._dp) then
         print*, '! hmRead: hplus_h2_cx.dat: a negative share'; stop
      end if
      do i = 1, nCx
         if (abs(sum(pCx(:, i)) - 1._dp) > 1.e-5_dp) then
            print*, '! hmRead: hplus_h2_cx.dat: the shares do not sum to 1 at point ', i; stop
         end if
      end do

      if (lgTalk) then
         print '(a,i4,a,i4,a)', " ! hmRead (H-057): Launay et al. 1991 for ", n, " of the ", h2NX, " X levels"
         print '(a,i6,a,2es13.6,a)', " ! hmRead (H-058): McLaughlin et al. 2017 photodetachment, ", nPd, &
              & " points at ", ePd(1)*hcRyd/eVerg, ePd(nPd)*hcRyd/eVerg, " eV"
         print '(a,es13.6)', " ! hmRead: H- photodetachment cross-section at 1.46 eV [cm2] ", &
              & sigPd(1.46_dp*eVerg/hcRyd)
         print '(a,3es13.6)', " ! hmRead: radiative attachment at 1e2, 1e3, 1e4 K [cm3 s-1] ", &
              & hmRA(1.e2_dp), hmRA(1.e3_dp), hmRA(1.e4_dp)
         print '(a,4es13.6)', " ! hmRead: H- + H -> H2 + e- at 300 K and 1e4 K, Kreckel; Launay's sum [cm3 s-1] ", &
              & kAdTot(300._dp), kAdTot(1.e4_dp), laSum(300._dp), laSum(1.e4_dp)
         print '(a,2es13.6)', " ! hmRead: H- + H+ -> H + H at 300 K and 1e4 K [cm3 s-1] ", kMN(300._dp), kMN(1.e4_dp)
         call cxRates(1.e4_dp, kCk)
         call cxShares(1.e4_dp, pCk)
         print '(a,i3,a,i2,a,3es13.6)', " ! hmRead (H-059): H+ + H2(v) -> H2+ + H for v = 0 -", nCxV - 1, &
              & ", H2+ + H into v' = 0 -", nCxB - 1, "; at 1e4 K k(v=0), k(v=4) [cm3 s-1] and share into v' = 4 ", &
              & kCk(0), kCk(4), pCk(4)
      end if
    end subroutine hmRead

    ! the photodetachment cross-section [cm^2] at photon energy e [Ryd]:
    ! linear between the table's points, zero outside them
    real(dp) function sigPd(e)
      real(dp), intent(in) :: e
      integer :: lo
      sigPd = 0._dp
      if (e < ePd(1) .or. e > ePd(nPd)) return
      lo = pdLocate(e)
      sigPd = sPd(lo) + (sPd(lo+1) - sPd(lo))*(e - ePd(lo))/(ePd(lo+1) - ePd(lo))
    end function sigPd

    ! the integral of sigma [cm^2 Ryd] from the table's first point to e
    ! [Ryd], exact for the linear table; e is held within the table
    real(dp) function pdInt(e)
      real(dp), intent(in) :: e
      real(dp) :: x, d
      integer :: lo
      x = min(max(e, ePd(1)), ePd(nPd))
      lo = pdLocate(x)
      d = x - ePd(lo)
      pdInt = cPd(lo) + sPd(lo)*d + 0.5_dp*(sPd(lo+1) - sPd(lo))/(ePd(lo+1) - ePd(lo))*d*d
    end function pdInt

    ! the table interval of e: ePd(lo) <= e < ePd(lo+1), and lo = nPd - 1 at
    ! the last point; e within the table
    integer function pdLocate(e)
      real(dp), intent(in) :: e
      integer :: lo, hi, m
      lo = 1; hi = nPd
      do while (hi - lo > 1)
         m = (hi + lo)/2
         if (ePd(m) > e) then
            hi = m
         else
            lo = m
         end if
      end do
      pdLocate = lo
    end function pdLocate

    ! the photodetachment rate [s^-1] on a cell's field: J per bin over the
    ! photon energy, the sum ionBalance takes for H2's photoionization (D-358),
    ! with sigma averaged over each bin. A bin's edges are the midpoints to its
    ! neighbours, and the end bins mirror theirs, so its width is widFlx's.
    real(dp) function hmPhotoRate(js, jd, nu, lgDbg)
      real, intent(in) :: js(:), jd(:), nu(:)
      logical, intent(in) :: lgDbg
      real(dp) :: lo, hi, sg
      integer :: i, n
      hmPhotoRate = 0._dp
      n = size(nu)
      do i = 1, n
         if (i > 1) then
            lo = 0.5_dp*(dble(nu(i-1)) + dble(nu(i)))
         else
            lo = dble(nu(1)) - 0.5_dp*(dble(nu(2)) - dble(nu(1)))
         end if
         if (i < n) then
            hi = 0.5_dp*(dble(nu(i)) + dble(nu(i+1)))
         else
            hi = dble(nu(n)) + 0.5_dp*(dble(nu(n)) - dble(nu(n-1)))
         end if
         if (hi <= lo .or. hi <= ePd(1) .or. lo >= ePd(nPd)) cycle
         sg = (pdInt(hi) - pdInt(lo))/(hi - lo)
         if (js(i) > 0.) hmPhotoRate = hmPhotoRate + dble(js(i))*sg/(hcRyd*dble(nu(i)))
         if (lgDbg .and. jd(i) > 0.) hmPhotoRate = hmPhotoRate + dble(jd(i))*sg/(hcRyd*dble(nu(i)))
      end do
    end function hmPhotoRate

    ! radiative attachment [cm^3 s^-1], the table held at 10 K and 1e5 K
    real(dp) function hmRA(T)
      real(dp), intent(in) :: T
      real(dp) :: lt, w
      integer :: i
      lt = min(max(log10(T), 1._dp), 5._dp)
      i = min(int((lt - 1._dp)/0.05_dp) + 1, nRa - 1)
      w = (lt - (1._dp + 0.05_dp*dble(i - 1)))/0.05_dp
      hmRA = 10._dp**(lRa(i) + w*(lRa(i+1) - lRa(i)))
    end function hmRA

    ! H- + H -> H2 + e-, the total of Kreckel et al. 2010 (their Table S1 fit),
    ! 10 K - 1e4 K
    real(dp) function kAdTot(T)
      real(dp), intent(in) :: T
      real(dp) :: x
      x = min(max(T, 10._dp), 1.e4_dp)
      kAdTot = 1.35e-9_dp*(x**9.8493e-2_dp + 0.32852_dp*x**0.5561_dp + 2.771e-7_dp*x**2.1826_dp) &
           & /(1._dp + 6.191e-3_dp*x**1.0461_dp + 8.9712e-11_dp*x**3.0424_dp + 3.2576e-14_dp*x**3.7741_dp)
    end function kAdTot

    ! Launay et al. 1991 by level [cm^3 s^-1]: log10 k interpolated linearly in
    ! log10 T, held at 10 K and 1e4 K; levels without data 0
    subroutine laLevels(T, k)
      real(dp), intent(in) :: T
      real(dp), intent(out) :: k(:)
      real(dp) :: lt, w
      integer :: i, l
      lt = min(max(log10(T), tLa(1)), tLa(nLa))
      do i = 1, nLa - 2
         if (lt <= tLa(i+1)) exit
      end do
      w = (lt - tLa(i))/(tLa(i+1) - tLa(i))
      k = 0._dp
      do l = 1, h2NX
         if (lgLa(l)) k(l) = 10._dp**(lLa(i,l) + w*(lLa(i+1,l) - lLa(i,l)))
      end do
    end subroutine laLevels

    real(dp) function laSum(T)
      real(dp), intent(in) :: T
      real(dp) :: k(h2NX)
      call laLevels(T, k)
      laSum = sum(k)
    end function laSum

    ! H- + H+ -> H + H, Stenrup, Larson & Elander 2009, eq. 48, 10 K - 1e4 K
    real(dp) function kMN(T)
      real(dp), intent(in) :: T
      real(dp) :: x, mu, kT
      x = min(max(T, 10._dp), 1.e4_dp)
      mu = mPu*mHmU/(mPu + mHmU)*amu
      kT = kB*x
      kMN = 4.77e-2_dp*sqrt(2._dp*mu/(pi*kT)) - 1.73e-9_dp + 2._dp*1.22e-14_dp*sqrt(2._dp*kT/(pi*mu)) &
           & + 3._dp*(-1.57e-21_dp)*kT/mu
    end function kMN

    ! H- + e- -> H + 2e-, Barklem & Amarsi 2024, eq. 14, 40 K - 1e5 K
    real(dp) function kED(T)
      real(dp), intent(in) :: T
      real(dp) :: x
      x = min(max(T, 40._dp), 1.e5_dp)
      kED = 9.28372e-10_dp*(x/300._dp)**0.5_dp*exp(-21787.8_dp/x)
    end function kED

    ! H- + H -> 2H + e-, Janev et al. 1987 as Glover & Abel 2008 (k15), T_e in
    ! eV; held at 10 K and 1e5 K
    real(dp) function kCD(T)
      real(dp), intent(in) :: T
      real(dp), parameter :: c(0:9) = (/-2.0372609e1_dp, 1.13944933_dp, -1.4210135e-1_dp, 8.4644554e-3_dp, &
           & -1.4327641e-3_dp, 2.0122503e-4_dp, 8.6639632e-5_dp, -2.5850097e-5_dp, 2.4555012e-6_dp, -8.0683825e-8_dp/)
      real(dp) :: te, lx, s
      integer :: i
      te = min(max(T, 10._dp), 1.e5_dp)*8.617333262e-5_dp
      if (te <= 0.1_dp) then
         kCD = 2.5634e-9_dp*te**1.78186_dp
      else
         lx = log(te); s = 0._dp
         do i = 9, 0, -1
            s = s*lx + c(i)
         end do
         kCD = exp(s)
      end if
    end function kCD

    ! H- + H+ -> H2+ + e-, Poulaert et al. 1978 as Glover & Abel 2008 (k16),
    ! 10 K - 1e4 K
    real(dp) function kAI(T)
      real(dp), intent(in) :: T
      real(dp) :: x
      x = min(max(T, 10._dp), 1.e4_dp)
      if (x <= 8000._dp) then
         kAI = 6.9e-9_dp*x**(-0.35_dp)
      else
         kAI = 9.6e-7_dp*x**(-0.9_dp)
      end if
    end function kAI

    ! H- + He+ -> H + He, Peart & Hayton 1994 as Glover & Abel 2008 (k28),
    ! 10 K - 1e4 K
    real(dp) function kHe(T)
      real(dp), intent(in) :: T
      real(dp) :: x
      x = min(max(T, 10._dp), 1.e4_dp)
      kHe = 2.32e-7_dp*(x/300._dp)**(-0.52_dp)*exp(x/22400._dp)
    end function kHe

    ! H- + X+ -> H + X for C+, O+ and Mg+, UMIST RATE22 (Harada & Herbst
    ! 2008), 10 K - 41000 K
    real(dp) function kMet(T)
      real(dp), intent(in) :: T
      real(dp) :: x
      x = min(max(T, 10._dp), 4.1e4_dp)
      kMet = 7.51e-8_dp*(x/300._dp)**(-0.5_dp)
    end function kMet

    ! H-059: H+ + H2(v) -> H2+ + H [cm^3 s^-1] for v = 0 .. nCxV-1 at T: log k
    ! linear in log T, held at the table's ends (100 K - 39.8 kK)
    subroutine cxRates(T, k)
      real(dp), intent(in) :: T
      real(dp), intent(out) :: k(0:)
      real(dp) :: lt, w
      integer :: i
      lt = min(max(log10(T), tCx(1)), tCx(nCx))
      i = min(int((lt - tCx(1))/dtCx) + 1, nCx - 1)
      w = (lt - tCx(i))/dtCx
      k(0:nCxV-1) = 10._dp**(lCx(:, i) + w*(lCx(:, i+1) - lCx(:, i)))
    end subroutine cxRates

    ! H-059: the shares of H + H2+ -> H2(v') + H+ for v' = 0 .. nCxB-1 at T,
    ! linear in log T, held at the table's ends, renormalised
    subroutine cxShares(T, p)
      real(dp), intent(in) :: T
      real(dp), intent(out) :: p(0:)
      real(dp) :: lt, w
      integer :: i
      lt = min(max(log10(T), tCx(1)), tCx(nCx))
      i = min(int((lt - tCx(1))/dtCx) + 1, nCx - 1)
      w = (lt - tCx(i))/dtCx
      p(0:nCxB-1) = max(pCx(:, i) + w*(pCx(:, i+1) - pCx(:, i)), 0._dp)
      p(0:nCxB-1) = p(0:nCxB-1)/sum(p(0:nCxB-1))
    end subroutine cxShares

    ! H-060: H+ + H2(v,J) -> H2+ + H [cm^3 s^-1] out of each level at T, by
    ! the level's v (applyH2LevelRates and hmLevels)
    subroutine hmCxLevels(T, k)
      real(dp), intent(in) :: T
      real(dp), intent(out) :: k(:)
      real(dp) :: kvT(0:nCxV-1)
      integer :: l
      call cxRates(T, kvT)
      do l = 1, h2NX
         k(l) = kvT(h2V(l))
      end do
    end subroutine hmCxLevels

    ! H-060: each level's coefficients at T [cm^3 s^-1]: kad, H- + H into the
    ! level (Launay's spread, Kreckel's total kAt); kda, e- + H2 out of it by
    ! detailed balance, a level above the H + H- energy at the value at that
    ! energy; kcx, H+ + H2 out of it; and the distributions, each summing to 1,
    ! of the molecules H- + H (phiAD) and H2+ + H (phiH2p: v' in the shares of
    ! hplus_h2_cx.dat, J = 0 and 1 in the nuclear-spin ratio 1:3) form
    subroutine hmLevels(T, kad, kda, kcx, phiAD, phiH2p, kAt)
      real(dp), intent(in) :: T
      real(dp), intent(out) :: kad(:), kda(:), kcx(:), phiAD(:), phiH2p(:), kAt
      real(dp) :: pv(0:nCxB-1), dE
      integer :: l, l0, l1, iv
      kAt = kAdTot(T)
      call laLevels(T, kad)
      if (sum(kad) > 0._dp) kad = kad*kAt/sum(kad)
      do l = 1, h2NX
         dE = (h2DissX - eaWN - h2E(l))*hcK/T
         kda(l) = kad(l)*4._dp/h2G(l)*massF*exp(-max(dE, 0._dp))
      end do
      call hmCxLevels(T, kcx)
      phiAD = 0._dp
      if (kAt > 0._dp) phiAD = kad/kAt
      call cxShares(T, pv)
      phiH2p = 0._dp
      do iv = 0, nCxB - 1
         l0 = h2Level(iv, 0); l1 = h2Level(iv, 1)
         if (l0 > 0) phiH2p(l0) = phiH2p(l0) + 0.25_dp*pv(iv)
         if (l1 > 0) phiH2p(l1) = phiH2p(l1) + 0.75_dp*pv(iv)
      end do
      if (sum(phiH2p) > 0._dp) phiH2p = phiH2p/sum(phiH2p)
    end subroutine hmLevels

    ! H-060: H- in local balance. Densities [cm^-3]: ne, nH0 (H), nHp (H+),
    ! nHep (He+), nMet (C+ + O+ + Mg+); gPd the photodetachment rate [s^-1];
    ! fDA the H- that dissociative attachment forms [cm^-3 s^-1]. Out: H-'s
    ! destruction per H- by channel d [s^-1] (photodetachment; H -> H2;
    ! H -> 2H; H+ -> 2H; H+ -> H2+; e-; He+; C+, O+, Mg+), the H- radiative
    ! attachment forms fRA [cm^-3 s^-1], n(H-) [cm^-3] and the share fAD of H-
    ! that makes H2
    subroutine hmBalance(T, ne, nH0, nHp, nHep, nMet, gPd, fDA, d, fRA, nHm, fAD)
      real(dp), intent(in) :: T, ne, nH0, nHp, nHep, nMet, gPd, fDA
      real(dp), intent(out) :: d(8), fRA, nHm, fAD
      real(dp) :: dTot
      d(1) = gPd
      d(2) = nH0*kAdTot(T)
      d(3) = nH0*kCD(T)
      d(4) = nHp*kMN(T)
      d(5) = nHp*kAI(T)
      d(6) = ne*kED(T)
      d(7) = nHep*kHe(T)
      d(8) = nMet*kMet(T)
      dTot = sum(d)
      fRA = ne*nH0*hmRA(T)
      nHm = 0._dp; fAD = 0._dp
      if (dTot > 0._dp) then
         nHm = (fRA + fDA)/dTot
         fAD = d(2)/dTot
      end if
    end subroutine hmBalance

    !---------------------------------------------------------------------------
    ! One cell, on the finished model. Densities [cm^-3]: ne, nH0 (H), nHp
    ! (H+), nH2, nHep (He+), nMet (C+ + O+ + Mg+), nH2p (H2+); kH2p the
    ! network's H + H2+ -> H2 + H+ and kCxN its thermal H+ + H2 -> H2+ + H
    ! [cm^3 s^-1]; fGr the H2 formed on grains [cm^-3 s^-1]; gPd the
    ! photodetachment rate [s^-1]; pops and kdiss the cell's solution and its
    ! Solomon rate out of each level (solveCell), which since H-060 carry the
    ! sinks and the formation themselves. out: output/h2Hminus.out's columns
    ! (h2Lines_mod writes their names).
    !---------------------------------------------------------------------------
    subroutine hmCell(T, ne, nH0, nHp, nH2, nHep, nMet, nH2p, kH2p, kCxN, fGr, gPd, pops, kdiss, out)
      real(dp), intent(in) :: T, ne, nH0, nHp, nH2, nHep, nMet, nH2p, kH2p, kCxN, fGr, gPd
      real(dp), intent(in) :: pops(:), kdiss(:)
      real(dp), intent(out) :: out(hmNOut)
      real(dp) :: kad(h2NX), kda(h2NX), kdx(h2NX), kcx(h2NX), phiAD(h2NX), phiH2p(h2NX)
      real(dp) :: d(8), kAt, fRA, fDA, nHm, fAD, daG, daX, rAD, fH2p, dE, cxL, cx4
      real(dp) :: pv(0:nCxB-1)
      integer :: l

      call hmLevels(T, kad, kda, kcx, phiAD, phiH2p, kAt)
      ! the exact reverse beside kda, its Boltzmann factor bounded at e^50
      ! (exact above 175 K)
      do l = 1, h2NX
         dE = (h2DissX - eaWN - h2E(l))*hcK/T
         kdx(l) = kda(l)*exp(min(max(-dE, 0._dp), 50._dp))
      end do
      daG = ne*sum(pops*kda)                 ! attachment per H2 [s^-1]
      daX = ne*sum(pops*kdx)
      fDA = nH2*daG                          ! e- + H2 -> H + H- [cm^-3 s^-1]
      call hmBalance(T, ne, nH0, nHp, nHep, nMet, gPd, fDA, d, fRA, nHm, fAD)
      rAD = kAt*nHm*nH0                      ! H2 formed by H- + H [cm^-3 s^-1]
      fH2p = kH2p*nH2p*nH0                   ! H2 formed by H2+ + H [cm^-3 s^-1]
      cxL = nHp*sum(pops*kcx)                ! H+ + H2 by level, per H2 [s^-1]
      cx4 = 0._dp
      if (cxL > 0._dp) cx4 = nHp*sum(pops*kcx, mask=h2V >= 4)/cxL
      call cxShares(T, pv)

      out = (/ T, ne, nH0, nHp, nH2, gPd, hmRA(T), kAt, d(1), d(2), d(3), d(4), d(5), d(6), d(7), d(8), &
           & fRA, fDA, nHm, fAD, daG, daG*(1._dp - fAD), daX, rAD, fGr, fH2p, &
           & daG, sum(pops, mask=h2E > 4100._dp), sum(pops*kdiss), &
           & nHp*kCxN, cxL, cx4, cxL, pv(4) /)
    end subroutine hmCell

end module hminus_mod
