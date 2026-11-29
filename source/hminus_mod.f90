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
!
! The processes and their data (dataPDR/h2/README.md):
!   H- + photon -> H + e-     the cell's own field times the cross-section of
!                             Doughty, Fraser & McEachran 1966
!                             (hminus_photodetach.dat), a natural cubic spline
!                             in the photoelectron energy, as Cloudy's hmiopc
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
! Each fit is evaluated at T held within the range its source states, or
! 10 K - 1e4 K where it states none.
!===============================================================================
module hminus_mod
    use h2_mod, only : h2NX, h2E, h2G, h2Level, h2DissX, h2NColl, h2Solve
    implicit none
    private

    integer, parameter :: dp = kind(1.d0)
    integer, parameter, public :: hmNOut = 29           ! values per cell (output/h2Hminus.out)

    real(dp), parameter :: pi = 3.14159265358979324_dp
    real(dp), parameter :: kB = 1.380649e-16_dp          ! [erg K^-1]
    real(dp), parameter :: hP = 6.62607015e-27_dp        ! [erg s]
    real(dp), parameter :: cL = 2.99792458e10_dp         ! [cm s^-1]
    real(dp), parameter :: mE = 9.1093837015e-28_dp      ! [g]
    real(dp), parameter :: amu = 1.66053906660e-24_dp    ! [g]
    real(dp), parameter :: hcK = 1.4387769_dp            ! hc/k [cm K]
    real(dp), parameter :: hcRyd = 2.1799153e-11_dp      ! h c Ryd [erg], update_mod's value
    real(dp), parameter :: eaWN = 6082.99_dp             ! electron affinity of H [cm^-1]
    real(dp), parameter :: eaRyd = eaWN/109737.31568_dp  ! [Ryd]
    ! masses [u]: H, H-, H2, the proton, the electron
    real(dp), parameter :: mHu = 1.007825_dp, mHmU = 1.008374_dp, mH2u = 2.015650_dp
    real(dp), parameter :: mPu = 1.007276_dp, mEu = 5.48579909e-4_dp
    real(dp) :: massF                                    ! (m_H m_H- / (m_H2 m_e))^1.5

    ! the photodetachment cross-section: photoelectron energy [Ryd], sigma
    ! [cm^2] and the spline's second derivatives
    integer, parameter :: nPd = 33
    real(dp) :: ePd(nPd), sPd(nPd), y2Pd(nPd)
    ! radiative attachment: log10 alpha [cm^3 s^-1] at log10 T = 1, 1.05, .., 5
    integer, parameter :: nRa = 81
    real(dp) :: lRa(nRa)
    ! Launay et al. 1991: log10 k [cm^3 s^-1] at log10 T = tLa, per level
    integer, parameter :: nLa = 7
    real(dp) :: tLa(nLa)
    real(dp), allocatable :: lLa(:,:)                    ! (temperature, level)
    logical, allocatable :: lgLa(:)

    public :: hmRead, hmPhotoRate, hmCell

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
      real(dp) :: e, k7(nLa), s, t, th, xmax, dx, x, f

      massF = ((mHu*mHmU)/(mH2u*mEu))**1.5_dp
      tLa = log10((/10._dp, 30._dp, 100._dp, 300._dp, 1000._dp, 3000._dp, 1.e4_dp/))

      ! (1) the photodetachment cross-section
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
         if (n > nPd) exit
         read(line, *, iostat=ios) ePd(n), sPd(n)
         if (ios /= 0) then
            print*, '! hmRead: bad line in hminus_photodetach.dat: ', trim(line); stop
         end if
      end do
      close(lu)
      if (n /= nPd) then
         print*, '! hmRead: hminus_photodetach.dat holds ', n, ' points, expected ', nPd; stop
      end if
      do i = 2, nPd
         if (ePd(i) <= ePd(i-1)) then
            print*, '! hmRead: hminus_photodetach.dat: energies do not increase at point ', i; stop
         end if
      end do
      sPd = sPd*1.e-17_dp
      call splineNat(ePd, sPd, y2Pd)

      ! (2) radiative attachment from it by detailed balance:
      ! alpha = (1/4) (h^2/(2 pi m_e k T))^1.5 (8 pi/c^2) int sigma nu^2
      ! exp(-(h nu - E_A)/kT) d nu, in x = (photoelectron energy)/kT
      do i = 1, nRa
         t = 10._dp**(1._dp + 0.05_dp*dble(i - 1))
         th = kB*t/hcRyd                                  ! kT [Ryd]
         xmax = min(ePd(nPd)/th, 60._dp)
         dx = xmax/4000._dp
         s = 0._dp
         do p = 0, 4000
            x = dble(p)*dx
            f = sigPd(th*x)*(th*x + eaRyd)**2*exp(-x)
            if (p == 0 .or. p == 4000) f = 0.5_dp*f
            s = s + f
         end do
         s = s*dx*th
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

      if (lgTalk) then
         print '(a,i4,a,i4,a)', " ! hmRead (H-057): Launay et al. 1991 for ", n, " of the ", h2NX, " X levels"
         print '(a,es13.6)', " ! hmRead: H- photodetachment cross-section at 1.46 eV [cm2] ", &
              & sigPd(1.46_dp/13.605693_dp - eaRyd)
         print '(a,3es13.6)', " ! hmRead: radiative attachment at 1e2, 1e3, 1e4 K [cm3 s-1] ", &
              & hmRA(1.e2_dp), hmRA(1.e3_dp), hmRA(1.e4_dp)
         print '(a,4es13.6)', " ! hmRead: H- + H -> H2 + e- at 300 K and 1e4 K, Kreckel; Launay's sum [cm3 s-1] ", &
              & kAdTot(300._dp), kAdTot(1.e4_dp), laSum(300._dp), laSum(1.e4_dp)
         print '(a,2es13.6)', " ! hmRead: H- + H+ -> H + H at 300 K and 1e4 K [cm3 s-1] ", kMN(300._dp), kMN(1.e4_dp)
      end if
    end subroutine hmRead

    ! natural cubic spline: the second derivatives y2 of y(x) (Numerical
    ! Recipes' spline with both end derivatives free, as Cloudy calls it)
    subroutine splineNat(x, y, y2)
      real(dp), intent(in) :: x(:), y(:)
      real(dp), intent(out) :: y2(:)
      real(dp) :: u(size(x)), sig, p
      integer :: i, n
      n = size(x)
      y2(1) = 0._dp; u(1) = 0._dp
      do i = 2, n - 1
         sig = (x(i) - x(i-1))/(x(i+1) - x(i-1))
         p = sig*y2(i-1) + 2._dp
         y2(i) = (sig - 1._dp)/p
         u(i) = (6._dp*((y(i+1) - y(i))/(x(i+1) - x(i)) - (y(i) - y(i-1))/(x(i) - x(i-1)))/(x(i+1) - x(i-1)) &
              & - sig*u(i-1))/p
      end do
      y2(n) = 0._dp
      do i = n - 1, 1, -1
         y2(i) = y2(i)*y2(i+1) + u(i)
      end do
    end subroutine splineNat

    ! the photodetachment cross-section [cm^2] at photoelectron energy e
    ! [Ryd]; zero outside the table, and never negative
    real(dp) function sigPd(e)
      real(dp), intent(in) :: e
      integer :: lo, hi, m
      real(dp) :: h, a, b
      sigPd = 0._dp
      if (e <= ePd(1) .or. e >= ePd(nPd)) return
      lo = 1; hi = nPd
      do while (hi - lo > 1)
         m = (hi + lo)/2
         if (ePd(m) > e) then
            hi = m
         else
            lo = m
         end if
      end do
      h = ePd(hi) - ePd(lo)
      a = (ePd(hi) - e)/h; b = (e - ePd(lo))/h
      sigPd = a*sPd(lo) + b*sPd(hi) + ((a**3 - a)*y2Pd(lo) + (b**3 - b)*y2Pd(hi))*h*h/6._dp
      sigPd = max(sigPd, 0._dp)
    end function sigPd

    ! the photodetachment rate [s^-1] on a cell's field: J per bin over the
    ! photon energy, the sum ionBalance takes for H2's photoionization (D-358)
    real(dp) function hmPhotoRate(js, jd, nu, lgDbg)
      real, intent(in) :: js(:), jd(:), nu(:)
      logical, intent(in) :: lgDbg
      real(dp) :: e, sg
      integer :: i
      hmPhotoRate = 0._dp
      do i = 1, size(nu)
         e = dble(nu(i)) - eaRyd
         if (e <= 0._dp .or. e >= ePd(nPd)) cycle
         sg = sigPd(e)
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

    !---------------------------------------------------------------------------
    ! One cell. Densities [cm^-3]: ne, nH0 (H), nHp (H+), nH2, nHep (He+), nMet
    ! (C+ + O+ + Mg+), nH2p (H2+); kH2p the network's H + H2+ -> H2 + H+
    ! [cm^3 s^-1]; fGr the H2 formed on grains [cm^-3 s^-1]; gPd the
    ! photodetachment rate [s^-1]; pops, dens, eta, beta, phi the cell's
    ! solution and its inputs (solveCell). out: output/h2Hminus.out's columns
    ! (h2Lines_mod writes their names). The trial solve is not kept.
    !---------------------------------------------------------------------------
    subroutine hmCell(T, ne, nH0, nHp, nH2, nHep, nMet, nH2p, kH2p, fGr, gPd, pops, dens, eta, beta, phi, out)
      real(dp), intent(in) :: T, ne, nH0, nHp, nH2, nHep, nMet, nH2p, kH2p, fGr, gPd
      real(dp), intent(in) :: pops(:), dens(h2NColl), eta(:), beta(:), phi(:)
      real(dp), intent(out) :: out(hmNOut)
      real(dp) :: kad(h2NX), kda(h2NX), kdx(h2NX), phiT(h2NX), popT(h2NX), kdT(h2NX), sink(h2NX)
      real(dp) :: d(8), kAt, dTot, fRA, fDA, nHm, fAD, daG, daX, rAD, fH2p, wTot, dE
      integer :: l, l0, l1

      ! H- + H -> H2(v,J) + e-: Launay's spread over the levels, Kreckel's total
      kAt = kAdTot(T)
      call laLevels(T, kad)
      if (sum(kad) > 0._dp) kad = kad*kAt/sum(kad)
      ! the reverse by detailed balance; a level above the H + H- energy takes
      ! the value at that energy (kda), and kdx is the exact reverse, its
      ! Boltzmann factor bounded at e^50 (exact above 175 K)
      do l = 1, h2NX
         dE = (h2DissX - eaWN - h2E(l))*hcK/T
         kda(l) = kad(l)*4._dp/h2G(l)*massF*exp(-max(dE, 0._dp))
         kdx(l) = kda(l)*exp(min(max(-dE, 0._dp), 50._dp))
      end do
      daG = ne*sum(pops*kda)                 ! attachment per H2 [s^-1]
      daX = ne*sum(pops*kdx)

      ! H- in local balance
      d(1) = gPd                             ! photodetachment
      d(2) = nH0*kAt                         ! H- + H -> H2 + e-
      d(3) = nH0*kCD(T)                      ! H- + H -> 2H + e-
      d(4) = nHp*kMN(T)                      ! H- + H+ -> H + H
      d(5) = nHp*kAI(T)                      ! H- + H+ -> H2+ + e-
      d(6) = ne*kED(T)                       ! H- + e- -> H + 2e-
      d(7) = nHep*kHe(T)                     ! H- + He+ -> H + He
      d(8) = nMet*kMet(T)                    ! H- + C+, O+, Mg+
      dTot = sum(d)
      fRA = ne*nH0*hmRA(T)                   ! H + e- -> H- + photon [cm^-3 s^-1]
      fDA = nH2*daG                          ! e- + H2 -> H + H-
      nHm = 0._dp; fAD = 0._dp
      if (dTot > 0._dp) then
         nHm = (fRA + fDA)/dTot
         fAD = d(2)/dTot                     ! the share of H- that makes H2
      end if
      rAD = kAt*nHm*nH0                      ! H2 formed by H- + H [cm^-3 s^-1]
      fH2p = kH2p*nH2p*nH0                   ! H2 formed by H2+ + H [cm^-3 s^-1]

      ! the trial: the attachment a sink out of every level, the formation
      ! shared by rate among grains (phi, the cell's own), H- + H (Launay's
      ! spread) and H2+ + H (v = 4 as Cloudy, after Krstic; J = 0 and 1 in the
      ! nuclear-spin ratio 1:3)
      sink = ne*kda
      wTot = fGr + rAD + fH2p
      phiT = phi
      if (wTot > 0._dp) then
         phiT = fGr*phi
         if (kAt > 0._dp) phiT = phiT + rAD*kad/kAt
         l0 = h2Level(4, 0); l1 = h2Level(4, 1)
         if (l0 > 0) phiT(l0) = phiT(l0) + 0.25_dp*fH2p
         if (l1 > 0) phiT(l1) = phiT(l1) + 0.75_dp*fH2p
         if (sum(phiT) > 0._dp) then
            phiT = phiT/sum(phiT)
         else
            phiT = phi
         end if
      end if
      call h2Solve(T, dens, eta, phiT, popT, kdiss=kdT, sink=sink, beta=beta)

      out = (/ T, ne, nH0, nHp, nH2, gPd, hmRA(T), kAt, d(1), d(2), d(3), d(4), d(5), d(6), d(7), d(8), &
           & fRA, fDA, nHm, fAD, daG, daG*(1._dp - fAD), daX, rAD, fGr, fH2p, &
           & ne*sum(popT*kda), sum(popT, mask=h2E > 4100._dp), sum(popT*kdT) /)
    end subroutine hmCell

end module hminus_mod
