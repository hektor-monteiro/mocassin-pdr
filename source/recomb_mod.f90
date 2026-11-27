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
! D-497: the total recombination coefficient, radiative plus dielectronic, of
! every recombining ion of H to Zn, X^(q+) + e- -> X^((q-1)+), q = 1..Z, from
! the fits of the CHIANTI database, version 10.1 (.rrparams, .drparams):
! Badnell (2006) and the dielectronic series of Badnell et al. (2003) onward
! for most ions, and the older fits CHIANTI keeps for the rest (Cl+, Ar+,
! Ar++ and the low stages of K to Zn).
!
! data/recombination_chianti10.1.dat is written by
! tools/d497_recomb_chianti.py from a CHIANTI 10.1 tree; its header gives the
! forms. readRecombData reads it once, from readData, on every rank; a
! missing, malformed or incomplete file stops the run. recombAlpha evaluates
! one ion at one temperature in double precision. Used by updateCell's
! calcAlpha (the ionization balance, and through it the chemistry's
! recombination of H+, He+, C+, O+ and Mg+, D-358) and by frontLines.
!===============================================================================
module recomb_mod
    implicit none
    private
    public :: readRecombData, recombAlpha

    integer, parameter :: nZ = 30
    integer, save :: rrType(nZ, nZ) = 0, drType(nZ, nZ) = 0, drN(nZ, nZ) = 0
    double precision, save :: rrPar(6, nZ, nZ) = 0.d0
    double precision, save :: drE(9, nZ, nZ) = 0.d0, drC(9, nZ, nZ) = 0.d0
    logical, save :: lgLoaded = .false.

contains

    subroutine readRecombData(path, lgTalk)
        character(len=*), intent(in) :: path
        logical, intent(in) :: lgTalk       ! print the summary and the check values
        character(len=1024) :: line
        integer :: lu, ios, z, q, rt, dt, n, nrec, i
        double precision :: rp(6), e(9), c(9)
        logical :: seen(nZ, nZ)
        integer, parameter :: chkZ(6) = (/1, 2, 6, 8, 12, 16/), chkQ(6) = (/1, 1, 1, 2, 2, 3/)
        double precision, parameter :: chkT(6) = (/1.d4, 1.d4, 50.d0, 1.d4, 1.d4, 1.d4/)

        open(newunit=lu, file=trim(path), status='old', action='read', iostat=ios)
        if (ios /= 0) then
           print*, "! readRecombData: cannot open ", trim(path)
           stop
        end if
        seen = .false.
        nrec = 0
        do
           read(lu, '(a)', iostat=ios) line
           if (ios /= 0) exit
           line = adjustl(line)
           if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
           read(line, *, iostat=ios) z, q, rt, rp, dt, n, e, c
           if (ios == 0) then
              if (z < 1 .or. z > nZ) ios = 1
           end if
           if (ios == 0) then
              if (q < 1 .or. q > z) ios = 1
           end if
           if (ios == 0) then
              if (seen(z, q) .or. rt < 1 .or. rt > 3 .or. dt < 0 .or. dt > 2 &
                   & .or. n < 0 .or. n > 9 .or. rp(1) <= 0.d0) ios = 1
           end if
           if (ios == 0) then
              if ((dt == 0 .and. n /= 0) .or. (dt == 1 .and. n < 1) .or. (dt == 2 .and. n /= 2)) ios = 1
           end if
           if (ios == 0) then
              if (rt /= 3 .and. (rp(3) <= 0.d0 .or. rp(4) <= 0.d0)) ios = 1
           end if
           if (ios /= 0) then
              print '(2a)', " ! readRecombData: bad record: ", trim(line(1:120))
              stop
           end if
           seen(z, q) = .true.
           nrec = nrec + 1
           rrType(z, q) = rt
           rrPar(:, z, q) = rp
           drType(z, q) = dt
           drN(z, q) = n
           drE(:, z, q) = e
           drC(:, z, q) = c
        end do
        close(lu)
        if (nrec /= nZ*(nZ+1)/2) then
           print '(a,i0,a,i0)', " ! readRecombData: ", nrec, " ions, expected ", nZ*(nZ+1)/2
           stop
        end if
        lgLoaded = .true.
        if (lgTalk) then
           print '(a,i0,2a)', " ! readRecombData: ", nrec, " ions of H to Zn from ", trim(path)
           do i = 1, 6
              print '(a,i2,a,i1,a,f8.1,a,es13.6)', " ! readRecombData: alpha(Z ", chkZ(i), ", q ", chkQ(i), &
                   & ", T ", chkT(i), " K) = ", recombAlpha(chkZ(i), chkQ(i), chkT(i))
           end do
        end if
    end subroutine readRecombData

    double precision function recombAlpha(z, q, T)
        integer, intent(in) :: z, q             ! atomic number; charge of the recombining ion
        double precision, intent(in) :: T       ! electron temperature [K]
        double precision :: s, b, dr
        integer :: i

        if (.not. lgLoaded) then
           print*, "! recombAlpha: the recombination data were not read (readRecombData)"
           stop
        end if
        if (z < 1 .or. z > nZ) then
           print*, "! recombAlpha: insane ion", z, q
           stop
        end if
        if (q < 1 .or. q > z .or. T <= 0.d0) then
           print*, "! recombAlpha: insane ion or temperature", z, q, T
           stop
        end if

        ! radiative recombination
        if (rrType(z, q) == 3) then
           recombAlpha = rrPar(1, z, q)*(T/1.d4)**(-rrPar(2, z, q))
        else
           b = rrPar(2, z, q)
           if (rrType(z, q) == 2) b = b + rrPar(5, z, q)*exp(-rrPar(6, z, q)/T)
           s = sqrt(T/rrPar(3, z, q))
           recombAlpha = rrPar(1, z, q)/(s*(1.d0 + s)**(1.d0 - b)*(1.d0 + sqrt(T/rrPar(4, z, q)))**(1.d0 + b))
        end if

        ! dielectronic recombination, floored at zero: a few fits carry small
        ! negative terms, none of which takes the sum below zero over
        ! 10 K - 1e7 K (D-497)
        dr = 0.d0
        if (drType(z, q) == 1) then
           do i = 1, drN(z, q)
              dr = dr + drC(i, z, q)*exp(-drE(i, z, q)/T)
           end do
           dr = dr*T**(-1.5d0)
        else if (drType(z, q) == 2) then
           dr = drC(1, z, q)*T**(-1.5d0)*exp(-drE(1, z, q)/T)*(1.d0 + drC(2, z, q)*exp(-drE(2, z, q)/T))
        end if
        recombAlpha = recombAlpha + max(dr, 0.d0)
    end function recombAlpha

end module recomb_mod
