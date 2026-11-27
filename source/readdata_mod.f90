! From MOCASSIN (R. Wesson; GPL version 2 or later).
! Modified 2025-2026 by Hektor Monteiro for MOCASSIN-PDR; the changes are
! recorded in the git history and in DEVLOG.md.
!
module readdata_mod
use common_mod
use recomb_mod, only : readRecombData    ! D-497

!subroutines to read in data files to arrays at beginning of simulation

contains

    subroutine readData()

        implicit none
        integer :: i, ios                    ! counter, io state
        integer :: iup, ilow                 ! H counters

    ! initialise all the arrays that we are reading in

        y_dat = 0.
        Ay_dat = 0.
        HIRecLineData = 0.
        HeIILymanData = 0.
        HeIILymanNu = 0.
        HeIIRecLinedata = 0.

    ! read in rates from data/HeI2phot.dat

        open(unit = 93,  action="read", file = PREFIX//"/share/mocassin/data/HeI2phot.dat", status = "old", position = "rewind", iostat=ios)
        if (ios /= 0) then
            print*, "! readData: can't open file: ",PREFIX,"/share/mocassin/data/HeI2phot.dat"
            stop
        end if
        do i = 1, 41
            read(unit = 93, fmt = *) y_dat(i), Ay_dat(i)
        end do

        close(93)

        ! read in HI recombination lines [e-25 ergs*cm^3/s]
        ! (Storey and Hummer MNRAS 272(1995)41)

        open(unit = 94,  action="read", file = PREFIX//"/share/mocassin/data/r1b0100.dat", status = "old", position = "rewind", iostat=ios)
        if (ios /= 0) then
            print*, "! readData: can't open file: ",PREFIX,"/share/mocassin/data/r1b0100.dat"
            stop
        end if

        do iup = 15, 3, -1
            read(94, fmt=*) (HIRecLinedata(iup, ilow), ilow = 2, min(8, iup-1))
        end do

        close(94)

        ! read in HeII Lyman line ratios up to level n=5 [e-25 ergs*cm^3/s]
        ! (Storey and Hummer MNRAS 272(1995)41)

        open(unit = 98,  action="read", file = PREFIX//"/share/mocassin/data/r2a0100.dat", status = "old", position = "rewind", iostat=ios)
        if (ios /= 0) then
            print*, "! readData: can't open file: ",PREFIX,"/share/mocassin/data/r2a0100.dat"
            stop
        end if

        do i = 1, NHeIILyman
            read(98, fmt=*) HeIILymanData(i), HeIILymanNu(i)
        end do

        close(98)

        ! read in HeII recombination lines [e-25 ergs*cm^3/s]
        ! (Storey and Hummer MNRAS 272(1995)41)

        open(unit = 95,  action="read", file = PREFIX//"/share/mocassin/data/r2b0100.dat", status = "old", position = "rewind", iostat=ios)
        if (ios /= 0) then
            print*, "! readData: can't open file: ",PREFIX,"/share/mocassin/data/r2b0100.dat"
            stop
        end if
        do iup = 30, 3, -1
            read(95, fmt=*) (HeIIRecLinedata(iup, ilow), ilow = 2, min(16, iup-1))
        end do

        close(95)

        ! D-497: the total recombination coefficients, radiative plus
        ! dielectronic, of every ion of H to Zn, from CHIANTI 10.1, in place of
        ! dielectronic.dat, aldrovandi.dat and radRecFit's radrec.dat
        call readRecombData(PREFIX//'/share/mocassin/data/recombination_chianti10.1.dat', taskid == 0)

        ! D-286/D-352: recombination cooling is Case A (update_mod, thermBalance);
        ! the MOCASSIN_RECCOOL switch to the legacy Case B is retired.

    end subroutine readData

end module readdata_mod

