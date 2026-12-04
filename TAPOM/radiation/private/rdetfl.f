      SUBROUTINE rdetfl(nw,wl,f)

*-----------------------------------------------------------------------------*
*=  PURPOSE:                                                                 =*
*=  Read and re-grid extra-terrestrial flux data.                            =*
*-----------------------------------------------------------------------------*
*=  PARAMETERS:                                                              =*
*=  NW     - INTEGER, number of specified intervals + 1 in working        (I)=*
*=           wavelength grid                                                 =*
*=  WL     - REAL, vector of lower limits of wavelength intervals in      (I)=*
*=           working wavelength grid                                         =*
*=  F      - REAL, spectral irradiance at the top of the atmosphere at    (O)=*
*=           each specified wavelength                                       =*
*-----------------------------------------------------------------------------*
*=  EDIT HISTORY:                                                            =*
*=  02/97  Changed offset for grid-end interpolation to relative number      =*
*=         (x * (1 +- deltax))                                               =*
*=  05/96  Put in different preset options                                   =*
*-----------------------------------------------------------------------------*
*= This program is free software;  you can redistribute it and/or modify     =*
*= it under the terms of the GNU General Public License as published by the  =*
*= Free Software Foundation;  either version 2 of the license, or (at your   =*
*= option) any later version.                                                =*
*= The TUV package is distributed in the hope that it will be useful, but    =*
*= WITHOUT ANY WARRANTY;  without even the implied warranty of MERCHANTIBI-  =*
*= LITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public     =*
*= License for more details.                                                 =*
*= To obtain a copy of the GNU General Public License, write to:             =*
*= Free Software Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.   =*
*-----------------------------------------------------------------------------*
*= To contact the authors, please mail to:                                   =*
*= Sasha Madronich, NCAR/ACD, P.O.Box 3000, Boulder, CO, 80307-3000, USA  or =*
*= send email to:  sasha@ucar.edu                                            =*
*-----------------------------------------------------------------------------*
*= Copyright (C) 1994,95,96  University Corporation for Atmospheric Research =*
*-----------------------------------------------------------------------------*

      IMPLICIT NONE
      INCLUDE 'params'

      integer kdata
      parameter(kdata=20000)

* input: (wavelength grid)
      INTEGER nw
      REAL wl(kw)
      INTEGER iw

* output: (extra terrestrial solar flux)
      REAL f(kw)

* INTERNAL:

* work arrays for input data files:

      CHARACTER*40 fil
      REAL x1(kdata), x2(kdata)
      REAL y1(kdata), y2(kdata)
      INTEGER nhead, n, i, ierr

* data gridded onto wl(kw) grid:

      REAL yg1(kw)
      REAL yg2(kw)

      REAL hc
      PARAMETER(hc = 6.62E-34 * 2.998E8)

*_______________________________________________________________________
* simple files are read and interpolated here in-line. Reading of 
* more complex files may be done with longer code in a read#.f subroutine.

******* SUSIM irradiance 

      fil = 'DATAE1/SUN/susim_hr.flx'
      CALL read1(nw,wl,yg1)

C      fil = 'DATAE1/SUN/wmo85.flx'
C      CALL read2(nw,wl,yg1)
      
C      fil = 'DATAE1/SUN/extsol.flx'
C      nhead = 3
C      n =121

C      fil = 'DATAE1/SUN/lowsun3.flx'
C      nhead = 3
C      n = 4327

C      fil = 'DATAE1/SUN/modtran1.flx'
C      nhead = 6
C      n = 14980

C      fil = 'DATAE1/SUN/nicolarv.flx'
C      nhead = 8
C      n = 1260

C      fil = 'DATAE2/SUN/solstice.flx'
* unofficial - do not use
C      nhead = 11
C      n = 2047

C      fil = 'DATAE2/SUN/suntoms.flx'
* unofficial - do not use
C      nhead = 3
C      n = 1200
C* suntoms.flx: original data is in milli-Watts m-2 nm-1
C*         y1(i) = y1(i) / 1000.

      fil = 'DATAE1/SUN/neckel.flx'
      nhead = 11
      n = 496
* neckel.flx:  convert from quanta cm-2 s-1 to watts m-2 nm-1
*         y1(i) = y1(i) * 1.E4 * hc / (x1(i) * 1.E-9)

      write(kout,*) fil
      OPEN(UNIT=kin,FILE=fil,STATUS='old')
      DO i = 1, nhead
         READ(kin,*)
      ENDDO
      DO 12, i = 1, n

* do file-specific read, and apply conversions here

         READ(kin,*) x1(i), y1(i)

* neckel.flx:  convert from quanta cm-2 s-1 to watts m-2 nm-1
         y1(i) = y1(i) * 1.E4 * hc / (x1(i) * 1.E-9)

   12 CONTINUE
      CLOSE (kin)

      CALL addpnt(x1,y1,kdata,n,x1(1)*(1.-deltax),0.)
      CALL addpnt(x1,y1,kdata,n,          0.,0.)
      CALL addpnt(x1,y1,kdata,n,x1(n)*(1.+deltax),0.)
      CALL addpnt(x1,y1,kdata,n,      1.e+38,0.)
      CALL inter2(nw,wl,yg2,n,x1,y1,ierr)
      IF (ierr .NE. 0) THEN
         WRITE(*,*) ierr, fil
         STOP
      ENDIF

* Adjoin susim and neckel

      DO 10,  iw = 1, nw-1
         IF (wl(iw) .GT. 350.) THEN
            f(iw) = yg2(iw)
         ELSE
           f(iw) = yg1(iw)
         ENDIF
   10 CONTINUE
      

*_______________________________________________________________________

      RETURN
      END

