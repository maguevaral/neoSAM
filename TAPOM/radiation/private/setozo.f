      SUBROUTINE setozo(default,dobnew,
     $     nz,z,nw,wl,ao3,
     $     xso3,s226,s263,s298,tlay,
     $     dto3)

*-----------------------------------------------------------------------------*
*=  PURPOSE:                                                                 =*
*=  Set up an altitude profile of ozone, and corresponding absorption        =*
*=  optical depths.  Subroutine includes a shape-conserving scaling method   =*
*=  that allows scaling of the entire profile to a given overhead ozone      =*
*=  column amount.                                                           =*
*-----------------------------------------------------------------------------*
*=  PARAMETERS:                                                              =*
*=  DOBNEW - REAL, overhead ozone column amount (DU) to which profile     (I)=*
*=           should be scaled.  If DOBNEW < 0, no scaling is done            =*
*=  NZ     - INTEGER, number of specified altitude levels in the working  (I)=*
*=           grid                                                            =*
*=  Z      - REAL, specified altitude working grid (km)                   (I)=*
*=  NW     - INTEGER, number of specified intervals + 1 in working        (I)=*
*=           wavelength grid                                                 =*
*=  WL     - REAL, vector of lower limits of wavelength intervals in      (I)=*
*=           working wavelength grid                                         =*
*=  XSO3   - REAL, molecular absoprtion cross section (cm^2) of O3 at     (I)=*
*=           each specified wavelength (WMO value at 273)                    =*
*=  S226   - REAL, molecular absoprtion cross section (cm^2) of O3 at     (I)=*
*=           each specified wavelength (value from Molina and Molina at 226K)=*
*=  S263   - REAL, molecular absoprtion cross section (cm^2) of O3 at     (I)=*
*=           each specified wavelength (value from Molina and Molina at 263K)=*
*=  S298   - REAL, molecular absoprtion cross section (cm^2) of O3 at     (I)=*
*=           each specified wavelength (value from Molina and Molina at 298K)=*
*=  TLAY   - REAL, temperature (K) at each specified altitude layer       (I)=*
*=  DTO3   - REAL, optical depth due to ozone absorption at each          (O)=*
*=           specified altitude at each specified wavelength                 =*
*-----------------------------------------------------------------------------*
*=  EDIT HISTORY:                                                            =*
*=  02/97  Read in profile from an input file                                =*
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

      INTEGER kdata
      PARAMETER(kdata=150)

********
* input:
********

* grids:
      REAL wl(kw)
      REAL z(kz)
      INTEGER nw
      INTEGER nz
* ozone absorption cross sections at 226, 263, and 298 K:
      REAL xso3(kw), s226(kw),s263(kw),s298(kw)
      REAL dobnew
* mid-layer temperature:
      REAL tlay(kz) 
* actual ozone profile:
      real ao3(nz+1)

      logical default

********
* output:
********
      REAL dto3(kz,kw)


********
* local:
********

      REAL cz(kz)

* ozone profile data:

      REAL zd(kdata), o3(kdata)
      REAL cd(kdata)
      REAL hscale
      REAL dobold, scale
      REAL colold, colnew
      REAL so3
      
c      integer ncol
c      real zcol(kdata)
c      real o3col(kdata)

* other:
      INTEGER i, iw, nd

********
* External functions:
********
      REAL fsum
      EXTERNAL fsum

      parameter (nd=39)
      data (zd(i),i=1,39) / 0, 1, 2, 4, 6, 8,10,12,14,16,18,20,22,24,26,
     & 28,30,32,34,36,38,40,42,44,46,48,50,52,54,56,58,60,62,64,66,68,
     & 70,72,74/
      data (o3(i),i=1,39) /1.02E+12,9.2E+11,6.8E+11,5.8E+11,5.7E+11,
     & 6.5E+11,1.13E+12,2.02E+12,2.35E+12,2.95E+12,4.04E+12,4.77E+12,
     & 4.86E+12,4.54E+12,4.03E+12,3.24E+12,2.52E+12,2.03E+12,1.58E+12,
     & 1.22E+12,8.73E+11,6.07E+11,3.98E+11,2.74E+11,1.69E+11,1.03E+11,
     & 6.64E+10,3.84E+10,2.55E+10,1.61E+10,1.12E+10,7.33E+09,4.81E+09,
     & 3.17E+09,1.72E+09,7.5E+08,5.4E+08,2.2E+08,1.7E+08/
 

*_______________________________________________________________________


* read in ozone profile
c -- data statment.

* compute column increments

      DO 11, i = 1, nd - 1
         cd(i) = (o3(i+1)+o3(i)) * 1.E5 * (zd(i+1)-zd(i)) / 2. 
   11 CONTINUE

* Include exponential tail integral from infinity to 50 km,
* fold tail integral into top layer
* specify scale height near top of data.

      hscale = 4.50e5
      cd(nd-1) = cd(nd-1) + hscale * o3(nd)

* alternative input ozone concentration data could include, e.g., 
* a read file here:

***********
*********** end data input.

* Compute column increments on standard z-grid.  

      CALL inter3(nz,z,cz, nd,zd,cd, 1)

C-- Use calculated values if default is .false.
      if (.not.default) then
         do i=1,nz-2
            cz(i) = ao3(i)
         enddo
         cz(nz-1) = cz(nz-1) + ao3(nz-1)
      endif

* scale values of cz(i) by any dobson unit

      colold = fsum(nz-1,cz)
      dobold = colold/2.687e16
C      WRITE(kout,100) colold, dobold
  100 FORMAT(5x,'old O3 Column = ', 1pe11.4,1x,'# cm-2  = ',
     $     0pf8.2, '  Dobson Units ')

      if (dobnew .lt. 0.) then
         scale = 1.
      else
         scale = dobnew/dobold
      endif

      do i = 1, nz-1
         cz(i) = cz(i) * scale
      enddo
      colnew = fsum(nz-1,cz)
C      WRITE(kout,105) colnew, colnew/2.687E16
  105 format(5x,'new O3 Column = ', 1pe11.4,1x,'# cm-2  = ',
     $     0pf8.2, '  Dobson Units ')

************************************
* calculate ozone optical depth for each layer, with temperature 
* correction.  Output, dto3(kz,kw)

      DO 20, iw = 1, nw-1
         so3 = xso3(iw)
         DO 10, i = 1, nz - 1

            IF ( wl(iw) .GT. 240.5  .AND. wl(iw+1) .LT. 350. ) THEN
               IF (tlay(i) .LT. 263.) THEN
                  so3 = s226(iw) + (s263(iw)-s226(iw)) / (263.-226.) *
     $                 (tlay(i)-226.)
               ELSE
                  so3 = s263(iw) + (s298(iw)-s263(iw)) / (298.-263.) *
     $              (tlay(i)-263.)
               ENDIF
            ENDIF

            dto3(i,iw) = cz(i)*so3

   10    CONTINUE
   20 CONTINUE
*_______________________________________________________________________

      RETURN
      END
