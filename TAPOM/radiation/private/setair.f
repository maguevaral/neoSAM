      SUBROUTINE setair(default,pmbnew,
     $     nz,z,nw,wl,
     $     airlev,dtrl,cz)

*-----------------------------------------------------------------------------*
*=  PURPOSE:                                                                 =*
*=  Set up an altitude profile of air molecules.  Subroutine includes a      =*
*=  shape-conserving scaling method that allows scaling of the entire        =*
*=  profile to a given sea-level pressure.                                   =*
*-----------------------------------------------------------------------------*
*=  PARAMETERS:                                                              =*
*=  PMBNEW  - REAL, sea-level pressure (mb) to which profile should be    (I)=*
*=            scaled.  If PMBNEW < 0, no scaling is done                     =*
*=  NZ      - INTEGER, number of specified altitude levels in the working (I)=*
*=            grid                                                           =*
*=  Z       - REAL, specified altitude working grid (km)                  (I)=*
*=  NW      - INTEGER, number of specified intervals + 1 in working       (I)=*
*=            wavelength grid                                                =*
*=  WL      - REAL, vector of lower limits of wavelength intervals in     (I)=*
*=            working wavelength grid                                        =*
*=  AIRLEV  - REAL, air density (molec/cc) at each specified altitude     (O)=*
*=  DTRL    - REAL, Rayleigh optical depth at each specified altitude     (O)=*
*=            and each specified wavelength                                  =*
*=  CZ      - REAL, number of air molecules per cm^2 at each specified    (O)=*
*=            altitude layer                                                 =*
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

* input: (grids)
      REAL wl(kw)
      REAL z(kz)
      INTEGER nw
      INTEGER nz
      REAL  pmbnew
      logical default

* output:
* air density (molec cm-3) at each grid level
* Rayleigh optical depths

      REAL airlev(kz) ! (I/O)
      REAL dtrl(kz,kw)

* local:
      REAL scale
c      REAL colold, colnew, pmbold
      REAL pmbold
      REAL pconv
      PARAMETER(pconv = 980.665 * 1.E-3 * 28.9644 / 6.022169E23)
* specified data:
      REAL zd(kdata), air(kdata)
      REAL hscale
      REAL cd(kdata)

* other:
      REAL cz(kz)
      REAL srayl(kw)
      REAL deltaz
      REAL wc, wmicrn, xx 
      INTEGER i, iw, nd
      
      logical first
      save first
      data first /.true./

* External functions:
      REAL fsum
      EXTERNAL fsum

C -- US standard atmospheree, 1976, for 45N, annual means 
c -- Each km from 0 to 120.
      data nd /121/
      data (zd(i),i=1,121) /0.,1.,2.,3.,4.,5.,6.,7.,8.,9.,10.,11.,12.,
     &    13.,14.,15.,16.,17.,18.,19.,20.,21.,22.,23.,24.,25.,26.,27.,
     &    28.,29.,30.,31.,32.,33.,34.,35.,36.,37.,38.,39.,40.,41.,42.,
     &    43.,44.,45.,46.,47.,48.,49.,50.,51.,52.,53.,54.,55.,56.,57.,
     &    58.,59.,60.,61.,62.,63.,64.,65.,66.,67.,68.,69.,70.,71.,72.,
     &    73.,74.,75.,76.,77.,78.,79.,80.,81.,82.,83.,84.,85.,86.,87.,
     &    88.,89.,90.,91.,92.,93.,94.,95.,96.,97.,98.,99.,100.,101.,
     &    102.,103.,104.,105.,106.,107.,108.,109.,110.,111.,112.,113.,
     &    114.,115.,116.,117.,118.,119.,120./
      data (air(i),i=1,121) /2.55E+19,2.31E+19,2.09E+19,1.89E+19,
     &   1.70E+19,1.53E+19,1.37E+19,1.23E+19,1.09E+19,9.71E+18,8.60E+18,
     &   7.59E+18,6.49E+18,5.54E+18,4.74E+18,4.05E+18,3.46E+18,2.96E+18,
     &   2.53E+18,2.16E+18,1.85E+18,1.57E+18,1.34E+18,1.14E+18,9.76E+17,
     &   8.33E+17,7.12E+17,6.09E+17,5.21E+17,4.47E+17,3.83E+17,3.28E+17,
     &   2.82E+17,2.41E+17,2.06E+17,1.76E+17,1.51E+17,1.30E+17,1.12E+17,
     &   9.62E+16,8.31E+16,7.19E+16,6.23E+16,5.40E+16,4.70E+16,4.09E+16,
     &   3.56E+16,3.11E+16,2.74E+16,2.42E+16,2.14E+16,1.89E+16,1.68E+16,
     &   1.49E+16,1.33E+16,1.18E+16,1.05E+16,9.30E+15,8.24E+15,7.29E+15,
     &   6.44E+15,5.68E+15,5.00E+15,4.40E+15,3.87E+15,3.39E+15,2.97E+15,
     &   2.60E+15,2.27E+15,1.98E+15,1.72E+15,1.50E+15,1.30E+15,1.12E+15,
     &   9.64E+14,8.30E+14,7.13E+14,6.12E+14,5.25E+14,4.49E+14,3.84E+14,
     &   3.27E+14,2.79E+14,2.37E+14,2.02E+14,1.71E+14,1.44E+14,1.21E+14,
     &   1.01E+14,8.50E+13,7.12E+13,5.96E+13,4.99E+13,4.18E+13,3.49E+13,
     &   2.92E+13,2.44E+13,2.04E+13,1.70E+13,1.42E+13,1.19E+13,9.99E+12,
     &   8.40E+12,7.07E+12,5.96E+12,5.02E+12,4.24E+12,3.58E+12,3.02E+12,
     &   2.55E+12,2.14E+12,1.80E+12,1.52E+12,1.30E+12,1.11E+12,9.68E+11,
     &   8.43E+11,7.38E+11,6.50E+11,5.75E+11,5.10E+11/

*_______________________________________________________________________

      if (first) then

* compute column increments (logarithmic integrals)
         DO 6, i = 1, nd - 1
            deltaz = 1.E5 * (zd(i+1)-zd(i)) 
            cd(i) =  (air(i+1)-air(i)) /ALOG(air(i+1)/air(i)) * deltaz
 6       CONTINUE

* Include exponential tail integral from infinity to 50 km,
* fold tail integral into top layer
* specify scale height near top of data.

         hscale = 8.05e5
         cd(nd-1) = cd(nd-1) + hscale * air(nd)

* alternative input air density data could include, e.g., a read file here:

* If want, can rescale to any total pressure:

c         colold = fsum(nd-1,cd)
c         pmbold = colold * pconv 
c      WRITE(kout,100) colold, pmbold
c  100 FORMAT(5x,'old sea level air column = ', 1pe11.4,1x,'# cm-2  = ',
c     $     0pf8.2,' mbar')

* assign new sea level pressure

         if (pmbnew .ge. 0.) then
            scale = pmbnew/pmbold
            DO i = 1, nd-1
               cd(i) = cd(i) * scale
               air(i) = air(i) * scale
            ENDDO
            air(nd) = air(nd) * scale
         endif

c         colnew = fsum(nd-1,cd)
c      WRITE(kout,105) colnew, colnew * pconv
c  105 FORMAT(5x,'new sea level air column = ', 1pe11.4,1x,'# cm-2  = ',
c     $     0pf8.2,' mbar')* read in air density profile
         

* Compute column increments on standard z-grid.
 
         CALL inter3(nz,z,cz, nd,zd,cd, 1)

      endif    ! first

********************** end data input.

      if (default) then
* Compute air density at each level
       
         CALL inter1(nz,z,airlev,nd,zd,air)
         if (first) then
            first = .false.
         else
            return
       endif
      endif  ! default


      DO i=1, nz-1
         deltaz = 1.e5 * (z(i+1)-z(i)) 
         cz(i) = (airlev(i)+airlev(i+1)) / 2 * deltaz
      enddo
      cz(nz-1) = cz(nz-1) + cz(nz)
      cz(nz) = 0.

* compute Rayleigh cross sections and depths:

      DO 30, iw = 1, nw - 1
         wc = (wl(iw) + wl(iw+1))/2.

* Rayleigh scattering cross section 
* from WMO 1985 (originally from Nicolet)

         wmicrn =  wc/1.E3
         IF( wmicrn .LE. 0.55) THEN
            xx = 3.677 + 0.389*wmicrn + 0.09426/wmicrn
         ELSE
            xx = 4. + 0.04
         ENDIF
         srayl(iw) = 4.02e-28/(wmicrn)**xx

* alternate (older) expression from
* Frohlich and Shaw, Appl.Opt. v.11, p.1773 (1980).
C     xx = 3.916 + 0.074*wmicrn + 0.050/wmicrn
C     srayl(iw) = 3.90e-28/(wmicrn)**xx

         DO 40, i = 1, nz - 1
            dtrl(i,iw) = cz(i)*srayl(iw)
   40    CONTINUE

   30 CONTINUE
*_______________________________________________________________________

      RETURN
      END
