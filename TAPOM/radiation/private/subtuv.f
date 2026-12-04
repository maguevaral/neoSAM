c      PROGRAM tuv
      subroutine subtuv(nz,z,aerod,ao3,aso2,ano2,rs,valj,zr,nj,jlabel,
     &                  along,alat,idate,ut,airlev,tlev,nw,wl,wc,wu,nsf,
     &                  sw,label,f,esrm2,xso3,s226,s263,s298,xsso2,
     &                  xsno2,aerosl)

*_______________________________________________________________________
*     Tropospheric Ultraviolet-Visible radiation model
*     version 3.9
*     Feb. 97 by Madronich et al.
*_______________________________________________________________________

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

* include parameter file

      INCLUDE 'params'

* ___ SECTION 1: VARIABLES AND PARAMETERS ______________________________

c -- For subtuv:
      integer idate
      real along, alat, ut
      logical aerosl
      real airlev(kz)
      REAL tlev(kz)
* wavelength grid:
      INTEGER nw
      REAL wl(kw), wc(kw), wu(kw)
* spectral weighting functions and weighted radiation:
      INTEGER nsf
      REAL sw(ks,kw)
      character*40 label(ks)
* extra terrestrial solar flux and earth-Sun distance ^-2
      REAL f(kw)
      REAL esrm2
* ozone absorption cross section and ozone optical depth:
      REAL xso3(kw), s226(kw), s263(kw), s298(kw)
* SO2 absorption cross section    
      REAL xsso2(kw)
* NO2 absorption cross section     
      REAL xsno2(kw)

* geometry

      REAL zen

* altitude grid:

      INTEGER nz, iz
      REAL z(kz)

* slant path lengths in spherical geometry

      INTEGER nid(0:kz)
      REAL dsdh(0:kz,kz)

* wavelength grid:

      INTEGER iw

* O2 absorption cross section

      REAL xso2(kz,kw)

* atmospheric optical parameters:

      REAL tlay(kz)
      REAL colinc(kz)
      REAL dtrl(kz,kw)
      REAL dto3(kz,kw), dto2(kz,kw), dtso2(kz,kw), dtno2(kz,kw)
      REAL dtcld(kz,kw), omcld(kz,kw), gcld(kz,kw)
      REAL dtaer(kz,kw), omaer(kz,kw), gaer(kz,kw)
      REAL albedo(kw)

* spectral irradiance and actinic flux (scalar irradiance):

      REAL edir(kz), edn(kz), eup(kz)
      REAL fdir(kz), fdn(kz), fup(kz)

* spectral weighting functions and weighted radiation:

      INTEGER is
      REAL rate(ks)!, dose(ks)
      REAL sirrad, sprate 

*! j-values:

      INTEGER nj, ij
      REAL sj(kj,kz,kw), valj(kj,kz)
      REAL saflux, deltaj
      CHARACTER*40 jlabel(kj)

* User-defined
* new sea level pressure, surface dobson, etc.

!      REAL dtime
      REAL azim

      REAL pmbnew, dobnew, so2new, no2new

      real aerod(kz),ao3(kz),aso2(kz),ano2(kz) ! (input)
      real rs ! (output)
      real zr ! (local-output)

      logical default,first
      save default,first
      data default /.false./, first /.true./

C --> default is .false.

* ___ SECTION 2: SET GRIDS _________________________________________________

C -- Now are outside the temporal loop. (colonne.f)

* ___ SECTION 3: SPECTRAL DATA ____________________________

C -- Now are outside the temporal loop. (colonne.f)

* ___ SECTION 4: SET MODEL ATMOSPHERE __________________________________

* temperature profile

      CALL settmp(nz,z,
     $     tlev,tlay)

*  air profile and rayleigh optical depths

      pmbnew = -999.
      CALL setair(default,pmbnew,
     $     nz,z,nw,wl,
     $     airlev,dtrl,colinc)


*!  now can select (altitude-dependent) photolysis reaction spectra  
*  (cross section)x(quantum yield)
*  (must know airlev, tlev from setair, settmp)
* reserve last slot for O2 photolysis (extra because of Schuman-Runge band 
* parameterization -> zenith angle dependence of effective cross section)

      ij = 0
c      CALL jspec1(nw,wl,nz-1,tlev,airlev,
      CALL jspec1_racm(nw,wl,nz,tlev,airlev,
     $     ij,sj,jlabel)
      CALL o2spec(ij,jlabel)
      nj = ij

* ozone optical depths (must give temperature)

      dobnew = -1.
      CALL setozo(default,dobnew,
     $     nz,z,nw,wl,ao3,
     $     xso3,s226,s263,s298,tlay,
     $     dto3)

* SO2 optical depth (also has temperature correction)
* so2new = new column SO2, in Dobson Units

      so2new = -1.
      CALL setso2(default,so2new,
     $     nz,z,nw,wl,aso2,
     $     xsso2, tlay,
     $     dtso2)

* NO2 optical depth (also has temperature correction)
* no2new = new column NO2, in Dobson Units

      no2new = -1.
      CALL setno2(default,no2new,
     $     nz,z,nw,wl,ano2,
     $     xsno2, tlay,
     $     dtno2)

*  cloud and aerosol optical depths:

      CALL setcld(nz,z,nw,wl,
     $     dtcld,omcld,gcld)

      CALL setaer(default,nz,z,aerod,nw,wl,aerosl,
     $     dtaer,omaer,gaer)

* surface albedo:

      CALL setalb(nw,wl,albedo)

* ___ SECTION 5: TIME AND LOCATION _____________________________________

       CALL zenith(alat,along,idate,ut,azim,zen,zr)

C       WRITE(kout,*) 'ut = ', ut, 'azimuth = ', azim, ' zen = ', zen

* ____ SECTION 6: CALCULATE ZENITH-ANGLE DEPENDENT QUANTITIES __________

* slant path lengths for spherical geometry

       CALL sphers(nz, z, zen, dsdh, nid)

*! effective O2 optical depth (SR bands, must know zenith angle!)
* reassign O2 cross section to sj(nj,*,*)

C       CALL zero2(dto2,kz,kw)
       CALL seto2(nz,z,nw,wl,colinc,zen,dto2,xso2)
       CALL sto2xs(nz,nw,xso2,nj,sj)

* ____ SECTION 7: WAVELENGTH LOOP ______________________________________

* initialize for wavelength integration

       call zero1(rate,ks)
       call zero2(valj,kj,kz)

      DO 10, iw = 1, nw-1

* monochromatic radiative transfer:

         CALL rtlink(nz,z,
     $        iw, albedo(iw), zen,
     $        dsdh,nid,
     $        dtrl,
     $        dto3,
     $        dto2,
     $        dtso2,
     $        dtno2,
     $        dtcld, omcld, gcld,
     $        dtaer,omaer,gaer,
     $        edir, edn, eup, fdir, fdn, fup)

***** weighted down-welling spectral irradiance (spectral rate)
* and cumulative irradiance (wavelength integration):
* surface irradiance, iz = 1:

         iz = 1 

         sirrad = f(iw) * esrm2 * (edir(iz) + edn(iz))
         DO 15, is = 1, nsf
            sprate = sirrad * sw(is,iw) 
            rate(is) = rate(is) + sprate * (wu(iw) - wl(iw))
 15      CONTINUE

***** spherical irradiance (actinic flux)
* as a function of altitude
* convert to quanta s-1 nm-1 cm-2
* ( 1.e-4 * (wc*1e-9) / (hc = 6.62E-34 * 2.998E8) )

         DO 17 iz = 1, nz
            saflux = f(iw) * esrm2 * 5.039e11 * wc(iw) *
     $           (fdir(iz) + fdn(iz) + fup(iz))
            DO 16, ij = 1, nj
               deltaj = saflux * sj(ij,iz,iw)
               valj(ij,iz) = valj(ij,iz) + deltaj * (wu(iw) - wl(iw))
 16         CONTINUE
 17      CONTINUE

 10   CONTINUE

*^^^^^^^^^^^^^^^^ end wavelength loop

* ____ SECTION 8: OUTPUT _______________________________________________
* (can also output spectral quantities from inside wavelength loop)

C use time integration for dose calculation.
C      DO 35, is = 1, nsf
C         WRITE(kout,99) is, label(is), rate(is)
C         dose(is) = dose(is) + rate(is) * dtime
C 35   CONTINUE

c -- rs output:
      rs = 0
      do is=1,nsf
         rs = rs + rate(is)
      enddo


C 20   CONTINUE   (uncomment if use time integration)

*^^^^^^^^^^^^^^^^ end time/zenith loop

*_______________________________________________________________________
   99 FORMAT(I4,1X,A40,1X,1PE10.3)
*_______________________________________________________________________
      return
      END
