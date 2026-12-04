      SUBROUTINE jspec1_racm(nw,wl,nz,tlev,airlev,
     $     nj,sq,jlabel)

*-----------------------------------------------------------------------------*
*=  PURPOSE:                                                                 =*
*=  Create or read various weighting functions, i.e. cross section x quantum =*
*=  yield.  Generally, weighting functions are altitude dependent due to     =*
*=  their dependence on temperature and pressure.  JSPEC1 is designated to   =*
*=  load weighting functions related to species that photolyse in the tropo- =*
*=  sphere.  For stratospherically relevant reactions, see JSPEC2.           =*
*-----------------------------------------------------------------------------*
*=  PARAMETERS:                                                              =*
*=  NW     - INTEGER, number of specified intervals + 1 in working        (I)=*
*=           wavelength grid                                                 =*
*=  WL     - REAL, vector of lower limits of wavelength intervals in      (I)=*
*=           working wavelength grid                                         =*
*=  NZ     - INTEGER, number of altitude levels in working altitude grid  (I)=*
*=  TLEV   - REAL, temperature (K) at each specified altitude level       (I)=*
*=  AIRLEV - REAL, air density (molec/cc) at each altitude level          (I)=*
*=  J      - INTEGER, counter for number of weighting functions defined  (IO)=*
*=  SQ     - REAL, cross section x quantum yield (cm^2) for each          (O)=*
*=           photolysis reaction defined, at each defined wavelength and     =*
*=           at each defined altitude level                                  =*
*=  JLABEL - CHARACTER*40, string identifier for each photolysis reaction (O)=*
*=           defined                                                         =*
*-----------------------------------------------------------------------------*
*=  EDIT HISTORY:                                                            =*
*=  03/97  Fix problem with upper end-point interpolation for NO2 cross sec. =*
*=  02/97  Include temperature dependence for H2O2, PAN cross section        =*
*=         Changed offset for grid-end interpolation to relative number      =*
*=         (x * (1 +- deltax))                                               =*
*=  08/96  Include original dataset from Cantrell et al. for CH2O cross sect.=*
*=         Switch to select from different O3 -> O(1D) quantum yield recomm. =*
*=         Change N2O5 cross section parametr. to avoid temp. discontinuity  =*
*=  05/96  Rename from LOADW4 to JSPEC1                                      =*
*=  03/95  Read ozone absorption cross section directly                      =*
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
      PARAMETER(kdata=1000)

* input

      INTEGER nw
      REAL wl(kw), wc(kw)
      
      INTEGER nz

      REAL tlev(kz)
      REAL airlev(kz)

* weighting functions

      CHARACTER*40 jlabel(kj)
      REAL sq(kj,kz,kw)

* input/output:
      INTEGER nj

* local

      REAL xso3(kw),s226(kw),s263(kw),s298(kw)
      real yg(kw),o3yg1(kw),o3yg2(kw),o3yg3(kw),o3yg4(kw)
      real hno3yg1(kw),hno3yg2(kw)
      integer n1,n2,n3,n4
      real x1(kdata),x2(kdata),x3(kdata),x4(kdata)
      real y1(kdata),y2(kdata),y3(kdata),y4(kdata)
      REAL qy1d, qy3p
      real a1, a2
      REAL so3,dum
      INTEGER i, iw, ierr
      INTEGER j,n,idum,snj
      character*60 datafile
      logical first
      save first,xso3,s226,s263,s298,o3yg1,o3yg2,o3yg3,o3yg4,
     &       hno3yg1,hno3yg2,snj
      data first /.true./

*_______________________________________________________________________


      DO 5, iw = 1, nw - 1
         wc(iw) = (wl(iw) + wl(iw+1))/2.
 5    CONTINUE
 
      if (first) then
         j=1
         jlabel(j) = 'NO2 -> NO + O(3P)'
         datafile = 'INPUT/no2.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'O3 -> O2 + O(1D)'

         j=j+1
         jlabel(j) = 'O3 -> O2 + O(3P)'
* cross sections:
* from WMO 1985 Ozone Assessment
* from 175.439 to 847.500 nm
* use value at 273 K

         OPEN(UNIT=kin,FILE='DATAE1/wmo85',STATUS='old')
         DO i = 1, 3
            read(kin,*)
         ENDDO
         n = 158
         DO i = 1, n
            READ(kin,*) idum, a1, a2, dum, dum, dum, dum, y1(i)
            x1(i) = (a1+a2)/2.
         ENDDO
         CLOSE (kin)
         
         CALL addpnt(x1,y1,kdata,n,x1(1)*(1.-deltax),0.)
         CALL addpnt(x1,y1,kdata,n,               0.,0.)
         CALL addpnt(x1,y1,kdata,n,x1(n)*(1.+deltax),0.)
         CALL addpnt(x1,y1,kdata,n,           1.e+38,0.)
         CALL inter2(nw,wl,yg,n,x1,y1,ierr)
         IF (ierr .NE. 0) THEN
            WRITE(*,*) ierr, jlabel(j)
            STOP
         ENDIF
         
         DO iw = 1, nw-1
            xso3(iw) = yg(iw)
         ENDDO
         
* For Hartley and Huggins bands, use temperature-dependent values from
* Molina, L. T., and M. J. Molina, Absolute absorption cross sections
* of ozone in the 185- to 350-nm wavelength range,
* J. Geophys. Res., vol. 91, 14501-14508, 1986.

         OPEN(UNIT=kin,FILE='DATAE1/O3/O3.molina.abs',STATUS='old')
         DO i = 1, 5
            READ(kin,*)
         ENDDO
         n1 = 220
         n2 = 220
         n3 = 220
         DO i = 1, n1
            READ(kin,*) x1(i), y1(i), y2(i), y3(i)
            x2(i) = x1(i)
            x3(i) = x1(i)
         ENDDO
         CLOSE (kin)

         CALL addpnt(x1,y1,kdata,n1,x1(1)*(1.-deltax),0.)
         CALL addpnt(x1,y1,kdata,n1,               0.,0.)
         CALL addpnt(x1,y1,kdata,n1,x1(n1)*(1.+deltax),0.)
         CALL addpnt(x1,y1,kdata,n1,            1.e+38,0.)
         CALL inter2(nw,wl,yg,n1,x1,y1,ierr)
         IF (ierr .NE. 0) THEN
            WRITE(*,*) ierr, jlabel(j)
            STOP
         ENDIF
         DO iw = 1, nw-1
            s226(iw) = yg(iw)*1.E-20
         ENDDO
         
         CALL addpnt(x2,y2,kdata,n2,x2(1)*(1.-deltax),0.)
         CALL addpnt(x2,y2,kdata,n2,               0.,0.)
         CALL addpnt(x2,y2,kdata,n2,x2(n2)*(1.+deltax),0.)
         CALL addpnt(x2,y2,kdata,n2,            1.e+38,0.)
         CALL inter2(nw,wl,yg,n2,x2,y2,ierr)
         IF (ierr .NE. 0) THEN
            WRITE(*,*) ierr, jlabel(j)
            STOP
         ENDIF
         DO iw = 1, nw-1
            s263(iw) = yg(iw)*1.E-20
         ENDDO

         CALL addpnt(x3,y3,kdata,n3,x3(1)*(1.-deltax),0.)
         CALL addpnt(x3,y3,kdata,n3,               0.,0.)
         CALL addpnt(x3,y3,kdata,n3,x3(n3)*(1.+deltax),0.)
         CALL addpnt(x3,y3,kdata,n3,            1.e+38,0.)
         CALL inter2(nw,wl,yg,n3,x3,y3,ierr)
         IF (ierr .NE. 0) THEN
            WRITE(*,*) ierr, jlabel(j)
            STOP
         ENDIF
         DO iw = 1, nw-1
            s298(iw) = yg(iw)*1.E-20
         ENDDO

* quantum yield data from 
* Shetter et al, J.Geophys.Res., v 101 (D9), pg. 14,631-14,641, June 20, 1996

         
            OPEN(UNIT=kin,FILE='DATAJ1/YLD/O3_shetter.yld',STATUS='OLD')
            READ(kin,*) idum, n
            DO i = 1, idum-2
               READ(kin,*)
            ENDDO
            n = n-2
            DO i = 1, n
               READ(kin,*) x1(i),y3(i),y4(i),y1(i),y2(i)
               x2(i) = x1(i)
               x3(i) = x1(i)
               x4(i) = x1(i)
            ENDDO
            DO i = n+1, n+2
               READ(kin,*) x3(i),y3(i),y4(i)
               x4(i) = x3(i)
            ENDDO
            CLOSE(kin)
            
            n1 = n
            n2 = n
            n3 = n+2
            n4 = n+2
        
* coefficients for exponential fit:

            CALL addpnt(x1,y1,kdata,n1,x1(1)*(1.-deltax), y1(1))
            CALL addpnt(x1,y1,kdata,n1,                0., y1(1))
            CALL addpnt(x1,y1,kdata,n1,x1(n1)*(1.+deltax),0.)
            CALL addpnt(x1,y1,kdata,n1,              1E38,0.)
            
            CALL inter2(nw,wl,o3yg1, n1,x1,y1, ierr)
            IF (ierr .NE. 0) THEN
               WRITE(*,*) ierr, jlabel(j)
               STOP
            ENDIF
            
            CALL addpnt(x2,y2,kdata,n2,x2(1)*(1.-deltax),y2(1))
            CALL addpnt(x2,y2,kdata,n2,               0.,y2(1))
            CALL addpnt(x2,y2,kdata,n2,x2(n2)*(1.+deltax),0.)
            CALL addpnt(x2,y2,kdata,n2,              1E38,0.)
            
            CALL inter2(nw,wl,o3yg2, n2,x2,y2, ierr)
            IF (ierr .NE. 0) THEN
               WRITE(*,*) ierr, jlabel(j)
               STOP
            ENDIF
            
* phi data at 298 and 230 K

            CALL addpnt(x3,y3,kdata,n3,x3(1)*(1.-deltax),y3(1))
            CALL addpnt(x3,y3,kdata,n3,               0.,y3(1))
            CALL addpnt(x3,y3,kdata,n3,x3(n3)*(1.+deltax),0.)
            CALL addpnt(x3,y3,kdata,n3,              1E38,0.)
            
            CALL inter2(nw,wl,o3yg3, n3,x3,y3, ierr)
            IF (ierr .NE. 0) THEN
               WRITE(*,*) ierr,jlabel(j)
               STOP
            ENDIF
            
            CALL addpnt(x4,y4,kdata,n4,x4(1)*(1.-deltax),y4(1))
            CALL addpnt(x4,y4,kdata,n4,               0.,y4(1))
            CALL addpnt(x4,y4,kdata,n4,x4(n4)*(1.+deltax),0.)
            CALL addpnt(x4,y4,kdata,n4,              1E38,0.)
            
            CALL inter2(nw,wl,o3yg4, n4,x4,y4, ierr)
            IF (ierr .NE. 0) THEN
               WRITE(*,*) ierr,jlabel(j)
               STOP
            ENDIF
      
         j=j+1
         jlabel(j) = 'HONO ->HO + NO'
         datafile = 'INPUT/hono.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'HNO3 -> HO + NO2'
* HNO3 cross section parameters from Burkholder et al. 1993
         
         OPEN(UNIT=kin,FILE='DATAJ1/ABS/HNO3_burk.abs',STATUS='old')
         DO i = 1, 6
            READ(kin,*)
         END DO
         n1 =  83
         n2 = n1
         DO i = 1, n1
            READ(kin,*) y1(i), y2(i)
            x1(i) = 184. + i*2.
            x2(i) = x1(i)
         END DO
         CLOSE (kin)

         CALL addpnt(x1,y1,kdata,n1,x1(1)*(1.-deltax),0.)
         CALL addpnt(x1,y1,kdata,n1,               0.,0.)
         CALL addpnt(x1,y1,kdata,n1,x1(n1)*(1.+deltax),0.)
         CALL addpnt(x1,y1,kdata,n1,            1.e+38,0.)
         CALL inter2(nw,wl,hno3yg1,n1,x1,y1,ierr)
         IF (ierr .NE. 0) THEN
            WRITE(*,*) ierr, jlabel(j)
            STOP
         ENDIF
         
         
         CALL addpnt(x2,y2,kdata,n2,x2(1)*(1.-deltax),y2(1))
         CALL addpnt(x2,y2,kdata,n2,               0.,y2(1))
         CALL addpnt(x2,y2,kdata,n2,x2(n2)*(1.+deltax),y2(n2))
         CALL addpnt(x2,y2,kdata,n2,            1.e+38,y2(n2))
         CALL inter2(nw,wl,hno3yg2,n2,x2,y2,ierr)
         IF (ierr .NE. 0) THEN
            WRITE(*,*) ierr, jlabel(j)
            STOP
         ENDIF
         
         j=j+1
         jlabel(j) = 'HNO4 -> .65HO2 + .65NO2 + .35HO + .35NO3'
         datafile = 'INPUT/hno4.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'NO3 -> NO + O2'
         datafile = 'INPUT/no31.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'NO3 -> NO2 + O(3P)'
         datafile = 'INPUT/no32.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
      
         j=j+1
         jlabel(j) = 'H2O2 -> HO + HO'
         datafile = 'INPUT/h2o2.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'HCHO -> H2 + CO'
         datafile = 'INPUT/hchom.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'HCHO -> 2HO2 + CO'
         datafile = 'INPUT/hchor.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'ALD -> MO2 + HO2 + CO'
         datafile = 'INPUT/ald.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'OP1 -> HCHO + HO2 + HO'
         datafile = 'INPUT/op1.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'OP2 -> ALD + HO2 + HO'
         datafile = 'INPUT/op1.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'PAA -> MO2 + HO'
         datafile = 'INPUT/paa.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'KET -> ETHP + ACO3'
         datafile = 'INPUT/ket.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'GLY -> .13HCHO + 1.87CO + .87H2'
         datafile = 'INPUT/glyl.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'GLY -> .45HCHO + 1.55CO + .8HO2 + 015H2'
         datafile = 'INPUT/glyh.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'MGLY -> CO + HO2 + ACO3'
         datafile = 'INPUT/mgly.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'DCB -> TCO3 + HO2'
         datafile = 'INPUT/dcb.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'ONIT -> .2ALD + .8KET + HO2 + NO2'
         datafile = 'INPUT/onit.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'MACR -> CO + HCHO + HO2 + ACO3'
         datafile = 'INPUT/macr.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         j=j+1
         jlabel(j) = 'HKET -> HCHO + HO2 + ACO3'
         datafile = 'INPUT/ket.dat'
         call getsq(nw,wl,nz,datafile,j,jlabel,sq)
         
         snj = j

         first = .false.
      endif
      
      nj = snj

*************       jlabel(j) = 'O3 -> O2 + O(1D)'
*************       jlabel(j) = 'O3 -> O2 + O(3P)'

      j = 3 

* compute cross sections and yields at different wavelengths, altitudes:

      DO iw = 1, nw-1
         so3 = xso3(iw)
         DO i = 1, nz
            IF ( wl(iw) .GT. 240.5  .AND. wl(iw+1) .LT. 350. ) THEN
               IF (tlev(i) .LT. 263.) THEN
                  so3 = s226(iw) + (s263(iw)-s226(iw)) / (263.-226.) *
     $                 (tlev(i)-226.)
               ELSE
                  so3 = s263(iw) + (s298(iw)-s263(iw)) / (298.-263.) *
     $              (tlev(i)-263.)
               ENDIF
            ENDIF

* quantum yields

* Shetter et al.:
* phi = A * exp(-B/T), A and B are based on meas. at 298 and 230 K
* do linear interpolation between phi(298) and phi(230) for wavelengths > 321
* as phi(230)=0. for those wavelengths, so there are no A and B factors

 
            IF (wl(iw+1) .LE. 321.) THEN
               qy1d = o3yg1(iw) * EXP(-1. * o3yg2(iw)/tlev(i))
            ELSE
               qy1d = (o3yg3(iw) - o3yg4(iw))/(298.-230.) * 
     >             (tlev(i)-230.) + o3yg4(iw)

* Avoid negative value for qy1d (tlev(i) << 230)
* (March 2000, Y.-A. Roulet, LPAS, email: yves-alain.roulet@epfl.ch)
c               qy1d = max(qy1d,o3yg4(iw))
               if (qy1d.lt.0.) qy1d = 0.
            ENDIF
   
           sq(j-1,i,iw) = qy1d*so3
           qy3p = 1.0 - qy1d
           sq(j,i,iw) = qy3p*so3

         ENDDO
      ENDDO

**************** HNO3 photodissociation

       j = 5

* quantum yield = 1
* correct for temperature dependence

      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = hno3yg1(iw) * 1.E-20
     $           * exp( hno3yg2(iw)/1.e3*(tlev(i)-298.) )
         END DO
      END DO

      return
      end
