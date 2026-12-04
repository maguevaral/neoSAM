      SUBROUTINE jspec1(nw,wl,nz,tlev,airlev,
     $     j,sq,jlabel)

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
C -- include static variables for subroutine readj
      include 'jstatic.inc'

      INTEGER kdata
      PARAMETER(kdata=16000)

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
      INTEGER j

* local

      REAL xso3(kw),s226(kw),s263(kw),s298(kw)
      REAL xsno2(kz,kw)
      REAL qy, qy1d, qy3p
      REAL phi1, phi2, phi20
      REAL tau, tau2, tau3
      REAL ak300, akt
      REAL a, b, c
      REAL a0, a1, a2, a3, a4, a5, a6, a7
      REAL b0, b1, b2, b3, b4
      REAL xl, xl0
      REAL so3
      REAL xs
      REAL t
      INTEGER kmich, kjpl87, kjpl92, kshet
      INTEGER i, iw
      INTEGER iz
      REAL slope,lambda, sum
      REAL sumA, sumB, chi
      REAL LBar
      logical first
      save first
      data first /.true./

*_______________________________________________________________________


      DO 5, iw = 1, nw - 1
         wc(iw) = (wl(iw) + wl(iw+1))/2.
 5    CONTINUE


      if (first) then
         call readj(nw,wl,wc,iyld,no2yg1,no2yg2,no2yg3,o3yg01,o3yg02,
     &        o3yg03,o3yg04,o3yg1,o3yg2,o3yg3,o3yg4,no3yg,no3yg1,n2o5yg,
     &        hno2yg,hno3yg1,hno3yg2,hno4yg,h2o2yg,ch2oyg1,ch2oyg2,
     &        ch2oyg3,ch2oyg4,ch3oohyg,ch3ono2yg,ch3choyg,ch3choyg1,
     &        ch3choyg2,ch3choyg3,ch3coch3yg,panyg,panyg2,ccl2oyg,
     &        ccl4yg,cclfoyg,cf2oyg,cfc113yg1,cfc113yg2,cfc114yg1,
     &        cfc114yg2,cfc115yg,cfc11yg,cfc12yg,ch3bryg,ch3ccl3yg1,
     &        ch3ccl3yg2,ch3ccl3yg3,ch3clyg1,ch3clyg2,ch3clyg3,clooyg,
     &        hcfc123coeff,hcfc123TBar,hcfc124coeff,hcfc124TBar,
     &        hcfc141byg,hcfc142bcoeff,hcfc142bTBar,hcfc225cayg,
     &        hcfc225cbyg,hcfc22yg1,hcfc22yg2,hcfc22yg3,hcfc22yg4,
     &        hcfc22yg5,ho2yg,cf2br2yg,cf2brclyg,cf3bryg,cf2brx2yg)
         first = .false.
      endif


****************************************************************
**************** NO2 photodissociation

      j = j + 1
      jlabel(j) = 'NO2 -> NO + O(3P)'

      DO iw = 1, nw-1
        DO i = 1, nz
           xsno2(i,iw) = no2yg1(iw) + no2yg2(iw)*(tlev(i)-273.15)
        ENDDO
      ENDDO 


* combine

      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = xsno2(i,iw)*no2yg3(iw)
         ENDDO
      ENDDO


*************       jlabel(j) = 'O3 -> O2 + O(1D)'
*************       jlabel(j) = 'O3 -> O2 + O(3P)'

      j = j + 1
      jlabel(j) = 'O3 -> O2 + O(1D)'
      
      j = j + 1
      jlabel(j) = 'O3 -> O2 + O(3P)'


      DO iw = 1, nw-1
         xso3(iw) = o3yg01(iw)
      ENDDO


      DO iw = 1, nw-1
         s226(iw) = o3yg02(iw)*1.E-20
      ENDDO


      DO iw = 1, nw-1
         s263(iw) = o3yg03(iw)*1.E-20
      ENDDO


      DO iw = 1, nw-1
         s298(iw) = o3yg04(iw)*1.E-20
      ENDDO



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


* quantum yield:

      kmich = 1
      kjpl87 = 2
      kjpl92 = 3
      kshet = 4

* quantum yields
* coefficients from jpl 87:

             IF (iyld .EQ. kjpl87) THEN
               tau = tlev(i) - 230.
               tau2 = tau*tau
               tau3 = tau2*tau
               xl = wc(iw)
               xl0 = 308.2 + 4.4871e-2*tau + 6.938e-5*tau2 -
     >               2.5452e-6*tau3
               a = 0.9*(0.369 + 2.85e-4*tau + 1.28e-5*tau2 + 
     >                  2.57e-8*tau3)
               b     = -0.575 + 5.59e-3*tau - 1.439e-5*tau2 - 
     >                  3.27e-8*tau3
               c = 0.9*(0.518 + 9.87e-4*tau - 3.94e-5*tau2 + 
     >                  3.91e-7*tau3)
               qy1d = a*atan(b*(xl-xl0)) + c
               qy1d = amax1(0.,qy1d)
               qy1d = amin1(0.9,qy1d)
             ENDIF

* from jpl90, jpl92:
* (caution: error in JPL92 for first term of a3)

             IF (iyld .EQ. kjpl92) THEN
               tau = 298. - tlev(i)
               tau2 = tau*tau
               xl0 = wc(iw) - 305.
               a0 =   .94932   - 1.7039e-4*tau + 1.4072E-6*tau2
               a1 = -2.4052e-2 + 1.0479e-3*tau - 1.0655e-5*tau2
               a2 =  1.8771e-2 - 3.6401e-4*tau - 1.8587e-5*tau2
               a3 = -1.4540e-2 - 4.7787e-5*tau + 8.1277e-6*tau2
               a4 =  2.3287e-3 + 1.9891e-5*tau - 1.1801e-6*tau2
               a5 = -1.4471e-4 - 1.7188e-6*tau + 7.2661e-8*tau2
               a6 =  3.1830e-6 + 4.6209e-8*tau - 1.6266e-9*tau2
               qy1d = a0 + a1*xl0 + a2*(xl0)**2 + a3*(xl0)**3 +
     >                a4*(xl0)**4 + a5*(xl0)**5 + a6*(xl0)**6
               IF (wc(iw) .LT. 305.) qy1d = 0.95
               IF (wc(iw) .GT. 320.) qy1d = 0.
               IF (qy1d .LT. 0.02) qy1d = 0.
             ENDIF

* from Michelsen, H. A., R.J. Salawitch, P. O. Wennber, and J. G. Anderson
* Geophys. Res. Lett., 21, 2227-2230, 1994.

           IF (iyld .EQ. kmich) THEN
             IF (wc(iw) .LT. 271.) THEN
                qy1d = 0.87
             ELSE IF (wc(iw) .GE. 271. .AND. wc(iw) .LT. 305.) THEN
                qy1d = 1.98 - 301./wc(iw)
             ELSE IF (wc(iw) .GE. 305. .AND. wc(iw) .LE. 325.) THEN
                qy1d = o3yg1(iw) * EXP (-o3yg2(iw) /(0.6951*tlev(i)))
             ELSE
                qy1d = 0.
             ENDIF
           ENDIF
 
* Shetter et al.:
* phi = A * exp(-B/T), A and B are based on meas. at 298 and 230 K
* do linear interpolation between phi(298) and phi(230) for wavelengths > 321
* as phi(230)=0. for those wavelengths, so there are no A and B factors

           IF (iyld .EQ. kshet) THEN
             IF (wl(iw+1) .LE. 321.) THEN
               qy1d = o3yg1(iw) * EXP(-1. * o3yg2(iw)/tlev(i))
             ELSE
               qy1d = (o3yg3(iw)-o3yg4(iw))/(298.-230.)*(tlev(i)-230.)+
     >                 o3yg4(iw)
             ENDIF
           ENDIF

           sq(j-1,i,iw) = qy1d*so3
           qy3p = 1.0 - qy1d
           sq(j,i,iw) = qy3p*so3

         ENDDO
      ENDDO

****************      jlabel(j) = 'NO3 -> NO2 + O(3P)'
****************      jlabel(j) = 'NO3 -> NO + O2'


* use JPL94 for wavelengths longer than 600 nm

      DO iw = 1, nw-1
         IF(wl(iw) .GT. 600.) no3yg(iw) = no3yg1(iw)
      ENDDO

* quantum yield:
* from Madronich (1988) see CEC NO3 book.

* for   NO3 ->NO+O2

      j = j + 1
      jlabel(j) = 'NO3 -> NO + O2'
      DO iw = 1, nw - 1
         IF (wc(iw).LT.584.) THEN 
            qy = 0.
         ELSEIF (wc(iw).GE.640.) THEN
            qy = 0.
         ELSEIF (wc(iw).GE.595.) THEN 
            qy = 0.35*(1.-(wc(iw)-595.)/45.)
         ELSE
            qy = 0.35*(wc(iw)-584.)/11.
         ENDIF
         DO i = 1, nz
            sq(j,i,iw) = no3yg(iw)*qy
         ENDDO
      ENDDO

* for  NO3 ->NO2+O
      j = j + 1
      jlabel(j) = 'NO3 -> NO2 + O(3P)'
      DO iw = 1, nw - 1
         IF (wc(iw).LT.584.) THEN
            qy = 1.
         ELSEIF (wc(iw).GT.640.) THEN
            qy = 0.
         ELSEIF (wc(iw).GT.595.) THEN
            qy = 0.65*(1-(wc(iw)-595.)/45.)
         ELSE
            qy = 1.-0.35*(wc(iw)-584.)/11.
         ENDIF
         DO i = 1, nz
            sq(j,i,iw) = no3yg(iw)*qy
         ENDDO
      ENDDO

**************** N2O5 photodissociation

      j = j + 1
      jlabel(j) = 'N2O5 -> NO3 + NO + O(3P)'

      j = j + 1
      jlabel(j) = 'N2O5 -> NO3 + NO2'



* quantum yield : see DATAJ1/YLD/N2O5.qy for explanation
* correct for T-dependence of cross section

      DO iw = 1, nw - 1

         qy = MIN( 1., 3.832441 - 0.012809638 * wc(iw) )
         qy = MAX( 0., qy )

         DO i = 1, nz
            IF (wc(iw) .GE. 285. .AND. wc(iw) .LE. 380.) THEN
              t = MAX(225.,MIN(tlev(i),300.))
              sq(j-1,i,iw) = qy *
     $            1.E-20*EXP( 2.735 + (4728.5-17.127*wc(iw)) / t )
               sq(j,i,iw) = (1.-qy) * 
     $            1.E-20*EXP( 2.735 + (4728.5-17.127*wc(iw)) / t )
            ELSE
               sq(j-1,i,iw) = qy * n2o5yg(iw)
               sq(j,i,iw) = (1.-qy) * n2o5yg(iw)
            ENDIF
         ENDDO
      ENDDO

**************** HNO2 photodissociation


      j = j + 1
      jlabel(j) = 'HNO2 -> OH + NO'

* quantum yield = 1

      qy = 1.
      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = hno2yg(iw)*qy
         ENDDO
      ENDDO

**************** HNO3 photodissociation

       j = j + 1
       jlabel(j) = 'HNO3 -> OH + NO2'




* quantum yield = 1
* correct for temperature dependence

      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = hno3yg1(iw) * 1.E-20
     $           * exp( hno3yg2(iw)/1.e3*(tlev(i)-298.) )
         END DO
      END DO


**************** HNO4 photodissociation

* cross section from JPL85 (identical to JPL92 and JPL94)

      j = j + 1
      jlabel(j) = 'HNO4 -> HO2 + NO2'


* quantum yield = 1

      qy = 1.
      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = hno4yg(iw)*qy
         ENDDO
      ENDDO

**************** H2O2 photodissociation

* cross section from Lin et al. 1978

      j = j + 1
      jlabel(j) = 'H2O2 -> 2 OH'

      A0 = 6.4761E+04            
      A1 = -9.2170972E+02        
      A2 = 4.535649              
      A3 = -4.4589016E-03        
      A4 = -4.035101E-05         
      A5 = 1.6878206E-07
      A6 = -2.652014E-10
      A7 = 1.5534675E-13

      B0 = 6.8123E+03
      B1 = -5.1351E+01
      B2 = 1.1522E-01
      B3 = -3.0493E-05
      B4 = -1.0924E-07

* quantum yield = 1
      qy = 1.

      DO iw = 1, nw - 1

* Parameterization (JPL94)
* Range 260-350 nm; 200-400 K

         IF ((wl(iw) .GE. 260.) .AND. (wl(iw) .LT. 350.)) THEN

           lambda = wc(iw)
           sumA = ((((((A7*lambda + A6)*lambda + A5)*lambda + 
     >                  A4)*lambda +A3)*lambda + A2)*lambda + 
     >                  A1)*lambda + A0
           sumB = (((B4*lambda + B3)*lambda + B2)*lambda + 
     >               B1)*lambda + B0

           DO i = 1, nz
              t = MIN(MAX(tlev(i),200.),400.)            
              chi = 1./(1.+EXP(-1265./t))
              xs = (chi * sumA + (1.-chi)*sumB)*1E-21
              sq(j,i,iw) = xs*qy
           ENDDO
         ELSE
           DO i = 1, nz
              sq(j,i,iw) = h2o2yg(iw)*qy
           ENDDO
         ENDIF

      ENDDO

**************** CH2O photodissociatation

      j = j+1
      jlabel(j) = 'CH2O -> H + HCO' 

      j = j+1
      jlabel(j) = 'CH2O -> H2 + CO'

      DO iw = 1, nw - 1
         DO i = 1, nz
            t = Max(223.15,MIN(tlev(i),293.15))-273.15
            xs = Max(ch2oyg3(iw)+ch2oyg4(iw)*t,0.)
            sq(j-1,i,iw) = xs * ch2oyg1(iw)
         ENDDO
      ENDDO

* pressure and temmperature dependent for w > 330.
      DO iw = 1, nw - 1
         DO i = 1, nz
            IF ( (wc(iw) .GE. 330.) .AND. (ch2oyg2(iw) .GT. 0.) ) THEN
               phi1 = ch2oyg1(iw)
               phi2 = ch2oyg2(iw)
               phi20 = 1. - phi1
               ak300=((1./phi2)-(1./phi20))/2.54E+19
               akt=ak300*(1.+61.69*(1.-tlev(i)/300.)*(wc(iw)/329.-1.))
               qy = 1. / ( (1./phi20) + airlev(i)*akt)
            ELSE
               qy = ch2oyg2(iw)
            ENDIF
            qy = MAX(0.,qy)
            qy = MIN(1.,qy)
            t = Max(223.15,MIN(tlev(i),293.15))-273.15
            xs = Max(ch2oyg3(iw)+ch2oyg4(iw)*t,0.)
            sq(j,i,iw) = xs * qy
         ENDDO
      ENDDO

**************** CH3OOH photodissociation

* cross section from JPL 94 (identical to JPL92)

      j = j + 1
      jlabel(j) = 'CH3OOH -> CH3O + OH'

* quantum yield = 1

      qy = 1.
      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = ch3oohyg(iw)*qy
         ENDDO
      ENDDO

**************** CH3ONO2 photodissociation

* cross section from Calvert and  Pitts

      j = j + 1
      jlabel(j) = 'CH3ONO2 -> CH3O+NO2'


* quantum yield = 1

      qy = 1.
      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = ch3ono2yg(iw)*qy
         ENDDO
      ENDDO

**************** CH3CHO photodissociation
 

      
      j = j + 1
      jlabel(j) = 'CH3CHO -> CH3+CHO'
      DO iw = 1, nw - 1
         DO i = 1, nz
            IF (ch3choyg1(iw).NE.0.) THEN
               qy = 1./(1.+ (1./ch3choyg1(iw) -1.)*airlev(i)/2.465E19)
            ELSE
               qy = 0.
            ENDIF
            sq(j,i,iw) = ch3choyg(iw)*qy
         ENDDO
      ENDDO

       j = j + 1
      jlabel(j) = 'CH3CHO -> ii'
      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = ch3choyg(iw)*ch3choyg2(iw)
         ENDDO
      ENDDO


       j = j + 1
      jlabel(j) = 'CH3CHO -> iii'
      DO iw = 1, nw - 1
         DO i = 1, nz
            sq(j,i,iw) = ch3choyg(iw)*ch3choyg3(iw)
         ENDDO
      ENDDO

**************** CH3COCH3 photodissociation

* cross section from Calvert and  Pitts

      j = j + 1
      jlabel(j) = 'CH3COCH3 '
    
* quantum yield from Gardiner et al. 1984:

      DO iw = 1, nw - 1
         DO i = 1, nz
            qy = 0.0766 + 0.09415*EXP(-airlev(i)/3.222e18)
            sq(j,i,iw) = ch3coch3yg(iw)*qy
         ENDDO
      ENDDO

**************** PAN photodissociation

      j = j+1
      jlabel(j) = 'PAN + hv -> products'

* quantum yield
* yet unknown, but assumed to be 1.0 (Talukdar et al., 1995)

      qy = 1.0

      DO iw = 1, nw-1
        DO i = 1, nz
          xs = panyg(iw) * EXP(panyg2(iw)*(tlev(i)-298.))
          sq(j,i,iw) = qy * xs
        ENDDO
      ENDDO 

**************************************************************
************* CCl2O photodissociation

      j = j+1
      jlabel(j) = 'CCl2O + hv -> Products'



*** quantum yield unity (Calvert and Pitts)
      qy = 1.
      DO iw = 1, nw-1
        DO iz = 1, nz
           sq(j,iz,iw) = qy * ccl2oyg(iw)
        ENDDO
      ENDDO
      
**************************************************************
************* CCl4 photodissociation
      
      j = j+1
      jlabel(j) = 'CCl4 + hv -> Products'


*** quantum yield assumed to be unity
      qy = 1.
      DO iw = 1, nw-1
        DO iz = 1, nz
           sq(j,iz,iw) = qy * ccl4yg(iw)
        ENDDO
      ENDDO
      
**************************************************************
************* CClFO photodissociation

      j = j+1
      jlabel(j) = 'CClFO + hv -> Products'



*** quantum yield unity
      qy = 1.
      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(j,iz,iw) = qy * cclfoyg(iw)
        ENDDO
      ENDDO
      
**************************************************************
************* CF2O photodissociation

      j = j+1
      jlabel(j) = 'CF2O + hv -> Products'


*** quantum yield unity (Nolle et al.)
      qy = 1.
      DO iw = 1, nw-1
        DO iz = 1, nz
           sq(j,iz,iw) = qy * cf2oyg(iw)
        ENDDO
      ENDDO
      
**************************************************************
************* CF2ClCFCl2 (CFC-113) photodissociation

      j = j+1
      jlabel(j) = 'CF2ClCFCl2 (CFC-113) + hv -> Products'


*** quantum yield assumed to be unity
      qy = 1.

      DO iz = 1, nz
        t = MAX(210.,MIN(tlev(iz),295.))
        slope = (t-210.)/(295.-210.)
        DO iw = 1, nw-1
            sq(j,iz,iw) = qy * (cfc113yg2(iw) + 
     &                    slope*(cfc113yg1(iw)-cfc113yg2(iw)))
        ENDDO
      ENDDO
      
**************************************************************
************* CF2ClCF2Cl (CFC-114) photodissociation

      j = j+1
      jlabel(j) = 'CF2ClCF2Cl (CFC-114) + hv -> Products'



*** quantum yield assumed to be unity
      qy = 1.

      DO iz = 1, nz
        t = MAX(210.,MIN(tlev(iz),295.))
        slope = (t-210.)/(295.-210.)
        DO iw = 1, nw-1
            sq(j,iz,iw) = qy * (cfc114yg2(iw) + 
     &                    slope*(cfc114yg1(iw)-cfc114yg2(iw)))
        ENDDO
      ENDDO

**************************************************************
************* CF3CF2Cl (CFC-115) photodissociation
      
      j = j+1
      jlabel(j) = 'CF3CF2Cl (CFC-115) + hv -> Products'


**** quantum yield assumed to be unity
      qy = 1.

      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(j,iz,iw) = qy * cfc115yg(iw)
        ENDDO
      ENDDO

      
**************************************************************
************* CCl3F (CFC-11) photodissociation
      
      j = j+1
      jlabel(j) = 'CCl3F (CFC-11) + hv -> Products'


**** quantum yield assumed to be unity
      qy = 1.

      DO iz = 1, nz
        t = 1E-04 * (tlev(iz)-298.)
        DO iw = 1, nw-1
          sq(j,iz,iw) = qy * cfc11yg(iw) * EXP((wc(iw)-184.9) * t)
        ENDDO
      ENDDO

**************************************************************
************* CCl2F2 (CFC-12) photodissociation
      
      j = j+1
      jlabel(j) = 'CCl2F2 (CFC-12) + hv -> Products'



**** quantum yield assumed to be unity
      qy = 1.

      DO iz = 1, nz
        t = 1E-04 * (tlev(iz)-298.) 
        DO iw = 1, nw-1
          sq(j,iz,iw) = qy * cfc12yg(iw) * EXP((wc(iw)-184.9) * t)
        ENDDO
      ENDDO

**************************************************************
************* CH3Br photodissociation
      
      j = j+1
      jlabel(j) = 'CH3Br + hv -> Products'
     
**** quantum yield assumed to be unity
      qy = 1.

      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(j,iz,iw) = qy * ch3bryg(iw)
        ENDDO
      ENDDO

**************************************************************
************* CH3CCl3 photodissociation
      
      j = j+1
      jlabel(j) = 'CH3CCl3 + hv -> Products'


**** quantum yield assumed to be unity
      qy = 1.

      DO iz = 1, nz
        t = MIN(295.,MAX(tlev(iz),210.))
        IF (t .LE. 250.) THEN
          slope = (t-210.)/(250.-210.)
          DO iw = 1, nw-1
            sq(j,iz,iw) = qy * (ch3ccl3yg3(iw) + 
     &                    slope*(ch3ccl3yg2(iw)-ch3ccl3yg3(iw)))
          ENDDO
        ELSE
          slope = (t-250.)/(295.-250.)
          DO iw = 1, nw-1
            sq(j,iz,iw) = qy * (ch3ccl3yg2(iw) + 
     &                    slope*(ch3ccl3yg1(iw)-ch3ccl3yg2(iw)))
          ENDDO
        ENDIF
      ENDDO

**************************************************************
************* CH3Cl photodissociation

      j = j+1
      jlabel(j) = 'CH3Cl + hv -> Products'



**** quantum yield assumed to be unity
      qy = 1.

      DO iz = 1, nz
        t = MAX(255.,MIN(tlev(iz),296.))
        IF (t .LE. 279.) THEN
          slope = (t-255.)/(279.-255.)
          DO iw = 1, nw-1
            sq(j,iz,iw) = qy * (ch3clyg3(iw)+
     &                    slope*(ch3clyg2(iw)-ch3clyg3(iw)))
          ENDDO
        ELSE
          slope = (t-279.)/(296.-279.)
          DO iw = 1, nw-1
            sq(j,iz,iw) = qy * (ch3clyg2(iw)+
     &                    slope*(ch3clyg1(iw)-ch3clyg2(iw)))
          ENDDO
        ENDIF
      ENDDO

**************************************************************
************* ClOO photodissociation

      j = j+1
      jlabel(j) = 'ClOO + hv -> Products'

**** quantum yield assumed to be unity
      qy = 1.

      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(j,iz,iw) = qy * clooyg(iw)
        ENDDO
      ENDDO

**************************************************************
************* CF3CHCl2 (HCFC-123) photodissociation
      
      j = j+1
      jlabel(j) = 'CF3CHCl2 (HCFC-123) + hv -> Products'

      LBar = 206.214
**** quantum yield assumed to be unity

      qy = 1. 

      DO iw = 1, nw-1
        lambda = wc(iw)
        IF (lambda .GE. 190. .AND. lambda .LE. 230.) THEN
          DO iz = 1, nz
             t = MIN(295.,MAX(tlev(i),203.))-hcfc123TBar
             sum = 0.
             DO i = 1, 4
                sum = (hcfc123coeff(i,1)+t*(hcfc123coeff(i,2)+
     >                t*hcfc123coeff(i,3)))*(lambda-LBar)**(i-1) + sum
             ENDDO 
             sq(j,iz,iw) = qy * EXP(sum)
          ENDDO
        ELSE
          DO iz = 1, nz
            sq(j,iz,iw) = 0.
          ENDDO
        ENDIF
      ENDDO

**************************************************************
************* CF3CHFCl (HCFC-124) photodissociation
      
      j = j+1
      jlabel(j) = 'CF3CHFCl (HCFC-124) + hv -> Products'




      LBar = 206.214

**** quantum yield assumed to be unity

      qy = 1. 

      DO iw = 1, nw-1
        lambda = wc(iw)
        IF (lambda .GE. 190. .AND. lambda .LE. 230.) THEN
          DO iz = 1, nz
             t = MIN(295.,MAX(tlev(i),203.))-hcfc124TBar
             sum = 0.
             DO i = 1, 4
                sum = (hcfc124coeff(i,1)+t*(hcfc124coeff(i,2)+
     >                t*hcfc124coeff(i,3)))*(lambda-LBar)**(i-1) + sum
             ENDDO
             sq(j,iz,iw) = qy * EXP(sum)
          ENDDO
        ELSE
          DO iz = 1, nz
            sq(j,iz,iw) = 0.
          ENDDO
        ENDIF
      ENDDO
      
**************************************************************
************* CH3CFCl2 (HCFC-141b) photodissociation

      j = j+1
      jlabel(j) = 'CH3CFCl2 (HCFC-141b) + hv -> Products'



**** quantum yield assumed to be unity
      qy = 1.

      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(j,iz,iw) = qy * hcfc141byg(iw)
        ENDDO
      ENDDO
      
**************************************************************
************* CH3CF2Cl (HCFC-142b) photodissociation

      j = j+1
      jlabel(j) = 'CH3CF2Cl (HCFC-142b) + hv -> Products'

      LBar = 206.214

**** quantum yield assumed to be unity

      qy = 1.

      DO iw = 1, nw-1
        lambda = wc(iw)
        IF (lambda .GE. 190. .AND. lambda .LE. 230.) THEN
          DO iz = 1, nz
             t = MIN(295.,MAX(tlev(i),203.))-hcfc142bTBar
             sum = 0.
             DO i = 1, 4
                sum = (hcfc142bcoeff(i,1)+t*(hcfc142bcoeff(i,2)+
     >                t*hcfc142bcoeff(i,3)))*(lambda-LBar)**(i-1) + sum
             ENDDO
             sq(j,iz,iw) = qy * EXP(sum)
          ENDDO
        ELSE
          DO iz = 1, nz
            sq(j,iz,iw) = 0.
          ENDDO
        ENDIF
      ENDDO
   
**************************************************************
************* CF3CF2CHCl2 (HCFC-225ca) photodissociation
       
      j = j+1
      jlabel(j) = 'CF3CF2CHCl2 (HCFC-225ca) + hv -> Products'



**** quantum yield assumed to be unity
      qy = 1.

      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(j,iz,iw) = qy * hcfc225cayg(iw)
        ENDDO
      ENDDO
      
**************************************************************
************* CF2ClCF2CHFCl (HCFC-225cb) photodissociation

      j = j+1
      jlabel(j) = 'CF2ClCF2CHFCl (HCFC-225cb) + hv -> Products'



**** quantum yield assumed to be unity
      qy = 1.

      DO iw = 1, nw-1
        DO iz = 1, nz
          sq(j,iz,iw) = qy * hcfc225cbyg(iw)
        ENDDO
      ENDDO
      
**************************************************************
************* CHClF2 (HCFC-22) photodissociation
       
      j = j+1
      jlabel(j) = 'CHClF2 (HCFC-22) + hv -> Products'



**** quantum yield assumed to be unity
      qy = 1.

      DO iz = 1, nz
         t = MIN(295.,MAX(tlev(iz),210.))
         IF (t .LE. 230.) THEN
            slope = (t-210.)/(230.-210.)
            DO iw = 1, nw-1
              sq(j,iz,iw) = qy * 
     &            (hcfc22yg5(iw)+slope*(hcfc22yg4(iw)-hcfc22yg5(iw)))
            ENDDO
         ELSEIF (t .LE. 250.) THEN
            slope = (t-230.)/(250.-230.)
            DO iw = 1, nw-1
              sq(j,iz,iw) = qy * 
     &            (hcfc22yg4(iw)+slope*(hcfc22yg3(iw)-hcfc22yg4(iw)))
            ENDDO
         ELSEIF (t .LE. 270.) THEN
            slope = (t-250.)/(270.-250.)
            DO iw = 1, nw-1
              sq(j,iz,iw) = qy * 
     &            (hcfc22yg3(iw)+slope*(hcfc22yg2(iw)-hcfc22yg3(iw)))
            ENDDO
         ELSE
            slope = (t-270.)/(295.-270.)
            DO iw = 1, nw-1
              sq(j,iz,iw) = qy * 
     &            (hcfc22yg2(iw)+slope*(hcfc22yg1(iw)-hcfc22yg2(iw)))
            ENDDO
         ENDIF
      ENDDO

**************************************************************
************* HO2 photodissociation

      j = j+1
      jlabel(j) = 'HO2 + hv -> OH + O'



**** quantum yield:  absolute quantum yield has not been reported yet, but
****                 Lee measured a quantum yield for O(1D) production at 248
****                 nm that was 15 time larger than at 193 nm
**** here:  a quantum yield of unity is assumed at 248 nm and beyond, for
****        shorter wavelengths a linear decrease with lambda is assumed

      DO iw = 1, nw-1
         IF (wc(iw) .GE. 248.) THEN
            qy = 1.
         ELSE
            qy = 1./15. + (wc(iw)-193.)*(14./15.)/(248.-193.)
            qy = MAX(qy,0.)
         ENDIF
         DO iz = 1, nz
           sq(j,iz,iw) = qy * ho2yg(iw)
         ENDDO
      ENDDO

**************************************************************
************* CF2Br2 (Halon-1202) photodissociation
      
      j = j+1
      jlabel(j) = 'CF2Br2 (Halon-1202) + hv -> Products'



**** quantum yield unity (Molina and Molina)
      qy = 1.
     
      DO iw = 1, nw-1
        DO iz = 1, nz
           sq(j,iz,iw) = qy * cf2br2yg(iw)
        ENDDO
      ENDDO

**************************************************************
************* CF2BrCl (Halon-1211) photodissociation

      j = j+1
      jlabel(j) = 'CF2BrCl (Halon-1211) + hv -> Products'



**** quantum yield assumed to be unity
      qy = 1.
     
      DO iw = 1, nw-1
        DO iz = 1, nz
           sq(j,iz,iw) = qy * cf2brclyg(iw)
        ENDDO
      ENDDO

**************************************************************
************* CF3Br (Halon-1301) photodissociation

      j = j+1
      jlabel(j) = 'CF3Br (Halon-1301) + hv -> Products'

**** quantum yield assumed to be unity
      qy = 1.
     
      DO iw = 1, nw-1
        DO iz = 1, nz
           sq(j,iz,iw) = qy * cf3bryg(iw)
        ENDDO
      ENDDO

**************************************************************
************* CF2BrCF2Br (Halon-2402) photodissociation

      j = j+1
      jlabel(j) = 'CF2BrCF2Br (Halon-2402) + hv -> Products'


**** quantum yield assumed to be unity
      qy = 1.
     
      DO iw = 1, nw-1
        DO iz = 1, nz
           sq(j,iz,iw) = qy * cf2brx2yg(iw)
        ENDDO
      ENDDO

**************************************************************
************* N2O photodissociation

      j = j+1
      jlabel(j) = 'N2O + hv -> N2 + O(1D)'

**** cross sections according to JPL94 recommendation
**** see file DATAJ1/ABS/N2O_jpl94.abs for detail

      A0 = 68.21023                
      A1 = -4.071805               
      A2 = 4.301146E-02            
      A3 = -1.777846E-04           
      A4 = 2.520672E-07

      B0 = 123.4014
      B1 = -2.116255
      B2 = 1.111572E-02
      B3 = -1.881058E-05

**** quantum yield of N(4s) and NO(2Pi) is less than 1% (Greenblatt and
**** Ravishankara), so quantum yield of O(1D) is assumed to be unity
      qy = 1.

      DO iw = 1, nw-1
         lambda = wc(iw)   
         IF (lambda .GE. 173. .AND. lambda .LE. 240.) THEN
           DO iz = 1, nz
             t = MAX(194.,MIN(tlev(iz),320.))
             A = (((A4*lambda+A3)*lambda+A2)*lambda+A1)*lambda+A0
             B = (((B3*lambda+B2)*lambda+B1)*lambda+B0)
             B = (t-300.)*EXP(B)
             sq(j,iz,iw) = qy * EXP(A+B)
           ENDDO
         ELSE
           DO iz = 1, nz
             sq(j,iz,iw) = 0.
           ENDDO 
         ENDIF
      ENDDO




****************************************************************
****************************************************************

      IF (j .GT. kj) STOP '1002'
      RETURN
      END
