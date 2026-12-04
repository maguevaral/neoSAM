C @(#)teeq.F	1.3 /export/disk4/urm/src/aqm/aero/SCCS/s.teeq.F 08/19/98 11:34:08
C
C=======================================================================
C
C *** UAM-AERO CODE
C *** BLOCK DATA TEEQBLK
C 
C=======================================================================
C
      BLOCK DATA TEEQBLK
      INCLUDE 'teeq.inc'                       ! UAM-AERO declarations
C
C *** AEROSOL EQUILIBRIUM DEBUG PARAMETERS ******************************
C
      DATA ICLDB(1)/38/, JCLDB(1)/19/, STNAME(1)/'rivr'/ ! RIVERSIDE
      DATA ICLDB(2)/33/, JCLDB(2)/22/, STNAME(2)/'clar'/ ! CLAREMONT
      DATA ICLDB(3)/23/, JCLDB(3)/21/, STNAME(3)/'cela'/ ! CENTRAL LA
      DATA ICLDB(4)/25/, JCLDB(4)/16/, STNAME(4)/'lbcc'/ ! LONG BEACH
      DATA ICLDB(5)/29/, JCLDB(5)/22/, STNAME(5)/'azus'/ ! AZUSA
      DATA ICLDB(6)/21/, JCLDB(6)/18/, STNAME(6)/'hawt'/ ! HAWTHORNE
      DATA ICLDB(7)/29/, JCLDB(7)/16/, STNAME(7)/'anah'/ ! ANAH
      DATA ICLDB(8)/10/, JCLDB(8)/10/, STNAME(8)/'ocen'/ ! OCEAN
      DATA OLDTIME /KSTNUM*-1.0/, KCLDB/KSTNUM*1/
C
      DATA CLKISO, TIMISO1, TIMISO2 /3*0.0/, RSTCLK /.FALSE./
C
C *** END OF BLOCK DATA TEEQBLK *****************************************
C
      END      



C=======================================================================
C
C *** UAM-AERO CODE
C *** SUBROUTINE TEEQ
C *** THIS SUBROUTINE CALCULATES THE AEROSOL EQUILIBRIUM CONCENTRATIONS.
C     INORGANICS EQUILIBRIUM IS CALCULATED BY ISORROPIA+
C 
C *** THERE IS ALSO PROVISION FOR A DEBUG FILE.
C --- There is no more such a provision, see original version.
C=======================================================================
C
      SUBROUTINE TEEQ (ISULF,INH3,INO3,IHCL,IORGG,GAS,AERO,TEMPI,RHI,
     &                 VP,NASPEC,NGTOTAL,IVEQ)
C
C 'isrpia.inc' declares IMPLICIT DOUBLE PRECISION (A-H, O-Z)
C
      INCLUDE 'isrpia.inc'       ! ISORROPIA declarations
      INCLUDE 'teeq.inc'         ! UAM-AERO declarations
C
      DIMENSION CONC(5), GASX(3)
c      DOUBLE PRECISION LMASS, SMASS
      DOUBLE PRECISION RHI, TEMPI
      REAL GAS(NGMAX), AERO(NASPEC), VP(1)
      DIMENSION AERLIQ(12),AERSLD(9),CNTRL(2),OTHER(6)
c      CHARACTER SCASE*15      ! allready declared in isrpia.inc.
      INTEGER ISULF,INH3,INO3,IHCL,IORGG
C
c      REAL SECOND
c      EXTERNAL SECOND
C
C =======================================================================
C *** INORGANICS EQUILIBRIUM ********************************************
C =======================================================================
C

      RT      = R*TEMPI          ! R defined in ISORROPIA+ COMMON block
      CONC(1) = (AERO(KAENA )/WMW(1)                )*1.D-6
      CONC(2) = (AERO(KAESO4)/WMW(2) + GAS(ISULF)/RT)*1.D-6
      CONC(3) = (AERO(KAENH4)/WMW(3) + GAS(INH3)/RT)*1.D-6
      CONC(4) = (AERO(KAENO3)/WMW(4) + GAS(INO3)/RT)*1.D-6
      CONC(5) = (AERO(KAECL )/WMW(5) + GAS(IHCL )/RT)*1.D-6
C
C *** CALL ISORROPIA+ ***************************************************
C
c      CLKISO = SECOND (0.0)
C
C      IPROBI = 0                 ! 1=Reverse prob, 0=Foreward prob
      CNTRL(1) = 0          	  ! 0=FORWARD PROBLEM, 1=REVERSE PROBLEM
      CNTRL(2) = 0  	 	  ! 0=SOLID+LIQUID AEROSOL, 1=METASTABLE
C
C      CALL ISRPIA (CONC, DBLE(RHI), DBLE(TEMPI), IPROBI)
c      CALL ISOPLUS (CONC, RHI, TEMPI, IPROBI, 
c     &                    GAS, AERLIQ, AERSLD, DRYI   )
      CALL ISOROPIA (CONC, RHI, TEMPI,  CNTRL, 
     &               W,  GASX, AERLIQ, AERSLD, SCASE, OTHER)
C
C
CCC      WRITE(*,*)' TIMISO1, CLKISO=', TIMISO1, CLKISO
c      DTIMI   = SECOND (0.0) - CLKISO
CCC      WRITE(*,*)' DTIMI=', DTIMI
c      TIMISO1 = TIMISO1 + DTIMI
C
c *** CALCULATE TOTAL GAS STUFF [PPM] ***********************************
C
      GAS(ISULF)   = 0.0                  ! --*mj*--
      GAS(INH3 )   = sngl(GNH3 *RT*1.0E6) ! sngl(a) intr. fct: conversion
      GAS(INO3 )   = sngl(GHNO3*RT*1.0E6) ! from real*8 to real*4
      GAS(IHCL )   = sngl(GHCL *RT*1.0E6)
C
C *** CALCULATE TOTAL AEROSOL STUFF [UG/M3] *****************************
C
      AERO(KAESO4) = sngl(aerliq(5)*WMW(2)*1.E6)
      AERO(KAENH4) = sngl(aerliq(3)*WMW(3)*1.E6)
      AERO(KAENO3) = sngl(aerliq(7)*WMW(4)*1.E6)
      AERO(KAECL ) = sngl(aerliq(4)*WMW(5)*1.E6)
      AERO(KAEWAT) = sngl(aerliq(8)*18*1.e6)
      aero(kaeh  ) = sngl(aerliq(1)*1*1.e6)
      aero(kaena ) = sngl(aerliq(2)*wmw(1)*1.e6)
C
C =======================================================================
C *** ORGANICS EQUILIBRIUM **********************************************
C =======================================================================
C
C NOTE:
C THE VAPOR PRESSURES OF THE SECONDARY ORGANICS IN THE PRESENT VERSION
C DO NOT CHANGE WITH TEMPERATURE.
C CALCULATION OF THE ORGANIC'S EQUILIBRIUM ASSUMING THAT EVERYTHING OVER
C THE VAPOR PRESSURE CONDENSES TO THE AEROSOL PHASE.
C
      GASEQ = GAS(IORGG)                                  ! in ug/m3
      IF (GASEQ .GE. VP(1)) THEN
         AERO(KAEO) = AERO(KAEO) + (GASEQ - VP(1))      ! condensation
         GAS (IORGG) = VP(1)
      ELSE
         VPMIN = VP(1) - GASEQ  
         IF (AERO(KAEO) .GE. VPMIN) THEN
            AERO(KAEO) = AERO(KAEO) - VPMIN     ! partial evaporation
            GAS (IORGG) = VP(1)
          ELSE
            AERO(KAEO) = 0.
            GAS (IORGG) = (GASEQ + AERO(KAEO))   ! complete evaporation
          ENDIF
      ENDIF
C
C =======================================================================
C *** DEBUG DUMP ********************************************************
C =======================================================================
C
C -- See original version. --
C
C *** END OF SUBROUTINE TEEQ ********************************************
C
      END
