C @(#)teeq.inc	1.2 /export/disk4/urm/src/aqm/aero/SCCS/s.teeq.inc 07/01/98 11:46:23
C
C
C =======================================================================
C *** PARAMETERS FROM PARAM.INC *****************************************
C =======================================================================
C
c declare maximum array sizes
c
      parameter (ngmax    = 76) ! maximum number of gas-phase species
      parameter (namax    = 10) ! maximum number of aersol components
      parameter (nsectmax = 5)  ! maximum number of total sections =
                                            !   nsect + ndrop
      parameter (ngspec  = 5)   ! number of condensible gas-phase species
c
c condensible gas-phase components in local arrays
c
      parameter (ngca =  1) 	! ammonia
      parameter (ngcn =  2) 	! nitric acid
      parameter (ngcc =  3) 	! hydrochloric acid
      parameter (ngc4 =  4) 	! gas-phase sulfate
      parameter (ngco =  5) 	! gas-phase organics
      parameter (ngcspec = ngspec) 	! alternative name
c
c total number of gas phase species so we know where the aerosol starts
c
c parameter (ngtotal) assigned in subroutine chread
cmj (in chparm.cmd ngtotal=nsmax)
c parameter (naspec ) assigned in nsect.inc
c
c aerosol species addresses
c
c
      parameter (kaena  = 1)	! sodium
      parameter (kaeh   = 2)	! hydrogen
      parameter (kaenh4 = 3)	! ammonium
      parameter (kaeno3 = 4)	! nitrate
      parameter (kaecl  = 5)	! chloride
      parameter (kaeso4 = 6)	! sulfate
      parameter (kaewat = 7)	! water
      parameter (kaeec  = 8)	! elemental carbon
      parameter (kaeo   = 9)	! organic carbon
      parameter (kaecr  = 10)	! crustal
      parameter (norg   = 1)  ! # of condensible organics
c
c array addresses
c
      CHARACTER*10 gaspecnm(ngspec)
      integer nmgaspec(10,ngspec)
      common /gasaddrs/ nga, ngn, ngc, ng4, ngo, kgso4, kgnh3,
     &  kgno3, kgcl, kga1, nmgaspec, gaspecnm
      equivalence (ngindex,nga)
C
C =======================================================================
C *** PARAMETERS FROM CONTROL.CMD ***************************************
C =======================================================================
C
      logical printbug, aerobug, bugcell, bugcell1
      real    tbug,     ctime
c
      common /cellinfo/ icell0, jcell0, kcell0,   ctime,   icbug, jcbug,
     &                  kcbug,  tbug,   printbug, aerobug, bugcell,
     &                  bugcell1
C
C =======================================================================
C *** AEROSOL EQUILIBRIUM DEBUG PARAMETERS ******************************
C =======================================================================
C
      PARAMETER (KSTNUM= 8)                           ! NUMBER OF STATIONS
      PARAMETER (IOIS  = 253, IOSQ = 254, IOTIM=255)  ! DEBUG UNITS
C
      CHARACTER*4 STNAME
      REAL OLDTIME, NEWTIME, CLKISO, TIMISO1, TIMISO2
      LOGICAL RSTCLK
      COMMON /TEEQCMN/ OLDTIME(KSTNUM), NEWTIME,       ICLDB(KSTNUM),
     &                 JCLDB(KSTNUM),   KCLDB(KSTNUM), STNAME(KSTNUM),
     &                 RSTCLK,          CLKISO,        TIMISO1,
     &                 TIMISO2
