C @(#)cntrol.cmd	1.1 /export/disk4/urm/src/aqm/aero/SCCS/s.cntrol.cmd 05/22/98 12:56:15
C
C     COMDECK.CNTROL 
C------------------------------------------------------------------------ 
C 
C     *** /CNTROL/ CONTAINS MANY CONTROL PARAMETERS OF GLOBAL INTEREST 
C 
C--DIMENSIONS AND REGION DESCRIPTORS USED A LOT 
C 
      COMMON /CNTROL/ NOZ   , NOZP1 , NOZM1 , NOSEG , NORS  , 
     $                NCOEF , 
     $                KBEG  , KBUP  , 
     $                DELTAX, DELTAY, DZSURF 
C 
C--LOGICAL CONTROL FLAGS 
C 
      COMMON /CNTROL/ LCHEM , LANYPH, LANYTD, LANYSI, LANYSB, 
     $                LPHFAC, LREST , LSINK , LPTS  , LRWY  , 
     $                LTEMP , LTERR , LCVAR 
C 
      LOGICAL LCHEM , LANYPH, LANYTD, LANYSI, LANYSB, 
     $        LPHFAC, LREST , LSINK , LPTS  , LRWY  , 
     $        LTEMP , LTERR , LCVAR 
C 
C--TIME CONTROLS 
C 
      COMMON /CNTROL/ NDATE , TTIME , NDLAST, TTLAST, 
     $                TSLIN , NSTEPS, TSLICE, 
     $                TIAVE , TAVE1 , TAVE  , 
     $                TIINST, TINST1, TINST 
C 
C--INTEGRATION CONTROLS AND HANDY VARIABLES 
C 
      COMMON /CNTROL/ RELERR, ABSERR, DTMIN , 
     $                XKXY  , IPSPTR, LPSNOW, 
     $                DELTXY, DELTZ3, 
     $                DEFRUF, DEFVEG, 
     $                FRDARK, 
     $                ELAPSO, 
     $                EL    , USTAR , DIFRES, ALOWLMT 
C 
      LOGICAL  LPSNOW 
C 
C--TRACE AND INTERNAL FILE UNIT NUMBERS 
C 
      COMMON /CNTROL/ NUTRC , NUII  , 
     $                NUBONR, NUBONW, NUCONR, NUCONW, 
     $                NUCUMR, NUCUMW, NUSEGR, NUSEGW 
C 
C--TRACE OPTIONS AND CURRENT LOCATION INDICATORS 
C 
      COMMON /CNTROL/ IISEG, ISTEP, ICELL, JCELL, KCELL, LCELL, 
     $                IPRINT(4) 
C 
C--DESCRIPTIVE STUFF 
C 
      COMMON /CNTROL/ MRUNID(60),     XUTM  , YUTM  , NZONE , 
     $                XORG  , YORG  , NOXG  , NOYG  , NOZG  , 
     $                NVLOW , NVUP  , DZMINL, DZMINU, NDTREF
c    Naresh: NDTREF added to previous line (06/22/95)
C 
C         MRUNID    A  RUN ID 
C         XUTM      R  REFERENCE ORIGIN 
C         YUTM      R  REFERENCE ORIGIN 
C 
      logical DoAero, olddep, Wesely, callaero, printbug, aerobug,
     1	bugcell, bugcell1
      common /runflags/DoAero,olddep,Wesely,callaero,itaero,ntaero,
     1	nadvec,ivereq
      common/cellinfo/icell0,jcell0,kcell0,ctime,
     1	icbug,jcbug,kcbug,tbug, printbug, aerobug, bugcell, bugcell1
