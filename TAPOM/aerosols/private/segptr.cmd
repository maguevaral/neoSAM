C @(#)segptr.cmd	1.1 /export/disk4/urm/src/aqm/aero/SCCS/s.segptr.cmd 05/22/98 12:59:06
C
C     COMDECK.SEGPTR
C---------------------------------------------------------------------------
c     --- modified for jjtempe, jjtempm, jjh2o, jjh2oe, jjh2om
c     --- modified for jjlwc
C
C     *** /SEGPTR/ CONTAINS POINTERS TO SEGMENT TABLE ENTRIES
C                  EACH POINTER IS AN INDEX WITHIN THE TABLE
C                  (I.E., =1 POINTS TO FIRST ENTRY)
C
C         THE POINTER VALUES ARE ASSIGNED BY -STABAL-
C         THE VALUES OF THE ENTRIES ARE SET IN -BTABAL-,
C         -SCRAL-, -SETUP-, -ALLOC-, RESWND-
C
C              SEE /SEGTAB/ FOR DEFINITION OF ENTRIES
C
      COMMON /SEGPTR/ NSEGPT,
     $  JIORGX, JIORGY, JNOX  , JNOY  ,
     $  JNPMAX, JNOPTS, JNXY  , JNXYZ , JNXYZS, JNXYS ,
     $  JNBON , JJSBON, JNCON , JJSCON,
     $  JNCUM , JJSCUM, JNSCR , JJSSCR,
     $  JZREF , JWXMAX, JWYMAX,
     $  JWAVW , JWAVE , JWAVS , JWAVN ,
     $  JDTMAX, JDT   , JNDT  , JISEQ ,
     $  JLEXW , JLEXE , JLEXS , JLEXN ,
     $  JJINDW, JJINDE, JJINDS, JJINDN,
     $  JJBCW , JJBCE , JJBCS , JJBCN ,
     $  JJCTOP, JJCUM , JJCUMV,
     $  JJDBD , JJDBE , JJDB1 , JJDB2 ,
     $  JJTOPD, JJTOPE, JJTOP1, JJTOP2,
     $  JJWX  , JJWY  , 
     $  JJTEMP, JJTEMPE, JJTEMPM,
     $  JJH2O , JJH2OE, JJH2OM, JJFOG, jjfoge,
     $  JJRUF , JJVEG , JJQT  , JJQR  , JJCARM,
     $  JJIJPS, JJKPTS, JJQPTS,
     $  JJCONC, JJCVAR, JJLWC
C
      DIMENSION  JPTR(73)
      EQUIVALENCE (JPTR, JIORGX)
