C @(#)chdata.cmd	1.1 /export/disk4/urm/src/aqm/aero/SCCS/s.chdata.cmd 05/22/98 12:55:49
C
C     CHDATA INCLUDE FILE
C---------------------------------------------------------------------
C
C     *** /CHDATA/ CONTAINS SPECIES INDICES, NAMES, AND COEFFICIENTS
C     REQUIRED BY THE SAPRC-90 MECHANISM FOR SARMAP MODEL (PRELIMI
C
      COMMON /CHDATA/ KHNO3 , KHONO , KHNO4 , KCO   , KH2O2 , KXOOH ,
     &                KPAN  , KPPN  , KHCHO , KCCHO , KRCHO , KMEK  ,
     &                KRNO3 , KMGLY , KAFG2 , KSO2  , KETHE , KOLE1 ,
     &                KOLE2 , KOLE3 , KOLE4 , KALK1 , KALK2 , KARO1 ,
     &                KARO2 , KXC   , KCOC  , KFACD , KAACD , KHSO4 ,
     &                KHCL  , KNH3  , KO3   , KNO   , KNO2  , KNO3  ,
     &                KN2O5 , KHO2  , KRO2  , KCCO3 , KPCO3 , KOH   ,
     &                KCRES , 
     &                KPNA1,KPNA2,KPNA3,MSPINTG(10,NSMAX),
     &                MSPINT(10,MXSPEC)
C
      COMMON /DEPINDEX/ KDHNO3 , KDHONO , KDHNO4 , KDH2O2 , KDXOOH ,
     &                  KDPAN  , KDPPN  , KDHCHO , KDCCHO , KDRCHO ,
     &                  KDRNO3 , KDMGLY , KDSO2  , KDFACD , KDAACD ,
     &                  KDHCL  , KDNH3  , KDO3   , KDNO   , KDNO2  ,
     &                  KDCRES 
C
      DIMENSION KINT(NSMAX), KDINDEX(MXDEP)
C
      EQUIVALENCE (KINT,KHNO3)
C
      EQUIVALENCE (KDINDEX,KDHNO3)
