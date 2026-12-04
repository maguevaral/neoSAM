C @(#)filcon.cmd	1.1 /export/disk4/urm/src/aqm/aero/SCCS/s.filcon.cmd 05/22/98 12:57:07
C
C     COMDECK.FILCON 
C----------------------------------------------------------------------- 
C 
C     *** /FILCON/ CONTAINS ALL FILE CONTROL VARIABLES 
c
c     --- modified for tbtmp, tetmp, tbh2o, teh2o
C 
      Parameter (mxspc=140) 
c 
      COMMON /FILCON/ NSPMAX, NAM(10), NID(60), MSPNAM(10,mxspc), 
     $ NUAQ  , NAMAQ (10), NBDAQ , BTAQ  , NEDAQ , ETAQ  , 
     $   NSAQ  , NSIAQ (mxspc), 
     $ NUBDY , NAMBDY(10), NBDBDY, BTBDY , NEDBDY, ETBDY , 
     $   NFRBDY, 
     $   NSBDY , NSIBDY(mxspc), 
     $ NUCHP , NAMCHP(10), 
     $ NUDB  , NAMDB (10), NBDDB , BTDB  , NEDDB , ETDB  , 
     $   NFRDB , TBDB  , TDDB  , 
     $ NUEM  , NAMEM (10), NBDEM , BTEM  , NEDEM , ETEM  , 
     $   NFREM , 
     $   NSEM  , NSIEM (mxspc) 
C 
      COMMON /FILCON/ 
     $ NUMET , NAMMET(10), NBDMET, BTMET , NEDMET, ETMET , 
     $   NFRMET, 
     $ NUPTS , NAMPTS(10), NBDPTS, BTPTS , NEDPTS, ETPTS , 
     $   NFRPTS, 
     $   NSPTS , NSIPTS(mxspc), 
     $ NUTOP , NAMTOP(10), NBDTOP, BTTOP , NEDTOP, ETTOP , 
     $   NFRTOP, TBTOP , TDTOP , 
     $ NURWY , NAMRWY(10), NBDRWY, BTRWY , NEDRWY, ETRWY , 
     $   NFRRWY, 
     $   NSRWY , NSIRWY(mxspc), 
     $ NUAV  , NAMAV (10) 
C 
      COMMON /FILCON/ 
     $ NUCTL , NAMCTL(10), 
     $ NUCON , NAMCON(10), 
     $ NUTMP , NAMTMP(10), NBDTMP, BTTMP , NEDTMP, ETTMP , 
     $   NFRTMP, tbtmp, tetmp,
     $ NUTER , NAMTER(10), 
     $ NUH2O , NAMH2O(10), NBDH2O, BTH2O , NEDH2O, ETH2O ,
     $   NFRH2O, tbh2o, teh2o,
     $ NUFOG , NAMFOG(10), NBDFOG, BTFOG , NEDFOG, ETFOG ,
     $   NFRFOG, TBFOG, TEFOG,
     $ NUCT  , NAMCT (10), NBDCT , BTCT  , NEDCT , ETCT  , 
     $   NFRCT , 
     $   NSCT  , NSICT (mxspc), 
     $ NUWND , NAMWND(10), NBDWND, BTWND , NEDWND, ETWND , 
     $   NFRWND, 
     $ NUVAR , NAMVAR(10) ,
     $ nudep , namdep(10) , nulu , nugdp , nucol , nuaer ,
     $ nubox , nulsd      , nurat
C 
       character*80 mtnam, ctlnam, chpnam, aqnam , bdynam,
     $      dbnam , emnam , ptsnam, tmpnam, fognam, ctnam , 
     $      topnam, ternam, wndnam, h2onam, lunam,  trcnam,
     $      avnam , connam, depnam, gdpnam, colnam, aernam,
     $      boxnam, lsdnam, ratnam

       common /filpth/ mtnam , ctlnam, chpnam, aqnam , bdynam,
     $         dbnam , emnam , ptsnam, tmpnam, fognam, ctnam , 
     $         topnam, ternam, wndnam, h2onam, lunam,  trcnam,
     $         avnam , connam, depnam, gdpnam, colnam, aernam,
     $         boxnam, lsdnam, ratnam
