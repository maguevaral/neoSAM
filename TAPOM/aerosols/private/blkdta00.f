C @(#)blkdta00.F	1.2 /export/disk4/urm/src/aqm/aero/SCCS/s.blkdta00.F 06/14/98 14:05:04
C
      BLOCK DATA AEROSOL
C
c
c     Modified by: Sonoma Technology, Inc.
c
c   --- nsegpt increased from 65 to 70 to accomdate jjtempe,
c       jjh2o, and jjh2oe in new version of segptr.cmd
c
c   --- nsegpt increased from 70 to 72 to accomdate jjfog and
c       jjfoge in latest version of segptr.cmd
c
C   LOAD DATA STORED IN COMMON BLOCKS
C
      INCLUDE "nsect.inc"
      include "param.inc"
      INCLUDE "chparm.cmd"
      INCLUDE "chdata.cmd"
      INCLUDE "cntrol.cmd"
      INCLUDE "filcon.cmd"
      INCLUDE "locptr.cmd"
      INCLUDE "mscal.cmd"
      INCLUDE "segptr.cmd"
C************************************************************************
C
C     ***  SET VALUES FOR CHEMISTRY
C          IN /CHDATA/
C
C     *** SET UNIT NUMBERS FOR TRACE AND FOR INTERNAL FILES
C         AND SET HORIZONTAL DIFFUSIVITY FACTOR
C          IN /CNTROL/
C
      DATA  NUII   /30/
C
      DATA  NUSEGR, NUSEGW /31, 32/
      DATA  NUCONR, NUCONW /33, 34/
      DATA  NUCUMR, NUCUMW /35, 36/
      DATA  NUBONR, NUBONW /37, 38/
C
      DATA  XKXY  /17.84E+04/
C========================================================================
C
C     ***  SET NUMBER OF SEGMENT POINTERS
C          IN /SEGPTR/
C
      DATA  NSEGPT /72/
C========================================================================
C
C     *** SET NUMBER OF LOCAL POINTERS
C          IN /LOCPTR/
C
      DATA  NLPTR  /40/
C========================================================================
C
C      *** SET MAX NUMBER OF SPECIES IN FILE TABLE
C          IN /FILCON/
C
      DATA NSPMAX /MXSPEC/
C
C     *** SET ALPHA FILE NAMES
C
      DATA  NAMAQ  /1HA, 1HI, 1HR, 1HQ, 1HU, 1HA, 1HL, 1HI, 1HT, 1HY /
      DATA  NAMBDY /1HB, 1HO, 1HU, 1HN, 1HD, 1HA, 1HR, 1HY, 1H , 1H  /
      DATA  NAMCHP /1HC, 1HH, 1HE, 1HM, 1HP, 1HA, 1HR, 1HA, 1HM, 1H  /
      DATA  NAMDB  /1HD, 1HI, 1HF, 1HF, 1HB, 1HR, 1HE, 1HA, 1HK, 1H  /
      DATA  NAMEM  /1HE, 1HM, 1HI, 1HS, 1HS, 1HI, 1HO, 1HN, 1HS, 1H /
      DATA  NAMMET /1HM, 1HE, 1HT, 1HS, 1HC, 1HA, 1HL, 1HA, 1HR, 1HS /
      DATA  NAMPTS /1HP, 1HT, 1HS, 1HO, 1HU, 1HR, 1HC, 1HE, 1H , 1H  /
      DATA  NAMTOP /1HR, 1HE, 1HG, 1HI, 1HO, 1HN, 1HT, 1HO, 1HP, 1H  /
      DATA  NAMRWY /1HR, 1HO, 1HA, 1HD, 1HW, 1HA, 1HY, 1H , 1H , 1H  /
      DATA  NAMCTL /1HS, 1HI, 1HM, 1HC, 1HO, 1HN, 1HT, 1HR, 1HO, 1HL /
      DATA  NAMTMP /1HT, 1HE, 1HM, 1HP, 1HE, 1HR, 1HA, 1HT, 1HU, 1HR /
      DATA  NAMH2O /1HW, 1HA, 1HT, 1HE, 1HR, 1HV, 1HA, 1HP, 1HO, 1HR / 
      DATA  NAMFOG /1HF, 1HO, 1HG, 1HI, 1HN, 1HD, 1HE, 1HX, 1H , 1H  / 
      DATA  NAMTER /1HT, 1HE, 1HR, 1HR, 1HA, 1HI, 1HN, 1H , 1H , 1H  /
      DATA  NAMCT  /1HT, 1HO, 1HP, 1HC, 1HO, 1HN, 1HC, 1H , 1H , 1H  /
      DATA  NAMWND /1HW, 1HI, 1HN, 1HD, 1H , 1H , 1H , 1H , 1H , 1H  /
      DATA  NAMAV  /1HA, 1HV, 1HE, 1HR, 1HA, 1HG, 1HE, 1H , 1H , 1H /
      DATA  NAMVAR /1HV, 1HA, 1HR, 1HI, 1HA, 1HT, 1HI, 1HO, 1HN, 1H /
      DATA  NAMDEP /1HD, 1HE, 1HP, 1HO, 1HS, 1HI, 1HT, 1HI, 1HO, 1HN/
C
C     *** ZERO FILE READ FLAGS
C
      DATA  NFRBDY, NFRDB , NFREM , NFRMET, NFRPTS, NFRTOP,
     $      NFRRWY, NFRTMP, NFRCT , NFRWND / 10*0/
C
C     *** SET FILE UNIT NUMBERS
C

CCCC -Junier EPFL march 2000 all units go to stderr
      DATA  NUTRC / 0/
      DATA  NUAQ  / 0/
      DATA  NUBDY / 0/
      DATA  NUCHP / 0/
      DATA  NUDB  / 0/
      DATA  NUEM  / 0/
      DATA  NUMET / 0/
      DATA  NUPTS / 0/
      DATA  NUTOP / 0/
      DATA  NURWY / 0/
      DATA  NUCTL / 0/
      DATA  NUTMP / 0/
      DATA  NUFOG / 0/
      DATA  NUTER / 0/
      DATA  NUCT  / 0/
      DATA  NUWND / 0/
      DATA  NUAV  / 0/
      DATA  NUCON / 0/
      DATA  NUVAR / 0/
      DATA  NUH2O / 0/
      data  nudep / 0/
      data  nulu  / 0/
c      data  nugdp / 0/
      data  nucol / 0/
      data  nuaer / 0/
      data  nubox / 0/
      data  nulsd / 0/
      data  nurat / 0/

c      DATA  NUTRC / 0/
c      DATA  NUAQ  / 0/
c      DATA  NUBDY /11/
c      DATA  NUCHP / 9/
c      DATA  NUDB  /12/
c      DATA  NUEM  /13/
c      DATA  NUMET / 7/
c      DATA  NUPTS /14/
c      DATA  NUTOP /44/
c      DATA  NURWY /16/
c      DATA  NUCTL / 8/
c      DATA  NUTMP /17/
c      DATA  NUFOG /18/
c      DATA  NUTER /45/
c      DATA  NUCT  /43/
c      DATA  NUWND /46/
c      DATA  NUAV  /41/
c      DATA  NUCON /42/
c      DATA  NUVAR /43/
c      DATA  NUH2O /48/
c      data  nudep /49/
c      data  nulu  /40/
cc      data  nugdp /51/
c      data  nucol /52/
cc      data  nuaer / 0/
c      data  nubox /54/
c      data  nulsd /55/
c      data  nurat /56/

C
C=======================================================================
C
C     *** INITIALIZE TIME INTERVAL FOR MSREAD
C         SET VARIABLE NAMES
C          IN /MSCAL /
C
      DATA FRKEND /0./
C
      DATA METNAM /1HT, 1HG, 1HR, 1HA, 1HD, 1HB, 1HE, 1HL, 1HO, 1HW,
     $             1HT, 1HG, 1HR, 1HA, 1HD, 1HA, 1HB, 1HO, 1HV, 1HE,
     $             1HE, 1HX, 1HP, 1HC, 1HL, 1HA, 1HS, 1HS, 1H , 1H ,
     $             1HR, 1HA, 1HD, 1HF, 1HA, 1HC, 1HT, 1HO, 1HR, 1H ,
     $             1HC, 1HO, 1HN, 1HC, 1HW, 1HA, 1HT, 1HE, 1HR, 1H ,
     $             1HA, 1HT, 1HM, 1HO, 1HS, 1HP, 1HR, 1HE, 1HS, 1HS/
c
c     set aerosol species names
c
      data specnm /'NA+       ','H+        ','NH4+      ','NO3-      ',
     &     'CL-       ','SO4=      ','H2O.      ',
     &     'EC.       ','OC.       ','PM.       '/
c
c     set gas phase condensible species names.
c
      data gaspecnm /'NH3','HNO3','HCL','HSO4','COC'/
c
      END

c***********************************************************************
      subroutine block

      INCLUDE "nsect.inc"
      include "param.inc"
      INCLUDE "chparm.cmd"
      INCLUDE "chdata.cmd"
C
      character*10 tempname
c
      do 5 i = 1,nsmax
         kint(i)=i
 5    continue
c
      ispec=nsmax                 ! set ispec to number of gas species
      do 50 j = 1,nsect+ndrop     ! loop over number of sections and 
                                  ! fog droplets
      do 30 i = 1,naspec          ! loop over number of aerosol species
            ispec=ispec+1
            tempname=specnm(i)
            do 10 l = 1,10
               if(tempname(l:l).eq.' ') then
                  if(j.lt.10) then
                     write(tempname(l:l),'(i1)')j
                  else
                     write(tempname(l:l+1),'(i2)')j
                  endif
                  go to 15
               endif
 10         continue
c
 15         do 20 l = 1,10
               read(tempname(l:l),'(a)')mspec(l,ispec)
 20         continue
 30      continue
 50   continue
c
c     Transfer condensible gas species names to integer array (nmgaspec)
c
      do 100 i = 1,ngspec
         tempname=gaspecnm(i)
         do 80 l = 1,10
            read(tempname(l:l),'(a)')nmgaspec(l,i)
 80      continue
 100  continue
C
      return
      end
