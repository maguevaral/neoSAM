C @(#)param.inc	1.2 /export/disk4/urm/src/aqm/aero/SCCS/s.param.inc 05/29/98 09:44:04
C
c -- type declaration for use with an 'implicit none' statement:
	integer namax,nsectmax,ngspec,ngca,ngcn,ngcc,ngc4,ngco,ngcspec
	integer kaena,kaeh,kaenh4,kaeno3,kaecl,kaeso4,kaewat,kaeec,kaeo
	integer kaecr,norg,ngmax

       real dp,dps,dpb,dpm,pi6,rhopart

       integer nga,ngn,ngc,ng4,ngo,kgso4,kgnh3,kgno3,kgcl,kga1,iaer2gas

       real factnh4,factno3,factcl,factso4,factoc,gasfac,water0,watereq
	real  waternew
 


c
c aerosol parameters
c
c declare maximum array sizes
c
      parameter(ngmax = 126)	! maximum number of gas-phase species
      parameter(namax = 10)	! maximum number of aersol components
      parameter(nsectmax = 5)	! maximum number of total sections =
				!   nsect + ndrop
      parameter (ngspec = 5) 	! number of condensible gas-phase species
c
c useful constants
c
c      parameter (pi  = 3.1415926535898)
      parameter (pi6 = 3.1415926535898/6.0)
      !parameter (rhopart    = 1.4e6)	! value used by Tony Wexler
      parameter (rhopart    = 1.2e6)	! particle density [ g/m^3]
					! value used by Spyros Pandis
c
c number and distribution of sections
c   section distribution:
c
c      |       |       |       | ...  |           |          |
c        dp(1)   dp(2)   dp(3)   ...   dp(nsect-1)  dp(nsect)
c       =dpmin                                       =dpmax
c
c     Cut points are given by dpb(i) = sqrt(dp(i)*dp(i+1)).
c
c     dpb's are assigned in "block data aero" at the beginning of
c     the file aeroaq.f
c
      common /diameter/ dp(nsectmax),dps(nsectmax),dpb(nsectmax+1),
     1                  dpm(nsectmax+1)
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
c      parameter (ngtotal = )   ! mj(assigned in subroutine chread)mj
c                               !mj assigned in chparm.cmd: ngtotal=nsmax.
c aerosol species addresses
c
c     parameter (naspec= 10)	! assigned in nsect.inc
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
c
c
c condensible gas-phase components in gas-phase array
c
c these are customized to have the correct addresses in subroutine
c chread and passed in common block /gasaddrs/ below
c
c      parameter (nga =  ) ! ammonia
c      parameter (ngn =  ) ! nitric acid
c      parameter (ngc =  ) ! hydrochloric acid
c      parameter (ng4 =  ) ! gas-phase sulfate
c      parameter (ngo =  ) ! gas-phase organics
c
c alternative parameter names
c
c      parameter (kgso4 = ng4)
c      parameter (kgnh3 = nga)
c      parameter (kgno3 = ngn)
c      parameter (kgcl  = ngc)
c      parameter (kga1  = ngo)
c
c number of condensible organic gas-phase species
c
      parameter (norg = 1)
c
c-----------------------------------------------------------------------
c
c common blocks used by aerosol routines
c
      character*10 gaspecnm(ngspec)
      integer nmgaspec(10,ngspec),ngindex(ngspec)
      common /gasaddrs/ nga, ngn, ngc, ng4, ngo, kgso4, kgnh3,
     &  kgno3, kgcl, kga1, nmgaspec, gaspecnm
      equivalence (ngindex,nga)
      common /aer2gas/ iaer2gas(namax)
c
      common /gfactors/ factnh4,factno3,factcl,factso4,factoc
      dimension gasfac(ngspec)
      equivalence (gasfac(1),factnh4)
      character*12 cvarrn,cvar0,cvar1,cvar2,cvar3,cvar4,cvar5,
     1  cvar6,cvar7,cvar8,cvar9,cvar10,cvar11,cvar12,cvar13
      common/cvars/cvarrn,cvar0,cvar1,cvar2,cvar3,cvar4,cvar5,
     1  cvar6,cvar7,cvar8,cvar9,cvar10,cvar11,cvar12,cvar13
      logical berror,berror0,binerr,binerr0
      common /binerror/ berror,berror0,binerr(nsectmax),
     1	binerr0(nsectmax)
      common /aerwat/ water0(nsectmax),watereq(nsectmax),
     1  waternew(nsectmax)
c
cEOF
