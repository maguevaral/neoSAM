C @(#)nsect.inc	1.1 /export/disk4/urm/src/aqm/aero/SCCS/s.nsect.inc 05/22/98 12:58:47
C 
      integer nsect,ndrop,naspec,nozout

      parameter (nsect = 4, ndrop=1)

      parameter (naspec= 10)
      parameter (nozout = 1)
c
      character*10 specnm(naspec)
c
      common /specname/ specnm
c
