      integer nsubst,neduct,nprod,nreact,nrptr
      double precision rth,dcdt,oldc,ppref
      integer isdecay,isprod,nsdecay,nsprod,isfast,iepref,iesubs,ipsubs,
     *ired,irprod,nretot,irptr,ifast,nfast,islow,nslow
      parameter (nsubst=76,neduct=429,nprod=774,nreact=236,nrptr=1203)
      logical isisfast(nsubst)
      common/chemc/rth(nsubst),dcdt(nsubst),oldc(nsubst),isdecay(nsubst)
     *,isprod(nsubst),nsdecay(nsubst),nsprod(nsubst),isfast(nsubst),isis
     *fast,iepref(neduct),iesubs(neduct),ppref(nprod),ipsubs(nprod),ired
     *(nreact+1),irprod(nreact+1),nretot(nreact),irptr(nrptr),ifast(nsub
     *st),islow(nsubst),nfast,nslow
