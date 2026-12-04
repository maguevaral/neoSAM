CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C                                                 C
C                      GONGCHO                    C
C                                                 C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C GONGCHO is a fast and efficient solver for      C
C stiff chemical reaction systems                 C
C It uses the method of Gong and Cho (Atmospheric C
C Environment, 1993)                              C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C This code was designed to work together witch the output
C of the chemical compiler "chemc"
C Normally only the routine "chemstep" is called and directly
C used by the calling program. All other routines are used
C internally by "chemstep".
C
C This module *MUST* be compiled with double precision reals!
C (f77 -r8 on the SUN-Workstation)
C
C "chemstep" furthermore requires a solver for linear equation
C systems, as it can be found in "matrix.f"
C
C (C) S.Perego' 1997
C
C23456789112345678921234567891323456789412345678951234567896123456789712
C
C History:
C
C June 2000, M. Junier EPFL-DGR-LPAS: 
C - k was declared as double precision, changed to integer.
C
C------------------------------------------------------------------------


      subroutine calcrates(cc,cnst,rate,tstep)
C
C  calculates the reaction rates in ppb per time-step for all reactions,
C  and makes an automatic division between fast and slow reaction species.
C  Fast reacting species are marked (in the common block data)
C
C  Input-Parameters:
C	cc	: Concentrations of substances (in ppb!)
C	cnst	: actual reaction constants (in ppb and sec)
C	tstep	: Time Step in seconds
C
C  Output-Parameters:
C	rate	: The reaction rates
C
      implicit none
      include 'gongcho.inc'
      double precision cnst(nreact),tstep,tmp
      integer i,j,h,k
      double precision cc(nsubst),rate(nreact)
      do 10 i=1,nreact
        rate(i) = cnst(i)*tstep
        do 10 j=ired(i),ired(i+1)-1
          rate(i) = rate(i) * cc(iesubs(j))**iepref(j)
   10 continue
      nslow = 0
      nfast = 0
      do 20 i=1,nsubst
        rth(i) = 0
        do 30 j=isdecay(i),isdecay(i)+nsdecay(i)-1
          tmp = cnst(irptr(j))*tstep
          do 40 k=ired(irptr(j)),ired(irptr(j)+1)-1
            h = iepref(k)
            if (iesubs(k).eq.i)  then
              h = h -1
            endif
            tmp = tmp * cc(iesubs(k))**h
   40     continue
          rth(i) = rth(i) + tmp
   30   continue
        if (isisfast(i).or.rth(i).gt.0.1) then
          nfast = nfast + 1
          isfast(i) = nfast
          ifast(nfast) = i
        else
          isfast(i) = 0
          nslow = nslow + 1
          islow(nslow) = i
        endif
   20 continue
      return
      end

      subroutine calcjacobian(cc,rate,cnst,njcb,rjcb,tstep)
C
C  calculates the "jacobian" matrix. The jacobian matrix consits
C  of the derivatives of the production/loss terms over the
C  concentrations. e.g. rjcb(i,j) is the derivative of production/
C  loss of substance i over the concentration of substance j
C
C  Input-Parameters:
C	cc	: The concentrations of the species
C	cnst	: The actual reaction constants
C	njcb	: The number of fast reactions to be considered
C	tstep	: The time-step of the integration step in seconds
C
C  Output-Parameters:
C	rate	: The reaction rates
C	rjcb	: The jacobian matrix
C
C--------------------------------------------------------------------------
C March 2001, M. Junier: lis(nsubst) was declared as double precision, now
C is integer.
C--------------------------------------------------------------------------
C
      implicit none
      include 'gongcho.inc'
      integer i,j,k,h,njcb,ns,lis(nsubst)
      double precision cnst(nreact),tstep,pr,tmp
      double precision cc(nsubst),rjcb(nsubst, nsubst),f(nsubst),
     *  rate(nreact)
      if (nfast.gt.njcb) then
        print *,'furnished Matrixarray is too small in calcjacobian'
        print *,'(need ',nfast,'x',nfast,')'
        stop
      endif
C Initialize Matrix with Unity-Matrix
      do i=1,nfast
        do j=1,nfast
          rjcb(i,j) = 0.
        enddo
        rjcb(i,i) = 1.
        dcdt(ifast(i)) = 0.
      enddo
      do i=1,nreact
        ns = 0
        pr = cnst(i)*tstep
        do j=ired(i),ired(i+1)-1
          if (isfast(iesubs(j)).gt.0) then
            f(ns+1)=pr*iepref(j)*cc(iesubs(j))**(iepref(j)-1)
            lis(ns+1)=isfast(iesubs(j))
          endif
          tmp = cc(iesubs(j))**iepref(j)
          pr = pr*tmp
          do k=1,ns
            f(k) = f(k)*tmp
          enddo
          if (isfast(iesubs(j)).gt.0) then
            ns = ns+1
          endif
        enddo
        rate(i) = pr
        do j=ired(i),ired(i+1)-1
          h = iesubs(j)
          if (isfast(h).gt.0) then
            dcdt(h) = dcdt(h)-iepref(j)*pr
            do k=1,ns
              rjcb(isfast(h),lis(k)) =
     *          rjcb(isfast(h),lis(k))+iepref(j)*f(k)
            enddo
          endif
        enddo
        do j=irprod(i),irprod(i+1)-1
          h = ipsubs(j)
          if (isfast(h).gt.0) then
            dcdt(h) = dcdt(h)+ppref(j)*pr
            do k=1,ns
              rjcb(isfast(h),lis(k)) =
     *          rjcb(isfast(h),lis(k))-ppref(j)*f(k)
            enddo
          endif
        enddo
      enddo
      return
      end



      subroutine calcslows(cc,rate)
C
C  calculates the new concentrations of the slow reacting species,
C  by doing an explicit integration step.
C
C  Input-Parameter:
C	cc	: Concentrations
C	rate	: Reaction rates
C
C  Output-Parameter:
C	cc	: new concentrations (at time step i+1)
C
C
      implicit none
      include 'gongcho.inc'
      integer h,i,j
      double precision cc(nsubst),rate(nreact)
      do 10 i=1,nsubst
   10   dcdt(i) = 0.
      do 20 i=1,nreact
        do 30 j=ired(i),ired(i+1)-1
          if (isfast(iesubs(j)).eq.0) then
            dcdt(iesubs(j)) = dcdt(iesubs(j))-iepref(j)*rate(i)
          endif
   30   continue
        do 40 j=irprod(i),irprod(i+1)-1
          if (isfast(ipsubs(j)).eq.0) then
            dcdt(ipsubs(j)) = dcdt(ipsubs(j))+ppref(j)*rate(i)
          endif
   40   continue
   20 continue
      do 50 i=1,nslow
        h = islow(i)
   50   cc(h) = oldc(h)+dcdt(h)
      return
      end

      subroutine chemstep(cc,temp,tstep,airc,ahumid,zang,
     &                  nit,kphot,swrad)
C
C  makes a Gong & Cho integration step over a fixed time step.
C
C  Input-Parameters:
C	cc	: concentrations at timestep i
C	temp	: Absolute air temperature (in K)
C	tstep	: time step (in seconds)
C	airc	: Concentration of air (in molecules/cm^3, often called "M")
C	ahumid  : Humidity of air, given as mixing ratio (kg/kg)
C	zang	: actual zenith angle of the sun (in radians)
c       swrad   : swich for tuv photochemical constants
C
C  Output-Parameters:
C	cc	: concentrations at timestep i+1
C	cnst	: reaction constants (depend on temp, airc, zang)
C	rate	: reaction rates
C	nit	: number of iterations, which were needed to carry out
C		  the integration. (Should be around 2-4)
C
      implicit none
      include 'dim.h'
      include 'gongcho.inc'
      integer i,h,nit,indx(nsubst)
      double precision cnst(nreact),temp,tstep,airc,ahumid,zang
      double precision cc(nsubst),rate(nreact),err,tmp,d
      double precision rjcb(nsubst,nsubst)
      double precision f(nsubst)
      logical repeat

      double precision kphot(njm) ! tuv photolysis rates
      logical swrad
      
      repeat = .false.
      call calcconst(temp,airc,ahumid,zang,cnst,kphot,njm,swrad)
      call calcrates(cc,cnst,rate,tstep)
      do 10 i=1,nsubst
        oldc(i) = cc(i)
   10   isisfast(i) = .false.
      call calcslows(cc,rate)
      if (nfast.eq.0)  return
   20 nit = 0
   30 call calcjacobian(cc,rate,cnst,nfast,rjcb,tstep)
      err=0.
      do 40 i=1,nfast
        h = ifast(i)
        if (cc(h).gt.1.e-7) then
          tmp = cc(h)
        else
          tmp = 1.
        endif
        f(i) = cc(h)-dcdt(h)-oldc(h)
        err = err+abs(f(i)/tmp)
   40 continue
      nit = nit+1
      if ((.not.repeat.and.(err.lt.1.e-5)).or.nit.gt.5) goto 50
      call ludcmp(rjcb,nfast,nsubst,indx,d)
      call lubksb(rjcb,nfast,nsubst,indx,f)
      repeat = .false.
      do 80 i=1,nfast
        h = ifast(i)
        cc(h) = cc(h)-f(i)
        if (cc(h).lt.0.) then
          cc(h) = 0.
          repeat = .true.
        endif
   80 continue
      goto 30
   50 continue
      if (nit.gt.5) then
        nit=-1
        return 
      endif
      call calcslows(cc,rate)
      do 60 i=1,nfast
        h = ifast(i)
        if (oldc(h).eq.0..or.abs(cc(h)-oldc(h))/oldc(h).lt.0.1) then
          isisfast(h) = .false.
        endif
   60 continue
      do 70 i=1,nslow
         h = islow(i)
         if (cc(h).lt.0.)  then
            isisfast(h) = .true.
            repeat = .true.
         end if
 70   continue
      if (repeat) then
         call calcrates(cc,cnst,rate,tstep)
         goto 20
      endif
      return
      end
