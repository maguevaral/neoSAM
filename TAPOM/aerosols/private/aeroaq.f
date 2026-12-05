c @(#)aeroaq.F	1.2 /export/disk4/urm/src/aqm/aero/SCCS/s.aeroaq.F 05/22/98 11:47:14
c file aeroaq.f: version of aerosol module with adaptations for
c simplified fog module
c
c This program calculates the amount of aerosol inorganics in an aerosol 
c section
c
c It assumes:
c    1) equilibrium between the gas and aerosol phases
c       (same surface partial pressures for all partihcles)
c    2) transport weighting to sectionally partition condensate and evaporate
c       (size distribution of condensate is completely transport governed)
c    3) processes the aerosol emissions
c
c original program aerosol.f by Spyros Pandis, Carnegie-Mellon University
c modified program aeroaq.f by Stefan Musarra, Sonoma Technology Inc.
c
c---------------------------------------------------------------------- 

cmj Skips interpolations in certains circanstances to avoid a NaN error
cmj with spline_sti.f. See lines 538-543. (19 jan 1999)

cmj-----------------------------------------------------------------------

      block data aero

      include 'param.inc'

      ! partihcle diameter cutpoints (um) are now read in CHREAD

      ! aerosol to local gas array mapping
      data iaer2gas(kaenh4)/ngca/
      data iaer2gas(kaeno3)/ngcn/
      data iaer2gas(kaecl )/ngcc/
      data iaer2gas(kaeso4)/ngc4/
      data iaer2gas(kaeo  )/ngco/

      ! character variables for diagnostic output labels
      data cvar0 /'     dp     '/
      data cvarrn/'     rn     '/
      data cvar1 /'   old aero '/
      data cvar2 /'   new aero '/
      data cvar3 /'   aero eq  '/
      data cvar4 /'   aero sum '/
      data cvar5 /'   aero tr  '/
      data cvar6 /'   old H2O  '/
      data cvar7 /'   H2O eq   '/
      data cvar8 /'   new H2O  '/
      data cvar9 /'   atrans   '/
      data cvar10/'   atrans0  '/
      data cvar11/'     gas    '/
      data cvar12/'     gas0   '/
      data cvar13/'   btrans   '/

      end
c
c---------------------------------------------------------------------- 

       subroutine aeroaq(spname,gas,aero,temp,rh,rn,fogcell,nsect,
     &                   ndrop,naspec,ngtotal,rhoair)


c
c main routine for aerosol inorganics
c
c inputs
c    spname - species name
c    gas    - gas phase concentrations [ppm] 
c    aero   - aerosol phase concentrations [ug/m^3]
c    temp   - temperature (Kelvin)
c    rh     - relative humidity (0-1)
c    nsect  - number of aerosol sections
c    ndrop  - number of fog droplet sections
c    naspec - number of aerosol & fog species
c    ngtotal- number of gas species
c    dpb    - partihcle size bin boundaries [um] (set in param.inc)
c    fogcell- logical variable: T = heavy fog, F = light or no fog
c
c outputs
c    gas    - updated gas concentrations [ppm]
c    aero   - aerosol concentrations  [um/m^3]
c    rn     - number of partihcles per section [arbitrary units]
c
c include files
c
      include 'param.inc'
c-----------------------------------------------------------------------
c include file and parameter additions
      include 'cntrol.cmd'  ! for unit number nutrc, PrintBug
      include 'filcon.cmd'  ! for unit number nuaer
      parameter(epsilon=1.e-4)	! minimum mass for non-empty bin
      parameter(gtol = -1.e-4)  ! write values to box model file if
				! equilibrium routine produces values
				! more negative than gtol
      parameter(gascon=8.205e-5)! gas constant
c      parameter(rhoair = 1187.) ! grams per meter cubed at STP
      parameter(airMW  = 28.97) ! air Molecular Weight
      parameter(rMWno3=62.)     ! NO3 Molecular Weight
      parameter(rMWnh4=18.)     ! NH4 Molecular Weight
      parameter(rMWso4=96.)     ! SO4 Molecular Weight
      parameter(rMWcl=35.5)     ! CL  Molecular Weight
c      real rh,temp
      integer is,ihno3,ihcl,isulf,inh3,iorgg
      double precision rh,temp
      character*5 spname

c-----------------------------------------------------------------------
c dimension arrays
c
      dimension gas(ngmax),aero(naspec,nsect)
      dimension rn(nsect)
      dimension aetot(namax),fac(nsectmax),
     1	facaq(nsectmax)
      dimension vp(1)                  ! in ug/m3 of air
      dimension y0(nsectmax), y1(nsectmax), aerom(namax,nsectmax)
      dimension spname(ngmax+namax*nsect)

c-----------------------------------------------------------------------
c new variable declarations
      dimension gas0(ngmax),aero0(namax,nsectmax)
      dimension gas00(ngmax),gaseq(ngmax),aero00(namax,nsectmax),
     1	aerotr(namax,nsectmax)
      dimension aero1(namax,nsectmax)
      dimension atotw(namax),atrans(namax),atrans0(namax)
c     dimension gasloc(ngspec), gasloc0(ngspec), gtrans(ngcspec) 
      logical empty,fogcell,printscr,useSTP
      logical origsect,recalc
      character*12 cfac
      character*2  csec,cicell,cjcell,ckcell,cctime*6
      character*80 label, label60*60
c     character*3 ccalc
      ! common /specname/ is also declared in nsect.inc
      character*10 specnm(namax)
      common/specname/specnm
c-----------------------------------------------------------------------
c data statements
c  assumed accommodation coefficient, partihcle density, air viscosity, 
c  gravity
      data alpha/1.0/
      data vp /0./		! zero organics vapor pressure
				! therefore, all organic gas condenses
c-----------------------------------------------------------------------
c initialize new variables
      data recalc/.false./
      data maxcalc/20/		! maximum number of recalculations
      data rnmin/100./  	! minimum value for number density
      data transinc/2./   	! increase transfac by 2. times 
      !data transinc/1.5/  	! increase transfac by 1.5 times 
      data icalc /0/		! recalculation iteration number
      data transfac /1./	! fraction of equilibrium water 
				! transported to aerosol phase
      data printscr/.false./
c     data printscr/.true./
c      data useSTP/.false./	! calculate ppm to ugm3 conversion with T
      data useSTP/.true./	! calculate ppm to ugm3 conv. with rhoair
c-----------------------------------------------------------------------
c      on real underflow ignore	! HP-UX compiler directive
c-----------------------------------------------------------------------
      if (naspec.gt.namax) then
	stop 'increase namax in aeroaq.f'
      endif
      if (ngtotal.gt.ngmax) then
	stop 'increase ngmax in aeroaq.f'
      endif
c-----------------------------------------------------------------------
c     printbug is set = T in step34 if (AeroBug = T .and. BugCell = T)
c     ! debugger
c     printbug=.true.
c-----------------------------------------------------------------------

c     Find the index of O3, SO2 & NO2 in the species array
c     ----------------------------------------------------

       do is=1,ngmax
        i1=ifirch(spname(is))
        i2=ilasch(spname(is))
        if ("HCL".eq.spname(is)(i1:i2)) ihcl=is
        if ("SULF".eq.spname(is)(i1:i2)) isulf=is
        if ("NH3".eq.spname(is)(i1:i2)) inh3=is
        if ("ORGG".eq.spname(is)(i1:i2)) iorgg=is
        if ("HNO3".eq.spname(is)(i1:i2)) ihno3=is
       end do

c-----------------------------------------------------------------------
      ! Print diagnostic message
      if (AeroBug) then
	call aerotext(0,'B',0,0.)
      endif

      ! These aerosol to gas conversion factors are passed in param.inc
      if (useSTP) then
        factno3 = airMW/(rhoair*rmwno3)
        factnh4 = airMW/(rhoair*rmwnh4)
        factcl  = airMW/(rhoair*rmwcl)
        factso4 = airMW/(rhoair*rmwso4)
	factoc  = 1.
      else
        rt = gascon * temp
        factno3 = rt/rmwno3
        factnh4 = rt/rmwnh4
        factcl  = rt/rmwcl
        factso4 = rt/rmwso4
	factoc  = 1.
      endif

      ! Explicitly set these variables with each call to the
      ! subroutine since data statements are not reinitialized
      ! when using compiler option +K (save variables)
      icalc = 0
      transfac = 1.
      origsect = .true.

      ! set diagnostic logical flags that there have been no resizing
      ! errors
      berror=.false.
      berror0=.false.
      do isect=1,nsect
	binerr0(isect) = .false.
	binerr(isect) = .false.
      enddo
      write(cctime,'(f6.2)')ttime
      write(cicell,'(i2)')icell0
      write(cjcell,'(i2)')jcell0
      write(ckcell,'(i2)')kcell0
c
c     CALCULATION OF LOGMEAN SECTIONAL DIAMETERS (Dp)  
c
      ! for 1-sectional model, there are no fog droplet bins
      if (nsect.eq.1) then
	fogcell = .false.
      else

      do isect=1,nsect
        dp(isect) = SQRT(dpb(isect)*dpb(isect+1))
        dps(isect)=dp(isect)			! old LOGMEAN DIAMETERS
      enddo
c
c     save initial aero and gas for later output if subroutine bombs
c
      do isect=1,nsect
        do ispec=1,naspec
	  aero00(ispec,isect)=aero(ispec,isect)
	  aero0(ispec,isect)=aero(ispec,isect)
	enddo
      enddo
      do igas = 1,ngtotal
	gas00(igas) = gas(igas)
	gas0(igas) = gas(igas)
      enddo

      endif
      if (PrintBug) then
  	label = 'Calling values, time = '//cctime//
     1		'  cell = '//cicell//','//cjcell//','//ckcell
  	  call dumpall(nubox,label,temp,rh,gas,ngtotal,
     1	    aero,naspec,nsect,dpb)
      endif
c
c neutralize aerosol
c
      if (PrintBug) then
        call neutbal(gas,aero,nsect,temp,1)
      endif

      call teneut(inh3,ihno3,ihcl,gas,aero,temp,nsect,naspec)

      if (PrintBug) then
        call neutbal(gas,aero,nsect,temp,2)
      endif

c
c calculate number of partihcles per section
c
      if (nsect.gt.1) then
	call NumDens(aero,naspec,nsect,rn)
        if (PrintBug) then
          label60 = 'After First Neutralization'
  	  call writevec(nuaer,rn,nsect,1,nsect,cvarrn,label60)
        endif
      endif ! nsect > 1
c
c calculate total of each aerosol species
c
      empty=.true.
      do ispec = 1,naspec
        aetot(ispec) = 0.0
	atrans(ispec) = 0.0
        do isect = 1,nsect
          aetot(ispec) = aetot(ispec) + aero(ispec,isect)
        enddo
      enddo

	if (aetot(kaena) .gt.epsilon) empty = .false.
	if (aetot(kaenh4).gt.epsilon) empty = .false.
	if (aetot(kaeno3).gt.epsilon) empty = .false.
	if (aetot(kaecl) .gt.epsilon) empty = .false.
	if (aetot(kaeso4).gt.epsilon) empty = .false.
c
c calculate new equilibrium between gas and aerosol phases
c    (aetot contains the total concentration of each aerosol species)
c
      ! do not call equilibrium routine when the bin is empty, else
      ! invalid floating point operations will occur
      if (.not.empty) then
c	if (printbug) write(nuaer,'(/,"call teeq")')

	do igas=1,ngtotal
	  ! These will be the equilibrium gas-phase concentrations
	  ! on return from subroutine teeq
	  gaseq(igas) = gas(igas)
	enddo

	call eqbal(ihno3,inh3,ihcl,isulf,gaseq,aetot,temp,1)

        call teeq(isulf,inh3,ihno3,ihcl,iorgg,gaseq,aetot,
     &            temp,rh,vp,naspec,ngtotal,ivereq)

	! check for negative gas phase concentrations and write
	! values to box-model file 

	if ((gaseq(inh3).lt.gtol).or.(gaseq(ihno3).lt.gtol).or.
     1	    (gaseq(ihcl).lt.gtol).or.(gaseq(isulf).lt.gtol)) then
          ! write cell values to file 
  	  label = 'Error in teeq, time = '//cctime//
     1		'  cell = '//cicell//','//cjcell//','//ckcell
  	  call dumpall(nubox,label,temp,rh,gas0,ngtotal,
     1	    aero0,naspec,nsect,dpb)
	endif

	call eqbal(ihno3,inh3,ihcl,isulf,gaseq,aetot,temp,2)

	! Calculate the amount to be transported from the gas phase
	! to the aerosol phase.

	call eqtrans(inh3,ihno3,ihcl,isulf,iorgg,gas,gaseq,
     &               ngtotal,aero,naspec,nsect,atrans)

      else  ! empty = .true.
	call aerotext(icalc,'E',isect,transfac)
	return
      endif  ! if(empty)
c
c+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c branch back to here after a successful transport calculation
c if transfac < 1
c
10    continue
c
c calculate transport factors (fac s)
c
      if (nsect.eq.1) then
	fac(1)=1.
      else
        call tefacs(dp,rn,alpha,temp,nsect,fac)
        if (fogcell) call aqfacs(aero,naspec,nsect,fac,facaq)
      endif
c
c save aero and gas for later restoration
c save atrans for diagnostic output
c
      do ispec=1,naspec
	atrans0(ispec) = atrans(ispec)
	do isect=1,nsect
	  aero0(ispec,isect)=aero(ispec,isect)
	enddo
      enddo
      do igas = 1,ngtotal
 	gas0(igas) = gas(igas)
      enddo
c
c+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
c branch back to here after a failed transport calculation
c
20    continue
c
c
c transport gas to (from) aerosol
c
      ! Don't use facaq
c     call transport (gas,ngtotal,aero,naspec,nsect,fac,facaq,
c    1	atrans,atrans0,aerotr,transfac,fogcell)
      call transport (inh3,ihno3,ihcl,isulf,iorgg,gas,ngtotal,
     &                aero,naspec,nsect,fac,fac,atrans,
     &                atrans0,aerotr,transfac,fogcell)

      ! check for negative gas phase concentrations and correct
      call checkgas(isulf,inh3,ihno3,ihcl,gas,gas00,aero,
     1  aero00,temp,rh,nsect,naspec,ngtotal)

      ! for 1-size sectional model, water content is not calculated
      ! also, no need to resize a single bin - just return to 
      ! call routine

      if (nsect.eq.1) return

      ! print diagnostic information
      if (printbug) then
	do isect=1,nsect
  	  if (binerr0(isect)) then
          write(csec,'(i2)')isect
          label60 = 'After Species Transport   Section = '//csec
          call write4vec(nuaer,atrans0,atrans,aerotr(1,isect),
     1      aero(1,isect),naspec,1,naspec,cvar10,cvar9,cvar5,cvar2,
     2      label60)
  	  endif
	enddo
	if (berror0) then
  	  write(cfac,'(g12.5)')transfac
  	  label = 'After Species Transport   Transfac = '//cfac
  	  call dumpall(nubox,label,temp,rh,gas,ngtotal,
     1	    aero,naspec,nsect,dpb)
	endif
      endif
c
c reneutralize aerosol
c
      if (PrintBug) then
        call neutbal(gas,aero,nsect,temp,1)
	! save aerosol values before neutralization for diagnostic output
	do isect=1,nsect
	  do ispec=1,naspec
	    aero1(ispec,isect) = aero(ispec,isect)
	  enddo
	enddo
      endif

      call teneut(inh3,ihno3,ihcl,gas,aero,temp,nsect,naspec)

      if (PrintBug) then
        call neutbal(gas,aero,nsect,temp,2)
      endif

      if (printbug) then
	do isect=1,nsect
  	if (binerr0(isect)) then
          write(csec,'(i2)')isect
          label60 = 'After Second Neutralization   Section = '//csec
          call write2vec(nuaer,aero1(1,isect),aero(1,isect),
     1      naspec,1,naspec,cvar1,cvar2,label60)
  	  write(cfac,'(g12.5)')transfac
  	  label = 'After Second Neutralization   Transfac = '//cfac
  	  call dumpall(nubox,label,temp,rh,gas,ngtotal,
     1	    aero,naspec,nsect,dpb)
  	endif
	enddo
      endif

c Calculate each section's equilibrium to get water content.
c   Can also be used to obtain composition if desired.
c
c save gas phase concentrations for restoration later
c
      tgnh3  = gas(inh3)
      tghno3 = gas(ihno3)
      tghcl  = gas(ihcl)
      tgh2so4= gas(isulf)
c
c loop over each section calculating water content
c
      do isect = 1,nsect

	empty=.true.
	! fill dummy vector of aerosol concentrations used to
	! calculate water equilibrium
        do ispec = 1,naspec
          atotw(ispec) = aero(ispec,isect)
        enddo
	if (atotw(kaena) .gt.epsilon) empty = .false.
	if (atotw(kaenh4).gt.epsilon) empty = .false.
	if (atotw(kaeno3).gt.epsilon) empty = .false.
	if (atotw(kaecl) .gt.epsilon) empty = .false.
	if (atotw(kaeso4).gt.epsilon) empty = .false.
	watereq(isect)=-99.
	water0(isect)=-99.
	waternew(isect)=-99.

	if (.not.empty) then
	  if (printbug) then
      	    write(nuaer,'(/,"call teeq for h2o, section = ",i2)')
     1        isect
c      	    call dumpconc(nuaer,temp,rh,gas,ngtotal,atotw,naspec)
	  endif

          call teeq(isulf,inh3,ihno3,ihcl,iorgg,gas,atotw,temp,rh,vp,
     &              naspec,ngtotal,ivereq)

c add only a fraction of the water for a recalculation
c         aero(kaewat,isect) = atotw(kaewat)
	  watereq(isect)=atotw(kaewat)
	  water0(isect)=aero(kaewat,isect)
	  waterdiff = atotw(kaewat) - aero(kaewat,isect)
          aero(kaewat,isect) = aero(kaewat,isect) 
     1	    + transfac * waterdiff
	  if (aero(kaewat,isect).lt.0) aero(kaewat,isect)=0.
          waternew(isect) = aero(kaewat,isect)
	  aerotr(kaewat,isect) = waternew(isect) - water0(isect)
	  ! Restore gas concentrations
          gas(inh3) = tgnh3
          gas(ihno3) = tghno3
          gas(ihcl)  = tghcl
          gas(isulf) = tgh2so4
	endif ! empty

      enddo ! isect
c
c calculate new dp values
c
      call NewDiam(aero,naspec,nsect,rn)
c
c calculate new partihcle bin cut points
c
      call  NewCutPt(temp,rh,gas,gas00,ngtotal,
     1	aero,aero00,aerotr,naspec,nsect,atrans,atrans0,transfac,
     2  icalc,maxcalc,origsect,recalc)
c
c reduce transport factor if a recalculation is necessary
c
      if (recalc) then
c	  Restore old values
	  do isect=1,nsect
	    do ispec=1,naspec
	      aero(ispec,isect)=aero0(ispec,isect)
	    enddo
	  enddo
 	  do igas=1,ngtotal
 	    gas(igas)=gas0(igas)
 	  enddo
	  do isect=1,nsect
	    dp(isect)=dps(isect)
	  enddo

	  ! Calculate the amount to be transported to (from) the aerosol
	  call eqtrans(inh3,ihno3,ihcl,isulf,iorgg,gas,gaseq,
     &                 ngtotal,aero,naspec,nsect,atrans)

	  ! This decreases transfac more for each failure
	  transfac = transfac * 
     1	   ((1. - float(icalc)/float(maxcalc+1)))/2.

	  if (PrintBug) then
  	    write(cfac,'(g12.5)')transfac
  	    label60 = 'Reduce transport rate  Transfac ='//cfac
	    write(nuaer,'(/,a)')label60
	  endif

	  ! Branch to repeat transport at lower rate
	  goto 20
      endif

c
c   SPLINE INTERPOLATION TO RETURN TO THE FIXED GRID
c      
      do i = 1, naspec
        do k=1, nsect
          ! LOAD SPECIES COLUMN TO VECTOR Y0
c          y0(k) = aero(i, k)/ALOG10(dpm(k+1)/dpm(k))
          y0(k) = aero(i, k)
        enddo
	! Fit new results to spline and split into original bins

       if(y0(1) .gt. 0.0 .and. y0(2) .eq. 0.0 .and. y0(3) .eq. 0.0
     &                   .and. y0(4) .eq. 0.0) goto 62
       if(y0(1) .eq. 0.0 .and. y0(2) .gt. 0.0 .and. y0(3) .eq. 0.0
     &                   .and. y0(4) .eq. 0.0) goto 62
       if(y0(1) .eq. 0.0 .and. y0(2) .eq. 0.0 .and. y0(3) .gt. 0.0
     &                   .and. y0(4) .eq. 0.0) goto 62

c        call newsections(dpm, y0, nsect, dpb, y1, nsect)
        call newsections(dps, y0, nsect, dpb, y1, nsect)
        do k=1, nsect
	  ! LOAD RESULTS BACK TO AERO
          aerom(i,k)=y1(k)                       
c          aero(i,k)=aerom(i,k)*ALOG10(dpb(k+1)/dpb(k))
          aero(i,k)=aerom(i,k)
        enddo
62     continue
      enddo
c      
c if this is was a recalculation that succeeded, then reset
c     flag and calculate with new equilibrium values.
c
      if (transfac.lt.1) then

	if (printbug) then

	  do isect=1,nsect
  	    if (binerr0(isect)) then
              write(csec,'(i2)')isect
              label60 = 'After Resizing   Section = '//csec
              call write4vec(nuaer,atrans0,atrans,aerotr(1,isect),
     1          aero(1,isect),naspec,1,naspec,cvar10,cvar9,cvar5,
     2          cvar2,label60)
	    endif
	  enddo

	  if (berror0) then
  	    write(cfac,'(g12.5)')transfac
  	    label = 'After Resizing  Transfac ='//cfac
  	    call dumpall(nubox,label,temp,rh,gas,ngtotal,
     1	      aero,naspec,nsect,dpb)
	  endif

	endif ! printbug == T

	! Write diagnostic message
	call aerotext(icalc,'S',0,transfac)

	! Reset flag
	recalc = .false.
	! Increase transport rate
	transfac = transinc*transfac  
	if (transfac.gt.1) transfac=1

	! restore original diameters
 	do isect=1,nsect
 	  dp(isect)=dps(isect)
 	enddo

	! calculate new number density before new transport calculation
	call NumDens(aero,naspec,nsect,rn)

	! Calculate the amount to be transported to (from) the aerosol
	call eqtrans(inh3,ihno3,ihcl,isulf,iorgg,gas,gaseq,
     &               ngtotal,aero,naspec,nsect,atrans)

	! Branch to compute another round of transport with current
	! equilibrium vapor pressures, but recalculate transport rates
	! and save latest values
        goto 10

      endif ! transfac < 1

      ! check for negative gas phase concentrations and correct
      call checkgas(isulf,inh3,ihno3,ihcl,gas,gas00,aero,
     1  aero00,temp,rh,nsect,naspec,ngtotal)

      if (printbug) then
	do isect=1,nsect
c	  if (binerr0(isect)) then
            write(csec,'(i2)')isect
            label60 = 'After Final Transport   Section = '//csec
            call write4vec(nuaer,atrans0,atrans,aero00(1,isect),
     1        aero(1,isect),naspec,1,naspec,cvar10,cvar9,cvar1,cvar2,
     2        label60)
c	  endif
	enddo
	if (berror0) then
  	  label = 'Final values  time = '//cctime//
     1		'  cell = '//cicell//','//cjcell//','//ckcell
  	  call dumpall(nubox,label,temp,rh,gas,ngtotal,
     1	    aero,naspec,nsect,dpb)
  	  label = 'Calling values  time = '//cctime//
     1		'  cell = '//cicell//','//cjcell//','//ckcell
  	  call dumpall(nubox,label,temp,rh,gas00,ngtotal,
     1	    aero00,naspec,nsect,dpb)
	endif
      endif

c all done

      return
      end

c---------------------------------------------------------------------- 

      subroutine NumDens(aero,naspec,nsect,rn)

c     by Stefan Musarra, Sonoma Technology Inc.
c     based on code by Spyros Pandis, Carnegie-Mellon University

c     input:
c
c     aero	aerosol concentrations (ug/m^3)
c
c     output:
c     rn	number density (arbitrary units, but consistent with
c		subroutine NewDiam)
c.......................................................................
      include 'param.inc'	! for pi,rhopart, dp's
      dimension aero(naspec,nsect), rn(nsect)
      real pi
      parameter (pi=3.14159265358979312)
c.......................................................................

      ! convert from g/m^3 to ug/um^3
      rho = rhopart * 1.e-12

      do isect = 1,nsect
        atot = 0.0
        do ispec = 1,naspec
          atot = atot + aero(ispec,isect)
        enddo
        rn(isect) = 6.0*atot/(pi*rho*dp(isect)**3)
      enddo

      return
      end

c---------------------------------------------------------------------- 

      subroutine NewDiam(aero,naspec,nsect,rn)

c     by Stefan Musarra, Sonoma Technology Inc.
c     based on code by Spyros Pandis, Carnegie-Mellon University

c     This subroutine calculates the new centerpoint section diameters.

c     inputs:
c
c     aero	aerosol concentrations (ug/m^3)
c     rn	number density (arbitrary units, but consistent with
c		subroutine NumDens)
c     output:
c
c     dp	new diameters (um) passed in param.inc
c.......................................................................
      include 'param.inc'	! for pi,rhopart, dp's
      dimension aero(naspec,nsect), rn(nsect)
      parameter(epsilon=1.e-4)  ! minimum value for number density
      data fracmass/.01/   	! do not change boundaries for sections
			   	! will less than 1% of total mass
      real pi
      parameter (pi=3.14159265358979312)
c.......................................................................

      ! convert from g/m^3 to ug/um^3
      rho = rhopart * 1.e-12

      totmass = 0.
      do isect = 1,nsect
	do ispec=1,naspec
	  totmass = totmass + aero(ispec,isect)
	enddo
      enddo 

      do isect = 1,nsect
        atot = 0.0
        do ispec = 1,naspec
          atot = atot + aero(ispec,isect)
        enddo
        ! do not change diameter if there is no mass in the bin
	if ((rn(isect).gt.epsilon).and.(atot.gt.epsilon).and.
     1	  atot.gt.totmass*fracmass) then
          dp(isect) = (6.0*atot/(pi*rho*rn(isect)))**(1.0/3.0)
	else
	  dp(isect) = dps(isect)
	endif
      enddo

      return
      end

c---------------------------------------------------------------------- 

      subroutine aqfacs(aero,naspec,nsect,fac,facaq)

c     by Stefan Musarra, Sonoma Technology Inc.

c     Calculate the transport factors under foggy conditions.
c     Transport factors = fraction of water in each bin.

c.......................................................................
      dimension aero(naspec,nsect),fac(nsect),facaq(nsect)
      parameter(epswat = 1.e-10)! minimum value of total water content to
				! calculate fog transport factors
      include 'param.inc'	! for kaewat
c.......................................................................

      ! calculate fraction of water in each section
      wattot=0.
      do isect=1,nsect
        wattot=wattot+aero(kaewat,isect)
      enddo
      if (wattot.gt.epswat) then
        do isect=1,nsect
          facaq(isect)=aero(kaewat,isect)/wattot
        enddo
      else
        ! if there is no water, distribute mass according to 
        ! transport limits
        do isect=1,nsect
            facaq(isect)=fac(isect)
        enddo
      endif

      return
      end

c---------------------------------------------------------------------- 

      subroutine eqtrans(inh3,ihno3,ihcl,isulf,iorgg,gas,gaseq,ngtotal,
     &                   aero,naspec,nsect,atrans)

c     by Stefan Musarra, Sonoma Technology Inc.

c     Calculate the amount to transfer to the aerosol phase based on
c     the current gas concentrations and the equilibrium gas 
c     concentrations.
c.......................................................................
      include 'param.inc'	! for gas and aerosol indices, conversion
				! factors, 
      dimension gas(ngtotal),gaseq(ngtotal),aero(naspec,nsect),
     1	atrans(naspec)
      integer inh3,ihno3,ihcl,isulf,iorgg
      
c.......................................................................

      ! amount to transfer = (input gas - output gas) / ppm_to_ugm3
      atrans(kaenh4) = (gas(inh3) - gaseq(inh3)) / factnh4
      atrans(kaeno3) = (gas(ihno3) - gaseq(ihno3)) / factno3
      atrans(kaecl)  = (gas(ihcl)  - gaseq(ihcl) ) / factcl
      atrans(kaeso4) = (gas(isulf) - gaseq(isulf)) / factso4
      atrans(kaeo)   = (gas(iorgg)  - gaseq(iorgg) ) / factoc

c reduce atrans if there is not enough aerosol to tranport 

      do ispec=1,naspec
	if (atrans(ispec).lt.0.) then
 	  totspec = 0.
           do isect=1,nsect
 	    totspec = totspec + aero(ispec,isect)
 	  enddo
	  if (totspec.lt.abs(atrans(ispec))) then
	    if (iaer2gas(ispec).ne.0) then
	      igas = iaer2gas(ispec)
	      value = atrans(ispec) * gasfac(igas)
	    else
	      igas = ispec
	      value = atrans(ispec)
	    endif
	    call aerotext(0,'T',igas,value)
 	    atrans(ispec) = -totspec
	  endif
	endif
      enddo

      return
      end

c---------------------------------------------------------------------- 

      subroutine NewCutPt(temp,rh,gas,gas00,ngtotal,
     1	aero,aero00,aerotr,naspec,nsect,atrans,atrans0,transfac,
     2  icalc,maxcalc,origsect,recalc)

c     by Stefan Musarra, Sonoma Technology Inc.

c     This routine calculates the new cut point diameters and
c     prints out diagnostic information if PrintBug == .true.

c     inputs
c
c     dp	= new partihcle bin midpoints (passed in param.inc)
c     dps	= old parlihcle bin midpoints (passed in param.inc)

c     outputs
c
c     dpb	= new partihcle cut points (passed in param.inc)
c     recalc	= logical variable: T = must recalcuate with lower transfac
c     origsect  = logical variable: T = original method used to calculate
c		=   partihcle bin boundaries
c     icalc	= number of recalculations (reset when origsect is toggled)

c     inputs for diagnostic purposes only
c
c     temp	= temperature (K)
c     rh	= relative humidity
c     gas	= gas-phase concentrations (ppm)
c     gas00	= calling values of gas to aeroaq
c     aero	= aerosol species concentrations (ug/m^3)
c     aero00	= calling values of aero to aeroaq
c     aerotr	= amount of aerosol transported
c     atrans	= amount remaining to be transported
c     transfac	= transport factor ( transmin < transfac <= 1)

c     local variables
c
c     dpOK      ! logical variable: T = new cut points correctly calculated
c.......................................................................

      include 'param.inc'
      include 'filcon.cmd'	! for nuaer
      include 'cntrol.cmd'	! for PrintBug
      parameter(dpepsilon=1.e-20) 	! minimum value for sqrt argument
      parameter(facmin = 1.e-4)		! minimum value for transfac
      parameter(dfactor=1.5)  		! bins must be 50% apart after 
					! resizing
      parameter(dchange=1.5)   		! bins must not change more than 50%
      logical dpOK,origsect,recalc
      character*80 label, label60*60
      character*2 csec,cicell,cjcell,ckcell,cctime*6,cfac*12,ccalc*3
      dimension aero(naspec,nsect),aerotr(naspec,nsect),atrans(naspec)
      dimension aero00(naspec,nsect),gas(ngtotal),gas00(ngtotal)
      dimension atrans0(naspec)
      double precision rh,temp
c.......................................................................

c check that diameters increase as bins increase, if not then recalc

      dpOK   = .true.
      recalc = .false.

      if (origsect) then

	do isect=1,nsect

	  ! See Seinfeld's book: Atmospheric Chemistry and Physics
	  ! of Air Pollution (1986), equation 8-95 for the derivation
	  ! of this resizing formula
          arg=(dpb(isect)**2+dp(isect)**2-dps(isect)**2)
	  binerr(isect) = .false.

	  if (arg.lt.dpepsilon) then
	    dpOK=.false.
	    binerr(isect) = .true.
	    ! Write diagnostic message
	    call aerotext(icalc,'U',isect,transfac)

	    if (printbug) then
  	      write(nuaer,'(/,"isect,arg = ",i2,g10.3)') isect,arg
  	      write(nuaer,'("dpb,dp,dps =",3(1x,g10.3))')
     1		dpb(isect),dp(isect),dps(isect)
	    endif

	    if (printbug) then

	    ! Write out diagnostic information if the current bin
	    ! with resizing problems was not same bin with
	    ! resizing problems during the last transport cycle
	    if (binerr(isect).and.(.not.binerr0(isect))) then
            write(csec,'(i2)')isect
            label60 = 'After Species Transport   Section = '//csec
            call write3vec(nuaer,atrans,aerotr(1,isect),
     1        aero(1,isect),naspec,1,naspec,cvar9,cvar5,cvar2,
     2        label60)

	    ! Write out current concentrations if there was no previous
	    ! unsuccessful calculation
	    if (.not.binerr0(isect)) then
  	    write(cfac,'(g12.5)')transfac
  	    label = 'After Species Transport   Transfac = '//cfac
  	    call dumpall(nubox,label,temp,rh,gas,ngtotal,
     1	      aero,naspec,nsect,dpb)
            endif 

            endif ! binerr and .not.binerr0
	    endif ! printbug == T

c	    if (printbug) then
c              write(csec,'(i2)')ierrsect
c  	      write(cfac,'(g12.5)')transfac
c              label60 = 'After Water Transport  Transfac = '//cfac
c              call write3vec(nuaer,water0(1),watereq(1),waternew(1),
c     1          nsect,1,nsect,cvar6,cvar7,cvar8,label60)
c	    endif ! printbug

	  else  ! arg > dpepsilon

            dpm(isect) = SQRT(arg)	! new partihcle bin boundaries

	  endif

	enddo ! isect

        ! Upper bound calculation is special
        arg=(dpb(nsect+1)**2+dp(nsect)**2-dps(nsect)**2)
	if (arg.gt.dpepsilon) then
	  dpm(nsect+1) = sqrt(arg)
	else
	  dpOK=.false.
	  binerr(isect) = .true.

	  ! Write diagnostic message
	  call aerotext(icalc,'U',nsect,transfac)

	  if (printbug) then
  	    write(nuaer,'(/,"isect,arg = ",i2,g10.3)') isect,arg
  	    write(nuaer,'("dpb,dp,dps =",3(1x,g10.3))')
     1        dpb(isect),dp(isect),dps(isect)
	  endif
	endif ! arg < dpepsilon

	! check that diameters are not too close
	if (dpOK) then

	  do isect=1,nsect
	    if (dpm(isect+1).lt.dpm(isect)*dfactor) then
	      dpOK=.false.
	      binerr(isect) = .true.

	      ! Write diagnostic message
	      call aerotext(icalc,'C',isect,transfac)

	      if (printbug) then
      write(nuaer,'(" Boundaries too close for section ",i2)')isect
	      endif

	    endif
	  enddo ! isect

c Note: this is often too strigent a test for nsect < 8
c	  ! check that diameters do not change by too much
c	  do isect=1,nsect+1
c	    dpdiff = abs(dpm(isect)-dpb(isect))
c	    if (dpdiff.gt.dpb(isect)*dchange) then
c	      dpOK=.false.
c	      binerr(isect) = .true.
c
c	      ! Write diagnostic message
c	      call aerotext(icalc,'M',isect,transfac)
c
c	      if (printbug) then
c	      write(nuaer,'(" Too rapid dpb movement at boundary ",
c    1		i2)')isect
c	      endif
c	    endif
c	  enddo

	endif ! dpOK

      else	! origsect == .false.

	! Fail-safe calculation: assume partihcle bin boundaries move at
	! the same rate as the centers of the bins.  Therefore, only need
	! to check that bin centers are increasing
        do isect=2,nsect
  	  if (dp(isect).lt.(dp(isect-1)+dpepsilon)) then
	    dpOK=.false.
	    binerr(isect) = .true.
	  endif
	enddo

	! calculate new partihcle bin boundaries
	do isect = 2,nsect
	  dpm(isect) = sqrt(dp(isect)*dp(isect-1))
	enddo
	! Special treatment for first and last cutpoints
	! This is the difference between the first bin center and 
	! the second bin cutpoint in log10 space
	dpdel1log = alog10(dpm(2)) - alog10(dp(1))
	! Assume that the first cut point is equally spaced as the second
	dpm1log = alog10(dp(1)) - dpdel1log
	dpm(1)=10.**dpm1log
	! This is the difference between the last bin center and 
	! the second to last bin cutpoint in log10 space
	dpdelnlog = alog10(dp(nsect)) - alog10(dpm(nsect))
	! Assume that the last cut point is equally spaced as the second
	! to last
	dpmnlog = alog10(dp(nsect)) + dpdelnlog
	dpm(nsect+1)=10.**dpmnlog

      endif	! origsect

c.......................................................................

      ! Print out tranport details if there was an error in this
      ! resizing or in the previous resizing.
      if (printbug) then

	write(nuaer,'(/,"New partihcle boundaries:")')
        write(nuaer,'(5(1pg12.5))')(dpm(is),is=1,nsect+1)

	do isect=1,nsect

	  if (binerr(isect)) berror = .true.

	  if (binerr(isect).or.binerr0(isect)) then

          write(csec,'(i2)')isect
          label60 = 'After Water Transport   Section = '//csec
          call write4vec(nuaer,atrans0,atrans,aerotr(1,isect),
     1      aero(1,isect),naspec,1,naspec,cvar10,cvar9,cvar5,cvar2,
     2      label60)

	  endif

	  binerr0(isect) = binerr(isect)

	enddo

	if (berror.or.berror0) then

  	  write(cfac,'(g12.5)')transfac
          label60 = 'After Water Transport  Transfac = '//cfac
          call write3vec(nuaer,water0(1),watereq(1),waternew(1),
     1      nsect,1,nsect,cvar6,cvar7,cvar8,label60)

	  if (berror) then
  	    write(ccalc,'(i3)')icalc
  	    write(cfac,'(g12.5)')transfac
  	    label = 'Failed calculation = '//ccalc//
     1	    '   Transfac = '//cfac
	  else if (berror0) then
  	    label = 'New Sectional Boundaries  Transfac = '//cfac
	  endif

  	  call dumpall(nubox,label,temp,rh,gas,ngtotal,
     1	    aero,naspec,nsect,dpm)

	endif

	berror0 = berror

      endif

c.......................................................................

      ! Set logical flags and write diagnostic messages if
      ! partihcle diameter calculation failed.

      if (.not.dpOK) then

	recalc = .true.
	icalc = icalc + 1
c	write(nuaer,*)'Number of recalculations = ',icalc

	if ((icalc.ge.maxcalc).or.(transfac.lt.facmin)) then

	  if (.not.origsect) then

            ! Abort program if transport calculation is failing
	    ! using geometric cut-points
  	    label60='Dp''s are still in non-increasing order.  '//
     1	    'Run aborted!!!'
  	    call writevec(6,dp,nsect,1,nsect,cvar0,label60)
  	    call writevec(nuaer,dp,nsect,1,nsect,cvar0,label60)
c 	    call dumpconc(6,temp,rh,gas0,ngtotal,atot10,naspec)
c	    call dumpconc(nuaer,temp,rh,gas0,ngtotal,atot10,naspec)

	    do isect=1,nsect
              write(csec,'(i2)')isect
            label60 = 'Initial vs. Final Values   Section = '//csec
            call write2vec(6,aero00(1,isect),aero(1,isect),
     1        naspec,1,naspec,cvar1,cvar2,label60)
            call write2vec(nuaer,aero00(1,isect),aero(1,isect),
     1        naspec,1,naspec,cvar1,cvar2,label60)
	    enddo

	    write(ccalc,'(i3)')icalc
  	    label = 'Number of recalculations = '//ccalc
  	    call dumpall(nubox,label,temp,rh,gas0,ngtotal,
     1	    aero0,naspec,nsect,dpb)
  	    label = 'Calling values'
  	    call dumpall(nubox,label,temp,rh,gas00,ngtotal,
     1	      aero00,naspec,nsect,dpb)
	    stop 'ERROR in aeroaq.f'

	  else ! switch to geometric mean cut points

	    ! reset logical flags and calculation number
	    icalc=0
	    origsect=.false.

	    ! Write diagnostic message
c	    call aerotext(icalc,'G',ierrsect,transfac)

	    if (Printbug) then
	    write(nuaer,
     1      '("Set origsect = .false.  cell = ",2(i2,","),i1)')
     2      icell0,jcell0,kcell0
	    endif

            ! write cell values to file 
	    write(cctime,'(f6.2)')ttime
	    write(cicell,'(i2)')icell0
	    write(cjcell,'(i2)')jcell0
	    write(ckcell,'(i2)')kcell0
  	    label = 'origsect = F, time = '//cctime//
     1	      '  cell = '//cicell//','//cjcell//','//ckcell
  	    call dumpall(nubox,label,temp,rh,gas00,ngtotal,
     1	      aero00,naspec,nsect,dpb)

	  endif ! .not.origsect

	endif ! repeated failure

      endif ! dpOK

      return
      end

c---------------------------------------------------------------------- 

      subroutine transport (inh3,ihno3,ihcl,isulf,iorgg,gas,ngtotal,
     &                      aero,naspec,nsect,fac,facaq,atrans,
     &                      atrans0,aerotr,transfac,fogcell)

c     inputs:
c     gas	gas concentrations (ppm)
c     aero	aerosol concentrations (ug/m^3)
c     atrans	amount to transfer to aerosol (ug/m^3)
c     atrans0	original amount to transfer to aerosol (ug/m^3)
c     fac	factor to transfer from each section
c     facaq	factor to transfer from each section under foggy
c		conditions
c     fogcell	logical flag = .true. for foggy conditions
c     transfac	transport reduction factor which is made < 1 
c		after a failed calculation
c     ispec	index of aerosol species
c
c     outputs:
c
c     atrans	amount remaining to transfer to aerosol (ug/m^3)
c     aerotr	amount transferred to (from) aerosol by species,section
c     gas	updated gas concentrations (ppm)
c     aero	updated aerosol concentrations (ug/m^3)
c.......................................................................
      include 'param.inc'
      logical fogcell
      dimension gas(ngtotal), aero(naspec,nsect),fac(nsect),
     1	facaq(nsect),atrans(naspec),atrans0(naspec),
     2  aerotr(naspec,nsect)
      dimension facspec(nsectmax),btrans(namax)
      integer inh3,ihno3,ihcl,isulf,iorgg
c.......................................................................

      do ispec = 1,naspec
	btrans(ispec) = 0.
	! Water equilibrium is calculated after mass transport
	if ((ispec.ne.kaewat).and.(atrans(ispec).ne.0)) then
	  ! Fill vector facspec of species-specific tranport factors
          do isect = 1,nsect
	    if (.not.fogcell) then  ! non-foggy conditions
	      facspec(isect) = fac(isect)
	    else ! foggy conditions
	      ! Distribute ionic species according to water content
	      if(ispec.ne.kaeo)then
	        facspec(isect) = facaq(isect)
	      else  ! distribute organics according to transport limits
	        facspec(isect) = fac(isect)
	      endif
	    endif ! fogcell
          enddo ! isect

	  call transaero(aero,naspec,nsect,atrans,atrans0,facspec,
     1	    transfac,ispec,btrans,aerotr)


	endif !   ispec != water  &&  atrans != 0
      enddo !   ispec

      call transgas(inh3,ihno3,ihcl,isulf,iorgg,gas,ngtotal,
     &              aero,naspec,nsect,btrans)

      return
      end

c---------------------------------------------------------------------- 

      subroutine transaero(aero,naspec,nsect,atrans,atrans0,fac,
     1 transfac,ispec,btrans,aerotr)

c     by Stefan Musarra, Sonoma Technology Inc.

c     This routine transfers the value of atrans*transfac to the 
c     aerosol.
c
c     inputs:
c
c     gas	gas concentrations (ppm)
c     aero	aerosol concentrations (ug/m^3)
c     atrans	amount to transfer to aerosol (ug/m^3)
c     atrans0	original amount to transfer to aerosol (ug/m^3)
c     fac	factor to transfer from each section
c     transfac	transport reduction factor which is made < 1 
c		after a failed calculation
c     ispec	index of aerosol species
c
c     outputs:
c
c     aero	updated aerosol concentrations (ug/m^3)
c     atrans	amount remaining to transfer to aerosol (ug/m^3)
c     btrans	amount transferred to (from) aerosol (ug/m^3)
c     aerotr	amount transferred to (from) aerosol by species,section
c
c.......................................................................
      include 'param.inc'
      include 'filcon.cmd'	! for nuaer
      dimension aero(naspec,nsect),atrans(naspec),btrans(naspec),
     1  atrans0(naspec),fac(nsect),aerotr(naspec,nsect)
      dimension aeroloc(nsectmax),atrloc(nsectmax)
      logical repeat,lprint
      parameter(atol = 1.e-10)
      character*60 label60,cvarf*12
      data lprint /.false./
c     data lprint /.true./
      data cvarf /"     fac    "/
c.......................................................................

c     if (lprint) then
c       write(label60,'("subroutine transaero  transfac = ",g12.5)') 
c    1	  transfac
c       call write3vec(nuaer,atrans0,atrans,btrans,naspec,1,naspec,
c    1    cvar10,cvar9,cvar13,label60)
c     endif

      repeat = .false.
      btrans(ispec) = 0.
      do itimes = 1,nsect

	! normalize transport factors
	call normfac(fac,nsect)

	if (lprint) then
 	  do isect=1,nsect
 	    aeroloc(isect) = aero(ispec,isect)
 	  enddo
          write(label60,'("call normfac, itimes = ",i2)')itimes
          call write2vec(nuaer,fac,aeroloc,nsect,1,nsect,
     1      cvarf,cvar2,label60)
	endif

	aatrans = atrans(ispec)
        do isect=1,nsect
	  if (fac(isect).gt.1.) stop 'error in transaero'
  	  trans = fac(isect) * aatrans * transfac
	  aero(ispec,isect) = aero(ispec,isect) + trans
	  atrans(ispec) = atrans(ispec) - trans
	  btrans(ispec) = btrans(ispec) + trans
	  aerotr(ispec,isect) = trans
	  if (aero(ispec,isect).lt.0.) then
	    atrans(ispec) = atrans(ispec) + aero(ispec,isect)
	    btrans(ispec) = btrans(ispec) - aero(ispec,isect)
	    aerotr(ispec,isect) = aerotr(ispec,isect) 
     1	      - aero(ispec,isect)
	    aero(ispec,isect) = 0.0
	    ! zero out transport factor for this section so that
	    ! renormalization will increase transport for other sections
	    fac(isect) = 0.0
	    ! repeat transport to remove more from other sections
	    repeat = .true.
	  endif
	  if (aero(ispec,isect).le.atol) fac(isect) = 0.
 	  aeroloc(isect) = aero(ispec,isect)
	  atrloc(isect) = aerotr(ispec,isect)
	enddo

c	if (lprint) then
c	  write(label60,'("amount transported & remaining =",
c    1	    2(1x,g12.5))') btrans(ispec),atrans(ispec)
c         call write3vec(nuaer,fac,atrloc,aeroloc,nsect,1,nsect,
c    1      cvarf,cvar5,cvar2,label60)
c	endif

	! return to calling routine if transport has finished
	if ((abs(atrans(ispec)).le.atol) .or. (.not. repeat)) then
	  return
	endif

      enddo

      return
      end

c---------------------------------------------------------------------- 

      subroutine transgas(inh3,ihno3,ihcl,isulf,iorgg,gas,ngtotal,
     &                    aero,naspec,nsect,btrans)

c     by Stefan Musarra, Sonoma Technology Inc.

c     This routine reduces the gas concentrations by the amount
c     transferred to the aerosol phase.

c     inputs:
c
c     gas	gas concentrations (ppm)
c     aero	aerosol concentrations (ug/m^3)
c     btrans	amount transferred to (from) aerosol (ug/m^3)
c
c     outputs:
c
c     gas	updated gas concentrations
c
c.......................................................................
      include 'param.inc'	! for species indices, conversion factors
      dimension gas(ngtotal), aero(naspec,nsect),btrans(naspec)
      dimension gtrans(ngmax)
      integer inh3,ihno3,ihcl,isulf,iorgg
c.......................................................................

      ! This is the amount transported from the gas phase
      gtrans(ngca) = btrans(kaenh4) * factnh4
      gtrans(ngcn) = btrans(kaeno3) * factno3
      gtrans(ngcc) = btrans(kaecl)  * factcl
      gtrans(ngc4) = btrans(kaeso4) * factso4
      gtrans(ngco) = btrans(kaeo)   * factoc

      ! Update gas concentrations
      gas(inh3) = gas(inh3) - gtrans(ngca)
      gas(ihno3) = gas(ihno3) - gtrans(ngcn)
      gas(ihcl)  = gas(ihcl)  - gtrans(ngcc)
      gas(isulf) = gas(isulf) - gtrans(ngc4)
      gas(iorgg)  = gas(iorgg)  - gtrans(ngco)

      return
      end

c---------------------------------------------------------------------- 

      subroutine normfac(fac,nsect)

      dimension fac(nsect)
      parameter(fmin = 1.e-15)

      factot = 0.
      do isect=1,nsect
	factot = factot + fac(isect)
      enddo

      if (factot.le.fmin) then
	return
      endif

      do isect=1,nsect
	fac(isect) = fac(isect) / factot
      enddo

      return
      end

c----------------------------------------------------------------------
      subroutine teneut(inh3,ihno3,ihcl,gas,aero,temp,nsect,naspec)

c     written by Spyros Pandis, Carnegie Mellon University
c     rewritten by Stefan Musarra, Sonoma Technology Inc.
c
c neutralize the acidic or basicness of the aerosol in each section
c
      parameter(atol = -1.e-3)  ! stop model if aerosol species are less
      parameter(gtol = -1.e-4)  ! stop model if gas species are less

c     Molecular weights of ions
      parameter(rmwNA  = 23.)
      parameter(rmwSO4 = 96.)
      parameter(rmwNH4 = 18.)
      parameter(rmwNO3 = 62.)
      parameter(rmwCL  = 35.5)

c     Molecular weights of gases
c     parameter(rmwH2SO4 = 98.)
c     parameter(rmwNH3   = 17.)
c     parameter(rmwHNO3  = 63.)
c     parameter(rmwHCL   = 36.5)
c
      include 'param.inc'
      include 'cntrol.cmd'
      include 'filcon.cmd'
c
c dimension arrays
c
      dimension gas(*),aero(naspec,nsect)
      dimension chrgmw(namax) ! g/mole-charge
      logical lprint
      double precision temp
      integer inh3,ihno3,ihcl
c
c data statements
c
      data rgas/8.205e-5/
c_______________________________________________________________________

      lprint = .false.
      if (PrintBug) lprint=.true.
c
c calculate rt
c
      rt = rgas*temp
c
c molecular weight/charge
c
      do ispec = 1,naspec
        chrgmw(ispec) = 0.0
      enddo

c original code (error in using associated species MW instead of ions)
c     chrgmw(kaena ) =  1.0/23.0
c     chrgmw(kaeso4) = -2.0/98.0
c     chrgmw(kaenh4) =  1.0/17.0
c     chrgmw(kaeno3) = -1.0/63.0
c     chrgmw(kaecl ) = -1.0/36.5

      chrgmw(kaena ) =  1.0/rmwNA
      chrgmw(kaeso4) = -2.0/rmwSO4
      chrgmw(kaenh4) =  1.0/rmwNH4
      chrgmw(kaeno3) = -1.0/rmwNO3
      chrgmw(kaecl ) = -1.0/rmwCL
c
c for each section, check electroneutrality and neutralize by moving
c HN03, HCl, or NH3
c

      if (lprint) write(nuaer,'(/,"Neutralization routine:")')
      do isect = 1,nsect
	! ctot = net charge in umoles/m**3
        ctot = 0.0
        do ispec = 1,naspec
c         if (aero(ispec,isect).lt.-1e-4) lprint = .true.
	  if (aero(ispec,isect).lt.0) aero(ispec,isect) = 0.
          ctot = ctot + aero(ispec,isect)*chrgmw(ispec)
        enddo

        if (lprint) then
	  write(nuaer,'("sect = ",i2,"   available   transported")')
     1	    isect
	endif

c	if (lprint) then
c         do ispec = 1,naspec
c    	    write(nuaer,*) 'aero(',ispec,') =',aero(ispec,isect)
c         enddo
c	  write(nuaer,*)'hso4:',gas(isulf)
c	  write(nuaer,*)'nh3 :',gas(inh3)
c	  write(nuaer,*)'hno3:',gas(ihno3)
c	  write(nuaer,*)'hcl :',gas(ihcl)
c	  write(nuaer,*)'coc :',gas(iorgg)
c	endif

c
c BASIC: add in acid to neutralize, or take out base
c
        if (ctot.gt.0.0) then
	  ! umoles/m**3 HNO3
          chno3g = gas(ihno3)/rt
c
c first move hno3 in
c
	  ! move the smaller of the amount required or available
          cmove = amin1(ctot,chno3g)
	  cremove = cmove * rt

          if (lprint) write(nuaer,'("Add HNO3 ",2(1x,g12.5))')chno3g,
     1	    cmove
          aero(kaeno3,isect) = aero(kaeno3,isect) + cmove * rmwNO3
          gas (ihno3) = gas(ihno3) - cremove
          ctot = ctot - cmove
c
c then move hcl in 
c
	  ! umoles/m**3 HCL
          chclg = gas(ihcl )/rt
	  ! move the smaller of the amount required or available
          cmove = amin1(ctot,chclg)
	  cremove = cmove * rt

	  if (ctot.gt.0) then
          if (lprint) write(nuaer,'("Add HCL ",2(1x,g12.5))')chclg,cmove
          aero(kaecl,isect) = aero(kaecl,isect) + cmove * rmwCL
          gas (ihcl) = gas(ihcl) - cremove
          ctot = ctot - cmove
c
c then move nh3 out 
c
	  ! umoles/m*3 NH3
          cnh4a = aero(kaenh4,isect) / rmwNH4
	  ! move the smaller of the amount required or available
          cmove = amin1(ctot,cnh4a)
          cadd = cmove * rt

	  if (ctot.gt.0) then
          if (lprint) write(nuaer,'("Remove NH4 ",2(1x,g12.5))')cnh4a,
     1	    cmove
          aero(kaenh4,isect) = aero(kaenh4,isect) - cmove * rmwNH4
          gas (inh3) = gas(inh3) + cadd
          ctot = ctot - cmove

	  endif ! NH3 move
	  endif ! HCL move

c
c ACIDIC: add in base to neutralize, or take out acid
c
        elseif (ctot.lt.0.0) then

          ctot = -ctot
	  ! umoles/m*3 NH3
          cnh4a  = gas(inh3)/rt
c
c first move nh3 in
c
	  ! move the smaller of the amount required or available
          cmove = amin1(ctot,cnh4a)
          if (lprint) write(nuaer,'("Add NH3 ",2(1x,g12.5))')cnh4a,cmove
	  cremove = cmove * rt
          aero(kaenh4,isect) = aero(kaenh4,isect) + cmove * rmwNH4
          gas (inh3) = gas(inh3) - cremove
          ctot = ctot - cmove
c
c then move hno3 out
c
	  if (ctot.gt.0) then
	  ! umoles/m**3 NO3
          chno3g = aero(kaeno3,isect)/rmwNO3
	  ! move the smaller of the amount required or available
          cmove = amin1(ctot,chno3g)
	  cadd = cmove * rt
          if (lprint) write(nuaer,'("Remove NO3 ",2(1x,g12.5))')chno3g,
     1	    cmove
          aero(kaeno3,isect) = aero(kaeno3,isect) - cmove * rmwNO3
          gas (ihno3) = gas(ihno3) + cadd
          ctot = ctot - cmove
c
c then move hcl out
c
	  if (ctot.gt.0) then
	  ! umoles/m**3 CL
          chclg  = aero(kaecl ,isect)/rmwCL
          cmove = amin1(ctot,chclg)
	  cadd = cmove * rt
          if (lprint) write(nuaer,'("Remove CL ",2(1x,g12.5))')chclg,
     1	    cmove
          aero(kaecl,isect) = aero(kaecl,isect) - cmove * rmwCL
          gas (ihcl) = gas(ihcl) + cadd
          ctot = ctot - cmove

	  endif ! HCL move
	  endif ! HNO3 move
	  ctot = -ctot

        endif ! Basic/Acidic

        if (lprint.and.(ctot.ne.0)) then
	  write(nuaer,*) 'final ctot = ',ctot
	endif

c write diagnostic message if ctot != 0

	if (ctot.ne.0.) call aerotext(0,'N',isect,ctot)

c check that all species are non-negative
	do ispec=1,naspec
	  if (aero(ispec,isect).lt.atol) then
	    write(*,*)'Error in neutralization routine'
	    write(*,'("aero(",i2,",",i2,") = ",g12.5)')
     1	      ispec,isect,aero(ispec,isect)
	    write(nutrc,*)'Error in neutralization routine'
	    write(nutrc,'("aero(",i2,",",i2,") = ",g12.5)')
     1	      ispec,isect,aero(ispec,isect)
	    write(nuaer,*)'Error in neutralization routine'
	    write(nuaer,'("aero(",i2,",",i2,") = ",g12.5)')
     1	      ispec,isect,aero(ispec,isect)
	    stop 'error'
	  else
	    if (aero(ispec,isect).lt.0) aero(ispec,isect)=0.
	  endif
	enddo

	  if (gas(inh3) .lt. gtol) then
	    write(*,*)'Error in neutralization routine'
	    write(nutrc,*)'Error in neutralization routine'
	    write(nuaer,*)'Error in neutralization routine'
	    write(*,'("NH3 = ",g12.5)')gas(inh3)
	    write(nutrc,'("NH3 = ",g12.5)')gas(inh3)
	    write(nuaer,'("NH3 = ",g12.5)')gas(inh3)
	    stop 'error'
	  else
	    if (gas(inh3) .lt. 0.) gas(inh3) = 0.
	  endif
	  if (gas(ihno3) .lt. gtol) then
	    write(*,*)'Error in neutralization routine'
	    write(nutrc,*)'Error in neutralization routine'
	    write(nuaer,*)'Error in neutralization routine'
	    write(*,'("HNO3 = ",g12.5)')gas(ihno3)
	    write(nutrc,'("HNO3 = ",g12.5)')gas(ihno3)
	    write(nuaer,'("HNO3 = ",g12.5)')gas(ihno3)
	    stop 'error'
	  else
	    if (gas(ihno3) .lt. 0.) gas(ihno3) = 0.
	  endif
	  if (gas(ihcl) .lt. gtol) then
	    write(*,*)'Error in neutralization routine'
	    write(nutrc,*)'Error in neutralization routine'
	    write(nuaer,*)'Error in neutralization routine'
	    write(*,'("HCL = ",g12.5)')gas(ihcl)
	    write(nutrc,'("HCL = ",g12.5)')gas(ihcl)
	    write(nuaer,'("HCL = ",g12.5)')gas(ihcl)
	    stop 'error'
	  else
	    if (gas(ihcl) .lt. 0.) gas(ihcl) = 0.
	  endif

      enddo ! isect loop
c
c all done
c
      return
      end
c----------------------------------------------------------------------- tefacs
      subroutine tefacs(dp,rn,alpha,temp,nsect,fac)
c
c calculate the transport moments for each size section
c
c inputs:
c   dp    - section size
c   rn    - number of partihcles per section
c   alpha - accommodation coefficient
c   temp  - temperature (Kelvin)
c   nsect - number of sections
c
c output:
c   fac   - normalized transport moment factors
c
      dimension dp(*),rn(*),fac(*)
      double precision temp
c
c data statements
c
      data rlambda/0.065/
c
c calculate factors
c
      factot = 0.0
      do isect = 1,nsect
        fac(isect) = rn(isect)*dp(isect)/(1.0+rlambda/(alpha*dp(isect)))
        factot = factot + fac(isect)
      enddo
c
c normalize
c
      do isect = 1,nsect
        fac(isect) = fac(isect)/factot
      enddo
c
c all done
      return
      end
c-----------------------------------------------------------------------

      subroutine dumpconc(nuout,temp,rh,gas,ng,atot,na)

c     by Stefan Musarra, Sonoma Technology Inc.

c     write the input variables for the stand-alone version of the
c     equilibrium code to file

      include 'nsect.inc'
      include 'param.inc'
      dimension gas(ng),atot(na)
      double precision rh,temp

c      write(nuout,'(1pg14.7,5x,1pg14.7)')temp,rh
c      write(nuout,'(1pg14.7,5x,a4)')gas(isulf),'HSO4'
c      write(nuout,'(1pg14.7,5x,a4)')gas(inh3),'NH3'
c      write(nuout,'(1pg14.7,5x,a4)')gas(ihno3),'HNO3'
c      write(nuout,'(1pg14.7,5x,a4)')gas(ihcl),'HCL'
c      write(nuout,'(1pg14.7,5x,a4)')gas(iorgg),'COC'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaena),'NA+'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaeh),'H+'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaenh4),'NH4+'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaeno3),'NO3-'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaecl),'CL-'
cc      write(nuout,'(1pg14.7,5x,a4)')atot(kaeso4),'SO4='
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaewat),'H2O'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaeec),'EC'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaeo),'OC'
c      write(nuout,'(1pg14.7,5x,a4)')atot(kaecr),'OTR'

      return
      end

c-----------------------------------------------------------------------
      subroutine dumpinit(iocell)

c     by Stefan Musarra, Sonoma Technology Inc.

c     write the header of variable names for the aerosol box-model file

      include 'nsect.inc'
      include 'param.inc'
      include 'chparm.cmd'
      parameter(ntot=ngtotal+(nsectmax)*naspec)
      character*8 ctemp,crh,cspec(ntot),
     1 cdpb(nsectmax),cspec1*1
      character*2 csect

      ctemp='temp  '
      crh='rh    '
      do i=1,ngtotal+(nsect+ndrop)*naspec
	do j=1,8
c	  write(cspec1,'(a1)')mspec(j,i)
	  cspec(i)(j:j)=cspec1
	enddo
c	write(*,'(a)')cspec(i)
      enddo

      do j=1,nsect
	if (j.lt.10) then
c	  write(csect,'(i1)')j
	else
c	  write(csect,'(i2)')j
	endif
	cdpb(j)='dpb.'//csect
      enddo
      j=nsect+1
      if (j.lt.10) then
c        write(csect,'(i1)')j
      else
c        write(csect,'(i2)')j
      endif
      cdpb(j)='dpb.'//csect

c      write(iocell)ctemp,crh,(cspec(i),i=1,ntot),
c     1	(cdpb(j),j=1,nsect+1)

      return
      end

c-----------------------------------------------------------------------

      subroutine dumpall(iocell,label,temp,rh,dump_gas,ngas,
     1	dump_aero,naspec,nsect,dpb)

c     write gas and aero concentrations to binary aerosol 
c     box-model file

      dimension dump_gas(ngas),dump_aero(naspec,nsect),dpb(nsect+1)
      character*80 label
      double precision rh,temp

c      write(iocell)label
c      write(iocell)temp,rh,(gas(i),i=1,ngas),
c     1	((aero(i,j),i=1,naspec),j=1,nsect),(dpb(j),j=1,nsect+1)

      return
      end

c-----------------------------------------------------------------------

      subroutine writegas(nunit,gas,label)

      include 'nsect.inc'
      include 'param.inc'
      dimension gas(*)
      character*(*)label

c      write(nunit,'(/,a60)')label
c      write(nunit,*)'hso4:',gas(isulf)
c      write(nunit,*)'nh3 :',gas(inh3)
c      write(nunit,*)'hno3:',gas(ihno3)
c      write(nunit,*)'hcl :',gas(ihcl)
c      write(nunit,*)'coc :',gas(iorgg)

      return
      end
c-----------------------------------------------------------------------

      subroutine writevec(nunit,vec,n,n1,n2,cvar,label)

      dimension vec(n)
      character*12 cvar
      character*60 label

c      write(nunit,'(/,1x,a)') label
c      write(nunit,'(6x,a)') cvar
      do i=n1,n2
c	write(nunit,'(i4,2x,g12.5)')i,vec(i)
      enddo

      return
      end


c-----------------------------------------------------------------------

      subroutine write2vec(nunit,vec1,vec2,
     1  n,n1,n2,cvar1,cvar2,label)
      
      character*12 cvar1,cvar2
      character*60 label
      dimension vec1(n),vec2(n)

c      write(nunit,'(/,1x,a)') label
c      write(nunit,'(6x,2(a12,2x))') cvar1,cvar2
      do i=n1,n2
c	write(nunit,'(i4,2x,g12.5,2x,g12.5)')i,vec1(i),vec2(i)
      enddo

      return
      end

c-----------------------------------------------------------------------

      subroutine write3vec(nunit,vec1,vec2,vec3,
     1  n,n1,n2,cvar1,cvar2,cvar3,label)
      
      character*12 cvar1,cvar2,cvar3
      character*60 label
      dimension vec1(n),vec2(n),vec3(n)

c      write(nunit,'(/,1x,a)') label
c      write(nunit,'(6x,3(a12,2x))') cvar1,cvar2,cvar3
      do i=n1,n2
c	write(nunit,'(i4,3(2x,g12.5))')i,vec1(i),vec2(i),vec3(i)
      enddo

      return
      end

c-----------------------------------------------------------------------

      subroutine write4vec(nunit,vec1,vec2,vec3,vec4,
     1  n,n1,n2,cvar1,cvar2,cvar3,cvar4,label)
      
      character*12 cvar1,cvar2,cvar3,cvar4
      character*60 label
      dimension vec1(n),vec2(n),vec3(n),vec4(n)

c      write(nunit,'(/,1x,a)') label
c      write(nunit,'(6x,4(a12,2x))') cvar1,cvar2,cvar3,cvar4
      do i=n1,n2
c	write(nunit,'(i4,4(2x,g12.5))')i,vec1(i),vec2(i),vec3(i),vec4(i)
      enddo

      return
      end

c-----------------------------------------------------------------------

      subroutine checkgas(isulf,inh3,ihno3,ihcl,gas,gas0,aero,aero0,
     &                    temp,rh,nsect,naspec,ngtotal)

c.......................................................................
      parameter(gtol=-1.e-1) 	! most negative value of gas phase (ppmv)
				! allowed to be zeroed out 
      include 'param.inc'
      include 'cntrol.cmd'  ! for current cell number and nutrc
      include 'filcon.cmd'  ! for nubox
      character*80 label
      dimension gas(*),gas0(*),aero(naspec,nsect),aero0(naspec,nsect)
      parameter(ttol = 1.e-20)  ! minimum amount of aerosol which can
				! be  borrowed to add to gas phase
      double precision rh,temp
      integer isulf,inh3,ihno3,ihcl
c.......................................................................

      if (gas(isulf).lt.0) then

	! Write diagnostic message
	call aerotext(0,'Z',ngc4,gas(isulf))

	! Determine if there is enough mass to borrow from aerosol phase
	totspec = 0.
	do isect=1,nsect
	  totspec = totspec + aero(kaeso4,isect)
	enddo
	totspec = totspec * factso4	! ppmv gas equivalent

	if (totspec.lt.abs(gas(isulf))) then
	  write(nutrc,*)'HSO4 less than minimum value ',gas(isulf)
	  write(nutrc,*)'Equivalent aerosol SO4 = ',totspec
	  write(nutrc,*)'cell = ',icell0,jcell0,kcell0
	  write(nutrc,*)'temp,rh = ',temp,rh
	  write(nuaer,*)'HSO4 less than minimum value ',gas(isulf)
	  write(nuaer,*)'Equivalent aerosol SO4 = ',totspec
	  write(nuaer,*)'cell = ',icell0,jcell0,kcell0
	  write(nuaer,*)'temp,rh = ',temp,rh
	  write(*,*)'HSO4 less than minimum value ',gas(isulf)
	  write(*,*)'Equivalent aerosol SO4 = ',totspec
	  write(*,*)'cell = ',icell0,jcell0,kcell0
	  write(*,*)'temp,rh = ',temp,rh
	  label = 'HSO4 less than minimum value'
	  call dumpall(nubox,label,temp,rh,gas0,ngtotal,
     1	    aero0,naspec,nsect,dpb)
	  gdiff = totspec - abs(gas(isulf))
	  if (gdiff.lt.gtol) then
	    stop 'Error in aeroaq.f'
	  endif
	endif

	! Borrow from aerosol phase
	cmove = abs(gas(isulf))
	gas(isulf)=0.
	if (totspec.gt.ttol) then
	tfactor = (totspec - cmove)/totspec
	if (tfactor.lt.0) tfactor=0.
	do isect = 1,nsect
	  aero(kaeso4,isect) = aero(kaeso4,isect) * tfactor
	enddo
	endif

      endif

      if (gas(inh3).lt.0) then

	! Write diagnostic message
	call aerotext(0,'Z',ngca,gas(inh3))

	! Determine if there is enough mass to borrow from aerosol phase
	totspec = 0.
	do isect=1,nsect
	  totspec = totspec + aero(kaenh4,isect)
	enddo
	totspec = totspec * factnh4	! ppmv gas equivalent

        if (totspec.lt.abs(gas(inh3))) then
	  write(nutrc,*)'NH3 less than minimum value ',gas(inh3)
	  write(nutrc,*)'Equivalent aerosol NH3 = ',totspec
	  write(nutrc,*)'cell = ',icell0,jcell0,kcell0
	  write(nutrc,*)'temp,rh = ',temp,rh
	  write(nuaer,*)'NH3 less than minimum value ',gas(inh3)
	  write(nuaer,*)'Equivalent aerosol NH3 = ',totspec
	  write(nuaer,*)'cell = ',icell0,jcell0,kcell0
	  write(nuaer,*)'temp,rh = ',temp,rh
	  write(*,*)'NH3 less than minimum value ',gas(inh3)
	  write(*,*)'Equivalent aerosol NH3 = ',totspec
	  write(*,*)'cell = ',icell0,jcell0,kcell0
	  write(*,*)'temp,rh = ',temp,rh
	  label = 'NH3 less than minimum value'
	  call dumpall(nubox,label,temp,rh,gas0,ngtotal,
     1	    aero0,naspec,nsect,dpb)
	  gdiff = totspec - abs(gas(inh3))
	  if (gdiff.lt.gtol) then
	    stop 'Error in aeroaq.f'
	  endif
	endif

	! Borrow from aerosol phase
	cmove = abs(gas(inh3))
	gas(inh3)=0.
	if (totspec.gt.ttol) then
	tfactor = (totspec - cmove)/totspec
	if (tfactor.lt.0) tfactor=0.
	do isect = 1,nsect
	  aero(kaenh4,isect) = aero(kaenh4,isect) * tfactor
	enddo
	endif

      endif

      if (gas(ihno3).lt.0) then

	! Write diagnostic message
	call aerotext(0,'Z',ngcn,gas(ihno3))

	! Determine if there is enough mass to borrow from aerosol phase
	totspec = 0.
	do isect=1,nsect
	  totspec = totspec + aero(kaeno3,isect)
	enddo
	totspec = totspec * factno3	! ppmv gas equivalent

        if (totspec.lt.abs(gas(ihno3))) then
	  write(nutrc,*)'HNO3 less than minimum value ',gas(ihno3)
	  write(nutrc,*)'Equivalent aerosol HNO3 = ',totspec
	  write(nutrc,*)'cell = ',icell0,jcell0,kcell0
	  write(nutrc,*)'temp,rh = ',temp,rh
	  write(nuaer,*)'HNO3 less than minimum value ',gas(ihno3)
	  write(nuaer,*)'Equivalent aerosol HNO3 = ',totspec
	  write(nuaer,*)'cell = ',icell0,jcell0,kcell0
	  write(nuaer,*)'temp,rh = ',temp,rh
	  write(*,*)'HNO3 less than minimum value ',gas(ihno3)
	  write(*,*)'Equivalent aerosol HNO3 = ',totspec
	  write(*,*)'cell = ',icell0,jcell0,kcell0
	  write(*,*)'temp,rh = ',temp,rh
	  label = 'HNO3 less than minimum value'
	  call dumpall(nubox,label,temp,rh,gas0,ngtotal,
     1	    aero0,naspec,nsect,dpb)
	  gdiff = totspec - abs(gas(ihno3))
	  if (gdiff.lt.gtol) then
	    stop 'Error in aeroaq.f'
	  endif
	endif

	! Borrow from aerosol phase
	cmove = abs(gas(ihno3))
	gas(ihno3)=0.
	if (totspec.gt.ttol) then
	tfactor = (totspec - cmove)/totspec
	if (tfactor.lt.0) tfactor=0.
	do isect = 1,nsect
	  aero(kaeno3,isect) = aero(kaeno3,isect) * tfactor
	enddo
	endif

      endif

      if (gas(ihcl).lt.0) then

	! Write diagnostic message
	call aerotext(0,'Z',ngcc,gas(ihcl))

	! Determine if there is enough mass to borrow from aerosol phase
	totspec = 0.
	do isect=1,nsect
	  totspec = totspec + aero(kaecl,isect)
	enddo
	totspec = totspec * factcl	! ppmv gas equivalent

        if (totspec.lt.abs(gas(ihcl))) then
	  write(nutrc,*)'HCl less than minimum value ',gas(ihcl)
	  write(nutrc,*)'Equivalent aerosol HCl = ',totspec
	  write(nutrc,*)'cell = ',icell0,jcell0,kcell0
	  write(nutrc,*)'temp,rh = ',temp,rh
	  write(nuaer,*)'HCl less than minimum value ',gas(ihcl)
	  write(nuaer,*)'Equivalent aerosol HCl = ',totspec
	  write(nuaer,*)'cell = ',icell0,jcell0,kcell0
	  write(nuaer,*)'temp,rh = ',temp,rh
	  write(*,*)'HCl less than minimum value ',gas(ihcl)
	  write(*,*)'Equivalent aerosol HCl = ',totspec
	  write(*,*)'cell = ',icell0,jcell0,kcell0
	  write(*,*)'temp,rh = ',temp,rh
	  label = 'HCl less than minimum value'
	  call dumpall(nubox,label,temp,rh,gas0,ngtotal,
     1	    aero0,naspec,nsect,dpb)
	  gdiff = totspec - abs(gas(ihcl))
	  if (gdiff.lt.gtol) then
	    stop 'Error in aeroaq.f'
	  endif
	endif

	! Borrow from aerosol phase
	cmove = abs(gas(ihcl))
	gas(ihcl)=0.
	if (totspec.gt.ttol) then
	tfactor = (totspec - cmove)/totspec
	if (tfactor.lt.0) tfactor=0.
	do isect = 1,nsect
	  aero(kaecl,isect) = aero(kaecl,isect) * tfactor
	enddo
	endif

      endif

      return
      end

c-----------------------------------------------------------------------

      subroutine eqbal(ihno3,inh3,ihcl,isulf,gas,aerotot,temp,icall)

c     by Stefan Musarra, Sonoma Technology Inc.

c     This subroutine performs a mass balance calculation around the
c     equilibrium routine and corrects errors in the balance by first
c     adding mass the aerosol phase, and second by adjusting the mass
c     in the gas phase.
c.......................................................................
      include 'nsect.inc'         ! for nsect for chparm.cmd
      include 'param.inc'         ! for kaeno3, kaenh4
      include 'chparm.cmd' ! for nsmax, mxspec for chdata.cmd
cmj      include 'chdata.cmd' ! for khno3, knh3
      include 'cntrol.cmd' ! for PrintBug
      include 'filcon.cmd' ! for nuaer
cmj -- for calulations associated to gong-cho/racm chemical mechanism:$
      include 'gongcho.inc'
      dimension gas(mxspec),aerotot(naspec)
      double precision temp
      integer ihno3,inh3,ihcl,isulf
      common/ebalance/ ppmhno3a, ppmnh3a, ppmhcla, ppmhso4a,
     1                 ppmno3a,  ppmnh4a, ppmcla,  ppmso4a
c.......................................................................

      if (icall.eq.1) then
        ! These are the gas-phase concentrations in PPM
cmj -- original code: 
cmj        ppmhno3a = gas(khno3)
cmj        ppmnh3a  = gas(knh3)
cmj        ppmhcla  = gas(khcl)
cmj        ppmhso4a = gas(khso4)
        ppmhno3a = gas(ihno3)
        ppmnh3a  = gas(inh3)
        ppmhcla  = gas(ihcl)
        ppmhso4a = gas(isulf)
C-------------------------------------------------------
cmj -- in the whole suroutine, khno3 is changed for HNO3
cmj --                         knh3 is changed for NH3
cmj --                         khcl is changed for HCL
cmj --                         khso4 is changed for SULF
C-------------------------------------------------------
        ! These are the aerosol-phase concentrations in PPM
        ppmno3a = aerotot(kaeno3)*factno3
        ppmnh4a = aerotot(kaenh4)*factnh4
        ppmcla  = aerotot(kaecl)*factcl
        ppmso4a = aerotot(kaeso4)*factso4
	return
      else
        ! These are the gas-phase concentrations in PPM
        ppmhno3b = gas(ihno3)
        ppmnh3b  = gas(inh3)
        ppmhclb  = gas(ihcl)
        ppmhso4b = gas(isulf)
        ! These are the aerosol-phase concentrations in PPM
        ppmno3b = aerotot(kaeno3)*factno3
        ppmnh4b = aerotot(kaenh4)*factnh4
        ppmclb  = aerotot(kaecl)*factcl
        ppmso4b = aerotot(kaeso4)*factso4
        ! Calculate the errors in PPM
        errno3 = ppmhno3b + ppmno3b - (ppmhno3a + ppmno3a)
        errnh3 = ppmnh3b  + ppmnh4b - (ppmnh3a  + ppmnh4a)
        errhcl  = ppmhclb  + ppmclb  - (ppmhcla  + ppmcla)
        errhso4 = ppmhso4b + ppmso4b - (ppmhso4a + ppmso4a)

	if (PrintBug) then
        ! Write out to standard output (screen) and to aerosol output file.
        write(*,22)
        write(nuaer,22)
        write(*,24)
        write(nuaer,24)
        write(*,26)'NH4+',ppmnh3a,ppmnh3b,ppmnh4a,ppmnh4b,errnh3
        write(nuaer,26)'NH4+',ppmnh3a,ppmnh3b,ppmnh4a,ppmnh4b,errnh3
        write(*,26)'NO3-',ppmhno3a,ppmhno3b,ppmno3a,ppmno3b,errno3
        write(nuaer,26)'NO3-',ppmhno3a,ppmhno3b,ppmno3a,ppmno3b,errno3
        write(*,26)'CL-',ppmhcla,ppmhclb,ppmcla,ppmclb,errhcl
        write(nuaer,26)'CL-',ppmhcla,ppmhclb,ppmcla,ppmclb,errhcl
        write(*,26)'SO4=',ppmhso4a,ppmhso4b,ppmso4a,ppmso4b,errhso4
        write(nuaer,26)'SO4=',ppmhso4a,ppmhso4b,ppmso4a,ppmso4b,errhso4
	endif ! PrintBug

      endif
22    format(/,'Equilibrium routine mass balance ',
     1  '(ppm gas equivalent):')
24    format('species      gas in      gas out      aero in',
     1       '     aero out   correction')
26    format(a6,5(1x,g12.5))

c     Negative NH3
      if (gas(inh3).lt.0) then
	! Write diagnostic message
	call aerotext(0,'Z',ngca,gas(inh3))
c       Transfer NH4 from aerosol
        ppmnh4b = aerotot(kaenh4)*factnh4
	cmove = abs(gas(inh3))
	if (cmove.gt.ppmnh4b) then
	  closs = ppmnh4b - cmove
	  cmove = ppmnh4b
	endif
	gas(inh3) = 0.
	aerotot(kaenh4) = aerotot(kaenh4) - cmove / factnh4
      endif

c     Negative HNO3
      if (gas(ihno3).lt.0) then
	! Write diagnostic message
	call aerotext(0,'Z',ngcn,gas(ihno3))
c       Transfer HNO3 from aerosol
        ppmno3b = aerotot(kaeno3)*factno3
	cmove = abs(gas(ihno3))
	if (cmove.gt.ppmno3b) then
	  closs = ppmno3b - cmove
	  cmove = ppmno3b
	endif
	gas(ihno3) = 0.
	aerotot(kaeno3) = aerotot(kaeno3) - cmove / factno3
      endif

c     Negative HCL
      if (gas(ihcl).lt.0) then
	! Write diagnostic message
	call aerotext(0,'Z',ngcc,gas(ihcl))
c       Transfer HCL from aerosol
        ppmclb  = aerotot(kaecl)*factcl
	cmove = abs(gas(ihcl))
	if (cmove.gt.ppmclb) then
	  closs = ppmclb - cmove
	  cmove = ppmclb
	endif
	gas(ihcl) = 0.
	aerotot(kaecl) = aerotot(kaecl) - cmove / factcl
      endif

c     Negative HSO4
      if (gas(isulf).lt.0) then
	! Write diagnostic message
	call aerotext(0,'Z',ngc4,gas(isulf))
c       Transfer HSO4 from aerosol
        ppmso4b = aerotot(kaeso4)*factso4
	cmove = abs(gas(isulf))
	if (cmove.gt.ppmso4b) then
	  closs = ppmso4b - cmove
	  cmove = ppmso4b
	endif
	gas(isulf) = 0.
	aerotot(kaeso4) = aerotot(kaeso4) - cmove / factso4
      endif

c     Correct all imbalances
      call fixEQ(gas(inh3) ,aerotot(kaenh4),factnh4,errnh3 ,ngca)
      call fixEQ(gas(ihno3),aerotot(kaeno3),factno3,errno3 ,ngcn)
      call fixEQ(gas(ihcl) ,aerotot(kaecl ),factcl ,errhcl ,ngcc)
      call fixEQ(gas(isulf),aerotot(kaeso4),factso4,errhso4,ngc4)

      return
      end

c-----------------------------------------------------------------------

      subroutine fixEQ(gas,aero,fact,err,ng)

c     by Stefan Musarra, Sonoma Technology Inc.

c     This subroutine adjusts a mass imbalance in the equilibrium routine.

c     inputs:
c
c     gas	gas concentrations (ppm)
c     aero	aerosol concentrations (ug/m^3)
c     err	error (gas equivalent ppm)
c     ng	local index of gas species
c
c     outputs:
c
c     gas	corrected gas concentrations (ppm)
c     aero	corrected aerosol concentrations (ug/m^3)
c.......................................................................
      ! Remove excess first from gas, then from aerosol
      if (err.gt.0) then
	if (gas.ge.err) then
	  gas = gas - err
	else
	  cmove = (err - gas) / fact
	  gas = 0.
	  if (aero.gt.cmove) then
	    aero = aero - cmove
	  else
	    excess = cmove - aero
	    aero = 0
	    call aerotext(0,'D',ng,excess)
	  endif
	endif
      ! Add deficient to aerosol
      else if (err.lt.0) then
	cmove = -err / fact
	aero = aero + cmove
      endif

      return
      end

c-----------------------------------------------------------------------

      subroutine neutbal(gas,aero,ntot,temper,icall)

c     by Stefan Musarra, Sonoma Technology Inc.

c.......................................................................
      include 'nsect.inc'         ! for nsect, naspec 
      include 'param.inc'         ! for kaeno3, kaenh4, kaecl, kaeso4,
				  ! conversion factors from ugm3 to ppm
      include 'chparm.cmd' ! for nsmax, mxspec for chdata.cmd
      include 'chdata.cmd' ! for khno3, knh3, khcl, khso4
      include 'cntrol.cmd' ! for nutrc
      include 'filcon.cmd' ! for nuaer
      dimension gas(ngtotal),aero(naspec,ntot)
      common/nbalance/ ppmhno3a, ppmnh3a, ppmhcla, ppmhso4a,
     1                 ppmno3a,  ppmnh4a, ppmcla,  ppmso4a
      double precision temper
c.......................................................................

      if (icall.eq.1) then
        ! These are the gas-phase concentrations in PPM
        ppmhno3a = gas(khno3)
        ppmnh3a  = gas(knh3)
        ppmhcla  = gas(khcl)
        ppmhso4a = gas(khso4)
        ! Initialize the variables for the aerosol totals
        ppmno3a = 0.
        ppmnh4a = 0.
        ppmcla  = 0.
        ppmso4a = 0.
        ! Loop aerosol bins and sum up species in equivalent gas PPM
        do js=1,ntot
          ppmno3a = ppmno3a + aero(kaeno3,js)*factno3
          ppmnh4a = ppmnh4a + aero(kaenh4,js)*factnh4
          ppmcla  = ppmcla  + aero(kaecl,js)*factcl
          ppmso4a = ppmso4a + aero(kaeso4,js)*factso4
        enddo
      else
        ! These are the gas-phase concentrations in PPM
        ppmhno3b = gas(khno3)
        ppmnh3b  = gas(knh3)
        ppmhclb  = gas(khcl)
        ppmhso4b = gas(khso4)
        ! Initialize the variables for the aerosol totals
        ppmno3b = 0.
        ppmnh4b = 0.
        ppmclb  = 0.
        ppmso4b = 0.
        ! Loop aerosol bins and sum up species in equivalent gas PPM
        do js=1,ntot
          ppmno3b = ppmno3b + aero(kaeno3,js)*factno3
          ppmnh4b = ppmnh4b + aero(kaenh4,js)*factnh4
          ppmclb  = ppmclb  + aero(kaecl,js)*factcl          
          ppmso4b = ppmso4b + aero(kaeso4,js)*factso4
        enddo
        ! Calculate the errors in PPM
        errno3 = ppmhno3b + ppmno3b - (ppmhno3a + ppmno3a)
        errnh3 = ppmnh3b  + ppmnh4b - (ppmnh3a  + ppmnh4a)
        errhcl  = ppmhclb  + ppmclb  - (ppmhcla  + ppmcla)
        errhso4 = ppmhso4b + ppmso4b - (ppmhso4a + ppmso4a)
        ! Write out to standard output (screen) and to sim output file.
c       write(*,22)
c       write(nutrc,22)
        write(nuaer,22)
c       write(*,24)
c       write(nutrc,24)
        write(nuaer,24)
c       write(*,26)'NH4+',ppmnh3a,ppmnh3b,ppmnh4a,ppmnh4b,errnh3
c       write(nutrc,26)'NH4+',ppmnh3a,ppmnh3b,ppmnh4a,ppmnh4b,errnh3
        write(nuaer,26)'NH4+',ppmnh3a,ppmnh3b,ppmnh4a,ppmnh4b,errnh3
c       write(*,26)'NO3-',ppmhno3a,ppmhno3b,ppmno3a,ppmno3b,errno3
c       write(nutrc,26)'NO3-',ppmhno3a,ppmhno3b,ppmno3a,ppmno3b,errno3
        write(nuaer,26)'NO3-',ppmhno3a,ppmhno3b,ppmno3a,ppmno3b,errno3
c       write(*,26)'CL-',ppmhcla,ppmhclb,ppmcla,ppmclb,errhcl
c       write(nutrc,26)'CL-',ppmhcla,ppmhclb,ppmcla,ppmclb,errhcl
        write(nuaer,26)'CL-',ppmhcla,ppmhclb,ppmcla,ppmclb,errhcl
c       write(*,26)'SO4=',ppmhso4a,ppmhso4b,ppmso4a,ppmso4b,errhso4
c       write(nutrc,26)'SO4=',ppmhso4a,ppmhso4b,ppmso4a,ppmso4b,errhso4
        write(nuaer,26)'SO4=',ppmhso4a,ppmhso4b,ppmso4a,ppmso4b,errhso4
      endif
22    format(/,'Neutralization routine mass balance:')
24    format('species      gas in      gas out      aero in',
     1       '     aero out        error')
26    format(a6,5(1x,g12.5))

      return
      end
c-----------------------------------------------------------------------

      subroutine aerotext(icalc,cflag,ibinspec,value)

c     by Stefan Musarra, Sonoma Technology Inc.

c     This subroutine writes out the input flag and value to the
c     diagnostic file.  The definitions of the flags are:
c
c     B       Debug: print cell and time only
c     U       Unable to calculate new section cut point
c     F       Failed calculation
c     S       Successful calculation
c     M       Boundaries moved too much
c     C       Boundaries too close
c     G       Use geometric-mean boundaries
c     Z       Zeroed out negative gas species
c     E       Gridcell is empty
c     N       Bin is not completely neutralized
c     T       More aerosol transported to gas than exists
c     D       Deficient amount to correct equilibrium routine
c.......................................................................
      include 'cntrol.cmd'
      include 'filcon.cmd'
      include 'param.inc'
      common /atext/iline,ilast,jlast,klast
      parameter (nlines = 30)	! repeat heading every nlines
      parameter (ztol = -1.e-8)	! do not print out negative values
				! greater than atol
      character*1 cflag, gasname*4
      logical PrintAll
      data ifirst/0/
      parameter(maxflags=12)
      character*1 aflags
      character*60 atext
      dimension aflags(maxflags),atext(maxflags)
      data aflags(1) /'B'/
      data atext(1)  /'Debug: print cell and time only'/
      data aflags(2) /'U'/
      data atext(2)  /'Unable to calculate new section cut point'/
      data aflags(3) /'F'/
      data atext(3)  /'Failed calculation'/
      data aflags(4) /'S'/
      data atext(4)  /'Successful calculation'/
      data aflags(5) /'M'/
      data atext(5)  /'Boundaries moved too much'/
      data aflags(6) /'C'/
      data atext(6)  /'Boundaries too close'/
      data aflags(7) /'G'/
      data atext(7)  /'Use geometric-mean boundaries'/
      data aflags(8) /'Z'/
      data atext(8)  /'Zeroed out negative gas species'/
      data aflags(9) /'E'/
      data atext(9)  /'Gridcell is empty'/
      data aflags(10) /'N'/
      data atext(10)  /'Bin is not completely neutralized'/
      data aflags(11) /'T'/
      data atext(11)  /'More aerosol transported to gas than exists'/
      data aflags(12) /'D'/
      data atext(12)  
     1		    /'Deficient amount to correct equilibrium routine'/
c.......................................................................

      ! PRODUCTION RUNS VERSION (comment out the next executable line
      ! if this is not a production run)
      ! Do not write out anything to the aerosol diagnostic file unless
      ! AeroBug == TRUE for the production runs to save on disk space
      if (.not.AeroBug) return

      ! Note: for this to print only for the very first call to the
      ! routine, the program must be compiled with the the compiler
      ! option that saves subroutine local variables between calls
      if (ifirst.eq.0) then
	write(nuaer,2)
	write(nuaer,4)(aflags(i),atext(i),i=1,maxflags)
	write(nuaer,6)
	write(nuaer,10)
	ifirst = 1
      endif

      if ((kcell0.eq.klast).and.(jcell0.eq.jlast).and.
     1	  (icell0.eq.ilast)) then
	PrintAll = .false.
      else
	PrintAll = .true.
	ilast = icell0
	jlast = jcell0
	klast = kcell0
      endif

      iline = iline + 1
      if (iline.eq.nlines) then
	write(nuaer,10)
	iline = 0
	PrintAll = .true.
      endif


      if ((cflag.eq.'U').or.(cflag.eq.'F').or.
     1	  (cflag.eq.'M').or.(cflag.eq.'C').or.(cflag.eq.'G')) then
	if (PrintAll) then
	  write(nuaer,20)ttime,icell0,jcell0,kcell0,icalc,cflag,
     1	    ibinspec,value
	else
	  write(nuaer,30)icalc,cflag,ibinspec,value
	endif
      else if (cflag.eq.'S') then
	if (PrintAll) then
	  write(nuaer,40)ttime,icell0,jcell0,kcell0,icalc,cflag,value
	else
	  write(nuaer,50)icalc,cflag,value
	endif
      else if (cflag.eq.'E') then
	if (PrintAll) then
	  write(nuaer,20)ttime,icell0,jcell0,kcell0,icalc,cflag
	else
	  write(nuaer,30)icalc,cflag
	endif
      else if (cflag.eq.'B') then
	if (PrintAll) then
	  write(nuaer,20)ttime,icell0,jcell0,kcell0,icalc,cflag
	else
	  write(nuaer,30)icalc,cflag
	endif
      else if (cflag.eq.'N') then
	if (PrintAll) then
	  write(nuaer,80)ttime,icell0,jcell0,kcell0,cflag,ibinspec,value
	else
	  write(nuaer,90)cflag,ibinspec,value
	endif
      else if ((cflag.eq.'Z').or.(cflag.eq.'T').or.(cflag.eq.'D')) then
	if (value.gt.ztol) then
	  if (iline.gt.0) iline = iline - 1
	  return
	endif
	if ((ibinspec.gt.0).and.(ibinspec.le.ngcspec))then
	  gasname = gaspecnm(ibinspec)(1:4)
	else
	  write(gasname,'(i4)')abs(ibinspec)
	endif
	if (PrintAll) then
	  write(nuaer,60)ttime,icell0,jcell0,kcell0,cflag,gasname,value
	else
	  write(nuaer,70)cflag,gasname,value
	endif
      else
	! debugger
	write(*,*)'fix subroutine aerotext'
      endif

2     format('Key to aerosol module flags:',/)
4     format(a1,4x,a60)
6     format(/,65('_'),/)

      ! label
10    format(/,
     1 'Time   i  j  k  icalc Flag Bin   Transfac   Spec    Value',/)

      ! Time   i  j  k  icalc Flag Bin   Transfac
20    format(f5.2,3(1x,i2),3x,i3,4x,a1,3x,i2,2x,1pe9.2)

      !                 icalc Flag Bin  Transfac
30    format('		 ',i3,4x,a1,3x,i2,2x,1pe9.2)

      ! Time   i  j  k  icalc Flag  -   Transfac
40    format(f5.2,3(1x,i2),3x,i3,4x,a1,7x,1pe9.2)

      !                 icalc Flag  -   Transfac
50    format('		 ',i3,4x,a1,7x,1pe9.2)

      ! Time   i  j  k    -   Flag  -       -       Spec    Value
60    format(f5.2,3(1x,i2),10x,a1,20x,a4,2x,1pe9.2)

      !                       Flag  -       -       Spec    Value
70    format('			',a1,20x,a4,2x,1pe9.2)

      ! Time   i  j  k    -   Flag Bin      -        -      Value
80    format(f5.2,3(1x,i2),10x,a1,3x,i2,21x,1pe9.2)

      !                       Flag Bin      -        -      Value
90    format('			',a1,3x,i2,21x,1pe9.2)

      return
      end
c-----------------------------------------------------------------------
cEOF

