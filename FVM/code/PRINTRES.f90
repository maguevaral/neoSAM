! ===6================================================================72
! ===6================================================================72

      subroutine PRINTRES (swini,lpar,lmes,runname,nx,ny,nz,nc, &
                           time,date0,hour0,rair,cp,p0, &
                           altc,latc,lonc,topo, &
                           rs,rho,v1,v2,v3,pt,hum,tke,dp,pr, &
                           prhyd,pthyd,cc,cc_dep,diva,divb,timepr, &
                           srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
                           srim_tke,srim_cc,                         &
                           srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
                           srex_tke,srex_cc,	                     &	       
			   srex_tot,srex_sens,cdz,zr,  &
			   xc,yc,zc,dzc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Print the results
! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
       implicit none

       include 'dim.h'
! ----------------------------------------------------------------------

! Input
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! logical unit of the message file
      integer nx,ny,nz                         ! number of grid points
      integer nc                               ! number of tracers
      real time                                ! simulation time in [s] (= 0 the starts)
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time
      real rair                                ! ideal gas constant [J.kg-1.K-1]
      real cp                                  ! heat capacity at constant pressure [J.kg-1.K-1]
      real p0                                  ! pressure at sea level [Pa]
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at te volume center
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real xc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real yc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real zc(0:nzm+1,0:nym+1,0:nxm+1)         ! control volume center coordinates
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real topo(0:nym+1,0:nxm+1)               ! altitude of the topograhy
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! humidity after advection
      real dp(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure perturbation
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)         ! passive scalar
      real cc_dep(ncm,0:nym+1,0:nxm+1)         ! passive scalar deposited
      character*256 runname                    ! run name
      real diva(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real divb(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srim_cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for tracers
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy
      real srex_cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for tracers
      real srex_tot(0:nzm+1,0:nym+1,0:nxm+1)              !total impact of pt [W/Kg]
      real srex_sens(0:nzm+1,0:nym+1,0:nxm+1)             !sensible impact of pt [W/Kg]
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Z-direction
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      
      
! Local
      real dtpr                                ! print time step [s]
      real tzone                               ! time in [s]  (local time - UTC)
      real ihzone                              ! hour number of the time zone (local time - UTC)
      real imzone                              ! minutes number of the time zone (local time - UTC)
      real timepr                              ! print time [s]
      integer year                             ! current simulation year
      integer month                            ! current simulation month
      integer day                              ! current simulation day
      integer hour                             ! current simulation hour
      integer min                              ! current simulation minute
      integer second                           ! current simulation second
      character*256 outfile                    ! outfile name
      character*256 line                       ! line
      real ust(0:nym+1,0:nxm+1)                !ustar  
      real tst(0:nym+1,0:nxm+1)                !tstar 
      real wdir(0:nzm+1,0:nym+1,0:nxm+1)        ! wind direction 
      real temp(0:nzm+1,0:nym+1,0:nxm+1)       ! temperature
      real pi ; parameter (pi=3.1416)
      integer iz,iy,ix
      integer lnblnk                           ! intrinsic function which give the last non-blank position in a character chain

      save dtpr
!      save timepr
      save outfile

! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then

       timepr=time

       call printpar(lpar,lmes,runname)                ! print the new parameter file

       call rpprint (lpar,lmes,dtpr,ihzone,imzone)
       tzone=ihzone*3600.+imzone*60.                   ! compute the time zone in second

       outfile=runname(1:lnblnk(runname))//'.cdf'

       if (swini.eq.1) then
        line='Print file: '//outfile
        write(6,*)
        write(6,'(A256)')  line
        write(6,'(A40)') '========================================'
        write(6,*)
       end if

       temp=pt*((dp+prhyd)/p0)**(rair/cp) 

       do iz=0,nz+1
       do iy=0,ny+1
       do ix=0,nx+1
        if (v1(iz,iy,ix).ge.0.) then
         wdir(iz,iy,ix)=(3*pi/2-atan(v2(iz,iy,ix)/v1(iz,iy,ix)))*180./pi
        else
         wdir(iz,iy,ix)=(pi/2-atan(v2(iz,iy,ix)/v1(iz,iy,ix)))*180./pi
        end if 
       end do
       end do
       end do

       do iy=0,ny+1
       do ix=0,nx+1
        ust(iy,ix)=dzc(1,iy,ix)*sqrt(-srim_v1(1,iy,ix)*sqrt((v1(1,iy,ix)**2+v2(1,iy,ix)**2)))
        if (ust(iy,ix).ne.0) then
         tst(iy,ix)=-dzc(1,iy,ix)*(srex_pt(1,iy,ix)+srim_pt(1,iy,ix)*pt(1,iy,ix))/ust(iy,ix)
        else
         tst(iy,ix)=0.
        end if 
       end do
       end do
		
       call printcdf(swini,lpar,lmes,nx,ny,nz,nc,outfile, &
                     time,date0,hour0,altc,lonc,latc,topo, &
                     rs,rho,v1,v2,v3,pt,hum,tke,dp,pr, &
                     temp,prhyd,cc,cc_dep,diva,divb, &
		     srex_tot,srex_sens,ust,tst,wdir,cdz,zr,  &
		     dzc)

       call finddate (lmes,time,date0,hour0, &
                      year,month,day,hour,min,second)

       write(lmes,'(A40)') '-----------------------------------------'
       write(lmes,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)') &
              'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min
       write(lmes,'(A40)') '-----------------------------------------'
       write(6,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)') &
              'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min



       timepr=timepr+dtpr

      end if ! swini

! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

       if (time.ge.timepr) then

        temp=pt*((dp+prhyd)/p0)**(rair/cp) 

        do iz=0,nz+1
        do iy=0,ny+1
        do ix=0,nx+1
         if (v1(iz,iy,ix).ge.0.) then
          wdir(iz,iy,ix)=(3*pi/2-atan(v2(iz,iy,ix)/v1(iz,iy,ix)))*180./pi
         else
          wdir(iz,iy,ix)=(pi/2-atan(v2(iz,iy,ix)/v1(iz,iy,ix)))*180./pi
         end if 
        end do
        end do
        end do

        do iy=0,ny+1
        do ix=0,nx+1
         ust(iy,ix)=dzc(1,iy,ix)*sqrt(-srim_v1(1,iy,ix)*sqrt((v1(1,iy,ix)**2+v2(1,iy,ix)**2)))
         if (ust(iy,ix).ne.0) then
          tst(iy,ix)=-dzc(1,iy,ix)*(srex_pt(1,iy,ix)+srim_pt(1,iy,ix)*pt(1,iy,ix))/ust(iy,ix)
         else
          tst(iy,ix)=0.
         end if 
        end do
        end do
 
        call printcdf(swini,lpar,lmes,nx,ny,nz,nc,outfile, &
                      time,date0,hour0,altc,lonc,latc,topo, &
                      rs,rho,v1,v2,v3,pt,hum,tke,dp,pr, &
                      temp,prhyd,cc,cc_dep,diva,divb, &
		      srex_tot,srex_sens,ust,tst,wdir,cdz,zr,  &
		      dzc)

        call finddate (lmes,time,date0,hour0, &
                       year,month,day,hour,min,second)

        write(lmes,'(A40)') '-----------------------------------------'
        write(lmes,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)') &
               'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min
        write(lmes,'(A40)') '-----------------------------------------'
        write(6,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)') &
               'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min


        timepr=timepr+dtpr

       end if

      end if !swini

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine rpprint (lpar,lmes,dtpr,ihzone,imzone)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!        Reading the input parameters conerning the results printing
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file

! Output:
      real dtpr                                ! print time step [s]
      real ihzone                              ! hour number of the time zone (local time - UTC)
      real imzone                              ! minutes number of the time zone (local time - UTC)

! Local:
      character*256 line

! ----------------------------------------------------------------------


! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

      if (index(line,'Print time step').ne.0) then
        read(lpar,*) dtpr
      end if
      if (index(line,'Time zone').ne.0) then
        read(lpar,*) ihzone,imzone
      end if

      go to 10

 20   continue

      rewind(lpar)

! Change the units in USI
! -----------------------

      dtpr=dtpr*60.         ! change the print time step from minutes in second

      return
      end

! ===6================================================================72
! ===6================================================================72

	subroutine printcdf(swini,lpar,lmes,nx,ny,nz,nc,outfile, &
                            time,date0,hour0,altc,lonc,latc,topo, &
                            rs,rho,v1,v2,v3,pt,hum,tke,dp,pr, &
                            pthyd,prhyd,cc,cc_dep,diva,divb, &
			    srex_tot,srex_sens,ust,tst,wdir,cdz,zr,  &
			    dzc)



!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!---------------------------------------------------------------------
!   Write the results of interpolation in NetCDF format
!---------------------------------------------------------------------

      use cdf
      implicit none
      include 'dim.h'

! Inputs
!-------
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! logical unit of the message file
      integer nx,ny,nz                         ! number of grid points
      character*256 outfile                    ! outfile name
      real time                                ! simulation time in [s] (= 0 the starts)
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at te volume center
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real topo(0:nym+1,0:nxm+1)               ! altitude of the topograhy
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! humidity after advection
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real dp(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure perturbation
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      integer nc                               ! number of tracers	
      real cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)     ! tracer
      real cc_dep(ncm,0:nym+1,0:nxm+1)         ! deposited tracer
      real diva(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real divb(0:nzm+1,0:nym+1,0:nxm+1)        ! air fluxes divergence
      real ust(0:nym+1,0:nxm+1)                 !ustar  
      real tst(0:nym+1,0:nxm+1)                 !tstar 
      real srex_tot(0:nzm+1,0:nym+1,0:nxm+1)              !total impact of pt [W/Kg]
      real srex_sens(0:nzm+1,0:nym+1,0:nxm+1)             !sensible impact of pt [W/Kg]
      real wdir(0:nzm+1,0:nym+1,0:nxm+1)        ! wind direction
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Z-direction
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle


! Local
!------
      real srex_bui(0:nzm+1,0:nym+1,0:nxm+1)          !buildings source 

      character*256 long_name,stmp
      character*256 units
      integer yyyy,mm,dd
      integer dx,dy
      integer i,j,k
      integer iz,iy,ix,ic
      real x(0:nx+1),y(0:ny+1),z(0:nz+1)	
      real lon3D(0:nzm+1,0:nym+1,0:nxm+1)
      real lat3D(0:nzm+1,0:nym+1,0:nxm+1)
      character*2 trname(ncm)
      real cwrk(0:nzm+1,0:nym+1,0:nxm+1)        ! tracer working array
      real cwrk_dep(0:nym+1,0:nxm+1)     ! deposited tracer working array
	
!--------------------------------------------------------------
! tracer names for the output (may be changed for name of species)
		
      trname(1)='c1'
      trname(2)='c2'
      trname(3)='c3'
      trname(4)='c4'
      trname(5)='c5'
      trname(6)='c6'

! Create a netCDF file
!---------------------

      if (swini.eq.1) then
	
       call cdfbegin(outfile,caller='printcdf',create=.true.)
!       call cdfattput('','Conventions','COARDS')
!       call cdfattput('','Source','preproc')
	    	
       call cdfdimput('x',nx+2)
       call cdfdimput('y',ny+2)
       call cdfdimput('z',nz+2)
       	
       j=1
       do i=0,nx+1
        x(i)=lonc(j,i)
       end do
	
       i=1
       do j=0,ny+1
        y(j)=latc(j,i)
       end do
	
       i=1
       j=1
       do k=0,nz+1
        z(k)=altc(k,j,i)
       enddo
	
	
       call cdfvarput('x',x(0:nx+1),(/'x'/))
       call cdfvarput('y',y(0:ny+1),(/'y'/))
       call cdfvarput('z',z(0:nz+1),(/'z'/))
	
      else
	
       call cdfbegin(outfile,caller='printcdf',create=.false.)

      endif ! swini
	
! Define time
!------------	

      yyyy=date0/10000
      mm=(date0-yyyy*10000)/100
      dd=date0-yyyy*10000-mm*100
	
      write(stmp,'(a13,x,i4.4,a1,i2.2,a1,i2.2,x,i2.2,a10)') &
      	 'seconds since',yyyy,'-',mm,'-',dd,hour0,':00:00 UTC'

      call cdftime('time',stmp)
      call cdfvarput('date0',date0,(/'UTC'/))
      call cdfvarput('hour0',hour0,(/'UTC'/))
	
! Write time independent variables
!---------------------------------
	
      if (swini.eq.1) then
	
       do i=0,nx+1
       do j=0,ny+1
       do k=0,nz+1	
        lon3D(k,j,i)=lonc(j,i)
        lat3D(k,j,i)=latc(j,i)
       end do
       end do
       end do
	
 
      call cdfvarput('dzc',dzc(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                       units='m',long_name= &
                      'dzc')
		      
       call cdfvarput('lon',lon3D(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                      units='degrees_east',long_name= &
                      'longitude')
       call cdfvarput('lat',lat3D(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                      units='degrees_north',long_name= &
                      'latitude')
       call cdfvarput('alt',altc(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                      units='m',long_name='altitude')

       call cdfvarput('topo',topo(0:ny+1,0:nx+1),(/'y','x'/), &
                      units='meters a.s.l.',long_name='topography')
	
      endif

! Write time dependent variables
!---------------------------------

         srex_tot=srex_tot*rho
	 srex_sens=srex_sens*rho
	 srex_bui=srex_tot-srex_sens
		

      call cdfvarput('rs',rs(0:ny+1,0:nx+1),(/'y','x'/), &
                       time=time,units='W m-2.', &
                       long_name='solar radiation')
      call cdfvarput('v1',v1(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                        time=time,units='m s-1',long_name= &
                        'wind velocity in the x-direction')
      call cdfvarput('v2',v2(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                        time=time,units='m s-1',long_name= &
                        'wind velocity in the y-direction')
      call cdfvarput('v3',v3(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                        time=time,units='m s-1',long_name= &
                        'wind velocity in the z-direction')	
      call cdfvarput('pt',pt(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='pot. temp. [K]',long_name= &
                     'potential temparature')
      call cdfvarput('hum',hum(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='kg vapor kg-1 dry air', &
                     long_name='absolute humidity')
      call cdfvarput('rho',rho(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='kg m-3',long_name= &
                     'air density')
      call cdfvarput('dp',dp(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='Pa',long_name= &
                     'pressure perturbation')

      call cdfvarput('pr',pr(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='Pa',long_name='air pressure')

      call cdfvarput('prhyd',prhyd(0:nz+1,0:ny+1,0:nx+1),(/'z','y', &
                     'x'/),time=time,units='Pa', &
                     long_name='hydrostatic pressure')
      call cdfvarput('pthyd',pthyd(0:nz+1,0:ny+1,0:nx+1),(/'z','y', &
                     'x'/),time=time,units='K', &
                     long_name='temperature')

      call cdfvarput('tke',tke(0:nz+1,0:ny+1,0:nx+1),(/'z','y', &
                     'x'/),time=time,units='J',long_name='TKE')	
 
     call cdfvarput('diva',diva(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='?',long_name='div after pressure')

     call cdfvarput('divb',divb(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='?',long_name='div before pressure')

     call cdfvarput('srex_tot',srex_tot(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='W/m2',long_name='total source')
     call cdfvarput('srex_sens',srex_sens(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='W/m2',long_name='sensible source')
     call cdfvarput('srex_bui',srex_bui(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='W/m2',long_name='building source')

!Added for Tapom
!---------------

     call cdfvarput('ust',ust(0:ny+1,0:nx+1),(/'y','x'/), &
                     time=time,units='m/s',long_name='ustar')

     call cdfvarput('tst',tst(0:ny+1,0:nx+1),(/'y','x'/), &
                     time=time,units='K',long_name='tstar')
		     
     call cdfvarput('wdir',wdir(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='deg',long_name='wind direction' )		     
		     
     call cdfvarput('cdz',cdz(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/), &
                     time=time,units='m2/s',long_name='cdz' )	


     call cdfvarput('zr',zr(0:ny+1,0:nx+1),(/'y','x'/), &
                     time=time,units='rad',long_name='zr')


      do ic=1,nc
       do ix=0,nx+1
       do iy=0,ny+1

!!        cwrk_dep(iy,ix)=cc_dep(ic,iy,ix)
       do iz=0,nz+1
        cwrk(iz,iy,ix)=cc(ic,iz,iy,ix)
       enddo
       enddo
       enddo

       call cdfvarput(trname(ic),cwrk(0:nz+1,0:ny+1,0:nx+1), &
                    (/'z','y', &
                     'x'/),time=time,units='-', &
                     long_name=trname(ic))
!!
!!      call cdfvarput(trname(ic)//'_dep',cwrk_dep(0:ny+1,0:nx+1), &
!!                     (/'y','x'/), &
!!                       time=time,units='-', &
!!                       long_name=trname(ic)//'_dep')
      enddo
    	
	
! Close the NetCDF file
!----------------------

      call cdfend()

      return
      end

! ===6================================================================72
! ===6================================================================72
! ===6================================================================72

      subroutine printpar(lpar,lmes,runname)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!                     Write the new parameter file
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input:
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file
      character*256 runname                    ! run name

! Output:

! Local:
      integer lnewpar                          ! logical unit of the new parameter file
      integer lnblnk                           ! intrinsic function which give the last non-blank position in a character chain
      character*256 newfilepar                 ! new parameter file name
      character*256 line

! ---------------------------------------------------------------------

      lnewpar=20
      newfilepar=runname(1:lnblnk(runname))//'.par'
      open(lnewpar,file=newfilepar,status='unknown')

      rewind(lpar)
 10    read(lpar,'(A256)',END=20) line
       if (index(line,'Running command:').eq.0) then
        write(lnewpar,'(A256)') line
       else
        read(lpar,*)
       end if
      go to 10
 20   rewind(lpar)
      close(lnewpar)

      return
      end

! ===6================================================================72
! ===6================================================================72

