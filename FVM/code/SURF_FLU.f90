! ===6================================================================72
! ===6================================================================72

      subroutine SURF_FLU (swini,lpar,lmes,timepr,time,               &
                           zr,deltar,ah,pi,dl_u,                      &
                           nx,ny,nz,ixs,ixe,iys,iye,izs,ize,          &
                           dt,nhourday,dzc,altc,ustar,tstar,qstar,    &
                           rho,v1,v2,pt,hum,tke,pthyd,prhyd,          &
                           rs,rld,rv,rair,p0,cp,sigma,grav,           &      ! Input
                           srim_v1,srim_v2,srim_v3,srim_pt,srim_hum,  &
                           srim_tke,                                  &
                           srex_v1,srex_v2,srex_v3,srex_pt,srex_hum,  &
                           srex_tke,dlg,hsurf,emsurf,tsurf,           &
			   srex_tot,srex_sens)                         ! Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!               Calculation of the surface fluxes effects
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'
      

! Input
! -----
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points

      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices

      real dt                                  ! time step
      real timepr                              ! print time [s]
      real nhourday			       ! Number of hours from the beginning of the day
      real time                                ! simulation time in [s] (= 0 the starts)
      
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real rld(0:nym+1,0:nxm+1)
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      real deltar(0:nym+1,0:nxm+1)             ! declination angle
      real ah(0:nym+1,0:nxm+1)                 ! hour angle
      real rv

      real rair                                ! ideal gas constant in J.kg-1.K-1
      real p0                                  ! pressure at sea level in Pa
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real sigma
      real grav                                ! gravity acceleration in m.s-2
      real pi                                  ! pi constant

! Input-Output
! ------------
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy


! Ouput
! -----
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy

      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy

      real srex_tot(0:nzm+1,0:nym+1,0:nxm+1)              !total impact of pt [W/Kg]
      real srex_sens(0:nzm+1,0:nym+1,0:nxm+1)             !sensible impact of pt [W/Kg]
 

      real dlg(0:nzm+1,0:nym+1,0:nxm+1)	       ! length scale lground  	
      real dl_u(0:nzm+1,0:nym+1,0:nxm+1)       ! length scale lb (takes into account buildings)
      real ustar(0:nclasm-1,0:nym+1,0:nxm+1)
      real tstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real qstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real hsurf(0:nym+1,0:nxm+1)               ! ground surface humidity
      real emsurf(0:nym+1,0:nxm+1)              ! ground surface emissivity
      real tsurf(0:nym+1,0:nxm+1)               ! ground surface temperature


! Local
! -----
      integer swsurf                           ! surface fluxes calculation switch
      integer nclas                            ! number of landuse classes
      real vk                                  ! von Karman constant
      parameter(vk=0.40)
      real alv                                 ! ?????????
      parameter(alv=2.45e6)
      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction
      save swsurf
      save nclas
      save landuse
    

! ----------------------------------------------------------------------


! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then

       call rpsurf (lpar,lmes,swsurf)

       call relanduse_ascii (lpar,lmes,nx,ny,nclas,landuse)

       if (swsurf.ne.0) then

        call surf_dyna (swini,lmes,timepr,time,nclas,landuse,      &
                        zr,deltar,ah,pi,dl_u, 	                   &
                        nx,ny,nz,ixs,ixe,iys,iye,izs,ize,          &
                        dt,nhourday,dzc,altc,ustar,tstar,qstar,    &
                        rho,v1,v2,pt,tke,hum,pthyd,prhyd,          &
                        rs,rld,rv,rair,p0,cp,sigma,grav,alv,vk,    &
                        srim_v1,srim_v2,srim_v3,srim_pt,srim_hum,  &
                        srim_tke,                                  &
                        srex_v1,srex_v2,srex_v3,srex_pt,srex_hum,  &
                        srex_tke,dlg,hsurf,emsurf,tsurf,           &
			srex_tot,srex_sens)

       end if ! swturb

      endif ! swini


! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

       if (swsurf.ne.0) then

        call surf_dyna (swini,lmes,timepr,time,nclas,landuse,      &
                        zr,deltar,ah,pi,dl_u,	                   &
                        nx,ny,nz,ixs,ixe,iys,iye,izs,ize,          &
                        dt,nhourday,dzc,altc,ustar,tstar,qstar,    &
                        rho,v1,v2,pt,tke,hum,pthyd,prhyd,          &
                        rs,rld,rv,rair,p0,cp,sigma,grav,alv,vk,    &
                        srim_v1,srim_v2,srim_v3,srim_pt,srim_hum,  &
                        srim_tke,                                  &
                        srex_v1,srex_v2,srex_v3,srex_pt,srex_hum,  &
                        srex_tke,dlg,hsurf,emsurf,tsurf,           &
			srex_tot,srex_sens)
	
       end if ! swturb

      endif ! swini

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end  ! Surf_flu

! ===6================================================================72
! ===6================================================================72

      subroutine rpsurf (lpar,lmes,swsurf)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!    Read the input parameters concerning the surface fluxes
! ----------------------------------------------------------------------

      implicit none

! Input:
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file

! Output:
      integer swsurf                           ! surface fluxe switch (=0 no radiation calculation)

! Local:
      character*256 line

! ----------------------------------------------------------------------

      swsurf=0

! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line


      if (index(line,'Surface flux calculation').ne.0) then
        read(lpar,*) swsurf
      end if

      go to 10

 20   continue

      rewind(lpar)


! Check the parameters and print information messages
! ---------------------------------------------------

      if (swsurf.eq.0) then
       write(lmes,*)
       write(lmes,*) 'WARNING: No surface flux Calculation'
       write(lmes,*)
       write(6,*) 'WARNING: No surface flux Calculation'
      end if


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine relanduse (lpar,lmes,nx,ny,nclas,landuse)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!                        Read the landuse file
! ----------------------------------------------------------------------

      use cdf

      implicit none

      include 'dim.h'

! Input
! -----
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny                            ! number of grid points

! Output
! ------
      integer nclas                            ! number of landuse classes
      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction

! Local
! -----
      integer ix,iy
      integer iclas
      integer nclas_inp
      character*256 landfile                   ! landuse file name
      real tmp(0:nclasm-1,0:nzm+1,0:nym+1,0:nxm+1)
      real sum
! ----------------------------------------------------------------------

      do ix=0,nxm+1
      do iy=0,nym+1
      do iclas=0,nclasm-1
       landuse(iclas,iy,ix)=0
      end do
      end do
      end do

      call rpland (lpar,lmes,landfile)

      if (index(landfile,'nothing').eq.0) then

!      open NetCDF session

       call cdfbegin(landfile,caller='relanduse', &
                     create=.false.,readonly=.true.)

!      get dimensions

       if (.not.cdfdimyes('x')) then
         write(lmes,*),'ERROR: x-dimension not found!'
         stop
       end if

       if (.not.cdfdimyes('y')) then
        write(lmes,*),'ERROR: y-dimension not found!'
        stop
       end if
      
       if (.not.cdfdimyes('nc')) then
        write(lmes,*),'ERROR: class number not found!'
        stop
       end if


       call cdfdimget('x',nx)
       call cdfdimget('y',ny)
       call cdfdimget('nc',nclas_inp)

!      check dimensions

       if ( nx.gt.nxm) then
         write(lmes,*),'ERROR: x-dimensions not large enough!'
         write(lmes,*),' x max,real =',nxm,nx
         stop
       end if

       if ( ny.gt.nym) then
         write(lmes,*),'ERROR: y-dimensions not large enough!'
         write(lmes,*),' y max,real =',nym,ny
         stop
       end if
      
       if ( nclas_inp.gt.nclasm) then
         write(lmes,*),'ERROR: class number not large enough!'
         write(lmes,*),' nclas max,real =',nclasm,nclas_inp
         stop
       end if

!      get landuse

       call cdfvarget('luse',landuse(1:nclas_inp,1:ny,1:nx))
  
!      close NetCDF session

       call cdfend()

!      correspondance between the input landuse and the cdf landuse
	


      call conv_landuse(lpar,lmes,nx,ny,nclas_inp,nclas,landuse)   
        
	do iy=0,nym+1
	do ix=0,nxm+1
	do iclas=0,nclasm
	 if(landuse(iclas,iy,ix).gt.1) then 
	    landuse(iclas,iy,ix)=1.
	 end if 
	end do
	end do
	end do

        
       if ( nclas.gt.nclasm) then
         write(lmes,*),'ERROR: class number not large enough!'
         write(lmes,*),' nclas max,real =',nclasm,nclas
         stop
       end if
      else

       nclas=20
       if (nclas.gt.nclasm) then
	write(lmes,*) 'Number of landuse classes is to big'	
	write(lmes,*) 'nclasm in dim.h should be at least: ', nclas
	stop
       end if ! nclas
       do ix=1,nx
       do iy=1,ny
        do iclas=0,nclas-1
         landuse(iclas,iy,ix)=0.
        end do
        landuse(6,iy,ix)=1.
       end do ! iy
       end do ! ix
       
      end if ! landfile
  
      tmp=0.
      tmp(:,1,:,:)=landuse
      do iclas=0,nclas-1
       call filbor(nx,ny,1,tmp(iclas,:,:,:))
      end do
      landuse=tmp(:,1,:,:)
      
 
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine conv_landuse(lpar,lmes,nx,ny,nclas_inp,nclas,landuse)

! ----------------------------------------------------------------------
!    Read the input landuse and convert it to the FVM one by reading
!    the instructions of the parameter file.     
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'

!-----------------------------------------------------------------------

!Input
!-----
      integer lpar,lmes                        ! parameter and message file unit number 
      integer nx,ny                            ! number of grid points 
      integer nclas_inp

!Input-Output
!------------
      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction

!Output
!------

      integer nclas                             ! Number of landuse classes

!Local
!-----
      character*256 line
      integer iclas
      integer ix,iy
      integer icol
      real wrk(2)
      integer conv(1:nclasm)
      real tmp(0:nclasm-1,0:nzm+1,0:nym+1,0:nxm+1)
      real landtemp(0:nclasm-1,0:nym+1,0:nxm+1) ! temporary landuse fraction
!---------------------------------------------------------------------

!Read the conversion between the landuse

       conv=0.
           
      rewind(lpar)

 10   read(lpar,'(A256)',END=40) line

       if (index(line,'input_landuse FVM_landuse').ne.0) then
	 read(lpar,*) line
         iclas=0
 20	 iclas=iclas+1
         read(lpar,*,ERR=30)(wrk(icol),icol=1,2)	
	conv(int(wrk(1)))=wrk(2)           
	 go to 20
 30      nclas=iclas-1  
       end if
            
      go to 10

 40   continue

      rewind(lpar)

! Build the landuse      

    landtemp=0.
    
    do iy=0,nym+1
    do ix=0,nxm+1
    do iclas=1,nclas_inp
     landtemp(conv(iclas),iy,ix)=landtemp(conv(iclas),iy,ix)+ & 
                                 landuse(iclas,iy,ix)             
    end do
    end do  
    end do

    nclas=nclasm
  
! Fill the borders
      
      tmp=0.
      tmp(:,1,:,:)=landtemp
      do iclas=0,nclas-1
       call filbor(nx,ny,1,tmp(iclas,:,:,:))
      end do
      landuse=tmp(:,1,:,:)
      
! Set up the FVM landuse

      landuse=landtemp 
       
!For test!!!!!

!	landuse=0.
	
!	do iy=0,nym+1
!	do ix=0,nxm+1
!         landuse(5,iy,ix)=1.
!        end do
!	end do
	
!	do ix=5,6
!	 do iclas=0,nclasm-1
!	  landuse(iclas,8,ix)=0.
!	 end do
!	 landuse(15,8,ix)=1.
!	end do
	      
!    	do ix=12,14
!	 do iclas=0,nclasm-1
!	  landuse(iclas,8,ix)=0.
!	 end do
!	 landuse(15,8,ix)=1.
!	end do

!	do ix=5,6 
!	 do iclas=0,nclasm-1
!	  landuse(iclas,9,ix)=0.
!	 end do
!	 landuse(15,9,ix)=1.
!	end do
       	      
!    	do ix=12,16
!	 do iclas=0,nclasm-1
!	  landuse(iclas,9,ix)=0.
!	 end do
!	 landuse(15,9,ix)=1.
!	end do
	
!    	do ix=3,15
!	 do iclas=0,nclasm-1
!	  landuse(iclas,10,ix)=0.
!	 end do
!	 landuse(15,10,ix)=1.
!	end do
	

!    	do ix=2,16
!         do iclas=0,nclasm-1
!	  landuse(iclas,11,ix)=0.
!	 end do
!	 landuse(15,11,ix)=1.
!	end do
	
!    	do ix=2,16
!	 do iclas=0,nclasm-1
!	  landuse(iclas,12,ix)=0.
!	 end do
!	 landuse(15,12,ix)=1.
!	end do
	
!	do ix=1,4
!	 do iclas=0,nclasm-1
!	  landuse(iclas,13,ix)=0.
!	 end do
!	 landuse(15,13,ix)=1.
!	end do	 			
	    
!	do ix=8,16
!	 do iclas=0,nclasm-1
!	  landuse(iclas,13,ix)=0.
!	 end do
!	 landuse(15,13,ix)=1.
!	end do
	
!	do ix=1,3
!         do iclas=0,nclasm-1
!	  landuse(iclas,14,ix)=0.
!	 end do
!	 landuse(15,14,ix)=1.
!	end do	 			
	    
!	do ix=10,17
!	 do iclas=0,nclasm-1
!	  landuse(iclas,14,ix)=0.
!	 end do
!	 landuse(15,14,ix)=1.
!	end do
	
!	do ix=1,2
!         do iclas=0,nclasm-1
!	  landuse(iclas,15,ix)=0.
!	 end do
!	 landuse(15,15,ix)=1.
!	end do	 			
	    
!	do ix=13,16
!	 do iclas=0,nclasm-1
!	  landuse(iclas,15,ix)=0.
!	 end do
!	 landuse(15,15,ix)=1.
!	end do
	
         
!	do ix=1,2
!         do iclas=0,nclasm-1
!	  landuse(iclas,16,ix)=0.
!	 end do
!	 landuse(15,16,ix)=1.
!	end do	

!----------------------------------------------------------------------


      return
      end
! ===6================================================================72
! ===6================================================================72

      subroutine rpland (lpar,lmes,landfile)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!    Read the input parameters concerning the surface fluxes
! ----------------------------------------------------------------------

      implicit none

! Input:
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file

! Output:
      character*256 landfile                   ! landuse file name

! Local:
      integer nsub
      character*256 line
      character*256 name
      character*256 sub(256)


! ----------------------------------------------------------------------

      landfile='nothing'

! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

      if (index(line,'Name of the landuse file').ne.0) then
        read(lpar,'(A256)') name
         call ckisub(name,sub,nsub)
         if (nsub.gt.1.or.nsub.le.0) then
          write(lmes,*)'Program stop'
          write(lmes,*)'Error reading the landuse file name'
          write(lmes,*)'No spaces must be included in the name'
           stop
         end if
         landfile=sub(1)
      end if

      go to 10

 20   continue

      rewind(lpar)


! Check the parameters and print information messages
! ---------------------------------------------------

      if (index(landfile,'nothing').ne.0) then
       write(lmes,*)
       write(lmes,*) 'WARNING: No landuse file is specified'
       write(lmes,*)
       write(6,*) 'WARNING: No landuse file is specified'
      end if


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine surf_dyna (swini,lmes,timepr,time,nclas,landuse,     &
                            zr,deltar,ah,pi,dl_u,                     &
                            nx,ny,nz,ixs,ixe,iys,iye,izs,ize,         &
                            dt,nhourday,dzc,altc,ustar,tstar,qstar,   &
                            rho,v1,v2,pt,tke,hum,pthyd,prhyd,         &
                            rs,rld,rv,rair,p0,cp,sigma,grav,alv,vk,   &
                            srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
                            srim_tke,                                 &
                            srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
                            srex_tke,dlg,hsurf,emsurf,tsurf,          &
			    srex_tot,srex_sens)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!          Calculation of the surface fluxes effects for the
!              - velocity,
!              - potential temperature,
!              - humidity
!              - turbulent kinetic energy
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'
      include 'bep.h'

! Input
! -----
      integer swini                            ! initialisation switch
      integer lmes                             ! message file unit number
      real timepr                              ! print time [s]
      real time                                ! simulation time in [s] (= 0 the starts)
      integer nx,ny,nz                         ! number of grid points
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer nclas                            ! number of landuse classes
      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction

      real dt                                  ! time step
      real nhourday			       ! Number of hours from the beginning of the day
      
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at the volume center (but altc(0,iy,ix)=ground)
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      real deltar(0:nym+1,0:nxm+1)             ! declenition angle
      real ah(0:nym+1,0:nxm+1)                 ! hour angle

      real rs(0:nym+1,0:nxm+1)		       ! short wave radiation	
      real rld(0:nym+1,0:nxm+1)                ! downword long wave radiation

      real rv
      real rair                                ! ideal gas constant in J.kg-1.K-1
      real p0                                  ! pressure at sea level in Pa
      real pi                                  ! pi constant
      real cp                                  ! heat capacity at constant pressure in J.kg-1.K-1
      real sigma
      real grav                                ! gravity acceleration in m.s-2
      real alv
      real vk                                  ! von Karman constant

! Ouput
! -----
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy
      
      real srex_tot(0:nzm+1,0:nym+1,0:nxm+1)              !total impact of pt [W/Kg]
      real srex_sens(0:nzm+1,0:nym+1,0:nxm+1)             !sensible impact of pt [W/Kg]
        
      real dlg(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lground
      real dl_u(0:nzm+1,0:nym+1,0:nxm+1)       ! length scale lb (takes into account buildings)
      real ustar(0:nclasm-1,0:nym+1,0:nxm+1)
      real tstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real qstar(0:nclasm-1,0:nym+1,0:nxm+1)
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real hsurf(0:nym+1,0:nxm+1)              ! ground surface humidity
      real emsurf(0:nym+1,0:nxm+1)             ! ground surface emissivity
      real tsurf(0:nym+1,0:nxm+1)              ! ground surface temperature


! Local
! -----
      integer iclasmin
      integer iclasmax
      real vl(nzm)                            ! Volume of the "mesoscale grid" cells taking into account the buildings
      real sf(nzm+1)                          ! Surface of the "mesoscale grid" cells taking into account the buildings
      integer ix,iy,iz


      real hsout(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)                  !sensible heat emitted by buildings [W]
      real hlout(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)                  !latent heat emitted by buildings [W]
      real hseqocc(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)	            !sensible heat generated by equipments and occupants [W]
      real hleqocc(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)	            !latent heat generated by occupants [W]
      real hsvent(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)                 !sensible heat generated by natural ventilation [W]  
      real hlvent(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)                 !latent heat generated by natural ventilation [W] 
      real hscond(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)	            !sensible heat generated by wall conduction [W]
      real hslev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)	            !sensible heat flux generated inside the room [W]
      real hllev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,5)	            !latent heat flux generatd inside the room [W]       

! ----------------------------------------------------------------------

      do ix=0,nx+1
      do iy=0,ny+1
       tsurf(iy,ix)=0.
       hsurf(iy,ix)=0.
       emsurf(iy,ix)=0.
      end do
      end do
      do ix=0,nx+1
      do iy=0,ny+1
      do iz=0,nz+1
       dlg(iz,iy,ix)=0.
      end do
      end do
      end do

      iclasmin=0

      call rural (swini,lmes,nclas,iclasmin,landuse, &
                  nx,ny,nz,ixs,ixe,iys,iye,izs,ize,sf,vl, &
                  dt,dzc,altc,ustar,tstar,qstar, &
                  rho,v1,v2,pt,tke,hum,pthyd,prhyd, &
                  rs,rld,rv,rair,p0,cp,sigma,grav,alv,vk, &              ! Input
                  srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
                  srim_tke, &
                  srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
                  srex_tke,dlg,hsurf,emsurf,tsurf,iclasmax)                                             ! Output

         iclasmin=iclasmax+1

!      call bep(swini,lmes,nclas,iclasmin,ixs,ixe,iys,iye,sf,vl, &
!               izs,ize,nx,ny,nz,landuse,sigma,vk,tsurf,emsurf, &
!               rho,v1,v2,pt,tke,hum,pthyd,prhyd,dt,dlg,dl_u, &
!               rs,rld,dzc,zr,deltar,ah,rair,cp,grav,p0, &
!               srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
!               srim_tke, &
!               srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
!               srex_tke)
	      

       call urban(swini,lmes,timepr,time,nclas,pi,sigma,rair,p0,vk, &
                  cp,grav,                                          &
                  dt,nhourday,dzc,iclasmin,ixs,ixe,iys,iye,nx,      &                  
		  ny,nz,landuse,ah,zr,deltar,rs,rld,v1,v2,pt,       &
                  pthyd,prhyd,rho,hum,emsurf,tsurf,dlg,dl_u,        &
                  srim_v1,srim_v2,srim_pt,srim_tke,                 & 
     		  srex_v1,srex_v2,srex_pt,srex_tke,srex_hum,        &
		  srex_tot,srex_sens)
		  
      return
      end ! surf_dyna

! ===6================================================================72
! ===6================================================================72

     subroutine relanduse_ascii (lpar,lmes,nx,ny,nclas,landuse)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!

! ----------------------------------------------------------------------
!                        Read the landuse file
! ----------------------------------------------------------------------

      implicit none
      
      include 'dim.h'

! Input
! -----
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny                            ! number of grid points

! Output
! ------
      integer nclas                            ! number of landuse classes
      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction

! Local
! -----
      integer lland                            ! landuse file unit number
      parameter (lland=50)
      integer nxr,nyr
      integer ix,iy
      integer iclas
      character*256 landfile                   ! landuse file name
      real tmp(0:nclasm-1,0:nzm+1,0:nym+1,0:nxm+1)

! ----------------------------------------------------------------------

      do ix=0,nxm+1
      do iy=0,nym+1
      do iclas=0,nclasm-1
       landuse(iclas,iy,ix)=0
      end do
      end do
      end do
      
      call rpland (lpar,lmes,landfile)
            
      if (index(landfile,'nothing').eq.0) then

        open(lland,file=landfile,status='old')

        read (lland,*) nxr,nyr,nclas
	
	if (nx.ne.nxr.or.ny.ne.nyr) then
	 write(lmes,*) 'Wrong cell number nx or ny in the'	
	 write(lmes,*) 'landuse file'
	 stop
	end if ! nx,ny
	if (nclas.gt.nclasm) then
	 write(lmes,*) 'Number of landuse classes is to big'	
	 write(lmes,*) 'nclasm in dim.h should be at least: ', nclas
	 stop
	end if ! nx,ny
	
	do ix=1,nx
	do iy=1,ny
	 read(lland,*) (landuse(iclas,iy,ix),iclas=0,nclas-1)
	end do ! iy
	end do ! ix
	
	close (lland)

      else

       nclas=20      
       do ix=1,nx
       do iy=1,ny
        do iclas=0,nclas-1
         landuse(iclas,iy,ix)=0.
        end do
        landuse(6,iy,ix)=1.
       end do ! iy
       end do ! ix
 
      end if ! landfile

      tmp=0.
      tmp(:,1,:,:)=landuse
      do iclas=0,nclas-1
       call filbor(nx,ny,1,tmp(iclas,:,:,:))
      end do
      landuse=tmp(:,1,:,:)
            
      return
      end

! ===6================================================================72
! ===6================================================================72
