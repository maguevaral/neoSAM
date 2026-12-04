! ===6================================================================72
! ===6================================================================72

      subroutine preinpFVM(swini,lmes,igrid,fvmdir,fvmfile,            &
                           time,date0,hour0,latc,lonc,                 &
                           cp,rair,p0,grav,                            &
                           nzinp,nyinp,nxinp,latinp,loninp,altinp,     &
                           topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,     &
                           prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
             

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Read and prepare the FVM variables
! ----------------------------------------------------------------------       

      use cdf             
      implicit none
      include 'dim.h'   

!Inputs
!------     
      integer lmes                               ! message file unit number
      character*256 fvmfile                      ! root of the FVM files name
      character*256 fvmdir                       ! directory name of the FVM file
      integer igrid                              ! index for the number of input grids[1;ngrid]
      integer swini                              ! interne initialisation switch
       
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center
       
      integer date0                              ! date of the run starting time (ddmmyyyy)
      integer hour0                              ! hour of the run starting time 
      real time                                  ! simulation time in [s] (= 0 the starts)
       
      real cp                                    ! heat capacity at constant pressure in [J.kg¯¹.K¯¹]                                
      real rair                                  ! ideal gas constant in [J.kg¯¹.K¯¹] 
      real p0                                    ! pressure at sea level in [Pa]     
      real grav                                  ! simulation time in [s] (= 0 the starts)

!Outputs
!-------       
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]

      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid [m]
      real rsinp(ngridm,nyinpm,nxinpm)            ! solar radiation in the input grid [W.m¯²]
      real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)    ! air density in the input grid in [kg.m¯³]
      real v1inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹]
      real v2inp(ngridm,nzinpm,nyinpm,nxinpm)     ! wind velocity in the input grid in [m.s¯¹] 
      real ptinp(ngridm,nzinpm,nyinpm,nxinpm)     ! potential temperature in the input grid in [K]  
      real huminp(ngridm,nzinpm,nyinpm,nxinpm)    ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prinp(ngridm,nzinpm,nyinpm,nxinpm)     ! air pressure in the input grid [Pa]
      real tkeinp(ngridm,nzinpm,nyinpm,nxinpm)    ! turbulent kinetic energy
      real cdzinp(ngridm,nzinpm,nyinpm,nxinpm)    ! vertical turbulent coefficient
      real ustinp(ngridm,nyinpm,nxinpm)           ! friction velocity u*
      real tstinp(ngridm,nyinpm,nxinpm)           ! teta star

!Local
!------
      character*256 nfile                         ! file name
      integer nx,ny,nz
      integer nt
      real tmp3D(0:nzinpm+1,nyinpm,nxinpm)
      real tmp2D(nyinpm,nxinpm)
      real timint                                 ! time interpolation coefficient (between 0 and 1)      
      integer lnblnk                              ! intrinsic function: gives the last non-blank position in a character chain
      integer iz,iy,ix                            ! indexes for the input grid
      integer itinf                               ! time index for the lower limit of time interval
      integer itsup                               ! time index for the upper limit of time interval
      integer it                                  ! current time index

      real rsinf(nyinpm,nxinpm)                   ! solar radiation in the input grid [W.m¯²]
      real rhoinf(0:nzinpm+1,nyinpm,nxinpm)       ! air density in the input grid in [kg.m¯³]
      real v1inf(0:nzinpm+1,nyinpm,nxinpm)        ! wind velocity in the input grid in [m.s¯¹]
      real v2inf(0:nzinpm+1,nyinpm,nxinpm)        ! wind velocity in the input grid in [m.s¯¹] 
      real ptinf(0:nzinpm+1,nyinpm,nxinpm)        ! potential temperature in the input grid in [K] 
      real huminf(0:nzinpm+1,nyinpm,nxinpm)       ! absolute humidity in the input grid [kg vapor.kg¯¹ dry air]
      real prinf(0:nzinpm+1,nyinpm,nxinpm)        ! air pressure in the input grid [Pa]
      real tkeinf(0:nzinpm+1,nyinpm,nxinpm)       ! turbulent kinetic energy
      real cdzinf(0:nzinpm+1,nyinpm,nxinpm)       ! vertical turbulent coefficient
      real ustinf(nyinpm,nxinpm)                  ! friction velocity u*
      real tstinf(nyinpm,nxinpm)                  ! teta star
      real rssup(nyinpm,nxinpm)                   ! solar radiation in the input grid [W.m¯²]
      real rhosup(0:nzinpm+1,nyinpm,nxinpm)       ! air density in the input grid in [kg.m¯³]
      real v1sup(0:nzinpm+1,nyinpm,nxinpm)        ! wind velocity in the input grid in [m.s¯¹]
      real v2sup(0:nzinpm+1,nyinpm,nxinpm)        ! wind velocity in the input grid in [m.s¯¹] 
      real ptsup(0:nzinpm+1,nyinpm,nxinpm)        ! potential temperature in the input grid in [K] 
      real humsup(0:nzinpm+1,nyinpm,nxinpm)       ! absolute humidity in the input grid [kg vapor.kg¯¹ dry air]
      real prsup(0:nzinpm+1,nyinpm,nxinpm)        ! air pressure in the input grid [Pa]
      real tkesup(0:nzinpm+1,nyinpm,nxinpm)       ! turbulent kinetic energy
      real cdzsup(0:nzinpm+1,nyinpm,nxinpm)       ! vertical turbulent coefficient
      real ustsup(nyinpm,nxinpm)                  ! friction velocity u*
      real tstsup(nyinpm,nxinpm)                  ! teta star

      save it
      save rsinf,rhoinf,v1inf,v2inf,ptinf,huminf,prinf,tkeinf,cdzinf,ustinf,tstinf
      save rssup,rhosup,v1sup,v2sup,ptsup,humsup,prsup,tkesup,cdzsup,ustsup,tstsup
      
! ----------------------------------------------------------------------

      
      nfile=fvmdir(1:lnblnk(fvmdir))//fvmfile
             
      call cdfbegin(nfile,caller='preinpFVM',create=.false.,readonly=.true.)

      
      if (.not.cdfdimyes('x')) then
        write(*,*),'ERROR: x-dimension not found!'
        stop
      end if
      if (.not.cdfdimyes('y')) then
        write(*,*),'ERROR: y-dimension not found!'
        stop
      end if
      if (.not.cdfdimyes('z')) then
        write(*,*),'ERROR: z-dimension not found!'
        stop
      end if

      call cdfdimget('x',nx)
      call cdfdimget('y',ny)
      call cdfdimget('z',nz)

      nz=nz-2
      nxinp(igrid)=nx ; nyinp(igrid)=ny ; nzinp(igrid)=nz

      if (nxinp(igrid).gt.nxinpm)  then
       write(lmes,*) 'ERROR: dimensions not large enough!'
       write(lmes,*)' nxinpm in dim.h should be at least=',nxinp(igrid)
       stop
      endif
      if (ny.gt.nyinpm)  then
       write(lmes,*) 'ERROR: dimensions not large enough!'
       write(lmes,*)' nyinpm in dim.h should be at least=',nyinp(igrid)
       stop
      endif
      if (nzinp(igrid).gt.nzinpm)  then
       write(lmes,*) 'ERROR: dimensions not large enough!'
       write(lmes,*)' nzinpm in dim.h should be at least=',nzinp(igrid)
       stop
      endif
       

      call rtimeFVM(lmes,time,date0,hour0,itsup,itinf,timint)


      if (swini.eq.1) then

       call cdfvarget('lat',tmp3D(0:nz+1,1:ny,1:nx))      
       latinp(igrid,:,:)=tmp3D(1,:,:)
       call cdfvarget('lon',tmp3D(0:nz+1,1:ny,1:nx))      
       loninp(igrid,:,:)=tmp3D(1,:,:)
       call cdfvarget('alt',tmp3D(0:nz+1,1:ny,1:nx))      
       altinp(igrid,:,:,:)=tmp3D(1:nz,:,:)
       topoinp(igrid,:,:)=tmp3D(0,:,:)


       it=itinf
       
       call cdfvarget('rs',rssup(1:ny,1:nx),tindex=it)
       call cdfvarget('rho',rhosup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('v1',v1sup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('v2',v2sup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('pt',ptsup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('hum',humsup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('prhyd',prsup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('tke',tkesup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('cdz',cdzsup(0:nz+1,1:ny,1:nx),tindex=it)		      
       call cdfvarget('ust',ustsup(1:ny,1:nx),tindex=it)
       call cdfvarget('tst',tstsup(1:ny,1:nx),tindex=it)

       it=-1
       
      end if


      if (it.ne.itsup) then

       rsinf=rssup
       rhoinf=rhosup
       v1inf=v1sup
       v2inf=v2sup
       ptinf=ptsup
       huminf=humsup
       tkeinf=tkesup
       cdzinf=cdzsup
       ustinf=ustsup
       tstinf=tstsup
       
       it=itsup

       call cdfvarget('rs',rssup(1:ny,1:nx),tindex=it)
       call cdfvarget('rho',rhosup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('v1',v1sup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('v2',v2sup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('pt',ptsup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('hum',humsup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('prhyd',prsup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('tke',tkesup(0:nz+1,1:ny,1:nx),tindex=it)
       call cdfvarget('cdz',cdzsup(0:nz+1,1:ny,1:nx),tindex=it)		      
       call cdfvarget('ust',ustsup(1:ny,1:nx),tindex=it)
       call cdfvarget('tst',tstsup(1:ny,1:nx),tindex=it)

      end if

      call cdfend()

      do iy=1,ny
      do ix=1,nx      
       rsinp(igrid,iy,ix)=(1.-timint)*rsinf(iy,ix)   &
                         +timint*rssup(iy,ix)
       ustinp(igrid,iy,ix)=(1.-timint)*ustinf(iy,ix)   &
                          +timint*ustsup(iy,ix)
       tstinp(igrid,iy,ix)=(1.-timint)*tstinf(iy,ix)   &
                          +timint*tstsup(iy,ix)
      end do
      end do
      
      do iz=1,nz
      do iy=1,ny
      do ix=1,nx      
       rhoinp(igrid,iz,iy,ix)=(1.-timint)*rhoinf(iz,iy,ix)   &
                             +timint*rhosup(iz,iy,ix)
       v1inp(igrid,iz,iy,ix)=(1.-timint)*v1inf(iz,iy,ix)     &
                            +timint*v1sup(iz,iy,ix)
       v2inp(igrid,iz,iy,ix)=(1.-timint)*v2inf(iz,iy,ix)     &
                            +timint*v2sup(iz,iy,ix)
       ptinp(igrid,iz,iy,ix)=(1.-timint)*ptinf(iz,iy,ix)     &
                            +timint*ptsup(iz,iy,ix)
       huminp(igrid,iz,iy,ix)=(1.-timint)*huminf(iz,iy,ix)   &
                             +timint*humsup(iz,iy,ix)
       prinp(igrid,iz,iy,ix)=(1.-timint)*prinf(iz,iy,ix)   &
                             +timint*prsup(iz,iy,ix)
       tkeinp(igrid,iz,iy,ix)=(1.-timint)*tkeinf(iz,iy,ix)   &
                             +timint*tkesup(iz,iy,ix)
       cdzinp(igrid,iz,iy,ix)=(1.-timint)*cdzinf(iz,iy,ix)   &
                             +timint*cdzsup(iz,iy,ix)
      end do
      end do
      end do
           
      return
      end

! ===6================================================================72
! ===6================================================================72
	
	subroutine rtimeFVM(lmes,time,date0,hour0, &
                            itsup,itinf,timint)

! ----------------------------------------------------------------------
!    Read the FVM time
! ----------------------------------------------------------------------

      use cdf
      implicit none

!Input
!-----
      integer lmes                                 ! message file unit number
      real time                                    ! current simulation time in [s] (= 0 the start
      integer date0                                ! date of the run starting time (ddmmyyyy)
      integer hour0                                ! hour of the run starting time

!Output
!-----
      integer itsup                                ! time index for the upper limit of time interval
      integer itinf                                ! time index for the lower limit of time interval
      real timint                                  ! time interpolation coefficient

!Local:
!-----
      real timeinp(9999)                           ! input file time vector
      character*256 tunits                         ! units in the forcing file time
      integer nt                                   ! length of the input file time vector
      integer it                                   ! length of the input file time vector
      integer date0inp                             ! date of start in the input file
      integer hour0inp                             ! hour of start in the input file
      real deltasecond
      character*4 yyyy
      integer year
      character*2 mm
      integer month
      character*2 dd
      integer day
      character*2 hh
      integer hour

!--------------------------------------------------------------------------


! get dimensions
      if (.not.cdfdimyes('time')) then
         print *,'ERROR: not all dimensions found!'
         stop
      endif
      call cdfdimget('time',nt)
	
! define time dimension and unit
      if (.not.cdfattyes('time','units')) then
         print *,'ERROR: time unit not found!'
         stop
      endif
      call cdfattget('time','units',tunits) ! get time units
      call cdftime('time',tunits)           ! define time variable

! get grid axes
      if (.not.cdfvaryes('time')) then
         print *,'ERROR: not all grid axes found!'
         stop
      endif


      call cdfvarget('time',timeinp(1:nt))

      yyyy=tunits(15:18)
      read(yyyy,'(I4)') year
      mm=tunits(20:21)
      read(mm,'(I4)') month
      dd=tunits(23:24)
      read(dd,'(I4)') day
      hh=tunits(26:27)
      read(hh,'(I4)') hour
      
      date0inp=day+month*100+year*10000
      hour0inp=hour
            

! Finding the upper and lower limits of the FVM file time interval enclosing
! the current simulation time
!---------------------------------------------------------------------------
	
      itsup=0
      itinf=0

      it=0
 10   it=it+1
       call deltadate(lmes,time,date0,hour0, &
                      timeinp(it),date0inp,hour0inp,deltasecond)
      if (it.le.nt) then
       if (deltasecond.gt.0.) then
        itsup=it
        itinf=it-1
       else
        go to 10
       end if
      end if
         	
      if (itinf.eq.0) then
       write(lmes,*) 'The simulation time is not included into the'
       write(lmes,*) 'the forcing file time'
       stop
      end if   	

      timint=deltasecond

      call deltadate(lmes,timeinp(itinf),date0inp,hour0inp, &
                     timeinp(itsup),date0inp,hour0inp,deltasecond)

      timint=timint/deltasecond

      return
      end


! ===6=================================================================72
! ===6=================================================================72
