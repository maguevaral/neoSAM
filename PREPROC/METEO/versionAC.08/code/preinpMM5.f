      subroutine preinpMM5(swich,lmes,igrid,mm5dir,mm5file,  
     &                     time,date0,hour0,latc,lonc,                     
     &                     cp,rair,p0,grav,                                
     &                     nzinp,nyinp,nxinp,latinp,loninp,altinp,         
     &                     topoinp,rsinp,rhoinp,v1inp,v2inp,ptinp,         
     &                     prinp,huminp,tkeinp,cdzinp,ustinp,tstinp)
             

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Read and prepare the MM5 variables
! ----------------------------------------------------------------------       
             
      implicit none
      include 'dim.h'   
  
!Inputs
!------     
      integer lmes                               ! message file unit number
      character*256 mm5file                      ! root of the NCEP files name
      character*256 mm5dir                       ! directory name of the NCEP file
      integer igrid                              ! index for the number of input grids[1;ngrid]
      integer swich                              ! interne initialisation switch
       
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center
       
      integer date0                              ! date of the run starting time (ddmmyyyy)
      integer hour0                              ! hour of the run starting time 
      real time                                  ! simulation time in [s] (= 0 the starts)
       
      real cp                                    ! heat capacity at constant pressure in [J.kg¯¹.K¯¹]                                
      real rair                                  ! ideal gas constant in [J.kg¯¹.K¯¹] 
      real p0                                    ! pressure at sea level in [Pa]     
      real grav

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
      real tkeinp(ngridm,nzinpm,nyinpm,nxinpm)   ! turbulent kinetic energy
      real cdzinp(ngridm,nzinpm,nyinpm,nxinpm)   ! vertical turbulent coefficient
      real ustinp(ngridm,nyinpm,nxinpm)          ! friction velocity u*
      real tstinp(ngridm,nyinpm,nxinpm)          ! teta star
     
!Local
!------
      character*256 nfile                         ! complete MM5 file name

      integer date0mm5
      integer hour0mm5
      integer ntime
      integer itime
      integer izinp,iyinp,ixinp                   ! indexes for the input grid

      real time0mm5
      real dtmm5
      real timemm5
      real dt0
      real timint                                 ! time interpolation coefficient (between 0 and 1)      
      real deltasecond                            ! 
      real v1inf(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹]
      real v2inf(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹] 
      real ptinf(nzinpm,nyinpm,nxinpm)            ! potential temperature in the input grid in [K] 
      real huminf(nzinpm,nyinpm,nxinpm)           ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prinf(nzinpm,nyinpm,nxinpm)            ! air pressure in the input grid [Pa]
      real v1sup(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹]
      real v2sup(nzinpm,nyinpm,nxinpm)            ! wind velocity in the input grid in [m.s¯¹] 
      real ptsup(nzinpm,nyinpm,nxinpm)            ! potential temperature in the input grid in [K] 
      real humsup(nzinpm,nyinpm,nxinpm)           ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
      real prsup(nzinpm,nyinpm,nxinpm)            ! air pressure in the input grid [Pa]
     
      save v1inf,v2inf,ptinf,prinf,huminf
      save v1sup,v2sup,ptsup,prsup,humsup
      save dt0,timemm5,dtmm5,date0mm5,hour0mm5
      
      
      integer lnblnk                              ! intrinsic function: gives the last non-blank position in a character chain

     
! ----------------------------------------------------------------------

! Initial step
! ------------
      
      if (swich.eq.1) then
 
        nfile=mm5dir(1:lnblnk(mm5dir))//mm5file

        call reMM5(swich,lmes,igrid,nfile,
     &             date0mm5,hour0mm5,time0mm5,dtmm5,
     &             nzinp,nyinp,nxinp,
     &             altinp,latinp,loninp,topoinp,
     &             v1sup,v2sup,ptsup,prsup,humsup)

        timemm5=time0mm5     

        call deltadate(lmes,timemm5,date0mm5,hour0mm5,
     &                 time,date0,hour0,dt0)


        if (dt0.lt.0.) then    ! WARNING
	 write(lmes,'(A)') 
     &     'Simulation time is lower than the lowest time in' 
	 write(lmes,'(A)') 
     &     'the forcing MM5 file:  ',nfile
        end if

      endif
      
! Every step
! ------------
          
      ntime=int((time+dt0-(timemm5-dtmm5))/dtmm5)  ! WARNING sign

      if (ntime.ne.0) then

       if (ntime.gt.1) then

	 
	  do itime=1,ntime-1
	  
            call reMM5(swich,lmes,igrid,nfile,
     &                 date0mm5,hour0mm5,time0mm5,dtmm5,
     &                 nzinp,nyinp,nxinp,
     &                 altinp,latinp,loninp,topoinp,
     &                 v1inf,v2inf,ptinf,prinf,huminf)
          end do

       else

	 
          do izinp=1,nzinp(igrid)
          do iyinp=1,nyinp(igrid)
          do ixinp=1,nxinp(igrid)      
           v1inf(izinp,iyinp,ixinp)=v1sup(izinp,iyinp,ixinp)
           v2inf(izinp,iyinp,ixinp)=v2sup(izinp,iyinp,ixinp)
           ptinf(izinp,iyinp,ixinp)=ptsup(izinp,iyinp,ixinp)
           prinf(izinp,iyinp,ixinp)=prsup(izinp,iyinp,ixinp)
           huminf(izinp,iyinp,ixinp)=humsup(izinp,iyinp,ixinp)
          end do      
          end do
          end do

      end if
	 
       call reMM5(swich,lmes,igrid,nfile,
     &            date0mm5,hour0mm5,time0mm5,dtmm5,
     &            nzinp,nyinp,nxinp,
     &            altinp,latinp,loninp,topoinp,
     &            v1sup,v2sup,ptsup,prsup,humsup)
       timemm5=timemm5+ntime*dtmm5

      end if
       
      call deltadate(lmes,timemm5,date0mm5,hour0mm5,
     &               time,date0,hour0,deltasecond)
      timint=-deltasecond/dtmm5


      do izinp=1,nzinp(igrid)
      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)      
       v1inp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*v1sup(izinp,iyinp,ixinp)
     &                           +timint*v1inf(izinp,iyinp,ixinp)
       v2inp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*v2sup(izinp,iyinp,ixinp)
     &                           +timint*v2inf(izinp,iyinp,ixinp)
       ptinp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*ptsup(izinp,iyinp,ixinp)
     &                           +timint*ptinf(izinp,iyinp,ixinp)
       prinp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*prsup(izinp,iyinp,ixinp)
     &                           +timint*prinf(izinp,iyinp,ixinp)
       huminp(igrid,izinp,iyinp,ixinp)=
     &                           (1.-timint)*humsup(izinp,iyinp,ixinp)
     &                           +timint*huminf(izinp,iyinp,ixinp)
      end do
      end do
      end do
      
      do izinp=1,nzinp(igrid)
      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)      
       tkeinp(igrid,izinp,iyinp,ixinp)=-999.
       cdzinp(igrid,izinp,iyinp,ixinp)=-999.
      end do
      end do
      end do

      do iyinp=1,nyinp(igrid)
      do ixinp=1,nxinp(igrid)      
       rsinp(igrid,iyinp,ixinp)=-999.
       ustinp(igrid,iyinp,ixinp)=-999.
       tstinp(igrid,iyinp,ixinp)=-999.
      end do
      end do
     
      return 
      end

! ===6=================================================================72
! ===6=================================================================72

      subroutine reMM5(swich,lmes,igrid,nfile,
     &                 date0mm5,hour0mm5,time0mm5,dtmm5,
     &                 nzinp,nyinp,nxinp,
     &                 altinp,latinp,loninp,topoinp,
     &                 v1,v2,pt,pr,hum)

 
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by H. Malakooti,                                            +
!     +                                                                +
!     +                                                                +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!               Read the parameters of MM5
! ----------------------------------------------------------------------       

 
      implicit none
      include 'dim.h'
      
      
!Inputs
!------
      integer swich                               ! interne initialisation switch
      integer lmes                                ! message file unit number
      integer igrid                               ! index for the number of input grids[1;ngrid]
      character*256 nfile                         ! MM5 file name


!Outputs
!--------
      integer nxinp(ngridm)                       ! number of points in the input grids
      integer nyinp(ngridm)                       ! number of points in the input grids
      integer nzinp(ngridm)                       ! number of points in the input grids
      integer date0mm5
      integer hour0mm5
      real time0mm5
      real dtmm5
      real latinp(ngridm,nyinpm,nxinpm)           ! latitude in the input grid in [-90°,90°]
      real loninp(ngridm,nyinpm,nxinpm)           ! longitude in the input grid in [-180°, 180°]
      real altinp(ngridm,nzinpm,nyinpm,nxinpm)    ! altitude in the input grid in [m]
      real topoinp(ngridm,nyinpm,nxinpm)          ! topography in the input grid [m]
      real v1(nzinpm,nyinpm,nxinpm)               ! wind velocity in the input grid in [m.s¯¹]
      real v2(nzinpm,nyinpm,nxinpm)               ! wind velocity in the input grid in [m.s¯¹] 
      real pt(nzinpm,nyinpm,nxinpm)               ! potential temperature in the input grid in [K] 
      real pr(nzinpm,nyinpm,nxinpm)               ! air pressure in the input grid [Pa]
      real hum(nzinpm,nyinpm,nxinpm)              ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]

!Local
!------
      integer :: ui
      integer :: ios
      integer :: flag
      integer :: ndim

      integer, dimension(50,20) :: BHI
      real, dimension(20,20) :: BHR

      character (len=80), dimension(50,20) :: BHIC
      character (len=80), dimension(20,20) :: BHRC

      integer, dimension(4) :: start_index, end_index
      real :: xtime

      character (len= 4) :: staggering
      character (len= 4) :: ordering
      character (len=24) :: current_date
      character (len= 9) :: name
      character (len=25) :: units
      character (len=46) :: description

      real, allocatable, dimension(:,:,:) :: field
      real, dimension(nzinpm) :: SIG                              !sigma
      real, dimension(nyinpm,nxinpm) ::pso                        !reference p* 
      real, dimension(nzinpm,nyinpm,nxinpm) :: po                 !reference pressure 
      real, dimension(nzinpm,nyinpm,nxinpm) ::PP                  !Perturbation pressure (Pa)
      real, dimension(nzinpm,nyinpm,nxinpm) ::T                   !temperature (k)
      
      integer :: n 
      real :: cp                     !heat capacity of air at constant pressure        
      real :: R                      !Const Dry Air (287.04)
      real :: ptop                   !pressure at at MM5 top
      real :: poo                    !rference sea level pressure
      real :: A                      !base state lapse rate d(T)/d(ln P)
      real :: Tso                    !reference sea level tempreture
      real :: G                      !gravity
      real :: Ra                     !gas constant
      integer :: ixinp, iyinp, izinp, jzinp
      integer :: year,month, day, hour, min, sec
      
      real dum
       
      save ui,ios

!xxxxxxxxx      BODY SUBROUTINE
!xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx


      n=1
      ptop = 10000.00                              
      poo = 100000.00
      A = 50.00
      Tso = 275.00
      G = 9.80
      R = 278.04
      Ra=8.314472
      cp=1005.
      
 
! Final step
! ----------
      if (swich.eq.1) then

      
       ui = 50
       open(unit=ui, file=nfile, status='old',
     &       iostat=ios,form='unformatted',convert='big_endian')

       if (ios /= 0) then               ! Check for the status of the file
        write(lmes,2000) trim(nfile)
 2000   format(/"There is a problem with the ",A," file. 
     & Check existence")
        stop
       endif

      end if
           

  10  continue

       
       read(ui, end=900) flag                       !Read flag

      
       if (flag == 0) then                          ! Read big header


        read(ui,iostat=ios) BHI, BHR, BHIC, BHRC 


        if (ios /= 0) then
         write(lmes,2001)
 2001    format(/"ERROR: reading big header")
         stop
        endif

        goto 10


       else if (flag == 1) then                     ! Read sub-header and fields


        read(ui,iostat=ios) ndim, start_index, end_index, xtime, 
     &                   staggering, ordering, current_date, name, 
     &                    units, description  
        if (ios /= 0) then
         write(lmes,2002)
 2002    format(/"ERROR: reading sub-header")
         stop
        endif

        allocate( field(end_index(1), end_index(2), end_index(3)) )

        read(ui,iostat=ios) field
        if (ios /= 0) then
         write(lmes,2003)
 2003    format(/"ERROR: reading the field")
         stop
        endif


        year=BHI(5,11)
	month=BHI(6,11)
	day=BHI(7,11)
	hour=BHI(8,11)+1
	min=BHI(9,11)
	sec=BHI(10,11)
	
	date0mm5=year*10000+month*100+day
	hour0mm5=hour
        dtmm5=BHR(4,12)*60.                      !in second
	time0mm5=0.                              !in second 
 
        nxinp(igrid)=BHI(17,1)-1
        nyinp(igrid)=BHI(16,1)-1
        nzinp(igrid)=BHI(12,11)

    !---- Read field ----
      if (trim(name)== 'LATITCRS') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)
                
           latinp(igrid,iyinp,ixinp)=field(iyinp,ixinp,izinp)
           
       enddo
       enddo
       enddo
      endif 
      
      if (trim(name)== 'LONGICRS') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)
           
	   loninp(igrid,iyinp,ixinp)=field(iyinp,ixinp,izinp)

       enddo
       enddo
       enddo
      endif
       
           
       if (trim(name)== 'SIGMAH') then
         do izinp = start_index(1), end_index(1)
         do iyinp = start_index(2), end_index(2)
         do ixinp = start_index(3), end_index(3)
          jzinp=nzinp(igrid)-izinp+1	     
           SIG(jzinp)=field(izinp,iyinp,ixinp)
         enddo
         enddo
         enddo
        endif

        if (trim(name)== 'TERRAIN') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)          
            topoinp(igrid,iyinp,ixinp)=field(iyinp,ixinp,izinp) 
         enddo
         enddo
         enddo
        endif

        if (trim(name)== 'PSTARCRS') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)
          pso(iyinp,ixinp)=field(iyinp,ixinp,izinp)
         enddo
         enddo
         enddo
        endif
       
         
           
       if (trim(name)== 'U') then
        do iyinp = start_index(1), end_index(1)
        do ixinp = start_index(2), end_index(2)
        do izinp = start_index(3), end_index(3)
          jzinp=nzinp(igrid)-izinp+1	     
	  v1(jzinp,iyinp,ixinp)=field(iyinp,ixinp,izinp)
         enddo
         enddo
         enddo
        endif

        if (trim(name)== 'V') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)
           jzinp=nzinp(igrid)-izinp+1	       
	   v2(jzinp,iyinp,ixinp)=field(iyinp,ixinp,izinp)	   
         enddo
         enddo
         enddo
        endif

	if (trim(name)== 'T') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)
          jzinp=nzinp(igrid)-izinp+1
	  T(jzinp,iyinp,ixinp)=field(iyinp,ixinp,izinp)
         enddo
         enddo
         enddo
        endif

	if (trim(name)== 'PP') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)
          jzinp=nzinp(igrid)-izinp+1
	  PP(jzinp,iyinp,ixinp)=field(iyinp,ixinp,izinp)
         enddo
         enddo
         enddo
        endif

        if (trim(name)== 'Q') then
         do iyinp = start_index(1), end_index(1)
         do ixinp = start_index(2), end_index(2)
         do izinp = start_index(3), end_index(3)
          jzinp=nzinp(igrid)-izinp+1
          hum(jzinp,iyinp,ixinp)=field(iyinp,ixinp,izinp)                
         enddo
	 enddo
         enddo
        endif
               
         	   
      deallocate( field )

      goto 10

      else if (flag == 2) then
      
    !-----------------------------

       do ixinp = 1,nxinp(igrid)
       do iyinp = 1, nyinp(igrid)

         pso(iyinp,ixinp)=poo*(exp((-Tso/A)+sqrt((Tso/A)**2
     &                   -2*G*topoinp(igrid,iyinp,ixinp)/(A*R))))-ptop

          
         do izinp = 1, nzinp(igrid)

          po(izinp,iyinp,ixinp)= pso(iyinp,ixinp)*SIG(izinp)+ ptop
 
          altinp(igrid,izinp,iyinp,ixinp)=
     &        -(R*A/(2*G))*(LOG(po(izinp,iyinp,ixinp)/poo))**2
     &        -(R*Tso/G)*((LOG(po(izinp,iyinp,ixinp)/poo)))
     
          pr(izinp,iyinp,ixinp)=SIG(izinp)*pso(iyinp,ixinp)
     &                                   +ptop+PP(izinp,iyinp,ixinp)

          pt(izinp,iyinp,ixinp)=((poo/pr(izinp,iyinp,ixinp))
     &                         **(Ra/cp))*T(izinp,iyinp,ixinp)

         enddo
        enddo
        enddo 

      endif

      
  900 continue

! Final step
! ----------
      if (swich.eq.-1) then
       rewind ui
       close(ui, status='keep')
      end if

      return
      end

! ===6=================================================================72
! ===6=================================================================72
