      
      subroutine preinpGTOPO30(swini,lpar,lmes,inpdir,igrid,latn,lonn,  &
  	                       latinp,loninp,nxinp,nyinp,topoinp,resinp)
                      
! -----------------------------------------------------------------------
!                    Prepare the input data
! -----------------------------------------------------------------------

      use constants
      use cdf
      use gtopo30


      implicit none
      
      include 'dim.h'
      
       
! Inputs
!-------
      integer swini                              ! initialisation switch
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number      
      integer igrid
      character*256 inpdir(ngridm)                ! input directory name
      real latn(nym+1,nxm+1)                      ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                      ! longitude at the volume nodes [-180°,180°]
      
      
! Outputs
!--------    
      
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real (kind=ireals) topoinp(ngridm,nyinpm,nxinpm) ! topography in the input grid [m]
      integer (kind=iintegers) nyinp,nxinp       ! Number of cells in y,x directions 
      real resinp                                ! Resolution of Input grid in Km

! Local
!------
      
      integer i,j
      integer ix,iy
      integer formatfile(ngridm)                 ! input file format
      character*256 inpfile(ngridm)              ! input file name
     
      real lats                                  ! Latitude Start of the domain
      real late                                  ! Latitude End of the domain
      real lons                                  ! Longitude Start of the domain
      real lone                                  ! Longitude End of the domain

      real reso_gt                               ! Resolution of GT30 Data grid

      real latsouth                              ! Latitude Start of the domain
      real latnorth                              ! Latitude End of the domain
      real lonwest                               ! Longitude Start of the domain
      real loneast                               ! Longitude End of the domain
      real (kind=ireals),allocatable:: topo(:,:)
! ---------------------------------------------------------------------
	  
      !Resolution of GT30 Grid [1km x 1km]
      reso_gt=1*1.
      resinp=reso_gt
      write(*,*) ' '
      write(*,*) 'Input Resol[km]',reso_gt
      
      
      !Conversion XY to Degree    
      reso_gt=reso_gt*xy2deg*1000. 
      
      write(*,*) 'Input Resol [deg]',reso_gt        	  
	      
      if (swini.eq.1) then

      !Initialise the topo
       topoinp=0.

      !Initialise the Input Grid
       latinp=0.
       latinp=0.	
		
!     Find the corners of the FVM grid
      lats=minval(latn)
      late=maxval(latn)
      latsouth=lats           ! Latitude [-90,90]
      latnorth=late
      
      lons=minval(lonc)       ! lonmax and lonmin [-180,180]
      lone=maxval(lonc)      
      if (lone-lons.lt.180.) then
       lonwest=lons
       loneast=lone
      else
       lonwest=lone
       loneast=lons
      end if
      
      if (lonwest.lt.0) lonwest=lonwest+360.       ! lonwest and loneast [0,360]
      if (loneast.lt.0) loneast=loneast+360.
	
	
!     Search for gtopo30 directory      	
       call gtopo30init(inpdir(igrid),.true.) 
            
      write(*,*) ' '
      write(*,*) 'FVM lon',lonwest,loneast
      write(*,*) 'FVM lat',latsouth,latnorth
      
!     Find the corners of the input grid
      call gtopo30find(latsouth,latnorth,lonwest,loneast,nyinp,nxinp)

      write(*,*) ' '
      write(*,*) ' lonwest ',lonwest,' loneast ',loneast
      write(*,*) ' latsouth ',latsouth,' latnorth ',latnorth
      write(*,*) ' '
      		 
      allocate (topo(nyinp,nxinp))
		  
!!       if (nxinp.ne.nxinpm.or.nyinp.ne.nyinpm) then
!!       write(*,*) ' '
!!       write(*,*) '** Please modify dim.h **'
!!       write(*,*) 'Set nxinpm & nyinpm to the following values:'
!!       write(*,*) 'nxinpm =',nxinp
!!       write(*,*) 'nyinpm =',nyinp
!!       write(*,*) ' '
!!       stop
!!       end if	  	
	
!     Write input topography
      call gtopo30get(topo,nyinp,nxinp)


      do ix=1,nxinp
      do iy=1,nyinp
      
       topoinp(igrid,iy,ix)=topo(iy,ix)
       
       if (ix.eq.1 .and. iy.eq.1) then
       
       latinp(igrid,iy,ix)=latsouth
       loninp(igrid,iy,ix)=lonwest
       
       else
       
       latinp(igrid,iy,ix)=latsouth+(iy-1)*reso_gt
       loninp(igrid,iy,ix)=lonwest+(ix-1)*reso_gt
       
       endif
       
      end do
      end do
      
      write(*,*) ' '
      write(*,*) 'Position of 4 Input grid corners:' 
      write(*,*) ' '
            
      write(*,*) '(',loninp(igrid,nyinp,1),' ; ',latinp(igrid,nyinp,1),') ', &
                 ' (',loninp(igrid,nyinp,nxinp),' ; ',latinp(igrid,nyinp,nxinp),')'
		       
      write(*,*) ' '
      write(*,*) '(',loninp(igrid,1,1),' ; ',latinp(igrid,1,1),') ', &
                 ' (',loninp(igrid,1,nxinp),' ; ',latinp(igrid,1,nxinp),')'
      write(*,*) ' '
      write(*,*) ' nxinp ',nxinp,' nyinp ',nyinp		 
            
      
      deallocate(topo)

!!      do i=1,nyinp
!!      do j=1,nxinp
      
!!       write(*,*) i,j,topoinp(1,i,j)

!!      end do
!!      end do
      	    	 	
      end if      

	
! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then
      
      end if


! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini
      

      return
      end    !subroutine preinpGTOPO30
       
! ===6=================================================================72
! ===6=================================================================72   

 
