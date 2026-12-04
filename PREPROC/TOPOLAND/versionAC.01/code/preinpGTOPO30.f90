! ===6================================================================72
! ===6================================================================72

     subroutine preinpGTOPO30(lmes,swini,igrid,inpdir, &
     		              latc,lonc,topoinp,latinp,loninp,nyinp,nxinp)

! -----------------------------------------------------------------------
!                    Prepare the input data from GTOPO30
! -----------------------------------------------------------------------

     use gtopo30

     include 'dim.h'
     
     
! Input
! -----
      integer lmes                               ! message file unit number      
      integer swini                              ! initialisation switch
      integer  igrid                             ! index for the number of input grids[1;ngrid]
      character*256 inpdir                       ! input directory name
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center     

! Output
! ------
      real (kind=ireals) topoinp(ngridm,nyinpm,nxinpm)  ! topography in the input grid [m]
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      integer (kind=iintegers) nxinp,nyinp       !  Number of cells in input grid
      

! Local
! -----
      integer i,j
      real lats                                  ! Latitude Start of the domain
      real late                                  ! Latitude End of the domain
      real lons                                  ! Longitude Start of the domain
      real lone                                  ! Longitude End of the domain

      real latsouth                              ! Latitude Start of the domain
      real latnorth                              ! Latitude End of the domain
      real lonwest                               ! Longitude Start of the domain
      real loneast                               ! Longitude End of the domain			   
      real (kind=ireals),allocatable:: topo(:,:)     ! topography in the input grid [m]

! ---------------------------------------------------------------------

! Initialise the topo
       
      topoinp=0.
		
!     Find the corners of the FVM grid
      lats=minval(latc)
      late=maxval(latc)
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


      write(*,*)latsouth, latnorth, lonwest, loneast	
	
!     Search for gtopo30 directory      	
      call gtopo30init(inpdir,.true.)
      
!     Find the corners of the input grid
      call gtopo30find(latsouth,latnorth,lonwest,loneast,nyinp,nxinp)		  

		  
!!       if (nxinp.ne.nxinpm.or.nyinp.ne.nyinpm) then
!!       write(*,*) ' '
!!       write(*,*) '** Please modify dim.h **'
!!       write(*,*) 'Set nxinpm & nyinpm to the following values:'
!!       write(*,*) 'nxinpm =',nxinp
!!       write(*,*) 'nyinpm =',nyinp
!!       write(*,*) ' '
!!		 stop
!!       end if	  	

      allocate (topo(nyinp,nxinp))
	
!     Write input topography
      call gtopo30get(topo,nyinp,nxinp)
      
      do ix=1,nxinp
      do iy=1,nyinp
       topoinp(igrid,iy,ix)=topo(iy,ix)
      end do
      end do
      
      deallocate(topo)
    
      do iy=1,nyinp
      do ix=1,nxinp
       write(*,*) ix,iy,topoinp(igrid,iy,ix)
      end do
      end do
      
      return
      end
      
! ===6================================================================72
! ===6================================================================72
      
