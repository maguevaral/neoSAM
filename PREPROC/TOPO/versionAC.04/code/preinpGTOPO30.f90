      
      subroutine preinpGTOPO30(swini,lpar,lmes,igrid,inpdir,latn,lonn,shlon,shlat,  &
  	                       nxinp,nyinp,latinp,loninp,topoinp)
                      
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
      character*256 inpdir(ngridm)               ! input directory name
      real latn(nym+1,nxm+1)                     ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                     ! longitude at the volume nodes [-180°,180°]
      real shlon,shlat                           ! Shift to fit topo grid
      
      
! Outputs
!--------         
      integer nxinp(ngridm)
      integer nyinp(ngridm)                      ! Number of cells in y/x directions
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real topoinp(ngridm,nyinpm,nxinpm)         ! topography in the input grid [m]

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

      real reso_x, reso_y                        ! Resolution of GT30 Data grid

      real latsouth                              ! Latitude Start of the domain
      real latnorth                              ! Latitude End of the domain
      real lonwest                               ! Longitude Start of the domain
      real loneast                               ! Longitude End of the domain
      
      integer nx,ny
       
      real (kind=ireals),allocatable:: topo(:,:)

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------	  

      if (swini.eq.1) then
		
       !Find the corners of the FVM grid
       !--------------------------------
       latsouth=minval(latn) - 0.1*(maxval(latn)-minval(latn))     ! Latitude [-90,90]
       latnorth=maxval(latn) + 0.1*(maxval(latn)-minval(latn))           
       
       lonwest=minval(lonn)  - 0.1*(maxval(lonn)-minval(lonn))     ! lonmax and lonmin [-180,180]
       loneast=maxval(lonn)  + 0.1*(maxval(lonn)-minval(lonn))           

       if (loneast-lonwest.lt.0.) then
          write(lmes,*) 'Problem with the [-180,+180] Limit!'
	  stop
       end if
		
       !Search for gtopo30 directory      
       !----------------------------       
       call gtopo30init(inpdir(igrid),.true.) 
                  
       !Find the number of points of the input grid
       !-------------------------------------------
       
       lonwest=lonwest-shlon		! Move topo to fit with landuse
       loneast=loneast-shlon          	! Move topo to fit with landuse
         
       latsouth=latsouth-shlat		! Move topo to fit with landuse
       latnorth=latnorth-shlat      	! Move topo to fit with landuse

       write(lmes,*) ' '
       write(lmes,*) 'Longitude after shift'
       write(lmes,*) '    West:',lonwest
       write(lmes,*) '    East:',loneast
       write(lmes,*) 'Latitude after shift'
       write(lmes,*) '    South:',latsouth
       write(lmes,*) '    North:',latnorth
       write(lmes,*) ' '

       nx=0 ; ny=0
      
       lons=lonwest   ;  lone=loneast

       !Read the data 
       !-------------       
       call gtopo30find(latsouth,latnorth,lons,lone,ny,nx)

       allocate (topo(ny,nx))
      
       call gtopo30get(topo,ny,nx)

       nxinp(igrid)=nx  ;  nyinp(igrid)=ny    

       if (nxinp(igrid).gt.nxinpm) then
        write(lmes,'(A34)') '"nxinpm" in "dim.h" is too small'     
        write(lmes,'(A23,I5)') 'it should be at least: ',nxinp(igrid)
        stop
       end if
       	  	
       if (nyinp(igrid).gt.nyinpm) then
        write(lmes,'(A34)') '"nyinpm" in "dim.h" is too small'     
        write(lmes,'(A23,I5)') 'it should be at least: ',nyinp(igrid)
        stop
       end if	 
	 
       topoinp(igrid,1:nyinp(igrid),1:nxinp(igrid))=topo      

       deallocate(topo)
                                                                         
       !Attribute an altitude for sea level
       !-----------------------------------       
       do ix=1,nxinp(igrid)
       do iy=1,nyinp(igrid) 
         if(topoinp(igrid,iy,ix).eq.-9999.) then
            topoinp(igrid,iy,ix)=0.
         endif 
       end do 
       end do

       !Remove Fitting Shifts after data collecting
       !------------------------------------------­
       lonwest=lonwest+shlon
       loneast=loneast+shlon
       
       latsouth=latsouth+shlat
       latnorth=latnorth+shlat

       if (lonwest.gt.180.) lonwest=lonwest-360.       ! lonwest and loneast [-180,180]
       if (loneast.gt.180.) loneast=loneast-360.

!      Calculate the latitude and longitude of the input grid
!      ------------------------------------------------------
       reso_x=1/120.  ! GT30 grid resolution [30" arc x 30" arc]
       reso_y=1/120.

       do ix=1,nxinp(igrid)
       do iy=1,nyinp(igrid)      
         latinp(igrid,iy,ix)=latsouth+(iy-1)*reso_y
         loninp(igrid,iy,ix)=lonwest+(ix-1)*reso_x
       end do
       end do
         	    	 	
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

 
