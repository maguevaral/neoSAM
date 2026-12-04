      
      subroutine preinpGLC2000(swini,lpar,lmes,igrid,inpdir,latn,lonn,  &
  	                       nxinp,nyinp,latinp,loninp,landinp)
                      
! -----------------------------------------------------------------------
!                    Prepare the input data
! -----------------------------------------------------------------------

      use constants
      use cdf
      use glc2000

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
      
! Outputs
!--------         
      integer nxinp(ngridm)
      integer nyinp(ngridm)                      ! Number of cells in y/x directions
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real landinp(ngridm,nyinpm,nxinpm,0:nclasm)! landuse in the input grid [-]

! Local
!------      
      integer i,j
      integer ix,iy,ic
      integer nx1,nx2,ny1,ny2
      integer formatfile(ngridm)                 ! input file format
      character*256 inpfile(ngridm)              ! input file name     
     
      real lats                                  ! Latitude Start of the domain
      real late                                  ! Latitude End of the domain
      real lons                                  ! Longitude Start of the domain
      real lone                                  ! Longitude End of the domain

      real reso_x, reso_y                        ! Resolution of GLC2000 Data grid

      real latsouth                              ! Latitude Start of the domain
      real latnorth                              ! Latitude End of the domain
      real lonwest                               ! Longitude Start of the domain
      real loneast                               ! Longitude End of the domain
      real dum  
      
      integer,allocatable:: land1(:,:)
      integer,allocatable:: land2(:,:)
      
      integer ncinp
      parameter (ncinp=23)			 ! Number of classes in the input data base
      integer relation(1:ncinp) 		 ! Transposition of classes from Input to FVM 
      
      relation(1)=6   ! Sandy Clay Loam
      relation(2)=6   ! Sandy Clay Loam
      relation(3)=6   ! Sandy Clay Loam
      relation(4)=6   ! Sandy Clay Loam      
      relation(5)=6   ! Sandy Clay Loam
      relation(6)=6   ! Sandy Clay Loam      
      relation(7)=6   ! Sandy Clay Loam
      relation(8)=6   ! Sandy Clay Loam
      relation(9)=6   ! Sandy Clay Loam
      relation(10)=6  ! Sandy Clay Loam
      relation(11)=6  ! Sandy Clay Loam
      relation(12)=6  ! Sandy Clay Loam
      relation(13)=6  ! Sandy Clay Loam
      relation(14)=6  ! Sandy Clay Loam
      relation(15)=6  ! Sandy Clay Loam
      relation(16)=6  ! Sandy Clay Loam
      relation(17)=6  ! Sandy Clay Loam
      relation(18)=6  ! Sandy Clay Loam
      relation(19)=6  ! Sandy Clay Loam
      relation(20)=0  ! WATER SURFACE
      relation(21)=6  ! Sandy Clay Loam
      relation(22)=14 ! URBAN SURFACE
      relation(23)=6  ! Sandy Clay Loam   (23 = No data...)


      
! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------	  

      if (swini.eq.1) then
		
       !Find the corners of the FVM grid
       !--------------------------------
        latsouth=minval(latn) - 0.1*(maxval(latn)-minval(latn))   ! Latitude [-90,90]
        latnorth=maxval(latn) + 0.1*(maxval(latn)-minval(latn))     
      
        lonwest=minval(lonn)  - 0.1*(maxval(lonn)-minval(lonn))   ! longitude [-180,180]
        loneast=maxval(lonn)  + 0.1*(maxval(lonn)-minval(lonn))           

        write(lmes,*) ' '
        write(lmes,*) 'Longitude after shift'
        write(lmes,*) '    West:',lonwest
        write(lmes,*) '    East:',loneast
        write(lmes,*) 'Latitude after shift'
        write(lmes,*) '    South:',latsouth
        write(lmes,*) '    North:',latnorth
        write(lmes,*) ' '       

        if (loneast-lonwest.lt.0.) then
          write(lmes,*)
          write(lmes,*) 'Problem with the [-180;+180] limit !'
	  stop
        end if

		
       !Search for glc2000 directory      	
       !----------------------------
        call glcinit(inpdir(igrid),.true.) 
                                                      
       !Find the number of points of the input grid
       !-------------------------------------------

        nx1=0 ; ny1=0 ; nx2=0 ; ny2=0
      
        lons=lonwest ; lone=loneast
       				  
       !Initialisation of the input grid
       !--------------------------------      
        landinp(igrid,1:nyinp(igrid),1:nxinp(igrid),0:nclasm)=0.
              
       !Read 1st tile
       !-------------       
        if (lonwest.gt.180.and.loneast.lt.180) lone=0.
       
        call glcfind(latsouth,latnorth,lons,lone,ny1,nx1)
       
        allocate (land1(ny1,nx1))
      
        call glcget(land1,ny1,nx1)

        nxinp(igrid)=nx1+nx2  ;  nyinp(igrid)=ny1+ny2    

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

       !Attribution of Classes
       !----------------------

        do ix=1,nx1
        do iy=1,ny1          
         landinp(igrid,iy,ix,relation(land1(iy,ix)))=1.
        end do !iy
        end do !ix          

        deallocate(land1)

       !Read 2nd tile (eventually)
       !--------------------------
        if (lonwest.gt.180.and.loneast.lt.180) then
       
         lons=0. ; lone=loneast
       
         call glcfind(latsouth,latnorth,lons,lone,ny2,nx2)
         write(lmes,*) 'nx2',nx2
	
         allocate (land2(ny2,nx2))
       
         call glcget(land2,ny2,nx2)
	       
         nxinp(igrid)=nx1+nx2-1  
	 if(ny1.eq.ny2) then
	  nyinp(igrid)=max(ny1,ny2)
	 else 
	  write(lmes,*) 'Problem with ny dim!'
	  stop
	 end if     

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

       !Attribution of Classes
       !----------------------       
         do ix=1,nx2
         do iy=1,ny2    
          landinp(igrid,iy,ix+nx1-1,relation(land2(iy,ix)))=1.
         end do !iy
         end do !ix

         deallocate(land2)                                                                         
      
        end if
 
       !Remove Fitting Shifts after data collecting
       !------------------------------------------­
        if (lonwest.gt.180.) lonwest=lonwest-360.       ! lonwest and loneast [-180,180]
        if (loneast.gt.180.) loneast=loneast-360.


       !Calculate the latitude and longitude of the input grid
       !------------------------------------------------------
        reso_x=1/112.  ! GLC2000 grid resolution [32" arc x 32" arc]
        reso_y=1/112.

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
      end    !subroutine preinpGLC2000
       
! ===6=================================================================72
! ===6=================================================================72   

 
