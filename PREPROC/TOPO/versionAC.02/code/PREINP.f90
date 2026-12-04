      
      subroutine PREINP(swini,lpar,lmes,latn,lonn, &
                        latinp,loninp,nxinp,nyinp,topoinp)      
                      
! -----------------------------------------------------------------------
!                    Prepare the input data
! -----------------------------------------------------------------------

      use constants
      use cdf


      implicit none
      
      include 'dim.h'
      
       
! Inputs
!-------
      integer swini                              ! initialisation switch
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number
      real latn(nym+1,nxm+1)                      ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                      ! longitude at the volume nodes [-180°,180°]

! Outputs
!--------    
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real (kind=ireals) topoinp(ngridm,nyinpm,nxinpm)   ! topography in the input grid [m]
      integer (kind=iintegers) nyinp,nxinp       ! Number of cells in y,x directions 
   
! Local		
!------
       integer ngrid                              ! number of input grids
       integer igrid  
       integer formatfile(ngridm)                 ! input file format
       character*256 inpdir(ngridm)               ! input directory name
       real int_fact(ngridm)                      ! Interpolation factor for grid resolution 
       
       real resinp                                ! Resolution of Input grid [Km] 
       real res_fvm				  ! Resolution of FVM grid [km] 
       
       real lat_ext(ngridm,nyinpm,nxinpm)                  !   Input data  
       real lon_ext(ngridm,nyinpm,nxinpm)                  !      for 
       integer (kind=iintegers) ny_ext,nx_ext              !   topography 
       real (kind=ireals) topo_ext(ngridm,nyinpm,nxinpm)   !  extrapolation
       real res_ext                                        !    routine
! ---------------------------------------------------------------------

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------
	      
      if (swini.eq.1) then

      call rppreinp (lmes,lpar,ngrid,inpdir,formatfile,int_fact) 

      do igrid=1,ngrid

! Use of GTOPO_30 Data Base
       if (formatfile(igrid).eq.1) then                 !GTOPO30
	 call preinpGTOPO30(swini,lpar,lmes,inpdir,igrid,latn,lonn,  &
  	                    latinp,loninp,nxinp,nyinp,topoinp,resinp)
       end if

! Use of Other Topography Data Base
!       if (formatfile(igrid).eq.2) then                !Other Topo Data Base
!        call preinpO.T.D.B.(swini,lpar,lmes,inpdir,igrid,latc,lonc,  &
!  	                     latinp,loninp,nxinp,nyinp,topoinp,resinp)
!       end if

        res_fvm=drx*dry

	write(*,*) ' '
	write(*,*) 'Compare Grid Resolutions with int_fact =',int_fact
	write(*,*) 'res_fvm = ',res_fvm,'resinp = ',resinp

!      Condition for Extrapolation of the input grid
 80    if (res_fvm.lt.int_fact(igrid)*resinp) then

      ! Compute the 
      do ix=1,nx+1
      do iy=1,ny
       dlat=min(dlat,latn(iy+1,ix)-latn(iy,ix))
      end do
      end do
      do ix=1,nx
      do iy=1,ny+1
       dlon=min(dlon,lonn(iy,ix+1)-lonn(iy,ix))
      end do
      end do
      
      write(*,*) 'dlat[deg]',dlat,'dlon[deg]',dlon
      
                
      do igrid=1,ngrid
      
       do ix=1,nxinp(igrid)
       do iy=1,nyinp(igrid)-1
        dlatinp=max(dlatinp,latinp(igrid,iy+1,ix)-latinp(igrid,iy,ix))
       end do
       end do
       do ix=1,nxinp(igrid)-1
       do iy=1,nyinp(igrid)
        dloninp=max(dloninp,loninp(igrid,iy,ix+1)-loninp(igrid,iy,ix))
       end do
       end do
       
      end do ! igrid

      write(*,*) 'dlatinp[deg]',dlatinp,'dloninp[deg]',dloninp
       
       write(*,*) 'Resolution Ratio implies Extrapolation'
       
       lat_ext=latinp
       lon_ext=loninp
       nx_ext=nxinp
       ny_ext=nyinp
       topo_ext=topoinp
       res_ext=resinp
       
       call extrapolinp(igrid,lat_ext,lon_ext,nx_ext,ny_ext,topo_ext,res_ext,  &
  	                    latinp,loninp,nxinp,nyinp,topoinp,resinp)
       
       write(*,*) ' '
       write(*,*) 'New values after Extrapolation'
       write(*,*) 'res_fvm ',res_fvm,'resinp ',resinp
       
        go to 80
       
       else
       
       write(*,*) 'The Ratio is sufficent for further interpolation'
       write(*,*) ' '
       
       endif ! (Condition for extrapolation)
           		 	 
      enddo ! igrid
	
     end if      


! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

       do igrid=1,ngrid

! Use of GTOPO_30 Data Base	
        if (formatfile(igrid).eq.1) then                !GTOPO30
	 call preinpGTOPO30(swini,lpar,lmes,inpdir,igrid,latc,lonc,  &
  	                    latinp,loninp,nxinp,nyinp,topoinp,resinp)		    
			    
        end if
	 	
! Use of Other Topography Data Base
!       if (formatfile(igrid).eq.2) then                !Other Topo Data Base
!        call preinpO.T.D.B.(swini,lpar,lmes,inpdir,igrid,latc,lonc,  &
!  	                     latinp,loninp,nxinp,nyinp,topoinp,resinp)
!       end if		
		 
       end do
      
      end if
	
! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if 
      

       return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine rppreinp (lmes,lpar,ngrid,inpdir,formatfile,int_fact)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!    Read the input parameters concerning the radiation calculation
! ----------------------------------------------------------------------

      implicit none
      
      include 'dim.h'
       
! Inputs
!-------  
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number 

! Outputs
!-------- 
      integer ngrid                              ! number of input grids
      integer formatfile(ngridm)                 ! input file format
      character*256 inpdir(ngridm)               ! input directory name
      real int_fact(ngridm)                      ! Interpolation factor for grid resolution 

! Local
!------            
      integer igrid                              ! grid index
      integer nsub                               ! number of subcolumn
      character*256 sub(256)                     ! subcolumn
      character*256 line                         ! line read
      
! ----------------------------------------------------------------------
     
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line


       if (index(line,'Host topo files').ne.0) then
      
	read(lpar,'(A256)')
        igrid=0
 30	read(lpar,'(A256)') line
	call ckisub(line,sub,nsub)

	if (nsub.eq.3) then
	 igrid=igrid+1
	 inpdir(igrid)=sub(1)
	 read(sub(2),*) formatfile(igrid)
	 read(sub(3),*) int_fact(igrid)
	go to 30
       
	end if
	 ngrid=igrid
       
       
       end if       
       
        
      go to 10
 20   continue

 
      return
      end
       
! ===6=================================================================72
! ===6=================================================================72  

      subroutine extrapolinp(igrid,lat_ext,lon_ext,nx_ext,ny_ext,topo_ext,res_ext,  &
  	                    latinp,loninp,nxinp,nyinp,topoinp,resinp)


! ----------------------------------------------------------------------
!    Extrapolate the input grid to improve its density
! ----------------------------------------------------------------------

      use constants

      implicit none
      
      include 'dim.h'
       
! Inputs	    
!-------  

      integer igrid 
      real lat_ext(ngridm,nyinpm,nxinpm)                  ! latitude in the input grid in [°]  
      real lon_ext(ngridm,nyinpm,nxinpm)                  ! longitude in the input grid in [°] 
      integer (kind=iintegers) ny_ext,nx_ext              ! Number of cells in y,x directions 
      real (kind=ireals) topo_ext(ngridm,nyinpm,nxinpm)   ! topography in the input grid [m]
      real res_ext                                        ! Resolution of Input grid in Km

! Outputs
!-------- 
      real latinp(ngridm,nyinpm,nxinpm)                   ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)                   ! longitude in the input grid in [°]
      integer (kind=iintegers) nyinp,nxinp                ! Number of cells in y,x directions      
      real (kind=ireals) topoinp(ngridm,nyinpm,nxinpm)    ! topography in the input grid [m]
      real resinp                                        ! Resolution of Input grid in Km

! Local
!------            
      integer ix,iy
      integer nx_extm,ny_extm

      
! ------------------------------------------------------------------------------

!		 |	     |
!		-X- - -o- - -X-		Principle of extrapolation :
!		 |	     |		==========================
!		    \	  /   		
!		 |	     |		Xn = original nodes of input grid
!		 o     o     o
!		 |	     |		o = created points : values calculated 
!		    /     \  		as the mean result of 2 (on the axis)
!		 |	     |		or 4 (in the center) existing nodes
!		-X- - -o- - -X-		of the previous mesh
!		 |	     |

! ------------------------------------------------------------------------------
    

!    Improve the number of dots in each direction twice :
     nxinp=2*nx_ext
     nyinp=2*ny_ext
     
     resinp=res_ext/4

     do ix=1,nx_ext-1
     do iy=1,ny_ext-1

      ! Fix the existing points from original grid (odd-odd)    
        
	latinp(igrid,2*iy-1,2*ix-1)=lat_ext(igrid,iy,ix)
        loninp(igrid,2*iy-1,2*ix-1)=lon_ext(igrid,iy,ix)     
        topoinp(igrid,2*iy-1,2*ix-1)=topo_ext(igrid,iy,ix)
     
     ! Calculation for intermediate X-axis new dots (odd-even)    
     
       latinp(igrid,2*iy-1,2*ix)=(lat_ext(igrid,iy,ix)+lat_ext(igrid,iy,ix+1))/2.
       loninp(igrid,2*iy-1,2*ix)=(lon_ext(igrid,iy,ix)+lon_ext(igrid,iy,ix+1))/2.     
       topoinp(igrid,2*iy-1,2*ix)=(topo_ext(igrid,iy,ix)+topo_ext(igrid,iy,ix+1))/2.

     ! Calculation for intermediate Y-axis new dots  (even-odd)   
     
      latinp(igrid,2*iy,2*ix-1)=(lat_ext(igrid,iy,ix)+lat_ext(igrid,iy+1,ix))/2.
      loninp(igrid,2*iy,2*ix-1)=(lon_ext(igrid,iy,ix)+lon_ext(igrid,iy+1,ix))/2.     
      topoinp(igrid,2*iy,2*ix-1)=(topo_ext(igrid,iy,ix)+topo_ext(igrid,iy+1,ix))/2.

     ! Calculation for central new dots  (even-even)   
     
      latinp(igrid,2*iy,2*ix)=(lat_ext(igrid,iy,ix)+lat_ext(igrid,iy+1,ix)+    &
                               lat_ext(igrid,iy,ix+1)+lat_ext(igrid,iy+1,ix+1))/4.			      
      loninp(igrid,2*iy,2*ix)=(lon_ext(igrid,iy,ix)+lon_ext(igrid,iy+1,ix)+    &
                               lon_ext(igrid,iy,ix+1)+lon_ext(igrid,iy+1,ix+1))/4.
      topoinp(igrid,2*iy,2*ix)=(topo_ext(igrid,iy,ix)+topo_ext(igrid,iy+1,ix)+ &
                               topo_ext(igrid,iy,ix+1)+topo_ext(igrid,iy+1,ix+1))/4.			      


!!     write(*,*) 'lat_ext',lat_ext(igrid,iy,ix),'lon_ext',lon_ext(igrid,iy,ix)
!!     write(*,*) 'odd-odd',latinp(igrid,2*iy-1,2*ix-1),'       ',loninp(igrid,2*iy-1,2*ix-1)
!!     write(*,*) 'odd-even',latinp(igrid,2*iy-1,2*ix),'       ',loninp(igrid,2*iy-1,2*ix)
!!     write(*,*) 'even-odd',latinp(igrid,2*iy,2*ix-1),'       ',loninp(igrid,2*iy,2*ix-1)
!!     write(*,*) 'even-even',latinp(igrid,2*iy,2*ix),'       ',loninp(igrid,2*iy,2*ix)

!!     write(*,*) 'topo_ext',topo_ext(igrid,iy,ix)
!!     write(*,*) 'odd-odd',topoinp(igrid,2*iy-1,2*ix-1)     
!!     write(*,*) 'odd-even',topoinp(igrid,2*iy-1,2*ix)     
!!     write(*,*) 'even-odd',topoinp(igrid,2*iy,2*ix-1)     
!!     write(*,*) 'even-even',topoinp(igrid,2*iy,2*ix)
!!     write(*,*) ' '
       
     enddo
     enddo

 
      return
      end
       
! ===6=================================================================72
! ===6=================================================================72   
 

 
