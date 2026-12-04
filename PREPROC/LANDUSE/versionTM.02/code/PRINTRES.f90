! ===6================================================================72
! ===6================================================================72

       subroutine PRINTRES(swini,lpar,lmes,latc,lonc,nx,ny,water,urban)               
	      

!---------------------------------------------------------------------
!   Write the results in NetCDF format
!---------------------------------------------------------------------

	use cdf
	implicit none
	include 'dim.h'

! Inputs
!-------

	integer swini
	integer lpar,lmes
        integer nx,ny 
        real water(0:nym+1,0:nxm+1)           ! landuse at the volume center [-]
        real urban(0:nym+1,0:nxm+1)           ! landuse at the volume center
	real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
        real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]              
! Local
!------

	character*256 outfile
	character*256 long_name,stmp
	character*256 units
	integer rx,ry
	
	integer i,j
	real  x(0:nxm+1),y(0:nym+1),z(0:nzm+1)
     
!---------------------------------------------------------------------------

! Create a netCDF file
!---------------------
	
	outfile='result_land.nc'

	if (swini.eq.1) then
 	
	    call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	    call cdfattput('','Conventions','COARDS')
	    call cdfattput('','Source','preproc')
	    	    
        call cdfdimput('x',nx+2)
        call cdfdimput('y',ny+2)
    
	    
	    
        j=1
        do i=0,nx+1
         x(i)=lonc(j,i)
        end do

        i=1
        do j=0,ny+1
         y(j)=latc(j,i)
        end do

        call cdfvarput('x',x(0:nx+1),(/'x'/))
        call cdfvarput('y',y(0:ny+1),(/'y'/))

	else
			    
	  call cdfbegin(outfile,caller='PRINTRES',create=.false.)

	endif      
       

! Write time independent variables
!---------------------------------
	
	if (swini.eq.1) then              
		     
	call cdfvarput('water',water(0:ny+1,0:nx+1),(/'y','x'/),  &
                     units='-',long_name='water')		     

	call cdfvarput('urban',urban(0:ny+1,0:nx+1),(/'y','x'/),  &
                     units='-',long_name='urban')
	
	endif
   
		
! Close the NetCDF file
!----------------------

	call cdfend()

	return
	end           ! Subroutine PRINTRES



! ===6================================================================72
! ===6================================================================72

        subroutine print_landuse(nx,ny,land)

!-----------------------------------------------------------------------

	implicit none
	include 'dim.h'
!-----------------------------------------------------------------------
!Input
!-----

        integer nx
	integer ny
	real land(ngridm,0:nym+1,0:nxm+1,0:nclasm)  ! landuse at the volume center [-]  

!Output
!------


!Local
!-----
       integer ix,iy
       integer iclas
       integer nclas
       real landuse(0:nclasm-1,0:nym+1,0:nxm+1)
!-----------------------------------------------------------------------	
	
	
	nclas=nclasm
	do iclas=0,nclas-1
         landuse(iclas,:,:)=land(1,:,:,iclas)
	end do
	
        open(10,file='landuse.land')
        write(10,*) nx,ny,nclas
	do ix=1,nx
	do iy=1,ny
	   write(10,*) (landuse(iclas,iy,ix),iclas=0,nclas-1)
	end do ! iy
	end do ! ix
           close (10)
  
       open(20,file='landuse_fit.land')
       write(20,*) nx,ny,nclas
       do iclas=0,nclas-1
	do ix=1,nx
	do iy=1,ny
	 write(20,*) iclas,iy,ix,landuse(iclas,iy,ix)
	end do !iy
	end do !ix       
       end do !iclas
       close(20)
              
  
     return
     end      

! ===6=================================================================72
! ===6=================================================================72	   

