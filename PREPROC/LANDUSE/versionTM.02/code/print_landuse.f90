! ===6=================================================================72
! ===6=================================================================72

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
	end do !iclas 
	end do ! iy
	end do ! ix
           close (10)
  
     return
     end      

! ===6=================================================================72
! ===6=================================================================72	   
