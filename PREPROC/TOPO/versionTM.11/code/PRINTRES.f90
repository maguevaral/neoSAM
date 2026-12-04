! ===6================================================================72
! ===6================================================================72

       subroutine PRINTRES(swini,lpar,latc,lonc,lmes,nx,ny,topo)               
	      

!---------------------------------------------------------------------
!                Write the results in NetCDF format
!---------------------------------------------------------------------

	use cdf
	implicit none
	include 'dim.h'

! Inputs
!-------

	integer swini
	integer lpar,lmes
        real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
        real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
	integer nx,ny 
        real topo(0:nym+1,0:nxm+1)                  ! topography at the volume center [m]
              
! Local
!------

	character*256 outfile
	character*256 long_name,stmp
	character*256 units
	integer rx,ry
	
	integer i,j
	real x(0:nxm+1),y(0:nym+1),z(0:nzm+1)
     
!---------------------------------------------------------------------------

! Create a netCDF file
!---------------------
	outfile='result_topo.nc'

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
       

	  call cdfvarput('topo',topo(0:ny+1,0:nx+1),(/'y','x'/),  &
                     units='meters a.s.l.',long_name='topography')
	
	endif
   
		
! Close the NetCDF file
!----------------------
	call cdfend()

	return
	end           ! Subroutine PRINTINP_topo



! ===6================================================================72
! ===6================================================================72

