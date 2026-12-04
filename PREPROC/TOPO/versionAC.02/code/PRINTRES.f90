! ===6================================================================72
! ===6================================================================72

	subroutine PRINTRES(swini,lpar,lmes,nx,ny,topo,drx,dry)               
	      

!---------------------------------------------------------------------
!   Write the results in NetCDF format
!---------------------------------------------------------------------

	use constants
	use cdf
	implicit none
	include 'dim.h'

! Inputs
!-------

	integer swini
	integer lpar,lmes
        integer(kind=iintegers) nx,ny 
        real drx,dry                         ! resolution of FVM grid      		                 
	real topo(nym,nxm)                   ! topography in the input grid
              
! Local
!------

	character*256 outfile
	character*256 long_name,stmp
	character*256 units
	integer vx,vy
	integer rx,ry
	
	integer i,j
	real x(1:nxm),y(1:nym),z(nzm)
     
!---------------------------------------------------------------------------

! Create a netCDF file
!---------------------
	
	outfile='result_topo.nc'

	if (swini.eq.1) then
	
	vx=nx
	vy=ny
 	
	    call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	    call cdfattput('','Conventions','COARDS')
	    call cdfattput('','Source','preproc')
	    	    
	    call cdfdimput('x',vx)  
	    call cdfdimput('y',vy)
	    
	
	   call cdfvarput('x',x(1:vx),(/'x'/))
	   call cdfvarput('y',y(1:vy),(/'y'/))

	
	else
			    
	    call cdfbegin(outfile,caller='PRINTRES',create=.false.)

	endif      
       

! Write time independent variables
!---------------------------------
	
	if (swini.eq.1) then       
       

	call cdfvarput('topo',topo(1:vy,1:vx),(/'y','x'/),  &
                     units='meters a.s.l.',long_name='topography')
	
	endif
   
	
	
! Close the NetCDF file
!----------------------

	call cdfend()

	return
	end           ! Subroutine PRINTINP_topo



! ===6================================================================72
! ===6================================================================72

