! ===6================================================================72
! ===6================================================================72

	subroutine PRINTINP_topo(swini,lpar,lmes,nxinp,nyinp,topoinp)               
	      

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
        integer(kind=iintegers) nxinp,nyinp 
		                 
	real topoinp(ngridm,nyinpm,nxinpm)               ! topography in the input grid
              
! Local
!------

	character*256 outfile
	character*256 long_name,stmp
	character*256 units
	integer nx,ny

	integer i,j
	real x(1:nxinpm),y(1:nyinpm),z(nzinpm)
     
!---------------------------------------------------------------------------

! Create a netCDF file
!---------------------
	
	outfile='input_topo.nc'
	
	nx=nxinp
	ny=nyinp

	if (swini.eq.1) then
	
	    call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	    call cdfattput('','Conventions','COARDS')
	    call cdfattput('','Source','preproc')
	    	    
	    call cdfdimput('x',nx)
	    call cdfdimput('y',ny)
	    
!                   j=1
	do i=1,nx
!	            x(i)=loninp(1,j,i)
        x(i)=i 
	enddo
	
!	            i=1
	do j=1,ny
!	             y(j)=latinp(1,j,i)
        y(j)=j
	enddo
	
	   call cdfvarput('x',x(1:nx),(/'x'/))
	   call cdfvarput('y',y(1:ny),(/'y'/))

	
	else
			    
	    call cdfbegin(outfile,caller='PRINTRES',create=.false.)

	endif      
       

! Write time independent variables
!---------------------------------
	
	if (swini.eq.1) then       
       

	call cdfvarput('topo',topoinp(1,1:ny,1:nx),(/'y','x'/),  &
                     units='meters a.s.l.',long_name='topography')

!	call cdfvarput('topo',topoinp(1,1:nyinp,1:nxinp),  &
!                     units='meters a.s.l.',long_name='topography')
	
	endif
   
	
	
! Close the NetCDF file
!----------------------

	call cdfend()

	return
	end           ! Subroutine PRINTINP_topo



! ===6================================================================72
! ===6================================================================72

