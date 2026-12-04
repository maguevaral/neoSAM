! ===6================================================================72
! ===6================================================================72

	subroutine PRINTINP(swini,lpar,lmes,nxinp,nyinp,landinp)               
	      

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
		                 
	real landinp(ngridm,nyinpm,nxinpm,0:nclasm)               ! landuse in the input grid
              
! Local
!------

	character*256 outfile
	character*256 long_name,stmp
	character*256 units
	integer nx,ny

	integer i,j
	real x(1:nxinpm),y(1:nyinpm)
     
!---------------------------------------------------------------------------

! Create a netCDF file
!---------------------
	
	outfile='input_land.nc'
	
	nx=nxinp
	ny=nyinp

	if (swini.eq.1) then
 	
	    call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	    call cdfattput('','Conventions','COARDS')
	    call cdfattput('','Source','preproc')
	    	    
	    call cdfdimput('x',nx)
	    call cdfdimput('y',ny)
	    
	do i=1,nx
        x(i)=i 
	enddo
	
	do j=1,ny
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
       
	call cdfvarput('Land',landinp(1,1:ny,1:nx,0:nclasm),(/'y','x'/),  &
                     units='-',long_name='Landuse')
	
	endif
   
	
	
! Close the NetCDF file
!----------------------

	call cdfend()

	return
	end           ! Subroutine PRINTINP



! ===6================================================================72
! ===6================================================================72

