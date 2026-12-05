! ===6================================================================72
! ===6================================================================72

	subroutine PRINTINP(swini,lpar,lmes,nxinp,nyinp,nzloc,
     *                time,date0,hour0,altinp,loninp,latinp,
     *                topoinp,solradinp,v1inp,v2inp,ptinp,
     *                 huminp,rhoinp,prinp)
	      


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!---------------------------------------------------------------------
!   Write the results of interpolation in NetCDF format
!---------------------------------------------------------------------

	use cdf
	implicit none
	include 'dim.h'

! Inputs
!-------

	integer swini
	integer lpar,lmes
	integer nxinp                    
        integer nyinp  
	integer nzloc	                 
        real time
	integer date0,hour0
        real latinp(ngridm,nyinpm,nxinpm)         ! latitude in the input grid in [°]
        real loninp(ngridm,nyinpm,nxinpm)         ! longitude in the input grid in [°]
        real altinp(ngridm,nzinpm,nyinpm,nxinpm)  ! altitude in the input grid in [m]
	real topoinp(ngridm,nyinpm,nxinpm)        ! topography in the input grid
        real solradinp(ngridm,nyinpm,nxinpm)      ! solar radiation in the input grid
        real rhoinp(ngridm,nzinpm,nyinpm,nxinpm)  ! air density in the input grid in [kg.m¯³]
        real v1inp(ngridm,nzinpm,nyinpm,nxinpm)   ! wind velocity in the input grid in [m.s¯¹]
        real v2inp(ngridm,nzinpm,nyinpm,nxinpm)   ! wind velocity in the input grid in [m.s¯¹] 
        real ptinp(ngridm,nzinpm,nyinpm,nxinpm)   ! potential temperature in the input grid in [K]  
        real huminp(ngridm,nzinpm,nyinpm,nxinpm)  ! absolute air humidity in the input grid in [kg vapor.kg¯¹ dry air]
        real prinp(ngridm,nzinpm,nyinpm,nxinpm)     ! air presssure in [Pa]
    	
       
       
! Local
!------

	character*256 outfile
	character*256 long_name,stmp
	character*256 units
	integer yyyy,mm,dd
	integer i,j,k
	real x(1:nxinp),y(1:nyinp),z(nzloc)
	real lon3D(nzinpm,nyinpm,nxinpm)
	real lat3D(nzinpm,nyinpm,nxinpm)
	

	    
       
!---------------------------------------------------------------------------


! Create a netCDF file
!---------------------
	
	outfile='input.nc'

	if (swini.eq.1) then
	
	    call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	    call cdfattput('','Conventions','COARDS')
	    call cdfattput('','Source','preproc')
	    
	    
	    call cdfdimput('x',nxinp)
	    call cdfdimput('y',nyinp)
	    call cdfdimput('z',nzloc)
	   
	 
	     j=1
	do i=1,nxinp
	x(i)=loninp(1,j,i)
	enddo
	
	i=1
	do j=1,nyinp
	y(j)=latinp(1,j,i)
	enddo
	
	
	i=1
	j=1
	do k=1,nzloc
	z(k)=altinp(1,k,j,i)
	enddo
	
	
	   call cdfvarput('x',x(1:nxinp),(/'x'/))
	   call cdfvarput('y',y(1:nyinp),(/'y'/))
	   call cdfvarput('z',z(1:nzloc),(/'z'/))
	
	
	else
			    
	    call cdfbegin(outfile,caller='PRINTRES',create=.false.)

	endif      
       
      
	    
! Define time
!---------------------------------	
	yyyy=date0/10000
	mm=(date0-yyyy*10000)/100
	dd=date0-yyyy*10000-mm*100
	
	write(stmp,'(a13,x,i4.4,a1,i2.2,a1,i2.2,x,i2.2,a10)')
     *	 'seconds since',yyyy,'-',mm,'-',dd,hour0,':00:00 UTC'
     
	call cdftime('time',stmp)

! Write time independent variables
!---------------------------------
	
	if (swini.eq.1) then       
       
       do i=1,nxinp
       do j=1,nyinp
       do k=1,nzloc
       lon3D(k,j,i)=loninp(1,j,i)
       lat3D(k,j,i)=latinp(1,j,i)
       enddo
       enddo
       enddo
       
      call cdfvarput('lon',lon3D(1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 units='degrees_east',
     *                 long_name='longitude')
      call cdfvarput('lat',lat3D(1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 units='degrees_north',
     *                 long_name='latitude')
      call cdfvarput('alt',altinp(1,1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 units='m',
     *                 long_name='altitude')
      call cdfvarput('topo',topoinp(1,1:nyinp,1:nxinp),
     *                 (/'y','x'/),
     *                 units='meters a.s.l.',
     *                 long_name='topography')
	
	endif
	
! Write time dependent variables
!---------------------------------	

      call cdfvarput('solrad',solradinp(1,1:nyinp,1:nxinp),
     *                 (/'y','x'/),
     *                 time=time,units='W m-2.',
     *                 long_name='solar radiation')
      call cdfvarput('v1',v1inp(1,1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 time=time,units='m s-1',
     *                 long_name='wind velocity in the x-direction')
      call cdfvarput('v2',v2inp(1,1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 time=time,units='m s-1',
     *                 long_name='wind velocity in the y-direction')
      call cdfvarput('pt',ptinp(1,1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 time=time,units='K',
     *                 long_name='potential temperature')
      call cdfvarput('hum',huminp(1,1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 time=time,units='kg vapor kg-1 dry air',
     *                 long_name='absolute humidity')
      call cdfvarput('rho',rhoinp(1,1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 time=time,units='kg m-3',
     *                 long_name='air density')
      call cdfvarput('pr',prinp(1,1:nzloc,1:nyinp,1:nxinp),
     *                 (/'z','y','x'/),
     *                 time=time,units='Pa',
     *                 long_name='air pressure')
   
	
	
! Close the NetCDF file
!----------------------

	call cdfend()

	return
	end



! ===6================================================================72
! ===6================================================================72