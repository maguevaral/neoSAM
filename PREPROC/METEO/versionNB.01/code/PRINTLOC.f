! ===6================================================================72
! ===6================================================================72

	subroutine  PRINTLOC(swini,lpar,lmes,nx,ny,nzloc,
     &                time,date0,hour0,altloc,lonc,latc,
     &                topoloc,solrad,v1loc,v2loc,v3loc,ptloc,
     &                 humloc,rholoc)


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
	integer nx                     
        integer ny                   
        real time
	integer date0,hour0
        real latc(0:nym+1,0:nxm+1)  
        real lonc(0:nym+1,0:nxm+1)  
	real solrad(0:nym+1,0:nxm+1) 
	real topoloc(0:nym+1,0:nxm+1) 
        real altloc(nzinpm,0:nym+1,0:nxm+1)
        real rholoc(nzinpm,0:nym+1,0:nxm+1)
        real v1loc(nzinpm,0:nym+1,0:nxm+1)
        real v2loc(nzinpm,0:nym+1,0:nxm+1)
        real v3loc(nzinpm,0:nym+1,0:nxm+1)
        real ptloc(nzinpm,0:nym+1,0:nxm+1)
        real humloc(nzinpm,0:nym+1,0:nxm+1)
        real pressloc(nzinpm,0:nym+1,0:nxm+1)
    	integer nzloc	
       
       
! Local
!------

	character*256 outfile
	character*256 long_name,stmp
	character*256 units
	integer yyyy,mm,dd
	integer i,j,k
	real x(0:nx+1),y(0:ny+1),z(nzloc)
	real lon3D(1:nzloc,0:nym+1,0:nxm+1)
	real lat3D(1:nzloc,0:nym+1,0:nxm+1)
	

	    
       
!---------------------------------------------------------------------------


! Create a netCDF file
!---------------------
	
	outfile='local.nc'

	if (swini.eq.1) then
	
	    call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	    call cdfattput('','Conventions','COARDS')
	    call cdfattput('','Source','preproc')
	    
	    
	    call cdfdimput('x',nx+2)
	    call cdfdimput('y',ny+2)
	    call cdfdimput('z',nzloc)
	   
	 
	     j=1
	do i=0,nx+1
	x(i)=lonc(j,i)
	enddo
	
	i=1
	do j=0,ny+1
	y(j)=latc(j,i)
	enddo
	
	
	i=1
	j=1
	do k=1,nzloc
	z(k)=altloc(k,j,i)
	enddo
	
	
	   call cdfvarput('x',x(0:nx+1),(/'x'/))
	   call cdfvarput('y',y(0:ny+1),(/'y'/))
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
     &	 'seconds since',yyyy,'-',mm,'-',dd,hour0,':00:00 UTC'
     
	call cdftime('time',stmp)

! Write time independent variables
!---------------------------------
	
	if (swini.eq.1) then       
       
       do i=0,nx+1
       do j=0,ny+1
       do k=1,nzloc
       
       lon3D(k,j,i)=lonc(j,i)
       lat3D(k,j,i)=latc(j,i)
       enddo
       enddo
       enddo
       
	call cdfvarput('lon',lon3D(1:nzloc,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 units='degrees_east',long_name=
     &                 'longitude')
	call cdfvarput('lat',lat3D(1:nzloc,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 units='degrees_north',long_name=
     &                 'latitude')
     	call cdfvarput('alt',altloc(1:nzloc,0:ny+1,0:nx+1),
     &                (/'z','y','x'/),units='m',long_name='altitude')
	call cdfvarput('topoloc',topoloc(0:ny+1,0:nx+1),(/'y','x'/),
     &               units='meters a.s.l.',long_name='topography')
	
	endif
	
! Write time dependent variables
!---------------------------------	

	call cdfvarput('solrad',solrad(0:ny+1,0:nx+1),(/'y','x'/),
     &                time=time,units='W m-2.',
     &                 long_name='solar radiation')
	call cdfvarput('v1',v1loc(1:nzloc,0:ny+1,0:nx+1),
     &                  (/'z','y','x'/),time=time,units='m s-1',
     &                  long_name='wind velocity in the x-direction')
	call cdfvarput('v2',v2loc(1:nzloc,0:ny+1,0:nx+1),
     &                 (/'z','y','x'/),time=time,units='m s-1',
     &                  long_name='wind velocity in the y-direction')
	call cdfvarput('v3',v3loc(1:nzloc,0:ny+1,0:nx+1),
     &                  (/'z','y','x'/),time=time,units='Pa s-1',
     &                  long_name='wind velocity in the z-direction')
	call cdfvarput('pt',ptloc(1:nzloc,0:ny+1,0:nx+1),
     &                  (/'z','y','x'/),time=time,units='K',
     &                  long_name='potential temperature')
	call cdfvarput('hum',humloc(1:nzloc,0:ny+1,0:nx+1),
     &                  (/'z','y','x'/),time=time,units=
     &                  'kg vapor kg-1 dry air',
     &                   long_name='absolute humidity')
	call cdfvarput('rho',rholoc(1:nzloc,0:ny+1,0:nx+1),
     &                  (/'z','y','x'/),time=time,units='kg m-3',
     &                  long_name='air density')
   
	
	
! Close the NetCDF file
!----------------------

	call cdfend()

	return
	end



! ===6================================================================72
! ===6================================================================72

