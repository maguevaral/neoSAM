! ===6================================================================72
! ===6================================================================72

	subroutine PRINTRES(swini,lpar,lmes,nx,ny,nz,
     &                      time,date0,hour0,altc,lonc,latc,topo,
     &                      solrad,v1,v2,v3,pt,hum,rho)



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

	integer swini                               ! switch
	integer lpar,lmes                           ! parameter and message file unit number
	integer nx,ny,nz                            ! number of fvm points
	real time                                   ! time
	integer date0,hour0                         ! date and hour of the simulation start
	

	real latc(0:nym+1,0:nxm+1)                  ! latitude at the volume center
	real lonc(0:nym+1,0:nxm+1)                  ! longitude at the volume center
	real altc(0:nzm+1,0:nym+1,0:nxm+1)          ! altitude at the volume center
	real topo(0:nym+1,0:nxm+1)                  ! topography at the volume center
	
	real solrad(0:nym+1,0:nxm+1)                ! solar radiation [W.m¯²]
	real rho(0:nzm+1,0:nym+1,0:nxm+1)           ! air density in [kg.m¯³]
	real v1(0:nzm+1,0:nym+1,0:nxm+1)            ! wind velocity in [m.s¯¹]
	real v2(0:nzm+1,0:nym+1,0:nxm+1)            ! wind velocity in [m.s¯¹]
	real v3(0:nzm+1,0:nym+1,0:nxm+1)            ! wind velocity in [m.s¯¹]
	real pt(0:nzm+1,0:nym+1,0:nxm+1)            ! potential temperature in [K]
	real hum(0:nzm+1,0:nym+1,0:nxm+1)	    ! absolute air humidity in [kg vapor.kg¯¹ dry]
		

! Local
!------
	character*256 outfile                       
	character*256 long_name,stmp                
	character*256 units
	integer yyyy,mm,dd                                        
	integer dx,dy,i,j,k
	real x(0:nx+1),y(0:ny+1),z(0:nz+1)	
	real lon3D(0:nzm+1,0:nym+1,0:nxm+1)
	real lat3D(0:nzm+1,0:nym+1,0:nxm+1)
	integer iz,iy,ix
      integer year                             ! current simulation year
      integer month                            ! current simulation month
      integer day                              ! current simulation day
      integer hour                             ! current simulation hour
      integer min                              ! current simulation minute
      integer second                           ! current simulation second
	
	
!--------------------------------------------------------------
		

! Write the current date
!-----------------------

       call finddate (lmes,time,date0,hour0,
     &                year,month,day,hour,min,second)  

       write(lmes,'(A40)') '-----------------------------------------'
       write(lmes,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)')
     &        'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min
       write(lmes,'(A40)') '-----------------------------------------'
       write(6,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)') 
     &        'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min	

! Create a netCDF file
!---------------------
			
	if (swini.eq.1) then

            call rpprint (lpar,lmes,outfile)
	
	    call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	    call cdfattput('','Conventions','COARDS')
	    call cdfattput('','Source','preproc')
	    
	    
	    call cdfdimput('x',nx+2)
	    call cdfdimput('y',ny+2)
	    call cdfdimput('z',nz+2)
	    
	  
	    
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
	   do k=0,nz+1
	   z(k)=altc(k,j,i)
	   enddo
	
	
	   call cdfvarput('x',x(0:nx+1),(/'x'/))
	   call cdfvarput('y',y(0:ny+1),(/'y'/))
	   call cdfvarput('z',z(0:nz+1),(/'z'/))
	    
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
	call cdfvarput('date0',date0,(/'UTC'/))
        call cdfvarput('hour0',hour0,(/'UTC'/))
	
	
! Write time independent variables
!---------------------------------
	
	if (swini.eq.1) then
		
	 do i=0,nx+1
	 do j=0,ny+1
	 do k=0,nz+1
	 lon3D(k,j,i)=lonc(j,i)
	 lat3D(k,j,i)=latc(j,i)
	 enddo
	 enddo
	 enddo
	
	
	 call cdfvarput('lon',lon3D(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                  units='degrees_east',long_name=
     &                  'longitude')
	 call cdfvarput('lat',lat3D(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                  units='degrees_north',long_name=
     &                  'latitude')
     	 call cdfvarput('alt',altc(0:nz+1,0:ny+1,0:nx+1),(/'z','y',
     &                  'x'/),units='m',long_name='altitude')
     
	 call cdfvarput('topo',topo(0:ny+1,0:nx+1),(/'y','x'/),
     &                  units='meters a.s.l.',long_name='topography')
	
	endif

! Write time dependent variables
!---------------------------------		
	
	call cdfvarput('solrad',solrad(0:ny+1,0:nx+1),(/'y','x'/),
     &                 time=time,units='W m-2.',
     &                 long_name='solar radiation')
	call cdfvarput('v1',v1(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='m s-1',long_name=
     &                 'wind velocity in the x-direction')
	call cdfvarput('v2',v2(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='m s-1',long_name=
     &                 'wind velocity in the y-direction')
	call cdfvarput('v3',v3(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='Pa s-1',long_name=
     &                 'wind velocity in the z-direction')
	call cdfvarput('pt',pt(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='K',long_name=
     &                 'potential temperature')
	call cdfvarput('hum',hum(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='kg vapor kg-1 dry air',
     &                 long_name='absolute humidity')
	call cdfvarput('rho',rho(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='kg m-3',long_name=
     &                 'air density')
     	
	
	
! Close the NetCDF file
!----------------------

	call cdfend()

	 return
	end



! ===6================================================================72
! ===6================================================================72

      subroutine rpprint (lpar,lmes,outfile)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


! ----------------------------------------------------------------------
!               Reading the general input parameters
! ----------------------------------------------------------------------

      implicit none
             
! Input:  
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file  

! Output: 
      character*256 outfile                    ! output file name

! Local:
      integer nsub
      character*256 line
      character*256 sub(100)

! ----------------------------------------------------------------------

     
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A100)',END=20) line

       if (index(line,'Forcing file name').ne.0) then
         read(lpar,'(A100)') line
         call ckisub(line,sub,nsub)
            if (nsub.gt.2) then
               print*, 'Program stop'
               print*, 'Error reading the frocing file name'
               print*, 'The name must not contain any space'//
     &              ' character'
               stop
            end if
            outfile = sub(1)
       end if
      
      go to 10
      
 20   continue
            
      rewind(lpar)
             
      return           
      end

! ===6================================================================72
! ===6================================================================72





