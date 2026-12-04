! ===6================================================================72
! ===6================================================================72

      subroutine PRINTRES (swini,lpar,lmes,nx,ny,nz,
     &                     time,date0,hour0,
     &                     altc,latc,lonc,topo,
     &                     rs,rho,v1,v2,v3,pt,tp,hum,pr,
     &                     tke,cdz,ust,tst)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Print the results
! ----------------------------------------------------------------------
 
! ----------------------------------------------------------------------
       implicit none
       
       include 'dim.h'
! ----------------------------------------------------------------------     

! Input
      integer swini                            ! initialisation switch      
      integer lpar                             ! parameter file unit number
      integer lmes                             ! logical unit of the message file  
      integer nx,ny,nz                         ! number of grid points
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time 
      real time                                ! simulation time in [s] (= 0 the starts)
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at te volume center
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real topo(0:nym+1,0:nxm+1)               ! altitude of the topograhy
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real tp(0:nzm+1,0:nym+1,0:nxm+1)         ! air temperature [K]
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! humidity after advection
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure [Pa] 
      real dp(0:nzm+1,0:nym+1,0:nxm+1)         ! pressure perturbation
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real cdz(0:nzm+1,0:nym+1,0:nxm+1)        ! vertical turbulent coefficient
      real ust(0:nym+1,0:nxm+1)                ! friction velocity u*
      real tst(0:nym+1,0:nxm+1)                ! teta star

! Local    
      integer year                             ! current simulation year
      integer month                            ! current simulation month
      integer day                              ! current simulation day
      integer hour                             ! current simulation hour
      integer min                              ! current simulation minute
      integer second                           ! current simulation second
      character*256 outfile                    ! output file name

      save outfile
        
! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then


       call finddate (lmes,time,date0,hour0,
     &                year,month,day,hour,min,second)  

       write(lmes,'(A40)') '-----------------------------------------'
       write(lmes,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)')
     &        'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min
       write(lmes,'(A40)') '-----------------------------------------'
       write(6,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)') 
     &        'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min

       call rpprint (lpar,lmes,outfile)

       call printcdf(swini,lpar,lmes,nx,ny,nz,outfile,
     &               time,date0,hour0,altc,lonc,latc,topo,
     &               rs,rho,v1,v2,v3,pt,tp,hum,pr,
     &               tke,cdz,ust,tst)



      end if ! swini

! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then
           

        call finddate (lmes,time,date0,hour0,
     &                 year,month,day,hour,min,second)  

        write(lmes,'(A40)') '-----------------------------------------'
        write(lmes,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)')
     &         'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min
        write(lmes,'(A40)') '-----------------------------------------'
        write(6,'(A6,I2.2,A1,I2.2,A1,I4.4,3X,A6,I2.2,A1,I2.2,3X)')
     &         'Date: ',day,'.',month,'.',year,'Time: ',hour,'h',min
     
     	call printcdf(swini,lpar,lmes,nx,ny,nz,outfile,
     &                time,date0,hour0,altc,lonc,latc,topo,
     &                rs,rho,v1,v2,v3,pt,tp,hum,pr,
     &                tke,cdz,ust,tst)


      
      end if !swini

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return
      end    

! ===6================================================================72
! ===6================================================================72

	subroutine printcdf(swini,lpar,lmes,nx,ny,nz,outfile,
     &                      time,date0,hour0,altc,lonc,latc,topo,
     &                      rs,rho,v1,v2,v3,pt,tp,hum,pr,
     &                      tke,cdz,ust,tst)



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
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! logical unit of the message file  
      integer nx,ny,nz                         ! number of grid points
      character*256 outfile                    ! outfile name
      real time                                ! simulation time in [s] (= 0 the starts)
      integer date0                            ! date of the run starting time (yyyymmdd)
      integer hour0                            ! hour of the run starting time 
      real altc(0:nzm+1,0:nym+1,0:nxm+1)       ! altitude at te volume center
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real topo(0:nym+1,0:nxm+1)               ! altitude of the topograhy
      real rs(0:nym+1,0:nxm+1)                 ! total solar radiation
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real tp(0:nzm+1,0:nym+1,0:nxm+1)         ! air temperature [K]
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! humidity after advection
      real pr(0:nzm+1,0:nym+1,0:nxm+1)         ! air pressure [Pa] 
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real cdz(0:nzm+1,0:nym+1,0:nxm+1)        ! vertical turbulent coefficient
      real ust(0:nym+1,0:nxm+1)                ! friction velocity u*
      real tst(0:nym+1,0:nxm+1)                ! teta star
		

! Local
!------
	character*256 long_name,stmp                
	character*256 units
	integer yyyy,mm,dd                                        
	integer dx,dy
	integer i,j,k
	integer iz,iy,ix
	real x(0:nx+1),y(0:ny+1),z(0:nz+1)	
	real lon3D(0:nzm+1,0:nym+1,0:nxm+1)
	real lat3D(0:nzm+1,0:nym+1,0:nxm+1)
	
	
!--------------------------------------------------------------
			
! Create a netCDF file
!---------------------
			
      if (swini.eq.1) then
	
       call cdfbegin(outfile,caller='PRINTRES',create=.true.)
       call cdfattput('','Conventions','COARDS')
       call cdfattput('','Source','preproc')
           	    
        call cdfdimput('x',nx+2)
        call cdfdimput('y',ny+2)
        call cdfdimput('z',nz+2)
	    
        j=1
        do i=0,nx+1
         x(i)=lonc(j,i)
        end do

        i=1
        do j=0,ny+1
         y(j)=latc(j,i)
        end do
	
        i=1
        j=1
        do k=0,nz+1
         z(k)=altc(k,j,i)
        end do


        call cdfvarput('x',x(0:nx+1),(/'x'/))
        call cdfvarput('y',y(0:ny+1),(/'y'/))
        call cdfvarput('z',z(0:nz+1),(/'z'/))
	    
      else
	    
        call cdfbegin(outfile,caller='PRINTRES',create=.false.)

      endif  ! swini
	
! Define time
!------------	
	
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
       end do
       end do
       end do
	
	
       call cdfvarput('lon',lon3D(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                units='degrees_east',long_name=
     &                  'longitude')
       call cdfvarput('lat',lat3D(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                units='degrees_north',long_name=
     &                  'latitude')
       call cdfvarput('alt',altc(0:nz+1,0:ny+1,0:nx+1),(/'z','y',
     &                'x'/),units='m',long_name='altitude')
     
       call cdfvarput('topo',topo(0:ny+1,0:nx+1),(/'y','x'/),
     &                units='meters a.s.l.',long_name='topography')
	
      end if

! Write time dependent variables
!---------------------------------		
	
      call cdfvarput('rs',rs(0:ny+1,0:nx+1),(/'y','x'/),
     &                 time=time,units='W m-2',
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
      call cdfvarput('tp',tp(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='K',long_name=
     &                 'temperature')           
      call cdfvarput('hum',hum(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='kg vapor kg-1 dry air',
     &                 long_name='absolute humidity')
      call cdfvarput('rho',rho(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='kg m-3',long_name=
     &                 'air density')
      call cdfvarput('pr',pr(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='Pa',long_name=
     &                 'air pressure')
      call cdfvarput('tke',tke(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='m s-1',long_name=
     &                 'turbulent kinetic energy')
      call cdfvarput('cdz',cdz(0:nz+1,0:ny+1,0:nx+1),(/'z','y','x'/),
     &                 time=time,units='m2 s-1',long_name=
     &                 'vertical turbulent coefficient')
      call cdfvarput('ustar',ust(0:ny+1,0:nx+1),(/'y','x'/),
     &                 time=time,units='m s-1',
     &                 long_name='U star')
      call cdfvarput('tstar',tst(0:ny+1,0:nx+1),(/'y','x'/),
     &                 time=time,units='K',
     &                 long_name='Teta star')
     	
	
	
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

 10   read(lpar,'(A256)',END=20) line

       if (index(line,'Forcing file name').ne.0) then
         read(lpar,'(A256)') line
         call ckisub(line,sub,nsub)
            if (nsub.gt.2) then
               print*, 'Program stop'
               print*, 'Error reading the forcing file name'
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





