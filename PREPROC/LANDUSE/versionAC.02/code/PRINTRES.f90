! ===6================================================================72
! ===6================================================================72

       subroutine PRINTRES(swini,lpar,lmes,latc,lonc,nx,ny,land,classname)               
	      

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
	real latc(0:nym+1,0:nxm+1)                  ! latitude at the volume center [-90°,90°]
        real lonc(0:nym+1,0:nxm+1)                  ! longiude at the volume center [-180°,180°]
        real land(0:nym+1,0:nxm+1,0:nclasm)         ! landuse percentage in each cell
        character*5 classname(0:nclasm)             ! landuse class name (WATER, RURAL, URBAN)
      
! Local
!------
	character*256 outfile
	integer lout
	parameter(lout=20)
	character*256 controlfile
	character*256 long_name,stmp
	character*256 units
	integer rx,ry
        real water(0:nym+1,0:nxm+1)                 ! landuse at the volume center [-]
        real urban(0:nym+1,0:nxm+1)                 ! landuse at the volume center
		
	integer i,j
        integer ix,iy
        integer ic

	real  x(0:nxm+1),y(0:nym+1),z(0:nzm+1)
     
!---------------------------------------------------------------------------

! Create a netCDF file
!---------------------
	

	if (swini.eq.1) then

!        Read the ouput file name
!        ------------------------

          call rpprint(lpar,lmes,outfile,controlfile)


!        Compute the water and urban landuse fraction
!        --------------------------------------------

          do ix=0,nx+1
	  do iy=0,ny+1
	   water(iy,ix)=0.
	   urban(iy,ix)=0.
	   do ic=0,nclasm
	    if (classname(ic).eq.'WATER') water(iy,ix)=water(iy,ix)+land(iy,ix,ic)
	    if (classname(ic).eq.'URBAN') urban(iy,ix)=urban(iy,ix)+land(iy,ix,ic)
	   end do
	  end do
	  end do
 	
	  call cdfbegin(controlfile,caller='PRINTRES',create=.true.)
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
       

!        Write time independent variables
!        ---------------------------------
			     
	  call cdfvarput('water',water(0:ny+1,0:nx+1),(/'y','x'/),  &
                     units='-',long_name='water')		     

	  call cdfvarput('urban',urban(0:ny+1,0:nx+1),(/'y','x'/),  &
                     units='-',long_name='urban')
	
!       Close the NetCDF file
!       ----------------------

	  call cdfend()


!       Write the landuse file
!       ----------------------	
          open(lout,file=outfile)
          write(lout,*) nx,ny,nclasm
	  do ix=1,nx
	  do iy=1,ny
	   write(lout,*) (land(iy,ix,ic),ic=0,nclasm-1)
	  end do ! iy
	  end do ! ix
          close (lout)

	endif
   		

	return
	end           ! Subroutine PRINTRES


! ===6================================================================72
! ===6================================================================72	   

      subroutine rpprint(lpar,lmes,outfile,controlfile)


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
      character*256 controlfile                ! control file name

! Local:
      integer nsub
      character*256 line
      character*256 sub(100)

! ----------------------------------------------------------------------

     
! Read the command file
! ---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

       if (index(line,'Name of the landuse file').ne.0) then
         read(lpar,'(A256)') line
         call ckisub(line,sub,nsub)
          if (nsub.gt.2) then
           write(lmes,*), 'Program stop'
           write(lmes,*), 'Error reading the landuse file name'
           write(lmes,*), 'The name must not contain any space character'
           stop
          end if
          outfile = sub(1)
       end if

       if (index(line,'Name of the control file').ne.0) then
         read(lpar,'(A256)') line
         call ckisub(line,sub,nsub)
          if (nsub.gt.2) then
           write(lmes,*), 'Program stop'
           write(lmes,*), 'Error reading the control file name'
           write(lmes,*), 'The name must not contain any space character'
           stop
          end if
          controlfile = sub(1)
       end if
      
      go to 10
      
 20   continue
            
      rewind(lpar)
             
      return           
      end

! ===6================================================================72
! ===6================================================================72
