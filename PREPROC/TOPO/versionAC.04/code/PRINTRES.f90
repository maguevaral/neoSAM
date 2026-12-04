! ===6================================================================72
! ===6================================================================72

       subroutine PRINTRES(swini,lpar,lmes,nx,ny,latc,lonc,topo)               
	      

!---------------------------------------------------------------------
!                Write the results in NetCDF format
!---------------------------------------------------------------------

      use cdf
      implicit none
      include 'dim.h'

! Inputs
!-------

      integer swini                            ! initialisation switch      
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file  
      integer nx,ny                            ! number of grid points
      real latc(0:nym+1,0:nxm+1)               ! latitude at the volume center [-90°,90°]
      real lonc(0:nym+1,0:nxm+1)               ! longiude at the volume center [-180°,180°]
      real topo(0:nym+1,0:nxm+1)               ! topography at the volume center [m]
              
! Local
!------

      character*256 outfile
      character*256 long_name,stmp
      character*256 units
      integer rx,ry
	
      integer i,j
      real x(0:nxm+1),y(0:nym+1),z(0:nzm+1)
     
!---------------------------------------------------------------------------


      if (swini.eq.1) then

!       Read the ouput file name
!       ------------------------

         call rpprint(lpar,lmes,outfile)

!       Create a netCDF file
!       ---------------------
 	
	 call cdfbegin(outfile,caller='PRINTRES',create=.true.)
	 call cdfattput('','Conventions','COARDS')
	 call cdfattput('','Source','preproc')
    
         call cdfdimput('x',nx)
         call cdfdimput('y',ny)
    
	    
         j=1
         do i=0,nx+1
          x(i)=lonc(j,i)
         end do

         i=1
         do j=0,ny+1
          y(j)=latc(j,i)
         end do

         call cdfvarput('x',x(1:nx),(/'x'/))
         call cdfvarput('y',y(1:ny),(/'y'/))


!       Write time independent variables
!       ---------------------------------

	 call cdfvarput('topo',topo(1:ny,1:nx),(/'y','x'/),  &
                     units='meters a.s.l.',long_name='topography')


!       Close the NetCDF file
!       ----------------------
	 call cdfend()


      endif      


      return
      end           ! Subroutine PRINTRES



! ===6================================================================72
! ===6================================================================72

      subroutine rpprint(lpar,lmes,outfile)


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

       if (index(line,'Name of the topography file').ne.0) then
         read(lpar,'(A256)') line
         call ckisub(line,sub,nsub)
          if (nsub.gt.2) then
           write(lmes,*), 'Program stop'
           write(lmes,*), 'Error reading the topography file name'
           write(lmes,*), 'The name must not contain any space character'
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

