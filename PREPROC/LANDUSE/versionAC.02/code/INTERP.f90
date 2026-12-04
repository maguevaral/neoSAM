
      subroutine INTERP(swini,lpar,lmes,ngrid,nxinp,nyinp,        &
                        latinp,loninp,landinp,nx,ny,nz,latn,lonn, &
                        land)
			
! -----------------------------------------------------------------------
!                    Interpolation of required Input Data
! -----------------------------------------------------------------------			
      
      implicit none  
          
      include 'dim.h'
        
! Inputs
!-------
      integer swini                              ! initialisation switch
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number
      integer ngrid                              ! number of input grid    
      integer nxinp(ngridm)                      ! number of points in the input grids
      integer nyinp(ngridm)                      ! number of points in the input grids
      
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real landinp(ngridm,nyinpm,nxinpm,0:nclasm)! landuse in the input grid [-] 
           
      integer nx,ny,nz                           ! number of grid points (FVM)           
      real latn(nym+1,nxm+1)                     ! latitude at the volume nodes [-90°,90°]
      real lonn(nym+1,nxm+1)                     ! longitude at the volume nodes [-180°,180°]
      
! Outputs
!--------
      real land(0:nym+1,0:nxm+1,0:nclasm)        ! landuse at the volume center [-]
      
! Local		
!------    
      integer igrid                              ! grid index       
      integer iy,ix,ic				 ! loop index on mesh grid
      integer ixtmp,iytmp       		 ! loop index on temp grid
      integer iyinp,ixinp		         ! loop index on inp  grid
      integer ixsub,iysub		 	 ! loop index on sub  grid

      real dlatinp                               ! Max resolution of Input grid [°]
      real dloninp                               ! Max resolution of Input grid [°]
      real dlat,dlon                             ! Min resolution of FVM grid [°]                   
      real int_fact                              ! Interpolation factor for grid resolution 

      integer iter         
      integer nsub			         ! Number of division on Input sub-grid
      real rnsub
      integer nxsub,nysub          	         ! Number of division on Input sub-grid 
      integer isub				 ! Increment on Sub-division
      
      real cumul                 	         ! Cumul of landuse values found in each cell                                          
      real min_count 				 ! Minimum cumul of landuse value over the all grid

      integer test

      real yint                                  ! point coordinate
      real xint                                  ! point coordinate
      real x(2,2)                                ! coordinates at the cell nodes (longitude [-180°,180°])
      real y(2,2)                                ! coordinates at the cell nodes (latitude [-90°,90°])
      integer swloc                              ! location swich (=0 xint, yint is not inside the cell)

      real lattmp(2,2)                           ! latitude of new input sub-grid
      real lontmp(2,2)                           ! longitude of new input sub-grid
      real landtmp(2,2)                          ! Data of new input sub-grid
   
      real, allocatable:: latsub(:,:)            ! latitude of new input sub-grid
      real, allocatable:: lonsub(:,:)            ! longitude of new input sub-grid
      real, allocatable:: landsub(:,:,:)         ! Data of new input sub-grid               

      integer swlon                              ! longitude switch for considering zero-longitude
      integer swper                              ! switch for considering a percentage repartition

      integer istep                              ! Increment for the countdown of calculation
      integer nstepm                             
      parameter(nstepm=120.)			 ! Max Increment for countdown of calculation

! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------

     if (swini.eq.1) then

      land(1:ny,1:nx,0:nclasm)=0.


      !Read the parameters needed for the interpolation
      !-----------------------------------------------
      call rpinterp (lmes,lpar,int_fact)



       do igrid=1,ngrid
      
            
       !Prepare the densification before extrapolation (if necessary)
       !-------------------------------------------------------------
        dloninp=-999.
        dlatinp=-999.
	
        do ix=1,nxinp(igrid)-1
        do iy=1,nyinp(igrid)-1
          dloninp=max(dloninp,loninp(igrid,iy,ix+1)-loninp(igrid,iy,ix))
          dlatinp=max(dlatinp,latinp(igrid,iy+1,ix)-latinp(igrid,iy,ix))
        end do
        end do

        dlat=999.
        dlon=999.
	
        do ix=1,nx
        do iy=1,ny
          dlon=min(dlon,lonn(iy,ix+1)-lonn(iy,ix))
          dlat=min(dlat,latn(iy+1,ix)-latn(iy,ix))
        end do
        end do

        isub=0.

       !Find the subdivision needed to densify the input grid
       !-----------------------------------------------------	
 80     if (dlon.lt.int_fact*dloninp.or.          &
            dlat.lt.int_fact*dlatinp) then
           
         dlatinp=dlatinp/2.       
         dloninp=dloninp/2.       
         
         isub=isub+1
	 
         go to 80

        end if ! (dlon, dlat)

        nsub=1

        do iter=1,isub
	  nsub=nsub*2
	enddo

!      Densify the input grid and cumulate the landuse percentage
!      ----------------------------------------------------------
        allocate (latsub(0:nsub,0:nsub))
        allocate (lonsub(0:nsub,0:nsub))
        allocate (landsub(0:nsub,0:nsub,0:nclasm))

        write(lmes,'(A38)') 'Minimum input grid dimension required:'
        write(lmes,'(3X,F10.0,A25)')  (2.**nsub)*nxinp(igrid), ' in X-direction (nxinpm)'
        write(lmes,'(3X,F10.0,A25)')  (2.**nsub)*nyinp(igrid), ' in Y-direction (nyinpm)'
        write(*,*) ' ' 
        write(*,*) 'Densification required on Input Grid : ',nsub,'  Divisions'  

        write(*,*) ' '
        write(*,*) 'Extrapolation Progress : Line   ','0','         /',nxinp(igrid)


        do ixinp=1,nxinp(igrid)-1            
        do iyinp=1,nyinp(igrid)-1

          do istep=1,nstepm
           if(ixinp.eq.10*istep) then
	    if(iyinp.eq.1) then	    
	     write(*,*) ' '
	     write(*,*) 'Extrapolation Progress : Line ',ixinp,'         /',nxinp(igrid)
	    endif
	   endif  
          end do ! isteps       

         !Densify the input grids using subdivisions
         !------------------------------------------

          lattmp=0.
          lontmp=0.
          landtmp=0.
	
          do ixtmp=1,2
          do iytmp=1,2
           lattmp(iytmp,ixtmp)=latinp(igrid,iyinp+iytmp-1,ixinp+ixtmp-1)
           lontmp(iytmp,ixtmp)=loninp(igrid,iyinp+iytmp-1,ixinp+ixtmp-1)	  
          end do ! iytmp
          end do ! ixtmp

          swlon=0 ! longitude switch off to take into account the zero-longitude
          swper=0 ! Percentage switch for different way of interpolation
	
          call densify(swlon,swper,nsub,lattmp,latsub)

          swlon=1 ! longitude switch off to take into account the zero-longitude
          swper=0 ! Percentage switch for different way of interpolation

          call densify(swlon,swper,nsub,lontmp,lonsub)


          do ic=0,nclasm
	
	   test=0 
           do ixtmp=1,2
           do iytmp=1,2
	     landtmp(iytmp,ixtmp)=landinp(igrid,iyinp+iytmp-1,ixinp+ixtmp-1,ic)	    	    
	     if(landtmp(iytmp,ixtmp).ne.0) then
	       test=1
	     endif
           end do ! iytmp
           end do ! ixtmp       	  	 	  
	  
           if(test.eq.1) then
             swlon=0 ! longitude switch off to take into account the zero-longitude
             swper=0 ! Percentage switch for different way of interpolation
	     call densify(swlon,swper,nsub,landtmp,landsub(0:nsub,0:nsub,ic))
	   else
	     landsub(0:nsub,0:nsub,ic)=0.	  
	   endif ! test

          end do ! ic

         !Locate the subdivised points and cumulate the landuse percentage
         !----------------------------------------------------------------	 
	  min_count=999.

	  do ix=1,nx
          do iy=1,ny	
	
            x(1,1)=lonn(iy,ix)     ; y(1,1)=latn(iy,ix)
	    x(1,2)=lonn(iy,ix+1)   ; y(1,2)=latn(iy,ix+1)
	    x(2,2)=lonn(iy+1,ix+1) ; y(2,2)=latn(iy+1,ix+1)
	    x(2,1)=lonn(iy+1,ix)   ; y(2,1)=latn(iy+1,ix)

            nxsub=nsub
            nysub=nsub
	   
	    if (ixinp.eq.nxinp(igrid)) nxsub=nsub+1
	    if (iyinp.eq.nyinp(igrid)) nysub=nsub+1	
	 	
	    do ixsub=0,nxsub-1   ! nxsub is included in next cell  
	    do iysub=0,nysub-1   ! nysub is included in next cell    

	     xint=lonsub(iysub,ixsub)
	     yint=latsub(iysub,ixsub)	 

             call locate(lmes,xint,yint,x,y,swloc)
	
	     if (swloc.eq.1) then                        
	      land(iy,ix,:)=land(iy,ix,:)+landsub(iysub,ixsub,:)	    
             end if ! swloc

            end do !iysub
            end do !ixsub                         
      
          end do !iy
          end do !ix 
	 		 			 
        end do ! iyinp
        end do ! ixinp	  	 	                     
    
        deallocate(latsub)
        deallocate(lonsub)
        deallocate(landsub)         

      end do ! igrid


     !Calculate the lanuse percentage in the FVM grid
     !-----------------------------------------------
      do ix=1,nx
      do iy=1,ny

        cumul=0.
	       
        do ic=0,nclasm	 
         cumul=cumul+land(iy,ix,ic)	 
        end do        
      
        do ic=0,nclasm		
          if(cumul.gt.0.and.land(iy,ix,ic).gt.0) then
            land(iy,ix,ic)=land(iy,ix,ic)/cumul        
	  end if
        end do ! ic

        min_count=min(min_count,cumul)
       
      end do ! iy
      end do ! ix         

      write(*,*) ' '
      write(*,*) 'MIN_COUNT_FINAL',min_count        	 


     !Ghost point equal to 1st cell value
     !-----------------------------------       
      land(0,:,:)=land(1,:,:)
      land(ny+1,:,:)=land(ny,:,:)  !Fill the borders
      land(:,0,:)=land(:,1,:)
      land(:,nx+1,:)=land(:,nx,:)

             
     end if ! swini=1              
		     

! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

      
      end if  ! swini=0   
      
! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if       

     return
     end      

! ===6=================================================================72
! ===6=================================================================72

      subroutine densify(swlon,swper,nsub,alpha,  &
                         alphasub)

! ----------------------------------------------------------------------
!           Densification for subgrid resolution and data (alpha)
! ----------------------------------------------------------------------

      implicit none
      
                   
! Inputs	    
!-------  
      integer swlon                              ! longitude switch for considering zero-longitude
      integer swper                              ! switch for considering a percentage repartition
      integer nsub				 ! Amount of division on Input grid
      real alpha(2,2)			         ! Data of 4 input sub-grid
      
! Outputs
!-------- 
      real alphasub(nsub+1,nsub+1)               ! Data of new input sub-grid
            
! Local
!------
      real x_loc,y_loc                           ! Position of new points of grid  
      integer ixsub,iysub                        ! Incremental parameters
      integer jx,jy                              ! Incremental parameters
      
! ------------------------------------------------------------------------------

      !Work on temporary sub-grid (2x2)
      !--------------------------------

      alphasub=0.

        !Loop on the local Cell
        !----------------------        
        do ixsub=1,nsub+1
	do iysub=1,nsub+1			   	
		
	  x_loc=0.
	  y_loc=0.	
		
	  x_loc=real(ixsub-1)/real(nsub)
	  y_loc=real(iysub-1)/real(nsub)

          !Consideration for specific percentage repartition
	  !-------------------------------------------------	  
	  if(swper.eq.1.) then
	  
	    if (x_loc.lt.0.5) x_loc=0.
	    if (y_loc.lt.0.5) y_loc=0.
	    	    
	    if (x_loc.eq.0.5) x_loc=0.5
	    if (y_loc.eq.0.5) y_loc=0.5
	    	    
	    if (x_loc.gt.0.5) x_loc=1.
	    if (y_loc.gt.0.5) y_loc=1.
	  
	  endif ! swper
	  	  
          !Consideration for Longitude specificity (I)
	  !-------------------------------------------
	  if(swlon.eq.1.) then
	  
            if (abs(alpha(1,1)-alpha(2,1)).gt.180. &
            .or.abs(alpha(1,1)-alpha(2,2)).gt.180. &
            .or.abs(alpha(1,1)-alpha(1,2)).gt.180.) then

             if (alpha(1,1).le.0) alpha(1,1)=alpha(1,1)+360.
             if (alpha(2,1).le.0) alpha(2,1)=alpha(2,1)+360.
             if (alpha(1,2).le.0) alpha(1,2)=alpha(1,2)+360.
             if (alpha(2,2).le.0) alpha(2,2)=alpha(2,2)+360.	  
	 
	    end if
	 
	  end if ! swlon
	  	  
          !Main Consideration for improvement of density
	  !---------------------------------------------	 
 
          alphasub(iysub,ixsub)=(alpha(1,1)*(1-x_loc)*(1-y_loc))+ &
	                        (alpha(1,2)*(x_loc)*(1-y_loc))+   &
			        (alpha(2,1)*(1-x_loc)*(y_loc))+   &
			        (alpha(2,2)*(x_loc*y_loc))	 
	  	  
          !Consideration for Longitude specificity (II)
	  !--------------------------------------------
	  if(swlon.eq.1.) then
	  
            if (alphasub(1,1).gt.180) alphasub(1,1)=alphasub(1,1)-360.
            if (alphasub(2,1).gt.180) alphasub(2,1)=alphasub(2,1)-360.
            if (alphasub(1,2).gt.180) alphasub(1,2)=alphasub(1,2)-360.
            if (alphasub(2,2).gt.180) alphasub(2,2)=alphasub(2,2)-360. 	  
	 
	  end if ! swlon
			 
	 end do ! iysub
	 end do ! ixsub
      
      return
      end 	  	  	  	  	 

                 
! ===6================================================================72
! ===6================================================================72

      subroutine locate(lmes,xint,yint,x,y,swloc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++


      implicit none
      include 'dim.h'
      
! Inputs
!-------
      integer lmes                         ! message file unit number
      real yint                            ! point coordinate
      real xint                            ! point coordinate
      real x(2,2)                          ! coordinates at the cell nodes (longitude [-180°,180°])
      real y(2,2)                          ! coordinates at the cell nodes (latitude [-90°,90°])
      
! Outputs
!--------
      integer swloc                        ! location swich (=0 xint, yint is not inside the cell)

! Local
!------
      real dist1,dist2,dist3,dist4

!-------------------------------------------------------------------

! The aim of this subroutine is to find the four points of the input grid enclosing each original point with a
! minimal surface and to find the related grid.
!
!             x(2,1)              x(2,2)
!             y(2,1)              y(2,2)
!              ° ***************** °            °: input grid points
!             *     | dist3       *             #: original grid point
!      dist4,*     |             *              ------: distances between the original point and a segment
!           *---- # ------------*               
!          *     |    dist2    *
!         *     |dist1        *
!        ° ***************** °	
!      x(1,1)               x(1,2)
!      y(1,1)               y(1,2)
!-----------------------------------------------------------------------------------------------------

      swloc=0

      call distface(1,x(1,1),y(1,1),x(1,2),y(1,2),xint,yint,dist1)      

      call distface(1,x(2,1),y(2,1),x(2,2),y(2,2),xint,yint,dist3)      

      call distface(2,y(1,2),x(1,2),y(2,2),x(2,2),yint,xint,dist2)      

      call distface(2,y(1,1),x(1,1),y(2,1),x(2,1),yint,xint,dist4)      

      if (dist1*dist3.le.0.and.dist2*dist4.le.0) then
        swloc=1
      end if
      
      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine distface(swlon,x1,y1,x2,y2,xint,yint,dist)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      implicit none
      
! Inputs
!-------
      integer swlon                      ! swlon=1 when x1, x2 are longitudes from [-180°,180°]
                                         ! swlon=2 when y1, y2 are longitudes from [-180°,180°]
      real x1,y1                         ! coordinates for the first point of the segment
      real x2,y2                         ! coordinates for the second point of the segment
      real xint,yint                     ! coordinates of the interpolated point

! Outputs
!--------
      real dist                          ! distance between the interpolated point and the element faces

! Local
!------
      real a,b,c                         ! coefficients fot the calculation of a distance between a point and a line

!-----------------------------------------------------------------------
!
! Calculation of the distance between the first segment and the original point
!
!                *****************             
!             *                   *             #: original grid point
!            *                   *              ------: distance between the original point and the segment
!           *     #             *                 
!          *     |             *    	       °: input grid points      
!         *     |dist         *   
!        ° ***************** °	
!    (x1,y1)              (x2,y2)
! 
!-----------------------------------------------------------------------

      if (swlon.eq.1.and.abs(x1-x2).gt.180.) then
       if (x1.lt.0.) x1=x1+360.
       if (x2.lt.0.) x2=x2+360.
       if (xint.lt.0.) xint=xint+360.
      end if
      if (swlon.eq.2.and.abs(y1-y2).gt.180.) then
       if (y1.lt.0.) y1=y1+360.
       if (y2.lt.0.) y2=y2+360.
       if (yint.lt.0.) yint=yint+360.
      end if
       
      if (x1.eq.x2) then
         a=1
         b=0
         c=-x1
      else  
         a=-(y1-y2)/(x1-x2)
         b=1.0
         c=(y1-y2)/(x1-x2)*x1-y1
      end if

      dist=(a*xint+b*yint+c)/sqrt(a**2+b**2)

      if (swlon.eq.1.and.abs(x1-x2).gt.180.) then
       if (x1.gt.180) x1=x1-360.
       if (x2.gt.180) x2=x2-360.
       if (xint.gt.180) xint=xint-360.
      end if
      if (swlon.eq.2.and.abs(y1-y2).gt.180.) then
       if (y1.gt.180) y1=y1-360.
       if (y2.gt.180) y2=y2-360.
       if (yint.gt.180) yint=yint-360.
      end if
 
      return
      end
           
! ===6================================================================72
! ===6================================================================72

      subroutine rpinterp (lmes,lpar,int_fact)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!    Read the input parameters concerning the interpolation
! ----------------------------------------------------------------------

      implicit none
      
      include 'dim.h'
       
! Inputs
!-------  
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number 

! Outputs
!-------- 
      real int_fact		                 ! Interpolation factor         

! Local
!------            
      character*256 line                         ! line read
      
! ----------------------------------------------------------------------
     
      !Read the command file
      !---------------------

      rewind(lpar)

 10   read(lpar,'(A256)',END=20) line
      
       if (index(line,'Interpolation factor').ne.0) then
         read(lpar,*) int_fact
       end if       
              
      go to 10
 20   continue

      return
      end
            
! ===6================================================================72
! ===6================================================================72
