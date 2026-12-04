
      subroutine INTERP(swini,lpar,lmes,ngrid,nx,ny,nz,latc,lonc,  &
                        drx,dry,latinp,loninp,nxinp,nyinp,topoinp, &
			topo)
			
! -----------------------------------------------------------------------
!                    Prepare the input data
! -----------------------------------------------------------------------			

      use constants

      implicit none
      
      include 'dim.h'
      
      
! Inputs
!-------

      integer swini                              ! initialisation switch
      integer lpar                               ! parameter file unit number
      integer lmes                               ! message file unit number
      integer ngrid                              ! number of input grid
      
      integer nx,ny,nz                           ! number of grid points (FVM)           
      real latc(0:nym+1,0:nxm+1)                 ! latitude at the volume center 
      real lonc(0:nym+1,0:nxm+1)                 ! longiude at the volume center 
      real drx,dry                               ! resolution of FVM grid        

   
      real latinp(ngridm,nyinpm,nxinpm)          ! latitude in the input grid in [°]
      real loninp(ngridm,nyinpm,nxinpm)          ! longitude in the input grid in [°]
      real (kind=ireals) topoinp(ngridm,nyinpm,nxinpm)   ! topography in the input grid [m]
      integer (kind=iintegers) nyinp,nxinp       ! Number of cells in y,x directions
      
      
! Outputs
!-------- 


       real topo(1:nym,1:nxm)                ! topography at the volume center [m]
!      real topo(0:nym+1,0:nxm+1)           ! topography at the volume center [m]
      

! Local		
!------

      integer igrid                              ! grid index
      
      integer iy_m,ix_m				 ! incrementaion on mesh grid
      integer iy_i,ix_i				 ! incrementaion on input grid
      
      real dx,dy				 ! resolution of the FVM grid [°]
      real cumul				 ! Cumulates the value of topo found for each cell
      integer counter				 ! Counts the number of input dots found for each cell
      integer count_min				 ! Check the min number of input used in one cell


! -----------------------------------------------------------------------
! Initialisation
! -----------------------------------------------------------------------
	      
     if (swini.eq.1) then
            
      do igrid=1,ngrid
      
      write(*,*) 'Interpolation on the FVM Grid'
      write(*,*) ' '
      write(*,*) 'drx[km]',drx,'dry[km]',dry
      
      !Conversion XY to Degree    
      dx=drx*xy2deg*1000. 
      dy=dry*xy2deg*1000.
      
      write(*,*) 'dx[deg]',dx,'dy[deg]',dy
      
      !Initialize counter check
      count_min=999.
      write(*,*) 'count_min',count_min
            
      !Loop on the FVM grid     
      do iy_m=1,nym
      do ix_m=1,nxm
      
        !initialize the temporary counters
        cumul=0.
        counter=0.      
            
         !Loop on the input grid      
         do iy_i=1,nyinpm
         do ix_i=1,nxinpm    
	
	   !Check the inclusion of input data in the FVM cell (lon)
           if(loninp(igrid,iy_i,ix_i).ge.(lonc(iy_m,ix_m)-(dx/2)).and.  &
	      loninp(igrid,iy_i,ix_i).lt.(lonc(iy_m,ix_m)+(dx/2))) then	

             !Check the inclusion of input data in the FVM cell (lat)
             if(latinp(igrid,iy_i,ix_i).ge.(latc(iy_m,ix_m)-(dy/2)).and.  &
	        latinp(igrid,iy_i,ix_i).lt.(latc(iy_m,ix_m)+(dy/2))) then
	      
	     cumul=cumul+topoinp(igrid,iy_i,ix_i)
	     counter=counter+1.	        
	     
	     endif ! (lat)
	   
	   endif ! (lon)
	       
        enddo ! (x-input)
        enddo ! (y-input)
	
!	write(*,*) 'cumul',cumul,'counter',counter
	
	!calculate the value of topography
	if(counter.gt.zero) then
	
	  topo(iy_m,ix_m)=cumul/counter
	  	
! 	 write(*,*) 'topo',topo(iy_m,ix_m)
	 
	 !Check min value of counters  
	 if (counter.lt.count_min) then 
	   
	   count_min=counter	   	   
	   
	 endif   	
		
	else ! (counter)
	
	write(*,*)'No point found in the cell!'	
	write(*,*) 'COUNTER = ',counter
	count_min=0.
	stop
	endif
	            
      enddo ! (x-fvm)
      enddo ! (y-fvm)
      
      write(*,*) ' '
      write(*,*) 'Final Count_min',count_min
      write(*,*) ' '
      
      enddo ! igrid
	
     end if ! swini=1     

! -----------------------------------------------------------------------
! Each time steps
! -----------------------------------------------------------------------

      if (swini.eq.0) then

       do igrid=1,ngrid
      



       end do ! igrid
      
      end if  ! swini=0   
      
! -----------------------------------------------------------------------
! Last step
! -----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if       

      return
      end      
