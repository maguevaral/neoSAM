! ===6================================================================72
! ===6================================================================72	
	
	subroutine BEM(nlev,swich,nhourday,dt,p0,bw,bl,rair,albins,
     &                 emins,nwal,nflo,nrof,ngrd,hswalout,hswinout, 
     &                 hsrof,latent,p_number,q_number,angle_in,
     &		       thickwin,sigma,albwal,albwin,emwin,albrof,
     &		       emrof,rswal,rswal_dir,rlwal,v1,v2,rhoout,tout,
     &		       humout,press,rs,rl,grav,vk,cp,dzwal,cswal,kwal,
     &		       cswin,dzflo,pwin,csflo,kflo,dzgrd,csgrd,kgrd,
     &		       dzrof,csrof,krof,emwal,dzlev,cop,beta,timeon,
     &                 timeoff,targtemp,gaptemp,cold_rat,targhum,
     &		       gaphum,hum_rat,sw_cond,tlev,shumlev,twal,
     &		       twin,tflo,tgrd,trof,hsout,hlout,hseqocc,
     &		       hleqocc,hsvent,hlvent,hscond,hslev,hllev,
     &                 hseff)




! ---------------------------------------------------------------------
	implicit none
	include 'bep.h'
	
! ---------------------------------------------------------------------	
c		       TOP
c	      ---------------------	
c	      !	----------------- !--->roof	(-) : level number	
c	      !	!		! !		rem: the windows are given 
c	      !	!---------------! !                  with respect to the 
c	      !	!---------------! !                  vertical walls-->win(2) 
c	   (n)! !(1)	     (1)!-!(n)
c	      !	!---------------! !		2D vision of the building
c   WEST      ! !-------4-------! !	EAST
c	    I ! ! 1    ilev    2! ! II               ^
c	      !	!-------3--------! !		     !  	
c	      ! !---------------! !--->floor 1	     ! 				
c	      !	!		! !                  !
c	      ! !		! !                  !
c	      !	----------------- !          <--------------(n)  	
c	      ------------------------>ground	------------(1)
c		     BOTTOM
!				i(6)			
!			        i
!                     +---------v-----+ 
!                    /|              /|    3D vision of a room	
!                   / | 4           / |		
!                  /  |            /  |
!                 /   |           /   |
!                /    |          /    |
!               +---------------+     |
!               |  1   |        |  2  |
!               |     +---------|-----+
!       dzlev   |    /          |    /
!               |   /    3      |   /
!               |  /bw          |  /
!               | /             | /  
!               |/              |/
!               +---------------+
!                     ^ bl
!		      i          
!                     i
!		     (5)	
!-----------------------------------------------------------------------


! Input:
! -----	

	real dt				!time step [s]
	real nhourday			!number of hours from the beginning of the day	real

	integer nlev			!number of rooms in the building
	integer nwal                    !number of levels inside the wall
	integer nrof                    !number of levels inside the roof
	integer nflo                    !number of levels inside the floor
	integer ngrd                    !number of levels inside the ground
	integer swich                   !swich over the type of building 
	real dzlev			!vertical grid resolution [m]			
	real bl				!Building length [m]
	real bw
	
	real albwal			!albedo of the walls 				!Building width [m]
	real albwin		 	!albedo of the windows
	real albrof			!albedo of the roof
	real albins			!albedo of the internal walls
	
	real emwal 	          	!emissivity of the walls
	real emwin			!emissivity of the windows
	real emrof			!emissivity of the walls
	real emins			!emissivity of the internal walls
	real pwin                       !window proportion
	
	real cswal(nwalm)		!Specific heat of the wall [J/(m3.K)] 
	real cswin			!Specific heat of the window [J/(m3.K)]
	real csflo(nflom)		!Specific heat of the floor [J/(m3.K)]
	real csrof(nrofm)		!Specific heat of the roof [J/(m3.K)] 
	real csgrd(ngrdm)		!Specific heat of the ground [J/(m3.K)]
	
	real kwal(nwalm+1)		!Thermal conductivity in each layers of the walls (face) [W/(m.K)]
	real kflo(nflom+1)		!Thermal diffusivity in each layers of the floors (face) [W/(m.K)]
	real krof(nrofm+1)		!Thermal diffusivity in each layers of the roof (face) [W/(m.K)]
	real kgrd(ngrdm+1)		!Thermal diffusivity in each layers of the ground (face) [W/(m.K)]
	
	real dzwal(nwalm)		!Layer sizes of walls [m]
	real dzflo(nflom)		!Layer sizes of floors [m]
	real dzrof(nrofm)		!Layer sizes of roof [m]
	real dzgrd(ngrdm)		!Layer sizes of ground [m]
	
	real latent                      ! latent heat of evaporation [J/Kg]
        real p_number                    ! Number of panes in the window configuration (1,2,or 3)
        real q_number                    ! Category parameter(between 1 and 10)	
        real angle_in(4)                 ! Angle of incidence from the sun [0°,90°]
        real cop                         ! Coefficient of performance	
        real beta                        ! Efficiency of the heat exchanger  

        integer sw_cond                  !air conditioning swich 
        real timeon                      !initial air conditioning time  
        real timeoff                     !ending air conditioning time 
        real targtemp                    !target temperature [K]
        real gaptemp                     !gap temperature [K]
        real cold_rat                    !temperature evacuation ratio [K/s]
        real targhum                     !target humidity
        real gaphum                      !humidity gap
        real hum_rat                     !humidity evacuation ratio [1/s] 
        real thickwin                    !thickness of the window [m] 

	real rs				!external short wave radiation [W/m2]
	real rl				!external long wave radiation [W/m2]
	real rswal(4,nzcanm)		!short wave radiation to the walls [W/m2]
	real rswal_dir(4,nzcanm)        !direct short wave
        real rlwal(4,nzcanm)		!long wave radiation of the walls [W/m2]	
	real v1(nzcanm)		        !X-component of horizontal velocity [m/s]
	real v2(nzcanm)		        !Y-component of horizontal velocity [m/s]
	real rhoout(nzcanm)		!air density [kg/m3]
	real tout(nzcanm)		!external temperature [K]
	real humout(nzcanm)		!absolute humidity [Kgwater/m3air]
	real press(nzcanm)		!external air pressure [Pa]
	
	real hswalout(4,nzcanm)	        !outside walls sensible heat flux [W/m2]
	real hswinout(4,nzcanm)	        !outside window sensible heat flux [W/m2]
	real hsrof			!Sensible heat flux at the roof [W/m2]
	
	real p0				!reference pressure [Pa]
	real rair			!ideal gas constant  [J.kg-1.K-1]
	real sigma			!parameter (wall is not black body) [W/m2.K4]
	real grav			!Gravity [m/s2]
	real vk         		!Von Karmann constant
	real cp				!specific heat of air [J/kg.K]

	

!Input-Output
!------------
	real tlev(nzcanm)		!temperature of the rooms [K] 
	real shumlev(nzcanm)		!specific humidity of the room
	real twal(4,nwalm,nzcanm)	!walls temperatures [K]
	real twin(4,nzcanm)		!windows temperatures [K]	
	real tflo(nflom,nzcanm-1)	!floor temperatures [K]
	real tgrd(ngrdm)		!ground temperature [K]
	real trof(nrofm)		!roof temperature [K]
	real hsout(nzcanm)		!sensible heat emitted outside the room [W]
	real hseff(nzcanm)              !effective flux [W] 
	real hlout(nzcanm)		!latent heat emitted outside the room [W]

	real hseqocc(nzcanm)		!sensible heat generated by equipments and occupants [W]
	real hleqocc(nzcanm)		!latent heat generated by occupants [W]
	real hsvent(nzcanm)		!sensible heat generated by natural ventilation [W]
	real hlvent(nzcanm)		!latent heat generated by natural ventilation [W] 
	real hscond(nzcanm)		!sensible heat generated by wall conduction [W]
	real hslev(nzcanm)		!sensible heat flux generated inside the room [W]
	real hllev(nzcanm)		!latent heat flux generatd inside the room [W]

! Local:
! -----
	integer swwal                   !swich for the physical coefficients calculation
	integer ilev			!index for rooms	
	integer iwal			!index for walls
	integer iflo			!index for floors
	integer ivw			!index for vertical walls
        integer igrd                    !index for ground
        integer irof                    !index for roof 
	real surwal(6,nzcanm)	        !Surface of the walls [m2]
	real surwal1D(6)	        !wall surfaces of a generic room [m2]
	real rsint(6)		        !internal walls short wave radiation [W/m2]
	real rswalins(6,nzcanm)	        !internal short wave radiation for the building [W/m2]
	real twin1D(4)		        !temperature of windows for a particular room [K]
	real twal_int(6)		!temperature of the first internal layers of a room [K]
	real rlint(6)		        !internal wall long wave radiation [w/m2]
	real rlwalins(6,nzcanm)	        !internal long wave radiation for the building [W/m2]	
	real hrwalout(4,nzcanm)	        !external radiative flux to the walls [W/m2]
	real hrwalins(6,nzcanm)	        !inside radiative flux to the walls [W/m2] 
	real hrwinout(4,nzcanm)	        !external radiative flux to the window [W/m2]
	real hrwinins(4,nzcanm)	        !inside radiative flux to the window [W/m2] 
	real hrrof			!external radiative flux to the roof [W/m2]
	real hs
        real hsneed(nzcanm)		!sensible heat needed by the room [W]
	real hlneed(nzcanm)		!latent heat needed by the room [W]	
        real hswalins(6,nzcanm)	        !inside walls sensible heat flux [W/m2]
	real hswalins1D(6)
	real hswinins(4,nzcanm)	        !inside window sensible heat flux [W/m2]
	real hswinins1D(4)	
	real htot(2)			!total heat flux at the wall [W/m2]
	real twal1D(nwalm)
	real tflo1D(nflom)	
        real tgrd1D(ngrdm)
        real trof1D(nrofm)
	real rswal1D(4)
        real rswal1D_dir(4) 
	real Qb				!Overall heat capacity of the indoor air [J/K]
	real vollev			!volume of the room [m3]
	real rhoint			!density of the internal air [Kg/m3]
	real cpint			!specific heat of the internal air [J/kg.K]
	real radflux
	external radflux
	
	real sum

! ------------------------------------------------------------------
	
!Calculation of the surfaces of the building 
!--------------------------------------------
	
       
	do ivw=1,6
	do ilev=1,nzcanm
	 surwal(ivw,ilev)=1.   !initialisation
	end do
	end do

	do ilev=1,nlev
	  do ivw=1,2
	   surwal(ivw,ilev)=dzlev*bw
	  end do
	  do ivw=3,4
	   surwal(ivw,ilev)=dzlev*bl
	  end do
	  do ivw=5,6 		
	   surwal(ivw,ilev)=bw*bl
	  end do 
	end do


!Initialisation
!--------------
         hseff=0. 


! Calculation of the short wave radiations at the internal walls
! ---------------------------------------------------------------
	

	do ilev=1,nlev	
	  
	  do ivw=1,4
	    rswal1D(ivw)=rswal(ivw,ilev)
            rswal1D_dir(ivw)=rswal_dir(ivw,ilev)
	  end do	

	  do ivw=1,6
	    surwal1D(ivw)=surwal(ivw,ilev)
	  end do
         
!We should re-define a surface and a radiation by testing over
!the number of vertical walls and over the direction of the building 		
	
	  call int_rsrad(albwin,albins,q_number,p_number,angle_in,
     &			 pwin,rswal1D,rswal1D_dir,surwal1D,bw,bl,
     &                   dzlev,rsint)

	  do ivw=1,6
	    rswalins(ivw,ilev)=rsint(ivw)
	  end do
          
	end do !ilev
	
	 

! Calculation of the long wave radiation at the internal walls
!-------------------------------------------------------------


!Intermediate rooms
       
       if (nlev.gt.2) then
	do ilev=2,nlev-1

	  do ivw=1,4
	    twin1D(ivw)=twin(ivw,ilev)
	    twal_int(ivw)=twal(ivw,1,ilev)
	  end do
	    
	    twal_int(5)=tflo(nflo,ilev-1)
	    twal_int(6)=tflo(1,ilev)		
		 
	   call int_rlrad(emins,emwin,sigma,twal_int,twin1D,
     &			  pwin,bw,bl,dzlev,rlint)
	  
	  
	  do ivw=1,6
	    rlwalins(ivw,ilev)=rlint(ivw)
	  end do
	    
	end do	!ilev 
      end if	 
	

      if (nlev.ne.1) then  

!bottom room

	  do ivw=1,4
	    twin1D(ivw)=twin(ivw,1)
	    twal_int(ivw)=twal(ivw,1,1)
	  end do
	  
	  twal_int(5)=tgrd(ngrd)
	  twal_int(6)=tflo(1,1)		
	  
	  						  	   
	   call int_rlrad(emins,emwin,sigma,twal_int,twin1D,
     &			  pwin,bw,bl,dzlev,rlint)
	  
	  do ivw=1,6
	    rlwalins(ivw,1)=rlint(ivw)
	  end do	  
            
!top room
	 
	  do ivw=1,4
	    twin1D(ivw)=twin(ivw,nlev)
	    twal_int(ivw)=twal(ivw,1,nlev)
	  end do
	  
	  twal_int(5)=tflo(nflo,nlev-1)
	  twal_int(6)=trof(1)		
	  
					
	   call int_rlrad(emins,emwin,sigma,twal_int,twin1D,
     &			  pwin,bw,bl,dzlev,rlint)
	  
	  do ivw=1,6
	    rlwalins(ivw,nlev)=rlint(ivw)
	  end do
	  
      else   !Top <---> Bottom
	  
	  do ivw=1,4
	    twin1D(ivw)=twin(ivw,1)
	    twal_int(ivw)=twal(ivw,1,1)
	  end do
	  
	  twal_int(5)=tgrd(ngrd)      
      	  twal_int(6)=trof(1)
	  
	  call int_rlrad(emins,emwin,sigma,twal_int,twin1D,
     &			 pwin,bw,bl,dzlev,rlint)
     	  
	  do ivw=1,6
	    rlwalins(ivw,1)=rlint(ivw)
	  end do
	
      end if  
	

! Calculation of the radiative fluxes
! -----------------------------------

!External vertical walls and windows

        do ilev=1,nlev
	 do ivw=1,4	 
	 hrwalout(ivw,ilev)=radflux(albwal,rswal(ivw,ilev),
     &	                    emwal,rlwal(ivw,ilev),sigma,
     &                      twal(ivw,nwal,ilev))
	
      	 						
	 hrwinout(ivw,ilev)=emwin*rlwal(ivw,ilev)-
     &	                     emwin*sigma*(twin(ivw,ilev)**4)
	 
	 
	 end do ! ivw
	end do  ! ilev
	
!Roof
	hrrof=radflux(albrof,rs,emrof,rl,sigma,trof(nrof))


!Internal walls for intermediate rooms

      if(nlev.gt.2) then
       
	do ilev=2,nlev-1
	 do ivw=1,4
         
	 hrwalins(ivw,ilev)=radflux(albins,rswalins(ivw,ilev),
     &	                    emins,rlwalins(ivw,ilev),sigma,
     &                      twal(ivw,1,ilev))
	 
	 
	 end do !ivw						

	 hrwalins(5,ilev)=radflux(albins,rswalins(5,ilev),
     &	                      emins,rlwalins(5,ilev),sigma,
     &                        tflo(nflo,ilev-1))

       
         hrwalins(6,ilev)=radflux(albins,rswalins(6,ilev),
     &                        emins,rlwalins(6,ilev),sigma,
     &                        tflo(1,ilev))
       
       end do !ilev

      end if 	


!Internal walls for the bottom and the top room	 

      if (nlev.ne.1) then 

	 do ivw=1,4

	    hrwalins(ivw,1)=radflux(albins,rswalins(ivw,1),
     &	                    emins,rlwalins(ivw,1),sigma,
     &                      twal(ivw,1,1))
	
	 end do
	
	
	  hrwalins(5,1)=radflux(albins,rswalins(5,1),
     &                     emins,rlwalins(5,1),sigma,    !bottom
     &                     tgrd(ngrd))
	   
          hrwalins(6,1)=radflux(albins,rswalins(6,1),
     &	                   emins,rlwalins(6,1),sigma,
     &                     tflo(1,1))  	 

         do ivw=1,4
   
          hrwalins(ivw,nlev)=radflux(albins,rswalins(ivw,nlev),
     &	                        emins,rlwalins(ivw,nlev),sigma,
     &                          twal(ivw,1,nlev))
	 
	 end do                                          !top

	
         hrwalins(5,nlev)=radflux(albins,rswalins(5,nlev),
     &	                      emins,rlwalins(5,nlev),sigma,
     &                        tflo(nflo,nlev-1))

	 hrwalins(6,nlev)=radflux(albins,rswalins(6,nlev),
     &                        emins,rlwalins(6,nlev),sigma,
     &                        trof(1))
      
      else       ! Top <---> Bottom room
      
	 do ivw=1,4

	    hrwalins(ivw,1)=radflux(albins,rswalins(ivw,1),
     &	                    emins,rlwalins(ivw,1),sigma,
     &                      twal(ivw,1,1))
         end do
     
     	    hrwalins(5,1)=radflux(albins,rswalins(5,1),
     &                     emins,rlwalins(5,1),sigma,
     &                     tgrd(ngrd))
     
     	    hrwalins(6,1)=radflux(albins,rswalins(6,nlev),
     &                            emins,rlwalins(6,nlev),sigma,
     &                            trof(1))
          

      end if
      
		
!Windows

	 do ilev=1,nlev
	  do ivw=1,4
	     hrwinins(ivw,ilev)=emwin*rlwalins(ivw,ilev)-
     &                          emwin*sigma*(twin(ivw,ilev)**4)
	  end do
	 end do
	
		
! Calculation of the sensible heat fluxes
! ---------------------------------------

!Vertical fluxes for walls
	
	do ilev=1,nlev
         do ivw=1,4
		
                call hsinsflux (2,2,tlev(ilev),twal(ivw,1,ilev),hs)		
		hswalins(ivw,ilev)=hs 
         
         end do ! ivw     
        end do ! ilev

      
!Vertical fluxes for windows

	do ilev=1,nlev

         do ivw=1,4
	 
		call hsinsflux (2,1,tlev(ilev),twin(ivw,ilev),hs)
		hswinins(ivw,ilev)=hs 
			
         end do ! ivw	
	
	end do !ilev      

!Horizontal fluxes
       
      if (nlev.gt.2) then
       
        do ilev=2,nlev-1
                
		call hsinsflux (1,2,tlev(ilev),tflo(nflo,ilev-1),hs)

		hswalins(5,ilev)=hs
            
		call hsinsflux (1,2,tlev(ilev),tflo(1,ilev),hs)

		hswalins(6,ilev)=hs

        end do ! ilev
       
      end if
       
      if (nlev.ne.1) then
       
       	        call hsinsflux (1,2,tlev(1),tgrd(ngrd),hs)

		hswalins(5,1)=hs				!Bottom room
		
		call hsinsflux (1,2,tlev(1),tflo(1,1),hs)

		hswalins(6,1)=hs		
		
	 
       	        call hsinsflux (1,2,tlev(nlev),tflo(nflo,nlev-1),hs)

		hswalins(5,nlev)=hs			        !Top room

		call hsinsflux (1,2,tlev(nlev),trof(1),hs)

		hswalins(6,nlev)=hs	       
      
      else  ! Bottom<--->Top 
      
                call hsinsflux (1,2,tlev(1),tgrd(ngrd),hs)
		
		hswalins(5,1)=hs
		
		call hsinsflux (1,2,tlev(nlev),trof(1),hs)
		
		hswalins(6,nlev)=hs
      
      end if



!Calculation of the temperature for the different surfaces 
! --------------------------------------------------------

! Vertical walls	
        
       swwal=1
       do ilev=1,nlev
        do ivw=1,4  

	   htot(1)=hswalins(ivw,ilev)+hrwalins(ivw,ilev)	
           htot(2)=hswalout(ivw,ilev)+hrwalout(ivw,ilev)

	   do iwal=1,nwal
	      twal1D(iwal)=twal(ivw,iwal,ilev)
	   end do
	  
	   call wall (swwal,nwal,dt,dzwal,kwal,cswal,htot,twal1D)
	
	   do iwal=1,nwal
	      twal(ivw,iwal,ilev)=twal1D(iwal)
	   end do

	end do ! ivw
       end do ! ilev
! Windows

       do ilev=1,nlev
        do ivw=1,4
       
         htot(1)=hswinins(ivw,ilev)+hrwinins(ivw,ilev)	
         htot(2)=hswinout(ivw,ilev)+hrwinout(ivw,ilev)	

         twin(ivw,ilev)=twin(ivw,ilev)+(dt/(cswin*thickwin))*
     &                  (htot(1)+htot(2))

	
	end do ! ivw
       end do ! ilev   

! Horizontal floors


      if (nlev.gt.1) then
       swwal=1
       do ilev=1,nlev-1
 
          htot(1)=hrwalins(6,ilev)+hswalins(6,ilev)
          htot(2)=hrwalins(5,ilev+1)+hswalins(5,ilev+1)	

	  do iflo=1,nflo
	     tflo1D(iflo)=tflo(iflo,ilev)
	  end do
        
	  call wall (swwal,nflo,dt,dzflo,kflo,csflo,htot,tflo1D)
	
	 do iflo=1,nflo
	    tflo(iflo,ilev)=tflo1D(iflo)
	 end do

       end do ! ilev
      end if 

! Ground 	
        
	swwal=1
	htot(1)=0.	!Diriclet b.c. at the internal boundary    
	htot(2)=hswalins(5,1)+hrwalins(5,1)      

        do igrd=1,ngrd
           tgrd1D(igrd)=tgrd(igrd)
        end do

        call wall (swwal,ngrd,dt,dzgrd,kgrd,csgrd,htot,tgrd1D)

        do igrd=1,ngrd
           tgrd(igrd)=tgrd1D(igrd)
        end do


! Roof
        
      swwal=1    

      htot(1)=hswalins(6,nlev)+hrwalins(6,nlev)     	
      htot(2)=hsrof+hrrof     


      do irof=1,nrof
         trof1D(irof)=trof(irof)
      end do

      call wall (swwal,nrof,dt,dzrof,krof,csrof,htot,trof1D)

      do irof=1,nrof
         trof(irof)=trof1D(irof)
      end do
      

! Calculation of the heat fluxes and of the temperature of the rooms
! ------------------------------------------------------------------


 	do ilev=1,nlev
	  	  
	 !Calculation of the heat generated by equipments and occupants
	 
	  call fluxeqocc(swich,nhourday,bw,bl,
     &			 hseqocc(ilev),hleqocc(ilev))


     	 !Calculation of the heat generated by natural ventilation
	
	  vollev=bw*bl*dzlev
	  rhoint=(press(ilev))/(rair*(1.+0.61*shumlev(ilev))*tlev(ilev))
	  cpint=cp*(1.+0.84*shumlev(ilev))
          
          
	  
	  call fluxvent(cpint,rhoint,vollev,tlev(ilev),tout(ilev),
     &                  latent,beta,humout(ilev),rhoout(ilev),
     &                  shumlev(ilev),hsvent(ilev),hlvent(ilev))
	
      
         !Calculation of the heat generated by conduction
	  
	   do iwal=1,6
	     hswalins1D(iwal)=hswalins(iwal,ilev)
	     surwal1D(iwal)=surwal(iwal,ilev)
	  end do
	  
	
	   do iwal=1,4
	     hswinins1D(iwal)=hswinins(iwal,ilev)
	   end do

	  call fluxcond(hswalins1D,hswinins1D,surwal1D,pwin,
     &                  hscond(ilev))

	!Calculation of the heat generated inside the room
 	
	  call fluxroo(hseqocc(ilev),hleqocc(ilev),hsvent(ilev),
     &         hlvent(ilev),hscond(ilev),hslev(ilev),hllev(ilev))
          
	!Evolution of the temperature and of the specific humidity 

	  Qb=rhoint*cpint*vollev

        ! temperature regulation

          call regtemp(sw_cond,nhourday,dt,Qb,hslev(ilev),timeon,
     &                 timeoff,targtemp,gaptemp,cold_rat, 
     &                 tlev(ilev),hsneed(ilev))
 
	  call reghum(sw_cond,nhourday,dt,vollev,rhoint,latent,
     &               timeon,timeoff,targhum,gaphum,hum_rat,  
     &               hllev(ilev),shumlev(ilev),hlneed(ilev))
	
	
!
!performance of the air conditioning system for the test
!	
	
        if(hsneed(ilev).gt.0) then    ! air conditioning is cooling 
                                      ! and the heat is pumped out in the atmosphere  	  
	  hsout(ilev)=((cop+1.)/cop)*(hsneed(ilev)+hlneed(ilev))
          hlout(ilev)=hlneed(ilev)
c          hsout(ilev)=0.              !ejected into the soil
c          hlout(ilev)=0.              !ejected into the soil
        else if(hsneed(ilev).eq.0.) then !air conditioning is not working
               hlneed(ilev)=0.           !no humidity regulation  
               hsout(ilev)=0.            !no output in the atmosphere 
               hlout(ilev)=0.  
             else  !hsneed(ilev) < 0.   !air conditioning is heating 
               hlneed(ilev)=0.          !no humidity regulation
               hlout(ilev)=0. 
               hsout(ilev)=((cop-1.)/cop)*(hsneed(ilev)+hlneed(ilev))          
c             hsout(ilev)=0.           !ejected into the soil              
        end if 
  
!Energy consumption (W)

	if(hsneed(ilev).gt.0) then
	 hseff(ilev)=((cop+1.)/cop)*(hsneed(ilev)+hlneed(ilev))
	else if(hsneed(ilev).eq.0.) then           	
         hseff(ilev)=0.    
        else
	 hseff(ilev)=((cop-1.)/cop)*(hsneed(ilev)+hlneed(ilev)) 
	end if


 	  tlev(ilev)=tlev(ilev)+(dt/Qb)*(hslev(ilev)-hsneed(ilev))
	  
          ! humidity regulation
	  	  
	  shumlev(ilev)=shumlev(ilev)+(dt/(vollev*rhoint*latent))*
     &                  (hllev(ilev)-hlneed(ilev))
                   

	end do !ilev

      return
      end

!===6=8===============================================================72
!===6=8===============================================================72

	subroutine wall(swwall,nz,dt,dz,k,cs,flux,temp)
	
!______________________________________________________________________

!The aim of this subroutine is to solve the 1D heat fiffusion equation
! for roof, walls and streets:

!	dT/dt=d/dz[K*dT/dz] where:

!	-T is the surface temperature(wall, street, roof)
!      	-Kz is the heat diffusivity inside the material.

!The resolution is done implicitly with a FV discretisation along the
!different layers of the material:

!	____________________________
!     n             *
!                   *
!                   *
!     	____________________________
!    i+2
!              	    I+1                 
!	____________________________        
!    i+1        
!                    I                ==>   [T(I,n+1)-T(I,n)]/DT= 
!	____________________________        [F(i+1)-F(i)]/DZI
!    i
!                   I-1              ==> A*T(n+1)=B where:
!	____________________________         
!   i-1              *                   * A is a TRIDIAGONAL matrix.
!                    *                   * B=T(n)+S takes into account the sources.
!                    *
!     1	____________________________

!________________________________________________________________

	implicit none
	
	
!Input:
!-----
	integer nz		!Number of layers inside the material
	real dt			!Time step
	real dz(nz)		!Layer sizes [m]
	real cs(nz)		!Specific heat of the material [J/(m3.K)] 
	real k(nz+1)		!Thermal conductivity in each layers (face) [W/(m.K)]
	real flux(2)		!Internal and external flux terms.

!Input-Output:
!-------------

	integer swwall          !swich for the physical coefficients calculation
	real temp(nz)		!Temperature at each layer

!Local:
!-----	

      real a(-1:1,nz)           !  a(-1,*) lower diagonal      A(i,i-1)
                               !  a(0,*)  principal diagonal  A(i,i)
                               !  a(1,*)  upper diagonal      A(i,i+1).
      
      real b(nz)		!Coefficients of the second term.	
      real k1(20)
      real k2(20)
      real kc(20)
      save k1,k2,kc
      integer iz
        	


!________________________________________________________________

	
!Calculation of the coefficients
	
	if (swwall.eq.1) then
	
	 call wall_coeff(nz,dt,dz,cs,k,k1,k2,kc)
	 swwall=0

	end if
 	
!Computation of the first value (iz=1) of A and B:

			
		 a(-1,1)=0.
		 a(0,1)=1+k2(1)
		 a(1,1)=-k2(1)
	
c		 a(-1,1)=0.
c		 a(0,1)=1
c		 a(1,1)=0.		 	 
		 
		b(1)=temp(1)+flux(1)*kc(1)
c 		b(1)=temp(1)

!Computation of the internal values (iz=2,...,n-1) of A and B:

	do iz=2,nz-1
		a(-1,iz)=-k1(iz)
		a(0,iz)=1+k1(iz)+k2(iz)
     		a(1,iz)=-k2(iz)
		b(iz)=temp(iz)
	end do		

!Computation of the external value (iz=n) of A and B:

	
		a(-1,nz)=-k1(nz)
		a(0,nz)=1+k1(nz)
		a(1,nz)=0.
	
		b(nz)=temp(nz)+flux(2)*kc(nz)


!Resolution of the system A*T(n+1)=B

	call tridia(nz,a,b,temp)


        return
	end  !subroutine diffusion	


!===6=8===============================================================72
!===6=8===============================================================72


	subroutine wall_coeff(nz,dt,dz,cs,k,k1,k2,kc)

	implicit none

	
!---------------------------------------------------------------------
!Input
!-----
	integer nz		!Number of layers inside the material
	real dt			!Time step
	real dz(nz)		!Layer sizes [m]
	real cs(nz)		!Specific heat of the material [J/(m3.K)] 
	real k(nz+1)		!Thermal diffusivity in each layers (face) [W/(m.K)]


!Input-Output
!------------

	real flux(2)		!Internal and external flux terms.


!Output
!------
      real k1(20)
      real k2(20)
      real kc(20)

!Local
!-----	
	integer iz
	real kf(nz)

!------------------------------------------------------------------

	do iz=2,nz
	 kc(iz)=dt/(dz(iz)*cs(iz))
	 kf(iz)=2*k(iz)/(dz(iz)+dz(iz-1))
	end do 
	
	kc(1)=dt/(dz(1)*cs(1))
        kf(1)=2*k(1)/(dz(1))

	do iz=1,nz
	 k1(iz)=kc(iz)*kf(iz)
	end do
	
	do iz=1,nz-1
	 k2(iz)=kc(iz)*kf(iz+1)*cs(iz)/cs(iz+1)
	end do


	return
	end

! ===6=8===============================================================72  
! ===6=8===============================================================72
	subroutine hsinsflux(swsurf,swwin,tin,tw,hsins)
	
	
	implicit none
	include 'bep.h'
	
! --------------------------------------------------------------------
! This routine computes the internal sensible heat flux.
! The swsurf, makes rhe difference between a vertical and a 
! horizontal surface. 	
! --------------------------------------------------------------------
!Input
!----
	integer swsurf  !swich for the type of surface (horizontal/vertical) 
        integer swwin   !swich for the type of surface (window/wall)
	real tin	!Inside temperature [K]
	real tw		!internal boundary wall temperature [K]  	


!Output
!------
	real hsins	!internal sensible heat flux [W/m2]
!Local
!-----
	real hc		!heat conduction coefficient [W/°C.m2]
!--------------------------------------------------------------------

	if(swsurf.eq.2) then	!vertical surface
         if(swwin.eq.1) then
           hc=2.8               !window surface
         else
           hc=5.678*1.09        !!8.!wall surface
         endif
	 hsins=hc*(tin-tw)	
	endif
	
	if(swsurf.eq.1)  then   !horizontal surface
         if(swwin.eq.1) then
           hc=2.8               !window surface
         else
           hc=5.678*1.09        !!8.!wall surface
         endif

         hsins=hc*(tin-tw)
        endif 		

	return
	end
! ===6=8===============================================================72  
! ===6=8===============================================================72


	subroutine int_rsrad(albwin,albwal,q_number,p_number,angle_in,
     &			     pwin,rswal,rswal_dir,surwal,bw,bl,zw,
     &                       rsint)
	
! ------------------------------------------------------------------
	implicit none
	include 'bep.h'
! ------------------------------------------------------------------	


!Input
!-----
	real albwin		!albedo of the window
	real albwal		!albedo of the internal wall
	real q_number		!category parameter(between 1 and 10)		
	real p_number		!number of panes in the window configuration (1,2,or 3)		
	real angle_in(4)	!angle of incidence n degrees (0,90)		
	real rswal(4)		!incoming short wave radiation [W/m2]
	real rswal_dir(4)       !direct short wave 
        real surwal(6) 		!surface of the walls [m2]
	real bw,bl		!width of the wall [m]
	real zw			!height of the wall [m]
	real pwin               !window proportion
	
!Output
!------
	real rsint(6)		!internal walls short wave radiation [W/m2]

!Local
!-----
	real tr_dir	!transmittance of the direct radiation.
	real tr_diff    !transmittance of the diffused radiation
        real rstr	!solar radiation transmitted through windows	
        real surtotwal  !total surface of the walls in the room
	integer iw
	real b(6)	!second member for the system
	real a(6,6)	!matrix for the system

!-------------------------------------------------------------------


! Calculation of the solar radiation transmitted through windows
        
c           do iw=1,4
c             angle_in(iw)=angle_in(iw)*(360./(2.*3.1415))
c            if(angle_in(iw).lt.0) then
c             angle_in(iw)=angle_in(iw)+180.
c            end if
c            if(angle_in(iw).gt.90.) then
c             angle_in(iw)=angle_in(iw)-90
c            end if  
c           end do
			
            
	    tr_diff=1.-albwin	            
            rstr = 0.
            do iw=1,4
 	     rstr = rstr+(surwal(iw)*pwin*tr_diff*rswal(iw)) 
            enddo

!We suppose that the radiation is spread isotropically within the
!room when it passes the window, so the fluxe [W/m²] incoming directly 
!each wall is:

            surtotwal=0.
            do iw=1,6
               surtotwal=surtotwal+surwal(iw)
            enddo
            
            rstr=rstr/surtotwal
 		
!Compute the short wave radiation to the internal walls
	
	call algebra_short(rstr,albwal,albwin,bw,bl,zw,pwin,
     & 			   a,b)
	
	
	call gaussj(a,6,b,6)
	
!Have the change in the orientation
            
        rsint(1)=b(4)
        rsint(2)=b(3)   
        rsint(3)=b(2)
        rsint(4)=b(1)
        rsint(5)=b(6)
        rsint(6)=b(5)

	return
	end


!===6=8===============================================================72  
!===6=8===============================================================72

	subroutine int_rlrad(emwal,emwin,sigma,twal_int,twin,
     &			     pwin,bw,bl,zw,rlint)
	
! ------------------------------------------------------------------
	implicit none
	include 'bep.h'
! ------------------------------------------------------------------	

!Input
!-----

	real emwal	!emissivity of the internal walls
	real emwin	!emissivity of the window
	real sigma	!parameter (wall is not black body) [W/m2.K4]
	real twal_int(6)!temperature of the first internal layers of a room [K]
	real twin(4)	!temperature of the windows [K]
	real bw		!width of the wall
	real bl		!length of the wall
	real zw		!height of the wall
	real pwin       !window proportion	

!Output
!------

	real rlint(6)	!internal walls long wave radiation [W/m2]


!Local
!------
	
	real b(6)	!second member vector for the system
	real a(6,6)	!matrix for the system

!----------------------------------------------------------------

!Compute the long wave radiation to the internal walls


	call algebra_long(emwal,emwin,sigma,twal_int,twin,pwin,
     &                    bw,bl,zw,a,b)
  			  



	call gaussj(a,6,b,6)

!Have the change in the orientation
            
        rlint(1)=b(4)
        rlint(2)=b(3)
        rlint(3)=b(2)
        rlint(4)=b(1)
        rlint(5)=b(6)
        rlint(6)=b(5)

            
	return
	end	


!===6=8===============================================================72  
!===6=8===============================================================72
	
	subroutine transmit_window(q_number,p_number,angle_in,albwin,
     &                              tr_dir,tr_diff)
	
	
! -------------------------------------------------------------------
!This routine calculates the transmittance passing through the window. 	
!If we suppose that the total solar radiation is coming to the vertical	
!wall (swmeth=0) then we have:
!                              transmit=1-albwin
!
!A more general method can be also computed (swmeth=1) based on the 
!paper of J.Karlsson and A.Roos(2000):"modelling the angular behaviour
!of the total solar energy transmittance of windows"
!Solar Energy Vol.69,No.4,pp. 321-329.
!The method takes into account the angle of incidence of beam sunlight.			      
! -------------------------------------------------------------------
	implicit none
	include 'bep.h'
! -------------------------------------------------------------------


!Input
!-----

	real q_number	! category parameter(between 1 and 10)		
	real p_number	!number of panes in the window configuration (1,2,or 3)		
	real angle_in	!angle of incidence n degrees (0,90)
	real albwin	! albedo of the window.
		
!Output
!------
	real tr_dir	!transmittance of the direct radiation
        real tr_diff    !transmittance of the diffused radiation 


!Local
!-----
	real a,b,c		!Polynomial coefficients
	real alfa,delta,gamma	!Polynomial powers
	real zeta		!Polynomial variable
	real g0			!transmittance when the angle of incidence is normal to the surface.
!--------------------------------------------------------------------		
	
         g0=4.*n1*n2/((n1+n2)*(n1+n2))
	 a=8.
	 b=0.25/q_number
         c=1.-a-b	
	 alfa =5.2 + (0.7*q_number)
	 delta =2.
	 gamma =(5.26+0.06*p_number)+(0.73+0.04*p_number)*q_number
	 zeta = angle_in/90.

	 tr_diff=1-albwin

	 tr_dir=g0*(1.-(a*(zeta**alfa))-
     &            (b*(zeta**delta))-(c*(zeta**gamma)))
         
	return
	end


!===6=8===============================================================72  
!===6=8===============================================================72


	subroutine algebra_short(rstr,albwal,albwin,aw,bw,zw,pwin,
     & 				 a,b)


!--------------------------------------------------------------------
!This routine computes the algebraic system that will be solved for 
!the shortwave radiation at the indoor floor.
!--------------------------------------------------------------------

	implicit none
	include 'bep.h'
c	include 'vfactors.h'
!--------------------------------------------------------------------

!Input
!-----
	real rstr	!solar radiation transmitted through windows		
	real albwal	!albedo of the internal wall
	real albwin	!albedo of the window.
	real bw		!length of the wall
	real aw		!width of the wall
	real zw		!height of the wall
	real fprl_int	!view factor
	external fprl_int
	real fnrm_int	!view factor
	external fnrm_int
	real pwin       !window proportion
!Output
!------
	real a(6,6)		!Matrix for the system
	real b(6)		!Second member for the system
!Local
!-----
	integer iw,jw	
	real albm
!----------------------------------------------------------------

!Initialise the variables

	do iw=1,6
           b(iw)= 0.
	  do jw=1,6
           a(iw,jw)= 0. 
          enddo
        enddo 

!Calculation of the second member

	do iw=1,6
	 b(iw)=-rstr
	end do	

!Calculation of the averadge albedo

	albm=pwin*albwin+(1-pwin)*albwal
	

!Calculation of the matrix a

            a(1,1)=-1.
            a(1,2)=albm*fprl_int(aw/bw,zw/bw)
            a(1,3)=albm*(bw/aw)*fnrm_int(aw/zw,bw/zw,
     &	           (aw*aw+bw*bw)/(zw*zw))
            a(1,4)=albm*a(1,3)/albm
            a(1,5)=albwal*(bw/zw)*fnrm_int(zw/aw,bw/aw,
     &	           (bw*bw+zw*zw)/(aw*aw))
            a(1,6)=albwal*a(1,5)/albwal

!----------------------------------------------------------------------

            a(2,1)=albm*a(1,2)/albm
            a(2,2)=-1.
            a(2,3)=a(1,3)
            a(2,4)=a(1,4)
            a(2,5)=a(1,5)
            a(2,6)=a(1,6)
 
!----------------------------------------------------------------------
	
            a(3,1)=albm*(aw/bw)*fnrm_int(bw/zw,aw/zw,
     &             (bw*bw+aw*aw)/(zw*zw))
	    a(3,2)=albm*a(3,1)/albm
	    a(3,3)=-1.
	    a(3,4)=albm*fprl_int(zw/aw,bw/aw)
	    a(3,5)=albwal*(aw/zw)*fnrm_int(zw/bw,aw/bw,
     &		  (aw*aw+zw*zw)/(bw*bw))
            a(3,6)=albwal*a(3,5)/albwal
	
!----------------------------------------------------------------------

            a(4,1)=a(3,1)
            a(4,2)=a(3,2)
            a(4,3)=albm*a(3,4)/albm
            a(4,4)=-1.
            a(4,5)=a(3,5)
            a(4,6)=a(3,6)

!----------------------------------------------------------------------

            a(5,1)=albm*(zw/bw)*fnrm_int(bw/aw,zw/aw,
     &             (bw*bw+zw*zw)/(aw*aw))
            a(5,2)=albm*a(5,1)/albm
            a(5,3)=albm*(zw/aw)*fnrm_int(aw/bw,zw/bw,
     &  	  (aw*aw+zw*zw)/(bw*bw))
            a(5,4)=albm*a(5,3)/albm
            a(5,5)=-1.
            a(5,6)=albwal*fprl_int(aw/zw,bw/zw)

!-----------------------------------------------------------------------

            a(6,1)=a(5,1)
            a(6,2)=a(5,2)
            a(6,3)=a(5,3)
            a(6,4)=a(5,4)
            a(6,5)=albwal*a(5,6)/albwal
            a(6,6)=-1.
	

	return
	end

!===6=8===============================================================72  
!===6=8===============================================================72

	subroutine algebra_long(emwal,emwin,sigma,twalint,twinint,
     &				pwin,aw,bw,zw,a,b)


!--------------------------------------------------------------------
!This routine computes the algebraic system that will be solved for 
!the longwave radiation at the indoor floor.
!--------------------------------------------------------------------
        implicit none 
	include 'bep.h'
c	include 'vfactors.h'
!--------------------------------------------------------------------


!Input
!-----

	real pwin       !window proportion 
	real emwal	!emissivity of the internal walls
	real emwin	!emissivity of the window
	real sigma	!parameter (wall is not black body) [W/m2.K4]
	real twalint(6) !temperature of the first internal layers of a room [K]
	real twinint(4)	!temperature of the windows [K]
	real aw		!width of the wall
	real bw		!length of the wall
	real zw		!height of the wall
	real fprl_int	!view factor
	external fprl_int
	real fnrm_int	!view factor
	external fnrm_int	

!Output
!------
	real b(6)	!second member vector for the system
	real a(6,6)	!matrix for the system
!Local
!-----
	integer iw,jw
	real b_wall(6)	
	real b_wind(6)
	real emwal_av		!averadge emissivity of the wall
	real emwin_av		!averadge emissivity of the window
	real em_av		!averadge emissivity
        real twal_int(6)        !twalint but with different orientation
	real twin(4)   		!twinint but with different orientation
!------------------------------------------------------------------


!Initialise the variables
!-------------------------

	 do iw=1,6
            b(iw)= 0.
            b_wall(iw)=0.
            b_wind(iw)=0.
          do jw=1,6
            a(iw,jw)= 0. 
          enddo
         enddo
	 
!Calculation of the averadge emissivity
!--------------------------------------

	emwal_av=(1-pwin)*emwal
	emwin_av=pwin*emwin
	em_av=emwal_av+emwin_av
	
!Change the orientation
!-----------------------
        
        twal_int(1)=twalint(4)
        twal_int(2)=twalint(3)
        twal_int(3)=twalint(2)
        twal_int(4)=twalint(1)
        twal_int(5)=twalint(6)
        twal_int(6)=twalint(5)
	twin(1)=twinint(4)
	twin(2)=twinint(3)
	twin(3)=twinint(2)
	twin(4)=twinint(1)

!Calculation of the second term for the wall
!-------------------------------------------

            b_wall(1)=(emwal*sigma*(twal_int(5)**4)*
     &	         fprl_int(aw/zw,bw/zw))+
     &           (sigma*(emwal_av*(twal_int(3)**4)+
     &            emwal_av*(twal_int(4)**4))*
     &           (zw/aw)*fnrm_int(aw/bw,zw/bw,(aw*aw+zw*zw)
     &           /(bw*bw)))+(sigma*(emwal_av*(twal_int(1)**4)+
     &            emwal_av*(twal_int(2)**4))*
     &           (zw/bw)*fnrm_int(bw/aw,zw/aw,(bw*bw+zw*zw)
     &           /(aw*aw)))
	
            b_wall(2)=emwal*sigma*(twal_int(6)**4)*
     &         	   fprl_int(aw/zw,bw/zw)+
     &            (sigma*(emwal_av*(twal_int(3)**4)+
     &            emwal_av*(twal_int(4)**4))*
     &           (zw/aw)*fnrm_int(aw/bw,zw/bw,(aw*aw+zw*zw)
     &           /(bw*bw)))+(sigma*(emwal_av*(twal_int(1)**4)+
     &           emwal_av*(twal_int(2)**4))*
     &           (zw/bw)*fnrm_int(bw/aw,zw/aw,(bw*bw+zw*zw)
     &           /(aw*aw)))

            b_wall(3)=emwal_av*sigma*(twal_int(4)**4)*
     &   	  fprl_int(zw/aw,bw/aw)+
     &           (sigma*(emwal_av*(twal_int(2)**4)+
     &            emwal_av*(twal_int(1)**4))*
     &           (aw/bw)*fnrm_int(bw/zw,aw/zw,(bw*bw+aw*aw)
     &           /(zw*zw)))+(sigma*(emwal*(twal_int(5)**4)+
     &            emwal*(twal_int(6)**4))*
     &           (aw/zw)*fnrm_int(zw/bw,aw/bw,(aw*aw+zw*zw)
     &           /(bw*bw)))

            b_wall(4)=emwal_av*sigma*(twal_int(3)**4)*
     &	          fprl_int(zw/aw,bw/aw)+
     &           (sigma*(emwal_av*(twal_int(2)**4)+
     &            emwal_av*(twal_int(1)**4))*
     &           (aw/bw)*fnrm_int(bw/zw,aw/zw,(bw*bw+aw*aw)
     &           /(zw*zw)))+(sigma*(emwal*(twal_int(5)**4)+
     &            emwal*(twal_int(6)**4))*
     &           (aw/zw)*fnrm_int(zw/bw,aw/bw,(aw*aw+zw*zw)
     &           /(bw*bw)))
          
            b_wall(5)=emwal_av*sigma*(twal_int(2)**4)*
     &	          fprl_int(aw/bw,zw/bw)+
     &           (sigma*(emwal_av*(twal_int(3)**4)+
     &            emwal_av*(twal_int(4)**4))*
     &           (bw/aw)*fnrm_int(aw/zw,bw/zw,(aw*aw+bw*bw)
     &           /(zw*zw)))+(sigma*(emwal*(twal_int(5)**4)+
     &            emwal*(twal_int(6)**4))*
     &           (bw/zw)*fnrm_int(zw/aw,bw/aw,(bw*bw+zw*zw)
     &           /(aw*aw)))

            b_wall(6)=emwal_av*sigma*(twal_int(1)**4)*
     &	         fprl_int(aw/bw,zw/bw)+
     &           (sigma*(emwal_av*(twal_int(3)**4)+
     &            emwal_av*(twal_int(4)**4))*
     &           (bw/aw)*fnrm_int(aw/zw,bw/zw,(aw*aw+bw*bw)
     &           /(zw*zw)))+(sigma*(emwal*(twal_int(5)**4)+
     &           emwal*(twal_int(6)**4))*
     &           (bw/zw)*fnrm_int(zw/aw,bw/aw,(bw*bw+zw*zw)
     &           /(aw*aw)))
	
!Calculation of the second term for the window
!---------------------------------------------

            b_wind(1)=(sigma*(emwin_av*(twin(3)**4)+
     &            emwin_av*(twin(4)**4))*
     &           (zw/aw)*fnrm_int(aw/bw,zw/bw,(aw*aw+zw*zw)
     &           /(bw*bw)))+(sigma*(emwin_av*(twin(1)**4)+
     &            emwin_av*(twin(2)**4))*
     &           (zw/bw)*fnrm_int(bw/aw,zw/aw,(bw*bw+zw*zw)
     &           /(aw*aw)))

            b_wind(2)=(sigma*(emwin_av*(twin(3)**4)+
     &            emwin_av*(twin(4)**4))*
     &           (zw/aw)*fnrm_int(aw/bw,zw/bw,(aw*aw+zw*zw)
     &           /(bw*bw)))+(sigma*(emwin_av*(twin(1)**4)+
     &            emwin_av*(twin(2)**4))*
     &           (zw/bw)*fnrm_int(bw/aw,zw/aw,(bw*bw+zw*zw)
     &           /(aw*aw)))
          
            b_wind(3)=emwin_av*sigma*(twin(4)**4)*
     &           fprl_int(zw/aw,bw/aw)+(sigma*(emwin_av*
     &           (twin(2)**4)+emwin_av*(twin(1)**4))*
     &           (aw/bw)*fnrm_int(bw/zw,aw/zw,(bw*bw+aw*aw)
     &           /(zw*zw)))

            b_wind(4)=emwin_av*sigma*(twin(3)**4)*
     &           fprl_int(zw/aw,bw/aw)+(sigma*(emwin_av*
     &            (twin(2)**4)+emwin_av*(twin(1)**4))*
     &           (aw/bw)*fnrm_int(bw/zw,aw/zw,(bw*bw+aw*aw)
     &           /(zw*zw)))
          
            b_wind(5)=emwin_av*sigma*(twin(2)**4)*
     &           fprl_int(aw/bw,zw/bw)+(sigma*(emwin_av*
     &           (twin(3)**4)+emwin_av*(twin(4)**4))*
     &           (bw/aw)*fnrm_int(aw/zw,bw/zw,(aw*aw+bw*bw)
     &           /(zw*zw)))
 
            b_wind(6)=emwin_av*sigma*(twin(1)**4)*
     &           fprl_int(aw/bw,zw/bw)+(sigma*(emwin_av*
     &           (twin(3)**4)+emwin_av*(twin(4)**4))*
     &           (bw/aw)*fnrm_int(aw/zw,bw/zw,(aw*aw+bw*bw)
     &           /(zw*zw)))
     
!Calculation of the total b term
!-------------------------------

	do iw=1,6
	 b(iw)=b_wall(iw)+b_wind(iw)
	end do     


!Calculation of the matrix of the system
!----------------------------------------

         a(1,1)=(em_av-1.)*(zw/bw)*fnrm_int(bw/aw,zw/aw,
     &	        (bw*bw+zw*zw)/(aw*aw))
         a(1,2)=(em_av-1.)*a(1,1)/(em_av-1.)
         a(1,3)=(em_av-1.)*(zw/aw)*fnrm_int(aw/bw,zw/bw,
     &    	 (aw*aw+zw*zw)/(bw*bw))
         a(1,4)=(em_av-1.)*a(1,3)/(em_av-1.)
         a(1,5)=(emwal-1.)*fprl_int(aw/zw,bw/zw)
         a(1,6)=1.

         a(2,1)=a(1,1)
         a(2,2)=a(1,2)
         a(2,3)=a(1,3)
         a(2,4)=a(1,4)
         a(2,5)=1.
         a(2,6)=(emwal-1.)*a(1,5)/(em_av-1.)

         a(3,1)=(em_av-1.)*(aw/bw)*fnrm_int(bw/zw,aw/zw,
     &	        (bw*bw+aw*aw)/(zw*zw))
         a(3,2)=(em_av-1.)*a(3,1)/(em_av-1.)
         a(3,3)=1.
         a(3,4)=(em_av-1.)*fprl_int(zw/aw,bw/aw)
         a(3,5)=(emwal-1.)*(aw/zw)*fnrm_int(zw/bw,aw/bw,
     &	        (aw*aw+zw*zw)/(bw*bw))
         a(3,6)=(emwal-1.)*a(3,5)/(em_av-1.)

         a(4,1)=a(3,1)
         a(4,2)=a(3,2)
         a(4,3)=(em_av-1.)*a(3,4)/(em_av-1.)
         a(4,4)=1.
         a(4,5)=a(3,5)
         a(4,6)=a(3,6)

         a(5,1)=1.
         a(5,2)=(em_av-1.)*fprl_int(aw/bw,zw/bw)
         a(5,3)=(em_av-1.)*(bw/aw)*fnrm_int(aw/zw,bw/zw,
     &	        (aw*aw+bw*bw)/(zw*zw))
         a(5,4)=(em_av-1.)*a(5,3)/(em_av-1.)
         a(5,5)=(emwal-1.)*(bw/zw)*fnrm_int(zw/aw,bw/aw,
     &	        (bw*bw+zw*zw)/(aw*aw))
         a(5,6)=(emwal-1.)*a(5,5)/(em_av-1.)

         a(6,1)=(em_av-1.)*a(5,2)/(em_av-1.)
         a(6,2)=1.
         a(6,3)=a(5,3)
         a(6,4)=a(5,4)
         a(6,5)=a(5,5)
         a(6,6)=a(6,5)

      return
      end 

!====6=8===============================================================72 
!====6=8===============================================================72 


	subroutine fluxroo(hseqocc,hleqocc,hsvent,hlvent,
     &                     hscond,hslev,hllev) 
	
!-----------------------------------------------------------------------
!This routine calculates the heat flux generated inside the room
!and the heat ejected to the atmosphere.
!----------------------------------------------------------------------	

	implicit none
	include 'bep.h'

!-----------------------------------------------------------------------


!Input
!-----
	real hseqocc		!sensible heat generated by equipments and occupants [W]
	real hleqocc		!latent heat generated by occupants [W]
	real hsvent		!sensible heat generated by natural ventilation [W]
	real hlvent		!latent heat generated by natural ventilation [W] 
	real hscond		!sensible heat generated by wall conduction 

!Output
!------
	real hslev		!sensible heat flux generated inside the room [W]
	real hllev		!latent heat flux generatd inside the room

!Local
!-----


!--------------------------------------------------------------------


!Calculation of the total sensible heat generated inside the room

	hslev=hseqocc+hsvent+hscond 
 
!Calculation of the total latent heat generated inside the room
	
	hllev=hleqocc+hlvent
        

!----------------------------------------------------------------------
	return
	end


!====6=8===============================================================72 
!====6=8===============================================================72

	subroutine phirat(swich,nhourday,rocc)


!----------------------------------------------------------------------
!This routine calculates the occupation ratio of a room
!rem: tgis is for an office room, and we can suppose that for a residence
!     room we will have rocc=1-rocc
!----------------------------------------------------------------------

!Input
!-----

	integer swich   ! test over the type of building 
	real nhourday	! number of hours from the beginning of the day in UTC
	
!Output
!------
	real rocc

!---------------------------------------------------------------------	

	if ((nhourday.ge.0.).and.(nhourday.lt.(8.5))) then
	  rocc=0.
	else if ((nhourday.ge.(8.5)).and.(nhourday.le.(9.5))) then
	  rocc=nhourday-8.5
	else if ((nhourday.gt.(9.5)).and.(nhourday.le.(18.5))) then
	  rocc=1.
	else if ((nhourday.gt.(18.5)).and.(nhourday.le.(19.5))) then
	  rocc=(19.5-nhourday)  
	else
	  rocc=0.
	end if
	 	
	if (swich.eq.2) rocc=1.-rocc      !residential area


!----------------------------------------------------------------------

	return
	end


!====6=8===============================================================72 
!====6=8===============================================================72

	subroutine fluxeqocc(swich,nhourday,bw,bl,hseqocc,hleqocc)
	
	implicit none
	include 'bep.h'

!---------------------------------------------------------------------
!This routine calculates the sensible and the latent heat flux 
!generated by equipments and occupants
!---------------------------------------------------------------------	


!Input
!-----
	integer date0   	!date of the run starting time (yyyymmdd)
	integer hour0   	!hour of the run starting time 
	integer swich           !swich over the type of building 
	real bw			!Room width [m]
	real bl			!Room lengzh [m]
	real nhourday		!number of hours from the beginning of the day

!Output
!------
	real hseqocc		!sensible heat generated by equipments and occupants [W]
	real hleqocc		!latent heat generated by occupants [W]
!Local
!-----
	real Af			!Air conditioned floor area [m2]
	real rocc		!occupation ratio of the room [0,1]
!-----------------------------------------------------------------

!			Sensible heat flux
!			------------------

	Af=bw*bl
	call phirat(swich,nhourday,rocc)

        if (swich.eq.2) then
           hseqocc=Af*rocc*perflores*hsocc+Af*rocc*perflores*40.
        else
           hseqocc=Af*rocc*perflocom*hsocc+Af*rocc*perflocom*40.
        endif
!!
!!	hseqocc=Af*rocc*perflocom*hsocc+Af*hsequ
!!      hseqocc=0.
!-----------------------------------------------------------------
!!
!!			Latent heat
!!			-----------

         if (swich.eq.2) then
	    hleqocc=Af*rocc*perflores*hlocc
         else
            hleqocc=Af*rocc*perflocom*hlocc
         endif
!!
!!       hseqocc=Af*rocc*30. ![W] this valour is for the test
!!       hleqocc=0.
!------------------------------------------------------------------

	return
	end


!====6=8===============================================================72 
!====6=8===============================================================72
	
	subroutine fluxvent(cpint,rhoint,vollev,tlev,tout,latent,beta,
     &                      humout,rhoout,shumlev,hsvent,hlvent)
	
	implicit none
	include 'bep.h'

!---------------------------------------------------------------------
!This routine calculates the sensible and the latent heat flux 
!generated by natural ventilation
!---------------------------------------------------------------------

!Input
!-----
	real cpint		!specific heat of the indoor air [J/kg.K]
	real rhoint		!density of the indoor air [Kg/m3]	
	real vollev		!volume of the room [m3]
	real tlev		!Room temperature [K]
	real tout		!outside air temperature [K]
	real latent		!latent heat of evaporation [J/Kg]
	real humout		!outside absolute humidity [Kgwater/m3air]
	real rhoout		!air density [kg/m3]
	real shumlev		!Specific humidity of the indoor air
	real beta               !Efficiency of the heat exchanger 
!Output
!------
	real hsvent		!sensible heat generated by natural ventilation [W]
	real hlvent		!latent heat generated by natural ventilation [W] 

!Local
!-----
	real shumout		!specific humidity of the outdoor air


!----------------------------------------------------------------------

!			Sensible heat flux
!			------------------
 	       
	hsvent=(1-beta)*cpint*rhoint*(vollev/(3600*ventrate))*
     &         (tout-tlev)
	
!			Latent heat flux
!			----------------

	shumout=humout
       
	hlvent=(1-beta)*latent*rhoint*(vollev/(3600*ventrate))*
     &	       (shumout-shumlev)



!----------------------------------------------------------------------

	return
	end

!====6=8===============================================================72 
!====6=8===============================================================72
	
	subroutine fluxcond(hswalins,hswinins,surwal,pwin,hscond)
	
	implicit none
	include 'bep.h'

!---------------------------------------------------------------------
!This routine calculates the sensible heat flux generated by 
!wall conduction.
!---------------------------------------------------------------------

!Input
!-----
	real hswalins(6)	!sensible heat at the internal layers of the wall [W/m2]
	real hswinins(4)	!internal window sensible heat flux [W/m2]
	real surwal(6)	        !surfaces of the room walls [m2]
	real pwin               !window proportion	


!Output
!------
	
	real hscond		!sensible heat generated by wall conduction [W]
	
!Local
!-----

	integer ivw

!----------------------------------------------------------------------

	  hscond=0.

	do ivw=1,4
	   hscond=hscond+surwal(ivw)*(1-pwin)*hswalins(ivw)+
     &           surwal(ivw)*pwin*hswinins(ivw)	         
	end do

	do ivw=5,6
    	   hscond=hscond+surwal(ivw)*hswalins(ivw)	
	end do
           


!Finally we must change the sign in hscond because the sensible heat
!gained or lost in walls or windows is changed to solve correctly
!the diffussion equation.
           hscond=(-1)*hscond 

!----------------------------------------------------------------------

	return
	end


!====6=8===============================================================72 
!====6=8===============================================================72
	
	subroutine regtemp(swcond,nhourday,dt,Qb,hsroo,timeon,timeoff,
     &                     targtemp,gaptemp,cold_rat,tlev,hsout)
	
	implicit none
	include 'bep.h'

!---------------------------------------------------------------------
!This routine calculates the sensible heat fluxes, 
!after anthropogenic regulation (air conditioning)
!---------------------------------------------------------------------

!Input:
!-----.
        integer swcond       !swich air conditioning
	real nhourday        !number of hours from the beginning of the day real
	real dt	             !time step [s]
	real Qb		     !overall heat capacity of the indoor air [J/K]
        real hsroo           !sensible heat flux generated inside the room [W]
        real tlev            !room air temperature [K]
        real timeon          !initial air conditioning time  
        real timeoff         !ending air conditioning time 
        real targtemp        !target temperature [K]
        real gaptemp         !gap temperature [K]
        real cold_rat        !temperature evacuation ratio [K/s]

!Local:
!-----.

        real templev         !hipotetical room air temperature [K]
        real alpha           !variable to control the heating/cooling of 
                             !the air conditining system
!Output:
!-----.
	real hsout	     !sensible heat ejected to the atmosphere [W]
!---------------------------------------------------------------------
!initialize variables
!---------------------
        templev = 0.
        alpha   = 0.
      
        if (swcond.eq.0) then ! there is not air conditioning
            hsout = 0.
            goto 100
        else
            if ((nhourday.ge.timeon).and.(nhourday.le.timeoff)) then
               templev=tlev+(dt/Qb)*hsroo
               goto 200
            else
               hsout = 0.     ! air conditioning is switching off
               goto 100
            endif
        endif

200     continue

        if (abs(templev-targtemp).le.gaptemp) then
           hsout = 0.
        else 
           if (templev.gt.(targtemp+gaptemp)) then
              hsout=hsroo-(Qb/dt)*(targtemp+gaptemp-tlev)
              alpha=(abs(hsout-hsroo)/Qb)
              if (alpha.gt.cold_rat) then
                  hsout=hsroo+cold_rat*Qb
                  goto 100
              else
                  goto 100
              endif
           else 
              hsout=hsroo-(Qb/dt)*(targtemp-gaptemp-tlev)
              alpha=(abs(hsout-hsroo)/Qb)
              if (alpha.gt.cold_rat) then
                  hsout=hsroo-cold_rat*Qb
                  goto 100
              else
                  goto 100
              endif
           endif
        endif 
	
!----------------------------------------------------------------------
100     continue
	return
	end
     
!====6=8==============================================================72
!====6=8==============================================================72
         
	 subroutine reghum(swcond,nhourday,dt,volroo,rhoint,latent,
     &                     timeon,timeoff,targhum,gaphum,hum_rat,  
     &                     hlroo,shumroo,hlout)

	implicit none
	include 'bep.h'

!---------------------------------------------------------------------
!This routine calculates the latent heat fluxes, 
!after anthropogenic regulation (air conditioning)
!---------------------------------------------------------------------

!Input:
!-----.
        integer swcond    !swich air conditioning
	real nhourday     !number of hours from the beginning of the day real[h]
	real dt	          !time step [s]
	real volroo       !volume of the room [m3]
        real rhoint       !density of the internal air [Kg/m3]
        real latent       !latent heat of evaporation [J/Kg]
        real hlroo        !latent heat flux generated inside the room [W]
        real shumroo      !specific humidity of the indoor air [kg/kg]
        real timeon       !initial air conditioning time  
        real timeoff      !ending air conditioning time 
        real targhum      !target humidity
        real gaphum       !humidity gap
        real hum_rat      !humidity evacuation ratio [1/s] 

!Local:
!-----.

        real humlev       !hipotetical specific humidity of the indoor [kg/kg]
        real betha        !variable to control the drying/moistening of
                          !the air conditioning system
!Output:
!-----.
	real hlout	  !latent heat ejected to the atmosphere [W]
!------------------------------------------------------------------------
!initialize variables
!---------------------
        humlev = 0.
        betha  = 0.

        if (swcond.eq.0) then ! there is not air conditioning
            hlout = 0.
            goto 100
        else
            if ((nhourday.ge.timeon).and.(nhourday.le.timeoff)) then
               humlev=shumroo+(dt/(latent*rhoint*volroo))*hlroo
               goto 200
            else
               hlout = 0.     ! air conditioning is switching off
               goto 100
            endif
        endif

200     continue

        if (abs(humlev-targhum).le.gaphum) then
           hlout = 0.
        else 
           if (humlev.gt.(targhum+gaphum)) then
              hlout=hlroo-((latent*rhoint*volroo)/dt)*
     &                    (targhum+gaphum-shumroo)
              betha=abs(hlout-hlroo)/(latent*rhoint*volroo)
              if (betha.gt.hum_rat) then
                  hlout=hlroo+hum_rat*(latent*rhoint*volroo)
                  goto 100
              else
                  goto 100
              endif
           else 
              hlout=hlroo-((latent*rhoint*volroo)/dt)*
     &                    (targhum-gaphum-shumroo)
              betha=abs(hlout-hlroo)/(latent*rhoint*volroo)
              if (betha.gt.hum_rat) then
                  hlout=hlroo-hum_rat*(latent*rhoint*volroo)
                  goto 100
              else
                  goto 100
              endif
           endif
        endif 
	
!----------------------------------------------------------------------
100     continue
	return
	end

!====6=8==============================================================72
!====6=8==============================================================72


      function radflux(alb,rs,em,rl,sigma,twal)

!-------------------------------------------------------------------
!This function calculates the radiative fluxe at a surface
!-------------------------------------------------------------------

	
	real alb	!albedo of the surface
	real rs		!shor wave radiation
	real em		!emissivity of the surface
	real rl 	!lon wave radiation
	real sigma	!parameter (wall is not black body) [W/m2.K4]
	real twal	!wall temperature [K]
	real radflux
	
	 radflux=(1.-alb)*rs+em*rl-em*sigma*twal**4
	
      end

!====6=8==============================================================72 
!====6=8==============================================================72
!       
!       we define the view factors fprl and fnrm, which are the angle 
!       factors between two equal and parallel planes, fprl, and two 
!       equal and orthogonal planes, fnrm, respectively
!
!-----------------------------------------------------------------------        
        function fprl_int(vx,vy)
        
	real vx,vy
	real fprl_int
        
	fprl_int=(2./(3.1415926*vx*vy))*
     &       (log(sqrt((1.+vx*vx)*(1.+vy*vy)/(1.+vx*vx+vy*vy)))+
     &        (vy*sqrt(1.+vx*vx)*atan(vy/sqrt(1.+vx*vx)))+
     &        (vx*sqrt(1.+vy*vy)*atan(vx/sqrt(1.+vy*vy)))-
     &        vy*atan(vy)-vx*atan(vx))
        end
!-----------------------------------------------------------------------

        function fnrm_int(wx,wy,wz)
        
	real wx,wy,wz
	real fnrm_int
	
        fnrm_int=(1./(3.1415926*wy))*(wy*atan(1./wy)+wx*atan(1./wx)-
     &        (sqrt(wz)*atan(1./sqrt(wz)))+
     &        (1./4.)*(log((1.+wx*wx)*(1.+wy*wy)/(1.+wz))+
     &        wy*wy*log(wy*wy*(1.+wz)/(wz*(1.+wy*wy)))+
     &        wx*wx*log(wx*wx*(1.+wz)/(wz*(1.+wx*wx)))))
        end

!====6=8==============================================================72 
!====6=8==============================================================72




