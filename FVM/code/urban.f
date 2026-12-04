! ===6================================================================72
! ===6================================================================72

       subroutine urban(swini,lmes,timepr,time,nclas,pi,sigma,rair,
     &                  p0,vk,cp,grav,
     &                  dt,nhourday,dz,iclasmin,ixs,ixe,iys,iye,nx,
     &                  ny,nz,landuse,ah,zr,deltar,rs,rld,v1,v2,pt,
     &                  pthyd,prhyd,rho,hum,emsurf,tsurf,dlg,dl_u,
     &                  srim_v1,srim_v2,srim_pt,srim_tke,
     &                  srex_v1,srex_v2,srex_pt,srex_tke,srex_hum,
     &                  srex_tot,srex_sens)

!---------------------------------------------------------------------
!This routine computes the urban surfaces contriburion. For every grid
!point, the bep routine is called in the case that the surface is urban.
!---------------------------------------------------------------------

       implicit none
       
       include 'dim.h'
       include 'bep.h'

!---------------------------------------------------------------------

!Input:
!-----
      integer swini                            ! initialisation switch
      integer lmes                             ! message file  
      integer nclas                            ! number of landuse classes 
      real pi                                  ! pi constant
      real sigma                               ! Constant (cf.sigma*t**4)
      real rair			               ! Ideal gas constant  [J.kg-1.K-1]
      real p0			               ! Reference pressure [Pa]
      real vk                                  ! Von Karmann constant
      real cp                                  ! heat capacity at constant pressure [J.kg-1.K-1]
      real grav                                ! gravity acceleration [m.s-2]
      
      real dt                                  ! Time step [s]
      real nhourday			       ! Number of hours from the beginning of the day
      real timepr                              ! print time [s]
      real time                                ! simulation time in [s] (= 0 the starts)
      
      real dz(0:nzm+1,0:nym+1,0:nxm+1)         ! Vertical space step at mesoscale [m]
      
      integer iclasmin                         ! First index for an urban class
      integer ixs,iys                          ! Starting loop indexes
      integer ixe,iye                          ! Ending loop indexes
      integer nx,ny,nz                         ! number of grid points
      
      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction
      real ah(0:nym+1,0:nxm+1)                 ! hour angle
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      real deltar(0:nym+1,0:nxm+1)             ! declenition angle
      real rs(0:nym+1,0:nxm+1)		       ! short wave radiation	
      real rld(0:nym+1,0:nxm+1)                ! downword long wave radiation
      
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! Mesoscale v1 velocity [m/s]
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! Mesoscale v2 velocity [m/s]
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! Mesoscale potential temperature [K]
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)        ! Mesoscal hydrostatic potential temperature [K]
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! Mesoscale density [kg/m3] 
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! Mesoscale absolute air humidity
      


!Input-Output:
!------------

      real emsurf(0:nym+1,0:nxm+1)                        ! ground surface emissivity (urban+rural)
      real dlg(0:nzm+1,0:nym+1,0:nxm+1)                   ! Height above ground (L_ground in formula (24) of the BLM paper). 
      real dl_u(0:nzm+1,0:nym+1,0:nxm+1)                  ! Length scale (lb in formula (22) of the BLM paper).
      real tsurf(0:nym+1,0:nxm+1)                         ! ground surface temperature [K]
      

      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)               !Implicit source of v1             
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)               !Implicit source of v2 
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)               !Implicit source of pt 
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)              !Implicit source of tke
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)               !Explicit source of v1 
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)               !Explicit source of v2
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)               !Explicit source of pt 
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)              !Explicit source of tke
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)              !Explicit source of humidity

      real srex_tot(0:nzm+1,0:nym+1,0:nxm+1)              !total impact of pt [W/Kg]
      real srex_sens(0:nzm+1,0:nym+1,0:nxm+1)             !sensible impact of pt [W/Kg]
        


!Output
!------
      real hsout(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                  !sensible heat emitted by buildings [W]
      real hlout(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                  !latent heat emitted by buildings [W]
      real hseqocc(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	            !sensible heat generated by equipments and occupants [W]
      real hleqocc(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	            !latent heat generated by occupants [W]
      real hsvent(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                 !sensible heat generated by natural ventilation [W]  
      real hlvent(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                 !latent heat generated by natural ventilation [W] 
      real hscond(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	            !sensible heat generated by wall conduction [W]
      real hslev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	            !sensible heat flux generated inside the room [W]
      real hllev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	            !latent heat flux generatd inside the room [W]       
      real hseff(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm) 
!Local:
!-----
      integer iclasmax             ! Last index for urban classes
      integer jclas                ! Index for the current urban class
      integer iclas	
      integer ix,iy,iz             ! Index over grid points
      integer ican                 ! Index over the number of canyons
      integer ivw                  ! Index over vertical walls
      integer izcan,jzcan 
      integer ibui
      integer istr                 ! Index over street levels
      integer iwal                 ! Index over wall levels
      integer iflo                 ! Index over floor levels
      integer igrd                 ! Index over building ground levels
      integer irof                 ! Index over roof levels
      integer icount
      
      integer nclasurb                         ! Number of urban classes   
      integer swbui(0:nclasm-1)                ! swich over the kind of building (residentia/commertial)
      real albins(0:nclasm-1)                  ! albedo of the internal walls   
      real emins(0:nclasm-1)                   ! emissivity of the internal walls
      real z0str(0:nclasm-1)                   ! roughness length of the streets [m] 
      real z0rof(0:nclasm-1)                   ! roughness length of the roofs [m]
      real z0wal(0:nclasm-1)                   ! roughness length of the walls [m]
      real z0win(0:nclasm-1)                   ! roughness length of the window [m]
      real diror(0:nclasm-1)                   ! Direcion of the building orientation [rad]
      real lenor(0:nclasm-1)                   ! Length of the building-oriented street [m]
      real albwin(0:nclasm-1)		       ! Albedo of the windows
      real emwin(0:nclasm-1)		       ! Emissivity of the windows
      real albrof(0:nclasm-1)                  ! Albedo of the roof
      real emrof(0:nclasm-1)                   ! Emissivity of the roof
      real emstr(0:nclasm-1)                   ! Emissivity of the street
      real emwal(0:nclasm-1)                   ! Emissivity of the wall 
      real albstr(0:nclasm-1)                  ! Albedo of the street
      real albwal(0:nclasm-1)                  ! Albedo of the wall
      real latent(0:nclasm-1)                  ! latent heat of evaporation [J/Kg]
      real p_number(0:nclasm-1)                ! Number of panes in the window configuration (1,2,or 3)
      real q_number(0:nclasm-1)                ! Category parameter(between 1 and 10)	
      real cop(0:nclasm-1)                     ! Coefficient of performance      
      real beta(0:nclasm-1)                    !thermal efficiency of the heat exchanger
      real timeon(0:nclasm-1)                  !initial air conditioning time  
      real timeoff(0:nclasm-1)                 !ending air conditioning time 
      real targtemp(0:nclasm-1)                !target temperature [K]
      real gaptemp(0:nclasm-1)                 !gap temperature [K]
      real cold_rat(0:nclasm-1)                !temperature evacuation ratio [K/s]
      real targhum(0:nclasm-1)                 !target humidity
      real gaphum(0:nclasm-1)                  !humidity gap
      real hum_rat(0:nclasm-1)                 !humidity evacuation ratio [1/s]
      real thickwin(0:nclasm-1)                !thickness of the window [m]
      integer sw_cond(0:nclasm-1)              !air conditioning swich  
      integer cond_syst(0:nclasm-1)            ! Air conditioning system swich (roof level or wall level)

      real kstr(0:nclasm-1,nstrm+1)            ! Thermal conductivity in each layers of the street (face) [W/(m.K)]       
      real csstr(0:nclasm-1,nstrm)             ! Specific heat of the street [J/(m3.K)]
      real dzstr(0:nclasm-1,nstrm)             ! Space step for the street levels [m]
      real kwal(0:nclasm-1,nwalm+1)            ! Thermal conductivity in each layers of the wall (face) [W/(m.K)]       
      real cswal(0:nclasm-1,nwalm)             ! Specific heat of the wall [J/(m3.K)]
      real dzwal(0:nclasm-1,nwalm)             ! Space step for the wall levels [m]      
      real kflo(0:nclasm-1,nflom+1)            ! Thermal conductivity in each layers of the floor (face) [W/(m.K)]       
      real csflo(0:nclasm-1,nflom)             ! Specific heat of the floor [J/(m3.K)]
      real dzflo(0:nclasm-1,nflom)             ! Space step for the floor levels [m]  
      real kgrd(0:nclasm-1,ngrdm+1)            ! Thermal conductivity in each layers of the building ground (face) [W/(m.K)]       
      real csgrd(0:nclasm-1,ngrdm)             ! Specific heat of the building ground [J/(m3.K)]
      real dzgrd(0:nclasm-1,ngrdm)             ! Space step for the building ground levels [m]
      real krof(0:nclasm-1,nrofm+1)            ! Thermal conductivity in each layers of the building roof (face) [W/(m.K)]       
      real csrof(0:nclasm-1,nrofm)             ! Specific heat of the building roof [J/(m3.K)]
      real dzrof(0:nclasm-1,nrofm)             ! Space step for the building roof levels [m]
      real cswin(0:nclasm-1)                   ! Specific heat of the window [J/(m3.K)]
      real pwin(0:nclasm-1)                    ! Window proportion
      
      integer nflo(0:nclasm-1)                 ! Number of levels inside the floor
      integer ngrd(0:nclasm-1)                 ! Number of levels inside the ground
      integer nrof(0:nclasm-1)                 ! Number of levels inside the roof
      integer nstr(0:nclasm-1)                 ! Number of levels inside the street 
      integer nwal(0:nclasm-1)                 ! Number of levels inside the wall
      
      integer nzcan(0:nclasm-1)                ! Number of levels inside the urban grid   
      real z(nzm+1)                            ! Mesoscale altitude above ground (face) [m] 
      real dz1d(nzm)
      real zcan(nzcanm+1)                      ! Altitude above ground at urban resolution [m]
      real dzcan                               ! Vertical urban grid resolution [m]
      
      real h_b(0:nclasm-1,nzcanm)              ! Building height 
      real d_b(0:nclasm-1,nzcanm)              ! The probability that a building has an height h_b      
      real ss(0:nclasm-1,nzcanm+1)             ! Probability to have a building of a given height 
      real pb(0:nclasm-1,nzcanm+1)             ! The probability that a building has an height greater or equal to z   
      
      
      real swor_we(0:nclasm-1)      
      real swor_sn(0:nclasm-1)      ! Width of the streets around the building [m]
      real bwor_we(0:nclasm-1)
      real bwor_sn(0:nclasm-1)     ! Width of the building [m]
      
       real twal_ini(0:nclasm-1)
       real twin_ini(0:nclasm-1)
       real tlev_ini(0:nclasm-1)                ! Initial temperatures of the surfaces
       real tflo_ini(0:nclasm-1)
       real trof_ini(0:nclasm-1) 

      real landuse_cl              ! landuse for the current class 
      
      integer swbui_cl             !swich over the kind of building for the current class (residential/commertial)
      real albins_cl               ! albedo of the internal walls for the current class
      real emins_cl                ! emissivity of the internal walls for the current class
      real z0str_cl                ! roughness length of the streets for the current class [m] 
      real z0rof_cl                ! roughness length of the roofs for the current class [m]
      real z0wal_cl                ! roughness length of the walls for the current class [m]
      real z0win_cl                ! roughness length of the window for the current class [m]
      real diror_cl                ! Direcion of the building orientation for the current class [rad]
      real lenor_cl                ! Length of the building-oriented street for the current class [m]
      real albwin_cl		   ! Albedo of the windows for the current class
      real emwin_cl                ! Emissivity of the window for the current class
      real albrof_cl               ! Albedo of the roof for the current class
      real emrof_cl                ! Emissivity of the roof for the current class
      real emstr_cl                ! Emissivity of the street for the current class
      real emwal_cl                ! Emissivity of the wall for the current class
      real albstr_cl               ! Albedo of the street for the current class
      real albwal_cl               ! Albedo of the wall for the current class  
      real latent_cl               ! latent heat of evaporation for the current class [J/Kg]
      real p_number_cl             ! Number of panes in the window configuration for the current class (1,2,or 3)
      real q_number_cl             ! Category parameter(between 1 and 10) for the current class	
      real cop_cl                  ! Coefficient of performance for the current class 
      real beta_cl                 !thermal efficiency of the heat exchanger for the current class
      real timeon_cl               !initial air conditioning time  
      real timeoff_cl              !ending air conditioning time 
      real targtemp_cl             !target temperature [K]
      real gaptemp_cl              !gap temperature [K]
      real cold_rat_cl             !temperature evacuation ratio [K/s]
      real targhum_cl              !target humidity
      real gaphum_cl               !humidity gap
      real hum_rat_cl              !humidity evacuation ratio [1/s]
      integer sw_cond_cl           !air conditioning swich  

      real kstr_cl(nstrm+1)        ! Thermal conductivity in each layers of the street fot the current class (face) [W/(m.K)]
      real csstr_cl(nstrm)         ! Specific heat of the street for the current class [J/(m3.K)]
      real dzstr_cl(nstrm)         ! Space step for the street levels for the current class [m]
      real kwal_cl(nwalm+1)        ! Thermal conductivity in each layers of the wall fot the current class (face) [W/(m.K)]
      real cswal_cl(nwalm)         ! Specific heat of the wall for the current class [J/(m3.K)]
      real dzwal_cl(nwalm)         ! Space step for the wall levels for the current class [m]      
      real kflo_cl(nflom+1)        ! Thermal conductivity in each layers of the floor fot the current class (face) [W/(m.K)]
      real csflo_cl(nflom)         ! Specific heat of the floor for the current class [J/(m3.K)]
      real dzflo_cl(nflom)         ! Space step for the floor levels for the current class [m]       
      real kgrd_cl(ngrdm+1)        ! Thermal conductivity in each layers of the building ground fot the current class (face) [W/(m.K)]
      real csgrd_cl(ngrdm)         ! Specific heat of the building ground for the current class [J/(m3.K)]
      real dzgrd_cl(ngrdm)         ! Space step for the building ground levels for the current class [m]
      real krof_cl(nrofm+1)        ! Thermal conductivity in each layers of the building roof for the current class (face) [W/(m.K)]
      real csrof_cl(nrofm)         ! Specific heat of the building roof for the current class [J/(m3.K)]
      real dzrof_cl(nrofm)         ! Space step for the building roof levels for the current class [m]
      real cswin_cl                ! Specific heat of the window for the current class [J/(m3.K)]
      real pwin_cl                 ! window proportion for the current class
      real thickwin_cl             ! window thickness for the current class [m]
      integer nflo_cl              ! Number of floor levels for the current class
      integer nrof_cl              ! Number of roof levels for the current class
      integer ngrd_cl              ! Number of ground levels for the current class
      integer nstr_cl              ! Number of levels inside the street for the current class
      integer nwal_cl              ! Number of levels inside the wall for the given class
      real swor_we_cl      
      real swor_sn_cl              ! Width of the streets around the building [m]
      real bwor_we_cl
      real bwor_sn_cl              ! Width of the building [m]
      integer nzcan_cl             ! Number of levels inside the urban grid for the current class
      integer cond_syst_cl         ! Air conditioning system swich for the current class (roof level or wall level)
      
      
      real v11d(nzm)                 ! Mesoscale v1 velocity [m/s]
      real v21d(nzm)                 ! Mesoscale v2 velocity [m/s]
      real pt1d(nzm)                 ! Mesoscale potential temperature [K]
      real pt01d(nzm)                ! Mesoscal hydrostatic potential temperature [K]
      real pr01d(nzm)                ! Mesoscale pressure [Pa]
      real rho1d(nzm)                ! Mesoscale density [kg/m3]
      real hum1d(nzm)                ! Mesoscale absolute air humidity
      
      real tstr1d(2,nstrm)                           ! Street temperature for the current class [K]
      real twal1d(4,nzcanm,nzcanm,nwalm)                  ! Walls temperature for the current class [K]
      real tmstr1d                                   ! Mean streets temperature for the current class [K] 
      
      real tg1d                                      ! Urban+Rural ground temperature [K]
      real emg1d                                     ! Urban-Rural ground emissivity
      real dlg1d(nzm)                                ! Height above ground (L_ground in formula (24) of the BLM paper). 
      real dl_u1d(nzm)                               ! Length scale (lb in formula (22) of the BLM paper).
      
      real twin1d(4,nzcanm,nzcanm)                        ! Temperature of the windows for the current class [K]
      real tlev1d(nzcanm,nzcanm)                          ! Temperatures inside buildings for the current class [K]
      real shumlev1d(nzcanm,nzcanm)                       ! Specific humidities inside buildings for the current class
      real tflo1d(nzcanm-1,nzcanm,nflom)                  ! Floors temperature for the current class [K]
      real tgrd1d(nzcanm,ngrdm)                           ! Buildings groung temperature for the current class [K]
      real trof1d(nzcanm,nrofm)                           ! Roofs temperature for the current class [K]
      
      real ss_cl(nzcanm+1)                           ! Probability to have a building of a given height
      real pb_cl(nzcanm+1)                           ! Probability to have a building with an height equal or higher      
      
      real hsout1d(nzcanm,nzcanm)                         !sensible heat emitted by buildings [W]
      real hseff1d(nzcanm,nzcanm)
      real hlout1d(nzcanm,nzcanm)                         !latent heat emitted by buildings [W]
      real hseqocc1d(nzcanm,nzcanm)	                     !sensible heat generated by equipments and occupants [W]
      real hleqocc1d(nzcanm,nzcanm)	                     !latent heat generated by occupants [W]
      real hsvent1d(nzcanm,nzcanm)                        !sensible heat generated by natural ventilation [W]  
      real hlvent1d(nzcanm,nzcanm)                        !latent heat generated by natural ventilation [W] 
      real hscond1d(nzcanm,nzcanm)		             !sensible heat generated by wall conduction [W]
      real hslev1d(nzcanm,nzcanm)		             !sensible heat flux generated inside the room [W]
      real hllev1d(nzcanm,nzcanm)		             !latent heat flux generatd inside the room [W]
      
      real srim1d_v1(nzm)               !Implicit source of v1             
      real srim1d_v2(nzm)               !Implicit source of v2 
      real srim1d_pt(nzm)               !Implicit source of pt 
      real srim1d_tke(nzm)              !Implicit source of tke
      real srex1d_v1(nzm)               !Explicit source of v1 
      real srex1d_v2(nzm)               !Explicit source of v2
      real srex1d_pt(nzm)               !Explicit source of pt 
      real srex1d_tke(nzm)              !Explicit source of tke
      real srex1d_hum(nzm)              !Explicit source of humidity
      
      real srex1d_tot(nzm)              !total impact of pt [W/Kg]
      real srex1d_sens(nzm)             !sensible impact of pt [W/Kg]
 
        

      real tstr(0:nym+1,0:nxm+1,0:nclasm-1,2,nstrm)                         ! Street temperature [K]
      real twal(0:nym+1,0:nxm+1,0:nclasm-1,4,nzcanm,nzcanm,nwalm)           ! Walls temperature [K]
      real tmstr(0:nym+1,0:nxm+1)                                           ! Mean streets temperature [K]
      real twin(0:nym+1,0:nxm+1,0:nclasm-1,4,nzcanm,nzcanm)                 ! Temperature of the windows [K]
      real tlev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                   ! Temperatures inside buildings [K]
      real shumlev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                ! Specific humidities inside buildings
      real tflo(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm-1,nzcanm,nflom)           ! Floors temperature [K]
      real tgrd(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,ngrdm)                    ! Buildings groung temperature [K]
      real trof(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nrofm)                    ! Roofs temperature [K]
      save tstr,twal,tmstr,twin,tlev,shumlev,tflo,tgrd,trof
      
      integer nlev(nzcanm)           ! Number of levels of the building 
      
      real sum_hout1                 ! Total heat emitted from air conditioning (building 1)
      real sum_hout2                 ! Total heat emitted from air conditioning (building 2)
      real sum_hout3                 ! Total heat emitted from air conditioning (building 3)
      real sum_hout4                 ! Total heat emitted from air conditioning (building 4)
      
      real sum_trof                 !variable needed for printing results
      real sum_tot                  !variable needed for printing results
      real sum_bui                  !variable needed for printing results

!--------------------------------------------------------------------            
      save nclasurb
      save albins,emins,albwal
      save emwal,albwin,emwin,albrof,emrof,albstr
      save emstr,z0str,z0rof,z0wal,z0win,p_number
      save q_number,cswin,pwin,latent,diror,cop,beta
      save sw_cond,cond_syst,timeon,timeoff,targtemp,gaptemp
      save cold_rat,targhum,gaphum,hum_rat,thickwin
      save lenor,swor_we,swor_sn,bwor_we,bwor_sn
      save nflo,ngrd,nrof,nstr,nwal,kstr,csstr,dzstr
      save kwal,cswal,dzwal,kflo,csflo,dzflo
      save kgrd,csgrd,dzgrd,krof,csrof,dzrof,dzcan,nzcan
      save zcan,h_b,d_b,ss,pb,swbui

!--------------------------------------------------------------------
	
      if (swini.eq.1) then
       
       call rpurbsoil(lmes,nclas,nclasurb,swbui,albins,emins,albwal,
     &                emwal,albwin,emwin,albrof,emrof,albstr,
     &                emstr,z0str,z0rof,z0wal,z0win,p_number,cop,
     &                sw_cond,timeon,timeoff,targtemp,gaptemp,
     &                cold_rat,targhum,gaphum,hum_rat,thickwin,  
     &                q_number,cswin,pwin,latent,diror,
     &                lenor,swor_we,swor_sn,bwor_we,bwor_sn,
     &                nflo,ngrd,nrof,nstr,nwal,kstr,csstr,dzstr,
     &                kwal,cswal,dzwal,kflo,csflo,dzflo,
     &                kgrd,csgrd,dzgrd,krof,csrof,dzrof,dzcan,
     &                zcan,h_b,d_b,twal_ini,twin_ini,tlev_ini,
     &                tflo_ini,trof_ini,beta,cond_syst)
     
      srex_tot=0.
      srex_sens=0.      
      end if
	
      iclasmax=iclasmin+nclasurb-1

!Initialise variables for printing results

      sum_trof=0.
      sum_tot=0.
      sum_bui=0.
      
      sum_hout1=0.
      sum_hout2=0.
      sum_hout3=0.
      sum_hout4=0.
     
      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1
!!      do ix=ixs,ixe
!!      do iy=iys,iye

            
       do iclas=0,nclas-1   !cycle over all the soil classes
      
        if (landuse(iclas,iy,ix).ne.0) then 
	 if (iclas.ge.iclasmin.and.iclas.le.iclasmax) then !test if urban	
	     jclas=iclas-iclasmin
 
 	   if(swini.eq.1) then
	    call icurban(jclas,ix,iy,h_b,zcan,d_b,p0,rair,
     &                   cp,trof_ini,twal_ini,twin_ini,tlev_ini,hum,
     &                   tflo_ini,prhyd,pthyd,tstr,twal,twin,tlev,
     &                   shumlev,tflo,tgrd,trof,hsout,hlout,
     &                   hseqocc,hleqocc,hsvent,nzcan,ss,pb,
     &                   hlvent,hscond,hslev,hllev)	    

	   end if   
	   

	 !Prepare the variable for the current class  
	 
	 
           z(1)=0.
           do iz=1,nzm
            z(iz+1)=z(iz)+dz(iz,iy,ix)
	    dz1d(iz)=dz(iz,iy,ix)
           end do

	 landuse_cl=landuse(iclas,iy,ix)   !!!

	 albins_cl=albins(jclas)
	 emins_cl=emins(jclas)
	 z0str_cl=z0str(jclas)
	 z0rof_cl=z0rof(jclas)
	 z0wal_cl=z0wal(jclas)
	 z0win_cl=z0win(jclas)
	 diror_cl=diror(jclas)
	 lenor_cl=lenor(jclas)
         albwin_cl=albwin(jclas)
	 albrof_cl=albrof(jclas)
	 emrof_cl=emrof(jclas)
	 emstr_cl=emstr(jclas)
	 emwal_cl=emwal(jclas)
	 albstr_cl=albstr(jclas)
	 albwal_cl=albwal(jclas)
	 latent_cl=latent(jclas)
	 q_number_cl=q_number(jclas)
	 p_number_cl=p_number(jclas)
	 emwin_cl=emwin(jclas)
         cop_cl=cop(jclas)
         beta_cl=beta(jclas)
	 sw_cond_cl=sw_cond(jclas)
	 cond_syst_cl=cond_syst(jclas)
	 timeon_cl=timeon(jclas)
         timeoff_cl=timeoff(jclas)
         targtemp_cl= targtemp(jclas)
         gaptemp_cl=gaptemp(jclas)
         cold_rat_cl=cold_rat(jclas)
         targhum_cl=targhum(jclas)
         gaphum_cl=gaphum(jclas)
         hum_rat_cl=hum_rat(jclas) 
	 thickwin_cl=thickwin(jclas)

         nflo_cl=nflo(jclas)
	 ngrd_cl=ngrd(jclas)
	 nrof_cl=nrof(jclas)
	 nstr_cl=nstr(jclas)
	 nwal_cl=nwal(jclas)
	 swbui_cl=swbui(jclas)
	 
	 nzcan_cl=nzcan(jclas)
	 
	 swor_we_cl=swor_we(jclas)
	 swor_sn_cl=swor_sn(jclas)
	 bwor_we_cl=bwor_we(jclas)
	 bwor_sn_cl=bwor_sn(jclas)

	 cswin_cl=cswin(jclas)
	 pwin_cl=pwin(jclas)
	 
	 do istr=1,nstrm+1
	  kstr_cl(istr)=kstr(jclas,istr)
	 end do
	 do istr=1,nstrm
	  csstr_cl(istr)=csstr(jclas,istr)
	  dzstr_cl(istr)=dzstr(jclas,istr) 
	 end do

	 do iwal=1,nwalm+1
	  kwal_cl(iwal)=kwal(jclas,iwal)
	 end do
	 do iwal=1,nwalm
	  cswal_cl(iwal)=cswal(jclas,iwal)
	  dzwal_cl(iwal)=dzwal(jclas,iwal) 
	 end do
	 do iflo=1,nflom+1
	  kflo_cl(iflo)=kflo(jclas,iflo)
	 end do
	 do iflo=1,nflom
	  csflo_cl(iflo)=csflo(jclas,iflo)
	  dzflo_cl(iflo)=dzflo(jclas,iflo) 
	 end do
         do igrd=1,ngrdm+1
	  kgrd_cl(igrd)=kgrd(jclas,igrd)
	 end do
	 do igrd=1,ngrdm
	  csgrd_cl(igrd)=csgrd(jclas,igrd)
	  dzgrd_cl(igrd)=dzgrd(jclas,igrd) 
	 end do
         do irof=1,nrofm+1
	  krof_cl(irof)=krof(jclas,irof)
	 end do
	 do irof=1,nrofm
	  csrof_cl(irof)=csrof(jclas,irof)
	  dzrof_cl(irof)=dzrof(jclas,irof) 
	 end do
	 
	 do izcan=1,nzcanm+1
	  ss_cl(izcan)=ss(jclas,izcan)
	  pb_cl(izcan)=pb(jclas,izcan)
	 end do	 
	 	 
!!	 !Test over the number of buildings (it has to be less than 5)
	 
!!	 icount=0
!!	 do izcan=1,nzcanm+1
!!	  if(ss_cl(izcan).gt.0.) then
!!	   icount=icount+1
!!	  end if 
!!	 end do
!!	 if(icount.gt.5) then
!!	  write(*,*) 'The number of building types in a class 
!!     &                should be less than 5'
!!	  stop
!!	 end if
	 
	 !Prepare the variables for urban calculation
	 
	 do iz=1,nzm
	  v11d(iz)=v1(iz,iy,ix)
	  v21d(iz)=v2(iz,iy,ix)
	  pt1d(iz)=pt(iz,iy,ix)
	  pt01d(iz)=pthyd(iz,iy,ix)
	  pr01d(iz)=prhyd(iz,iy,ix)
	  rho1d(iz)=rho(iz,iy,ix)
	  hum1d(iz)=hum(iz,iy,ix)
	 end do !iz
	 	   	 
	 do ican=1,2
	 do istr=1,nstrm
	  tstr1d(ican,istr)=tstr(iy,ix,jclas,ican,istr)
	 end do
	 end do
	 
	 do ivw=1,4
	 do izcan=1,nzcanm
	 do ibui=1,nzcanm
	 do iwal=1,nwalm
          twal1d(ivw,izcan,ibui,iwal)=twal(iy,ix,jclas,ivw,izcan,
     &                                     ibui,iwal)
	 end do
	 end do
	 end do
	 end do

	 tmstr1d=tmstr(iy,ix)    !initialised to 0 inside bep
	 tg1d=tsurf(iy,ix)       !comes from rural routine  
	 emg1d=emsurf(iy,ix)     !comes from rural routine
	 
	 do iz=1,nzm
	  dlg1d(iz)=dlg(iz,iy,ix)
	  dl_u1d(iz)=dl_u(iz,iy,ix)
	 end do
	 
	 do ivw=1,4
	 do izcan=1,nzcanm
	 do ibui=1,nzcanm 
	  twin1d(ivw,izcan,ibui)=twin(iy,ix,jclas,ivw,izcan,ibui) 
	 end do
	 end do
	 end do

	 do izcan=1,nzcanm
	 do ibui=1,nzcanm
	  tlev1d(izcan,ibui)=tlev(iy,ix,jclas,izcan,ibui)
	  shumlev1d(izcan,ibui)=shumlev(iy,ix,jclas,izcan,ibui) 
	 end do
	 end do
	 
	 do izcan=1,nzcanm-1
	 do ibui=1,nzcanm
	 do iflo=1,nflom
	  tflo1d(izcan,ibui,iflo)=tflo(iy,ix,jclas,izcan,ibui,iflo)
	 end do
	 end do
	 end do
	 
	 do ibui=1,nzcanm
	 do igrd=1,ngrdm
	  tgrd1d(ibui,igrd)=tgrd(iy,ix,jclas,ibui,igrd)
	 end do
	 end do
	 
	 do ibui=1,nzcanm
	 do irof=1,nrofm
	  trof1d(ibui,irof)=trof(iy,ix,jclas,ibui,irof)
	 end do
	 end do
	  
	 do izcan=1,nzcanm
	 do ibui=1,nzcanm
	  hsout1d(izcan,ibui)=hsout(iy,ix,jclas,izcan,ibui)
	  hlout1d(izcan,ibui)=hlout(iy,ix,jclas,izcan,ibui)
	  hseff1d(izcan,ibui)=hseff(iy,ix,jclas,izcan,ibui)
	  hseqocc1d(izcan,ibui)=hseqocc(iy,ix,jclas,izcan,ibui)
	  hsvent1d(izcan,ibui)=hsvent(iy,ix,jclas,izcan,ibui)
	  hlvent1d(izcan,ibui)=hlvent(iy,ix,jclas,izcan,ibui)
	  hscond1d(izcan,ibui)=hscond(iy,ix,jclas,izcan,ibui)
	  hslev1d(izcan,ibui)=hslev(iy,ix,jclas,izcan,ibui)
	  hllev1d(izcan,ibui)=hllev(iy,ix,jclas,izcan,ibui)
	 end do
	 end do 
	 
	 do iz=1,nzm
	  srim1d_v1(iz)=srim_v1(iz,iy,ix)
	  srim1d_v2(iz)=srim_v2(iz,iy,ix)
	  srim1d_pt(iz)=srim_pt(iz,iy,ix)
	  srim1d_tke(iz)=srim_tke(iz,iy,ix)
	  srex1d_v1(iz)=srex_v1(iz,iy,ix)
	  srex1d_v2(iz)=srex_v2(iz,iy,ix)
	  srex1d_pt(iz)=srex_pt(iz,iy,ix)
	  srex1d_tke(iz)=srex_tke(iz,iy,ix)
          srex1d_hum(iz)=srex_hum(iz,iy,ix)
	  srex1d_tot(iz)=srex_tot(iz,iy,ix)        
          srex1d_sens(iz)=srex_sens(iz,iy,ix)      
 
	 end do

	 ! Call the bep routine

	  call bep(swbui_cl,pi,sigma,rair,p0,vk,cp,grav,landuse_cl,
     &	           albins_cl,emins,z0str_cl,z0rof_cl,
     &             z0wal_cl,z0win_cl,diror_cl,
     &             lenor_cl,albwin_cl,emwin_cl,albrof_cl,emrof_cl, 
     &             emg1d,latent_cl,p_number_cl,q_number_cl,beta_cl,
     &             cop_cl,thickwin_cl,timeon_cl,timeoff_cl,targtemp_cl,
     &             gaptemp_cl,cold_rat_cl,targhum_cl,gaphum_cl,
     &             hum_rat_cl,sw_cond_cl,  
     &             dt,kstr_cl,csstr_cl,dzstr_cl,nflo_cl,
     &             ngrd_cl,nrof_cl,ah(iy,ix),zr(iy,ix),deltar(iy,ix),
     &             swor_we_cl,swor_sn_cl,bwor_we_cl,bwor_sn_cl,
     &             nzcan_cl,zcan,dzwal_cl,kwal_cl,cswal_cl,dzflo_cl,               
     &             kflo_cl,csflo_cl,dzgrd_cl,kgrd_cl,csgrd_cl,
     &             dzrof_cl,krof_cl,csrof_cl,cswin_cl,pwin_cl,
     &             nhourday,rs(iy,ix),rld(iy,ix),dzcan,ss_cl,pb_cl,
     &             emstr_cl,emwal_cl,albstr_cl,albwal_cl,nz,z,dz1d,v11d,
     &             v21d,pt1d,pt01d,pr01d,rho1d,hum1d,nstr_cl,            
     &             nwal_cl, tstr1d,twal1d,tmstr1d,twin1d,tlev1d,
     &             shumlev1d,tflo1d,tgrd1d,trof1d,hsout1d,hlout1d,
     &             hseqocc1d,hleqocc1d,hsvent1d,hlvent1d,
     &             hscond1d,hseff1d,hslev1d,hllev1d,dlg1d,
     &             dl_u1d,tg1d,srex1d_v1,srex1d_v2,srex1d_pt,
     &             srex1d_tke,srex1d_hum,srim1d_v1,srim1d_v2,
     &             srim1d_pt,srim1d_tke,cond_syst_cl,
     &             iy,ix,sum_trof,sum_tot,sum_bui,nlev,timepr,time,
     &             srex1d_tot,srex1d_sens)
	 
       ! Update the variables after urban calculation
	 
	 do ican=1,2
	 do istr=1,nstrm
	  tstr(iy,ix,jclas,ican,istr)=tstr1d(ican,istr)
	 end do
	 end do
	 
	 do ivw=1,4
	 do izcan=1,nzcanm
	 do ibui=1,nzcanm
	 do iwal=1,nwalm
          twal(iy,ix,jclas,ivw,izcan,ibui,iwal)=
     &               twal1d(ivw,izcan,ibui,iwal)
	 end do
	 end do
	 end do
	 end do
	 
	 tmstr(iy,ix)=tmstr1d
	 tsurf(iy,ix)=tg1d
	 emsurf(iy,ix)=emg1d
	 
	 do ivw=1,4
	 do izcan=1,nzcanm
	 do ibui=1,nzcanm 
	  twin(iy,ix,jclas,ivw,izcan,ibui)=twin1d(ivw,izcan,ibui) 
	 end do
	 end do
	 end do
          
	  
	 do izcan=1,nzcanm
	 do ibui=1,nzcanm
	  tlev(iy,ix,jclas,izcan,ibui)=tlev1d(izcan,ibui)
	  shumlev(iy,ix,jclas,izcan,ibui)=shumlev1d(izcan,ibui) 
	 end do
	 end do
	 
	 do izcan=1,nzcanm-1
	 do ibui=1,nzcanm
	 do iflo=1,nflom
	  tflo(iy,ix,jclas,izcan,ibui,iflo)=tflo1d(izcan,ibui,iflo)
	 end do
	 end do
	 end do
	 
	 do ibui=1,nzcanm
	 do igrd=1,ngrdm
	  tgrd(iy,ix,jclas,ibui,igrd)=tgrd1d(ibui,igrd)
	 end do
	 end do
	 
	 do ibui=1,nzcanm
	 do irof=1,nrofm
	  trof(iy,ix,jclas,ibui,irof)=trof1d(ibui,irof)
	 end do
	 end do

	 do izcan=1,nzcanm
	 do ibui=1,nzcanm
	  hsout(iy,ix,jclas,izcan,ibui)=hsout1d(izcan,ibui)
	  hseff(iy,ix,jclas,izcan,ibui)=hseff1d(izcan,ibui)
	  hlout(iy,ix,jclas,izcan,ibui)=hlout1d(izcan,ibui)
	  hseqocc(iy,ix,jclas,izcan,ibui)=hseqocc1d(izcan,ibui)
	  hsvent(iy,ix,jclas,izcan,ibui)=hsvent1d(izcan,ibui)
	  hlvent(iy,ix,jclas,izcan,ibui)=hlvent1d(izcan,ibui)
	  hscond(iy,ix,jclas,izcan,ibui)=hscond1d(izcan,ibui)
	  hslev(iy,ix,jclas,izcan,ibui)=hslev1d(izcan,ibui)
	  hllev(iy,ix,jclas,izcan,ibui)=hllev1d(izcan,ibui)
	 end do
	 end do
	 
	 do iz=1,nzm
	  dlg(iz,iy,ix)=dlg1d(iz)
	  dl_u(iz,iy,ix)=dl_u1d(iz)
	 end do
	 
	 do iz=1,nzm
	  srim_v1(iz,iy,ix)=srim1d_v1(iz)
	  srim_v2(iz,iy,ix)=srim1d_v2(iz)
	  srim_pt(iz,iy,ix)=srim1d_pt(iz)
	  srim_tke(iz,iy,ix)=srim1d_tke(iz)
	  srex_v1(iz,iy,ix)=srex1d_v1(iz)
	  srex_v2(iz,iy,ix)=srex1d_v2(iz)
	  srex_pt(iz,iy,ix)=srex1d_pt(iz)
	  srex_tke(iz,iy,ix)=srex1d_tke(iz)
          srex_hum(iz,iy,ix)=srex1d_hum(iz)
	  srex_tot(iz,iy,ix)=srex1d_tot(iz)
	  srex_sens(iz,iy,ix)=srex1d_sens(iz)
	 end do 

	 end if
	end if
      
       end do !iclas 
      
      end do !ix
      end do !iy
       

!-------------------------------------------------------------------

      return
      end

! ===6================================================================72
! ===6================================================================72
       subroutine rpurbsoil(lmes,nclas,nclasurb,swbui,albins,emins,
     &                      albwal,emwal,albwin,emwin,albrof,
     &                      emrof,albstr,
     &                      emstr,z0str,z0rof,z0wal,z0win,p_number,cop,
     &                      sw_cond,timeon,timeoff,targtemp,gaptemp,
     &                      cold_rat,targhum,gaphum,hum_rat,thickwin, 
     &                      q_number,cswin,pwin,latent,diror,
     &                      lenor,swor_we,swor_sn,bwor_we,bwor_sn,
     &                      nflo,ngrd,nrof,nstr,nwal,kstr,csstr,dzstr,
     &                      kwal,cswal,dzwal,kflo,csflo,dzflo,
     &                      kgrd,csgrd,dzgrd,krof,csrof,dzrof,dzcan,
     &                      zcan,h_b,d_b,twal_ini,twin_ini,tlev_ini,
     &                      tflo_ini,trof_ini,beta,cond_syst)
       
!-------------------------------------------------------------------
!This routine reads the input parameters of the urban soil
!------------------------------------------------------------------       

       implicit none
       include 'bep.h'
       include 'dim.h'
       
!-------------------------------------------------------------------

!Input
!-----
       integer lmes                            ! message file unit number
       integer nclas                           ! Number of landuse classes

!Output
!------
      
      integer nclasurb                         ! Number of urban classes   
      integer swbui(0:nclasm-1)                ! Swich over the type of building (residential/commertial)
      integer cond_syst(0:nclasm-1)            ! Air conditioning system swich (roof level or wall level)
      real albins(0:nclasm-1)                  ! albedo of the internal walls   
      real emins(0:nclasm-1)                   ! emissivity of the internal walls
      real z0str(0:nclasm-1)                   ! roughness length of the streets [m] 
      real z0rof(0:nclasm-1)                   ! roughness length of the roofs [m]
      real z0wal(0:nclasm-1)                   ! roughness length of the walls [m]
      real z0win(0:nclasm-1)                   ! roughness length of the window [m]
      real diror(0:nclasm-1)                   ! Direcion of the building orientation [rad]
      real lenor(0:nclasm-1)                   ! Length of the building-oriented street [m]
      real albwin(0:nclasm-1)		       ! Albedo of the windows
      real emwin(0:nclasm-1)		       ! Emissivity of the windows
      real albrof(0:nclasm-1)                  ! Albedo of the roof
      real emrof(0:nclasm-1)                   ! Emissivity of the roof
      real emstr(0:nclasm-1)                   ! Emissivity of the street
      real emwal(0:nclasm-1)                   ! Emissivity of the wall 
      real albstr(0:nclasm-1)                  ! Albedo of the street
      real albwal(0:nclasm-1)                  ! Albedo of the wall
      real latent(0:nclasm-1)                  ! latent heat of evaporation [J/Kg]
      real p_number(0:nclasm-1)                ! Number of panes in the window configuration (1,2,or 3)
      real q_number(0:nclasm-1)                ! Category parameter(between 1 and 10)	
      real cop(0:nclasm-1)                     !Coefficient of performance       
      real timeon(0:nclasm-1)                  !initial air conditioning time  
      real timeoff(0:nclasm-1)                 !ending air conditioning time 
      real targtemp(0:nclasm-1)                !target temperature [K]
      real gaptemp(0:nclasm-1)                 !gap temperature [K]
      real cold_rat(0:nclasm-1)                !temperature evacuation ratio [K/s]
      real targhum(0:nclasm-1)                 !target humidity
      real gaphum(0:nclasm-1)                  !humidity gap
      real beta(0:nclasm-1)                    !thermal efficiency of the heat exchanger
      real hum_rat(0:nclasm-1)                 !humidity evacuation ratio [1/s]
      real thickwin(0:nclasm-1)                !thickness of the window [m]      
      integer sw_cond(0:nclasm-1)              !air conditioning swich  



      real kstr(0:nclasm-1,nstrm+1)            ! Thermal conductivity in each layers of the street (face) [W/(m.K)]       
      real csstr(0:nclasm-1,nstrm)             ! Specific heat of the street [J/(m3.K)]
      real dzstr(0:nclasm-1,nstrm)             ! Space step for the street levels [m]
      real kwal(0:nclasm-1,nwalm+1)            ! Thermal conductivity in each layers of the wall (face) [W/(m.K)]       
      real cswal(0:nclasm-1,nwalm)             ! Specific heat of the wall [J/(m3.K)]
      real dzwal(0:nclasm-1,nwalm)             ! Space step for the wall levels [m]      
      real kflo(0:nclasm-1,nflom+1)            ! Thermal conductivity in each layers of the floor (face) [W/(m.K)]       
      real csflo(0:nclasm-1,nflom)             ! Specific heat of the floor [J/(m3.K)]
      real dzflo(0:nclasm-1,nflom)             ! Space step for the floor levels [m]  
      real kgrd(0:nclasm-1,ngrdm+1)            ! Thermal conductivity in each layers of the building ground (face) [W/(m.K)]       
      real csgrd(0:nclasm-1,ngrdm)             ! Specific heat of the building ground [J/(m3.K)]
      real dzgrd(0:nclasm-1,ngrdm)             ! Space step for the building ground levels [m]
      real krof(0:nclasm-1,nrofm+1)            ! Thermal conductivity in each layers of the building roof (face) [W/(m.K)]       
      real csrof(0:nclasm-1,nrofm)             ! Specific heat of the building roof [J/(m3.K)]
      real dzrof(0:nclasm-1,nrofm)             ! Space step for the building roof levels [m]
      real cswin(0:nclasm-1)                   ! Specific heat of the window [J/(m3.K)]
      real pwin(0:nclasm-1)                    ! Window proportion
      
      integer nflo(0:nclasm-1)                 ! Number of levels inside the floor
      integer ngrd(0:nclasm-1)                 ! Number of levels inside the ground
      integer nrof(0:nclasm-1)                 ! Number of levels inside the roof
      integer nstr(0:nclasm-1)                 ! Number of levels inside the street 
      integer nwal(0:nclasm-1)                 ! Number of levels inside the wall
      
      real zcan(nzcanm+1)                      ! Altitude above ground at urban resolution [m]
      real dzcan                               ! Vertical urban grid resolution [m]
      
      real h_b(0:nclasm-1,nzcanm)            ! Building height 
      real d_b(0:nclasm-1,nzcanm)            ! The probability that a building has an height h_b      
      
      real swor_we(0:nclasm-1)      
      real swor_sn(0:nclasm-1)                 ! Width of the streets around the building [m]
      real bwor_we(0:nclasm-1)
      real bwor_sn(0:nclasm-1)                 ! Width of the building [m] 

      real twal_ini(0:nclasm-1)
      real twin_ini(0:nclasm-1)
      real tlev_ini(0:nclasm-1)                ! Initial temperatures of the surfaces
      real tflo_ini(0:nclasm-1)
      real trof_ini(0:nclasm-1)

!Local
!-----
      character*256 urbfile                    ! name of the urban landuse file
      integer lurb
      parameter (lurb=60)
      character*256 line
      integer iline
      integer icol
      integer ilu
      integer iclas
      integer izcan
      integer nline
      real wrk(20)
      real dtot 
!-------------------------------------------------------------------


      urbfile='DATA/surf_flu/urban_new.par'

      open(lurb,file=urbfile,status='old')
      
 10   read (lurb,'(A256)',END=20) line

      if (index(line,'Number of urban classes').ne.0) then
       read(lurb,*) nclasurb
       if (nclasurb.gt.nclas+1) then
       write(lmes,*) 'Number of urban classes is too big'
       write(lmes,*) 'nclas should be at least: ',nclasurb
       stop
       endif
      endif
     
      if (index(line,'Urban grid resolution').ne.0) then
       read(lurb,*) dzcan
      end if 
      
      if (index(line,'Albedo and emissivity').ne.0) then
         read(lurb,*)line
         iline=0
 30	 iline=iline+1
         read(lurb,*,ERR=40)(wrk(icol),icol=1,10)
	 albins(int(wrk(1)))=wrk(2)
	 emins(int(wrk(1)))=wrk(3)
	 albwal(int(wrk(1)))=wrk(4)
	 emwal(int(wrk(1)))=wrk(5)
	 emwin(int(wrk(1)))=wrk(6)
	 albrof(int(wrk(1)))=wrk(7)
	 emrof(int(wrk(1)))=wrk(8)
	 albstr(int(wrk(1)))=wrk(9)
	 emstr(int(wrk(1)))=wrk(10)
	 go to 30
	 
 40      nline=iline-1   
      end if
	

       if (index(line,'Roughness parameters').ne.0) then
         read(lurb,*)line
         iline=0
 50	 iline=iline+1
         read(lurb,*,ERR=60)(wrk(icol),icol=1,5)
	 z0str(int(wrk(1)))=wrk(2)
	 z0rof(int(wrk(1)))=wrk(3)
	 z0wal(int(wrk(1)))=wrk(4)
	 z0win(int(wrk(1)))=wrk(5)
	 go to 50
	 
 60      nline=iline-1   
      end if
 
       if (index(line,'Windows parameters').ne.0) then
         read(lurb,*)line
         iline=0
 70	 iline=iline+1
         read(lurb,*,ERR=80)(wrk(icol),icol=1,7)
	 p_number(int(wrk(1)))=wrk(2)
	 q_number(int(wrk(1)))=wrk(3)
	 cswin(int(wrk(1)))=wrk(4)
	 pwin(int(wrk(1)))=wrk(5)
	 latent(int(wrk(1)))=wrk(6)
         thickwin(int(wrk(1)))=wrk(7)
	 go to 70
	 
 80      nline=iline-1   
      end if           
   
        if (index(line,'Street configuration parameters').ne.0) then
         read(lurb,*)line
         iline=0
 90	 iline=iline+1
         read(lurb,*,ERR=100)(wrk(icol),icol=1,7)
	 diror(int(wrk(1)))=wrk(2)
	 lenor(int(wrk(1)))=wrk(3)
	 swor_we(int(wrk(1)))=wrk(4)
	 swor_sn(int(wrk(1)))=wrk(5)
	 bwor_we(int(wrk(1)))=wrk(6)
	 bwor_sn(int(wrk(1)))=wrk(7)
	 go to 90

 100      nline=iline-1   
      end if
      
        if (index(line,'Number of levels').ne.0) then
         read(lurb,*)line
         iline=0
 110	 iline=iline+1
         read(lurb,*,ERR=120)(wrk(icol),icol=1,6)
	 nflo(int(wrk(1)))=wrk(2)
	 ngrd(int(wrk(1)))=wrk(3)
	 nrof(int(wrk(1)))=wrk(4)
	 nstr(int(wrk(1)))=wrk(5)
	 nwal(int(wrk(1)))=wrk(6)
	 go to 110
	 
 120      nline=iline-1   
      end if 
      
        if (index(line,'Street thermal conductivity').ne.0) then
         read(lurb,*)line
         iline=0
 130	 iline=iline+1
         read(lurb,*,ERR=140)(wrk(icol),icol=1,12)
	 do icol=1,11
	  kstr(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 130
	 
 140      nline=iline-1   
      end if
      
        if (index(line,'Street specific heat').ne.0) then
         read(lurb,*)line
         iline=0
 150	 iline=iline+1
         read(lurb,*,ERR=160)(wrk(icol),icol=1,11)
	 do icol=1,10
	  csstr(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 150
	 
 160      nline=iline-1   
      end if
      
        if (index(line,'Street discretisation').ne.0) then
         read(lurb,*)line
         iline=0
 170	 iline=iline+1
         read(lurb,*,ERR=180)(wrk(icol),icol=1,11)
	 do icol=1,10
	  dzstr(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 170
	 
 180      nline=iline-1   
      end if
      
        if (index(line,'Wall thermal conductivity').ne.0) then
         read(lurb,*)line
         iline=0
 190	 iline=iline+1
         read(lurb,*,ERR=200)(wrk(icol),icol=1,12)
	 do icol=1,11
	  kwal(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 190
	 
 200      nline=iline-1   
      end if
             
        if (index(line,'Wall specific heat').ne.0) then
         read(lurb,*)line
         iline=0
 210	 iline=iline+1
         read(lurb,*,ERR=220)(wrk(icol),icol=1,11)
	 do icol=1,10
	  cswal(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 210
	 
 220      nline=iline-1   
      end if
      
        if (index(line,'Wall discretisation').ne.0) then
         read(lurb,*)line
         iline=0
 230	 iline=iline+1
         read(lurb,*,ERR=240)(wrk(icol),icol=1,11)
	 do icol=1,10
	  dzwal(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 230
	 
 240      nline=iline-1   
      end if
      
        if (index(line,'Floor thermal conductivity').ne.0) then
         read(lurb,*)line
         iline=0
 250	 iline=iline+1
         read(lurb,*,ERR=260)(wrk(icol),icol=1,12)
	 do icol=1,11
	  kflo(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 250
	 
 260      nline=iline-1   
      end if
      
        if (index(line,'Floor specific heat').ne.0) then
         read(lurb,*)line
         iline=0
 270	 iline=iline+1
         read(lurb,*,ERR=280)(wrk(icol),icol=1,11)
	 do icol=1,10
	  csflo(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 270
	 
 280      nline=iline-1   
      end if
      
        if (index(line,'Floor discretisation').ne.0) then
         read(lurb,*)line
         iline=0
 290	 iline=iline+1
         read(lurb,*,ERR=300)(wrk(icol),icol=1,11)
	 do icol=1,10
	  dzflo(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 290
	 
 300      nline=iline-1   
      end if
      
        if (index(line,'Ground thermal conductivity').ne.0) then
         read(lurb,*)line
         iline=0
 310	 iline=iline+1
         read(lurb,*,ERR=320)(wrk(icol),icol=1,12)
	 do icol=1,11
	  kgrd(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 310
	 
 320      nline=iline-1   
      end if
      
        if (index(line,'Ground specific heat').ne.0) then
         read(lurb,*)line
         iline=0
 330	 iline=iline+1
         read(lurb,*,ERR=340)(wrk(icol),icol=1,11)
	 do icol=1,10
	  csgrd(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 330
	 
 340      nline=iline-1   
      end if
      
        if (index(line,'Ground discretisation').ne.0) then
         read(lurb,*)line
         iline=0
 350	 iline=iline+1
         read(lurb,*,ERR=360)(wrk(icol),icol=1,11)
	 do icol=1,10
	  dzgrd(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 350                    
 
 360     nline=iline-1
       end if
       
         if (index(line,'Roof thermal conductivity').ne.0) then
         read(lurb,*)line
         iline=0
 370	 iline=iline+1
         read(lurb,*,ERR=380)(wrk(icol),icol=1,12)
	 do icol=1,11
	  krof(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 370
	 
 380      nline=iline-1   
      end if
      
        if (index(line,'Roof specific heat').ne.0) then
         read(lurb,*)line
         iline=0
 390	 iline=iline+1
         read(lurb,*,ERR=400)(wrk(icol),icol=1,11)
	 do icol=1,10
	  csrof(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 390
	 
 400      nline=iline-1   
      end if
      
        if (index(line,'Roof discretisation').ne.0) then
         read(lurb,*)line
         iline=0
 410	 iline=iline+1
         read(lurb,*,ERR=420)(wrk(icol),icol=1,11)
	 do icol=1,10
	  dzrof(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	 go to 410                    
 
 420     nline=iline-1
       end if      
             
        
       if (index(line,'Buldings heights').ne.0) then
        read(lurb,*)line
        iline=0
 430      iline=iline+1
         read(lurb,*,ERR=440)(wrk(icol),icol=1,9)
	 do icol=1,8
	  h_b(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	goto 430
 	stop
 440     nline=iline-1

	endif

      if (index(line,'The probability that a building').ne.0) then
       read(lurb,*)line
       iline=0
450     iline=iline+1
        read(lurb,*,ERR=460)(wrk(icol),icol=1,9)
	 do icol=1,8
	  d_b(int(wrk(1)),icol)=wrk(icol+1)
	 end do
	goto 450
 	
 460     nline=iline-1

	endif  

	if (index(line,'Initial temperatures').ne.0) then
         read(lurb,*)line
         iline=0
 470	 iline=iline+1
         read(lurb,*,ERR=480)(wrk(icol),icol=1,6)
	 twal_ini(int(wrk(1)))=wrk(2)
	 twin_ini(int(wrk(1)))=wrk(3)
	 tlev_ini(int(wrk(1)))=wrk(4)
	 tflo_ini(int(wrk(1)))=wrk(5)
	 trof_ini(int(wrk(1)))=wrk(6)
	 go to 470
	 
 480      nline=iline-1   
         end if

	if (index(line,'Air conditioning parameters').ne.0) then
         read(lurb,*)line
         iline=0
 490	 iline=iline+1
         read(lurb,*,ERR=500)(wrk(icol),icol=1,13)
	 cop(int(wrk(1)))=wrk(2)
         sw_cond(int(wrk(1)))=wrk(3)
         cond_syst(int(wrk(1)))=wrk(4)
	 timeon(int(wrk(1)))=wrk(5)
         timeoff(int(wrk(1)))=wrk(6)
         targtemp(int(wrk(1)))=wrk(7)
         gaptemp(int(wrk(1)))=wrk(8)
         cold_rat(int(wrk(1)))=wrk(9)
         targhum(int(wrk(1)))=wrk(10)
         gaphum(int(wrk(1)))=wrk(11)
         hum_rat(int(wrk(1)))=wrk(12)
	 beta(int(wrk(1)))=wrk(13)
	 go to 490
	 
 500      nline=iline-1   
         end if
	 
	if (index(line,'Kind of building').ne.0) then
         read(lurb,*)line
         iline=0
 510	 iline=iline+1
         read(lurb,*,ERR=520)(wrk(icol),icol=1,2)
	  swbui(int(wrk(1)))=wrk(2)
	 go to 510
	 
 520      nline=iline-1   
         end if	 	 		
  	
	goto 10        


 20    continue

      close(lurb)

! Computation of the urban levels height

      zcan(1)=0.
     
      do izcan=1,nzcanm                  
         zcan(izcan+1)=zcan(izcan)+dzcan
      end do
      
! Normalisation of the building density

      do iclas=0,nclasm-1
         dtot=0.
         do ilu=1,nzcanm
            dtot=dtot+d_b(iclas,ilu)
         end do	 
	 do ilu=1,nzcanm
            if (dtot.eq.0.) then
	     d_b(iclas,ilu)=0.
	    else
	     d_b(iclas,ilu)=d_b(iclas,ilu)/dtot
	    end if
	 end do
      end do

!Albedo of the window
       do iclas=0,nclasm-1
        call albedowin(p_number(iclas),q_number(iclas),albwin(iclas))
       end do	       

!--------------------------------------------------------------------       


       return
       end
! ===6================================================================72
! ===6================================================================72

       subroutine icurban(jclas,ix,iy,h_b,zcan,d_b,p0,rair,
     &                    cp,trof_ini,twal_ini,twin_ini,tlev_ini,hum,
     &                    tflo_ini,prhyd,pthyd,tstr,twal,twin,tlev,
     &                    shumlev,tflo,tgrd,trof,hsout,hlout,
     &                    hseqocc,hleqocc,hsvent,nzcan,ss,pb,
     &                    hlvent,hscond,hslev,hllev)


       implicit none
       include 'bep.h'
       include 'dim.h'
       
!-------------------------------------------------------------------
!Initialisation of urban variables
!-------------------------------------------------------------------

!Input
!-----
      integer jclas                            ! Current class index
      integer ix,iy                            ! Horizontal cell index
      real h_b(0:nclasm-1,nzcanm)              ! Building height
      real d_b(0:nclasm-1,nzcanm)              ! The probability that a building has an height h_b      
      real zcan(nzcanm+1)                      ! Altitude above ground at urban resolution [m] 

      real p0			                ! Reference pressure [Pa]
      real rair			                ! Ideal gas constant  [J.kg-1.K-1]
      real cp                                   ! heat capacity at constant pressure [J.kg-1.K-1]
      
      real trof_ini(0:nclasm-1)                 ! Initial roof temperature
      real twal_ini(0:nclasm-1)                 ! Initial wall temperature
      real twin_ini(0:nclasm-1)                 ! Initial window temperature
      real tlev_ini(0:nclasm-1)                 ! Initial level temperatures
      real tflo_ini(0:nclasm-1)                 ! Initial floor temperature
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)       ! hydrostatic pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)       ! hydrostatic potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)         ! Mesoscale absolute air humidity
      
!Output
!------
       integer nzcan(0:nclasm-1)               ! Maximum number of urban levels
       real ss(0:nclasm-1,nzcanm+1)            ! Probability to have a building of a given height 
       real pb(0:nclasm-1,nzcanm+1)            ! The probability that a building has an height greater or equal to z   

       real tstr(0:nym+1,0:nxm+1,0:nclasm-1,2,nstrm)                    ! Street temperature [K]
       real twal(0:nym+1,0:nxm+1,0:nclasm-1,4,nzcanm,nzcanm,nwalm)           ! Walls temperature [K]
       real twin(0:nym+1,0:nxm+1,0:nclasm-1,4,nzcanm,nzcanm)                 ! Temperature of the windows [K]
       real tlev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                   ! Temperatures inside buildings [K]
       real shumlev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                ! Specific humidities inside buildings
       real tflo(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm-1,nzcanm,nflom)           ! Floors temperature [K]
       real tgrd(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,ngrdm)                    ! Buildings groung temperature [K]
       real trof(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nrofm)                    ! Roofs temperature [K]
      
       real hsout(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                  !sensible heat emitted by buildings [W]
       real hlout(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                  !latent heat emitted by buildings [W]
       real hseqocc(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	        !sensible heat generated by equipments and occupants [W]
       real hleqocc(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	        !latent heat generated by occupants [W]
       real hsvent(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                 !sensible heat generated by natural ventilation [W]  
       real hlvent(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)                 !latent heat generated by natural ventilation [W] 
       real hscond(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	                !sensible heat generated by wall conduction [W]
       real hslev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	                !sensible heat flux generated inside the room [W]
       real hllev(0:nym+1,0:nxm+1,0:nclasm-1,nzcanm,nzcanm)	                !latent heat flux generatd inside the room [W]       


!Local
!-----
       real hbmax                   ! Maximal height of the building
       integer ilu
       integer izcan,jzcan
      integer ivw
      integer irof
      integer iwal
      integer istr
      integer ican
      integer igrd
      integer iflo
       
!--------------------------------------------------------------------       

         hbmax=0.
         nzcan(jclas)=0
         do ilu=1,nzcanm
            if(h_b(jclas,ilu).gt.hbmax)hbmax=h_b(jclas,ilu)
 	 end do

         do izcan=1,nzcanm                       
            if(zcan(izcan+1).gt.hbmax)go to 87
	 end do
 87      continue

	 nzcan(jclas)=izcan+1

	 !Test if the building height is compatible with the urban grid
	 
	 if(nzcan(jclas).ge.nzcanm+1) then
	  write(*,*) 'Building is to height with respect
     &                to the urban grid'
          stop 
	 end if
	 
	 do izcan=1,nzcan(jclas)
            ss(jclas,izcan)=0.
               do ilu=1,nzcanm
                  if(zcan(izcan).le.h_b(jclas,ilu)                         
     &               .and.zcan(izcan+1).gt.h_b(jclas,ilu))then
                        ss(jclas,izcan)=ss(jclas,izcan)+
     &	                 		 d_b(jclas,ilu)
                  end if 
               end do
            end do

	 pb(jclas,1)=1.
         do izcan=1,nzcan(jclas)
            pb(jclas,izcan+1)=max(0.,pb(jclas,izcan)-ss(jclas,izcan))
         end do
	 
      do izcan=1,nzcanm
      do jzcan=1,nzcanm
       hsout(iy,ix,jclas,izcan,jzcan)=0.
       hlout(iy,ix,jclas,izcan,jzcan)=0.
       hseqocc(iy,ix,jclas,izcan,jzcan)=0.
       hleqocc(iy,ix,jclas,izcan,jzcan)=0.
       hsvent(iy,ix,jclas,izcan,jzcan)=0.
       hlvent(iy,ix,jclas,izcan,jzcan)=0.
       hscond(iy,ix,jclas,izcan,jzcan)=0.
       hslev(iy,ix,jclas,izcan,jzcan)=0.
       hllev(iy,ix,jclas,izcan,jzcan)=0.
      end do
      end do

      do izcan=1,nzcanm
      do irof=1,nrofm
       trof(iy,ix,jclas,izcan,irof)=trof_ini(jclas)
      end do
      end do

      do ivw=1,4
      do izcan=1,nzcanm
      do jzcan=1,nzcanm
      do iwal=1,nwalm
       twal(iy,ix,jclas,ivw,izcan,jzcan,iwal)=twal_ini(jclas)
      end do
      end do
      end do
      end do
      
      do ivw=1,4
      do izcan=1,nzcanm
      do jzcan=1,nzcanm
       twin(iy,ix,jclas,ivw,izcan,jzcan)=twin_ini(jclas)  
      end do
      end do
      end do
      
      do izcan=1,nzcanm
      do jzcan=1,nzcanm    
       tlev(iy,ix,jclas,izcan,jzcan)=tlev_ini(jclas)
       shumlev(iy,ix,jclas,izcan,jzcan)=hum(1,iy,ix) 
      end do
      end do
      
      do izcan=1,nzcanm-1
      do jzcan=1,nzcanm
      do iflo=1,nflom
       tflo(iy,ix,jclas,izcan,jzcan,iflo)=tflo_ini(jclas)
      end do
      end do
      end do
      
      
      do ican=1,2
      do istr=1,nstrm 
       tstr(iy,ix,jclas,ican,istr)=(pthyd(1,iy,ix))*
     &                              (prhyd(1,iy,ix)/p0)**(rair/cp)
      end do
      end do
        
      do izcan=1,nzcanm
      do igrd=1,ngrdm
       tgrd(iy,ix,jclas,izcan,igrd)=(pthyd(1,iy,ix))*
     &                              (prhyd(1,iy,ix)/p0)**(rair/cp)
      end do
      end do


!--------------------------------------------------------------------
       return
       end

! ===6================================================================72
! ===6================================================================72

        function fonc(x,aa,bb,cc,alf,delt,gam)
!
        real x,aa,bb,cc
        real alf,delt,gam
        real numpi
        real fonc
        parameter(numpi=3.141592654) !numero pi
  
        fonc=(((aa*(x**alf))/(numpi**alf))+
     &        ((bb*(x**delt))/(numpi**delt))+
     &        ((cc*(x**gam))/(numpi**gam)))*sin(x)
        
	end   

! ===6================================================================72
! ===6================================================================72

         subroutine albedowin(p_number,q_number,albwin)
		
!-------------------------------------------------------------------
	implicit none
	include 'bep.h'

! -------------------------------------------------------------------
!This routine calculates the albedo in a window. 	
!If we suppose that the total solar radiation is incoming the vertical	
!wall isotropicaly then we have:
!                              transmit=1-albwin
!A more general method can be also computed (swmeth=1) based on the 
!paper of J.Karlsson and A.Roos(2000):"modelling the angular behaviour
!of the total solar energy transmittance of windows"
!Solar Energy Vol.69,No.4,pp. 321-329.
!The method takes into account the angle of incidence of beam sunlight.			      
! -------------------------------------------------------------------
!Input
!-----	
         real p_number
         real q_number 	
!Output
!------
         real albwin	        ! albedo of the window  
!Local
!-----
	 real a,b,c		!Polynomial coefficients
	 real alfa,delta,gamma	!Polynomial powers
	 real g0			!transmittance when the angle 
                                !of incidence is normal to the surface.
         real asup,ainf
	 real fonc
	 external fonc

!Constants
!--------------------
         real pi
         parameter(pi=3.141592654) !numero pi
         real epsilon              !accuracy of the integration
         parameter (epsilon=1.e-7) 
         integer intg,k
!--------------------------------------------------------------------		

        if(p_number.eq.0) then
                  
           albwin=0.
        
        else

         g0=4.*n1*n2/((n1+n2)*(n1+n2))
	 a=8.
	 b=0.25/q_number
         c=1.-a-b	
	 alfa =5.2 + (0.7*q_number)
	 delta =2.
	 gamma =(5.26+0.06*p_number)+(0.73+0.04*p_number)*q_number

         intg=1
!----------------------------------------------------------------------


100      asup=0.
         ainf=0.

         do k=1,intg
          asup=asup+(pi/intg)*fonc((pi*k/intg),a,b,c,alfa,delta,gamma)
         enddo

         intg=intg+1

         do k=1,intg
         ainf=ainf+(pi/intg)*fonc((pi*k/intg),a,b,c,alfa,delta,gamma)
         enddo
	 
         if(abs(asup-ainf).lt.epsilon) then
           albwin=1-g0+(g0/2.)*asup
         else
           goto 100
         endif
        end if
!---------------------------------------------------------------------- 	
	return
	end
!====================================================================72
!====================================================================72

	

