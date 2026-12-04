! ===6================================================================72
! ===6================================================================72

	subroutine bep(swbui,pi,sigma,rair,p0,vk,cp,grav,landuse,
     &	              albins,emins,z0str,z0rof,z0wal,z0win,diror,
     &                lenor,albwin,emwin,albrof,emrof,emg, 
     &                latent,p_number,q_number,beta,cop,thickwin,
     &                timeon,timeoff,targtemp,gaptemp,cold_rat,
     &                targhum,gaphum,hum_rat,sw_cond, 
     &                dt,kstr,csstr,dzstr,nflo,ngrd,nrof,ah,zr,deltar,
     &                swor_we,swor_sn,bwor_we,bwor_sn,nzcan,zcan,
     &                dzwal,kwal,cswal,dzflo,kflo,csflo,dzgrd,kgrd,
     &                csgrd,dzrof,krof,csrof,cswin,pwin,nhourday,               
     &                rs,rl,dzcan,ss,pb,emstr,emwal,albstr,albwal,
     &                nz,z,dz,v1,v2,pt,pt0,pr0,rho,hum,nstr,nwal,
     &                tstr,twal,tmstr,twin,tlev,shumlev,tflo,tgrd,             ! output
     &                trof,hsout,hlout,hseqocc,hleqocc,hsvent,hlvent,
     &                hscond,hseff,hslev,hllev,dlg,dl_u,tg,
     &                srex_v1,srex_v2,srex_pt,srex_tke,srex_hum,
     &                srim_v1,srim_v2,srim_pt,srim_tke,cond_syst,
     &                iy,ix,sum_trof,sum_tot,sum_bui,nlev,timepr,
     &                time,srex_tot,srex_sens)                                 


! This routine has to compute the urban effects for a given grid point
! (x,y) and for a given urban class jclas.
!Every orientation defines two different canyons as shown in the figure:

!           N (4)
!	------------                  E  ! !  W
!       !          !  bl                 ! !
!       !          !                     ! !     S 
! W (1) !          !  E (2)  ==>   -----------------------
!	!	   !               ----------------------- 
!       ------------                     ! !    N
!          S (3)      /                  ! !
!           bw       / /                 ! ! 
!                   / /\
!                  / /\ \ N
!               W / /  \ \                  
!                / / Bui\ \    
!               / /\     \ \
!              / /\ \    /\ \
!             / /  \ \  / /\ \
!                 S \ \/ /E \ \
!       ------------ \/ /--------------------
!                    / /   
!
! In particular it computes the effects of buildings on momentum, heat and
!  TKE (turbulent kinetic energy) sources or sinks and on the mixing length.
! It provides momentum, heat and TKE sources or sinks at different levels of a
!  mesoscale grid defined by the altitude of its cell interfaces "z" and
!  its number of levels "nz".
! The meteorological input parameters (wind, temperature, solar radiation)
!  are specified on the "mesoscale grid".
! The inputs concerning the building and street charateristics are defined
!  on a "urban grid". The "urban grid" is defined with its number of levels
!  "nz_u" and its space step "dz_u".
! The input parameters are interpolated on the "urban grid". The sources or sinks
!  are calculated on the "urban grid". Finally the sources or sinks are 
!  interpolated on the "mesoscale grid".
 

!  Mesoscale grid            Urban grid             Mesoscale grid
!  
! z(4)    ---                                               ---
!          |                                                 |
!          |                                                 |
!          |   Interpolation                  Interpolation  |
!          |            Sources or sinks calculation         |
! z(3)    ---                                               ---
!          | ua               ua_u  ---  uv_a         a_u    |
!          | va               va_u   |   uv_b         b_u    |
!          | pt               pt_u  ---  uh_b         a_v    |
! z(2)    ---                        |    etc...      etc...---
!          |                 z_u(1) ---                      |
!          |                         |                       |
! z(1) ------------------------------------------------------------

!     
! Reference:
! Martilli, A., Clappier, A., Rotach, M.W.:2002, 'AN URBAN SURFACE EXCHANGE
! PARAMETERISATION FOR MESOSCALE MODELS', Boundary-Layer Meteorolgy 104:
! 261-304	   
!--------------------------------------------------------------------

	implicit none
	include 'bep.h'
	include 'dim.h'
!--------------------------------------------------------------------	

!Input
!-----
      

      real pi                          ! pi constant
      real sigma                       ! Constant (cf.sigma*t**4)
      real rair			       ! Ideal gas constant  [J.kg-1.K-1]
      real p0			       ! Reference pressure [Pa]
      real vk                          ! Von Karmann constant
      real cp                          ! heat capacity at constant pressure [J.kg-1.K-1]
      real grav                        ! gravity acceleration [m.s-2]
      
      integer iy,ix                     ! needed for printing results
      integer cond_syst                 ! Air conditioning system swich (roof level or wall level)
      real timepr                       ! print time [s]
      real time                         ! simulation time
      
      integer swbui                    !swich over the kind of building (residential or commertial)
      real thickwin                    !thickness of the window [m]  
      real landuse                     ! Landuse of the current class 
      real latent                      ! latent heat of evaporation [J/Kg]
      real p_number                    ! Number of panes in the window configuration (1,2,or 3)
      real q_number                    ! Category parameter(between 1 and 10)	
      real cop                         ! Coefficient of performance      
      real beta                        !Thermal efficiency of the heat exchanger
      real timeon                      !initial air conditioning time  
      real timeoff                     !ending air conditioning time 
      real targtemp                    !target temperature [K]
      real gaptemp                     !gap temperature [K]
      real cold_rat                    !temperature evacuation ratio [K/s]
      real targhum                     !target humidity
      real gaphum                      !humidity gap
      real hum_rat                     !humidity evacuation ratio [1/s]
      integer sw_cond                  !air conditioning swich  

      integer nstr                     ! number of levels inside the street
      real dzstr(nstrm)                ! Space step for the street levels [m]
      real kstr(nstrm+1)               ! Thermal conductivity in each layers of the street (face) [W/(m.K)]   
      real csstr(nstrm)                ! Specific heat of the street [J/(m3.K)]       
      
      integer nwal                     ! number of levels inside the wall
      real dzwal(nwalm)                ! Space step for the walls levels [m]
      real kwal(nwalm+1)               ! Thermal conductivity in each layers of the walls (face) [W/(m.K)]  
      real cswal(nwalm)                ! Specific heat of the wall [J/(m3.K)]


      integer nflo                     ! nimber of levels inside the floor              
      real dzflo(nflom)                ! Space step for the floor levels [m]
      real kflo(nflom+1)               ! Thermal conductivity in each layers of the floor (face) [W/(m.K)]  
      real csflo(nflom)                ! Specific heat of the floor [J/(m3.K)]

      integer ngrd                     ! number of levels inside the building ground
      real dzgrd(ngrdm)                ! Space step for the ground levels [m]
      real kgrd(ngrdm+1)               ! Thermal conductivity in each layers of the ground (face) [W/(m.K)]  
      real csgrd(ngrdm)                ! Specific heat of the ground [J/(m3.K)]

      integer nrof                     ! number of levels inside the roof      
      real dzrof(nrofm)                ! Space step for the roof levels [m]
      real krof(nrofm+1)               ! Thermal conductivity in each layers of the roof (face) [W/(m.K)]  
      real csrof(nrofm)                ! Specific heat of the roof [J/(m3.K)]

      real cswin                       ! Specific heat of the window [J/(m3.K)]
      real pwin                        !window proportion

      real dt                          ! Time step [s]
      real nhourday			 ! Number of hours from the beginning of the day


      real z0str                       ! roughness length of the streets [m] 
      real z0rof                       ! roughness length of the roofs [m]
      real z0wal                       ! roughness length of the walls [m]
      real z0win                       ! roughness length of the window [m]
      
      real diror                 ! Direcion of the building orientation [rad]
      real lenor                 ! Length of the building-oriented street [m]
      real swor_we      
      real swor_sn               ! Width of the streets around the building [m]
      real bwor_we
      real bwor_sn               ! Width of the building [m]
      
      integer nzcan                    ! Number of vertical levels at the urban resolution
      integer nz                       ! Number of vertical levels of the mesoscale grid      
      real zcan(nzcanm+1)              ! Altitude above ground at urban resolution [m]
      real z(nzm+1)                    ! Mesoscale altitude above ground (face) [m]      
      real dz(nzm)                     ! Vertical space step at mesoscale [m]
      real dzcan                       ! Vertical urban grid resolution [m]
      
      real ss(nzcanm+1)                ! Probability to have a building of a given height
      real pb(nzcanm+1)                ! Probability to have a building with an height equal or higher      
      
      real v1(nzm)                     ! Mesoscale v1 velocity [m/s]
      real v2(nzm)                     ! Mesoscale v2 velocity [m/s]
      real pt(nzm)                     ! Mesoscale potential temperature [K]
      real pt0(nzm)                    ! Mesoscal hydrostatic potential temperature [K]
      real pr0(nzm)                     ! Mesoscale pressure [Pa]
      real rho(nzm)                    ! Mesoscale density [kg/m3]
      real hum(nzm)                    ! Mesoscale absolute air humidity
      
      real emstr                       ! Emissivity of street for the current urban class
      real emwal                       ! Emissivity of walls for the current urban class
      real emins                       ! Emissivity of the walls for the current urban class 
      real emwin		       ! Emissivity of the windows
      real emrof		       ! Emissivity of the roof
      real albstr                      ! Albedo of the street for the current urban class
      real albwal                      ! Albedo of the wall for the current urban class
      real albins                      ! Albedo of the internal walls for the current urban class
      real albwin		       ! Albedo of the windows
      real albrof		       ! Albedo of the roof

      real ah                          ! Hour angle (it should come from the radiation routine)
      real zr                          ! Zenith angle
      real deltar                      ! Declination of the sun
      real rs                          ! Incoming short wave radiation [W/m2]
      real rl                          ! Downward long wave radiation [W/m2] 

      integer nlev(nzcanm)           ! Number of levels of the building 


!Input-Output
!------------

      real tstr(2,nstrm)                      ! Street temperature [K]
      real twal(4,nzcanm,nzcanm,nwalm)             ! Walls temperature [K]
      real tmstr                              ! Mean streets temperature [K] 
      real twin(4,nzcanm,nzcanm)                   ! Temperature of the windows [K]
      real tlev(nzcanm,nzcanm)                     ! Temperatures inside buildings [K]
      real shumlev(nzcanm,nzcanm)                  ! Specific humidities inside buildings
      real tflo(nzcanm-1,nzcanm,nflom)             ! Floors temperature [K]
      real tgrd(nzcanm,ngrdm)                      ! Buildings groung temperature [K]
      real trof(nzcanm,nrofm)                      ! Roofs temperature [K]


      real hsout(nzcanm,nzcanm)                    !sensible heat emitted by buildings [W]
      real hseff(nzcanm,nzcanm)
      real hlout(nzcanm,nzcanm)                    !latent heat emitted by buildings [W]
      real hseqocc(nzcanm,nzcanm)	              !sensible heat generated by equipments and occupants [W]
      real hleqocc(nzcanm,nzcanm)	              !latent heat generated by occupants [W]
      real hsvent(nzcanm,nzcanm)                   !sensible heat generated by natural ventilation [W]  
      real hlvent(nzcanm,nzcanm)                   !latent heat generated by natural ventilation [W] 
      real hscond(nzcanm,nzcanm)		      !sensible heat generated by wall conduction [W]
      real hslev(nzcanm,nzcanm)		      !sensible heat flux generated inside the room [W]
      real hllev(nzcanm,nzcanm)		      !latent heat flux generatd inside the room [W]  
      
      real srim_v1(nzm)               !Implicit source of v1             
      real srim_v2(nzm)               !Implicit source of v2 
      real srim_pt(nzm)               !Implicit source of pt 
      real srim_tke(nzm)              !Implicit source of tke
      real srex_v1(nzm)               !Explicit source of v1 
      real srex_v2(nzm)               !Explicit source of v2
      real srex_pt(nzm)               !Explicit source of pt 
      real srex_tke(nzm)              !Explicit source of tke
      real srex_hum(nzm)              !Explicit component of humidity
      
      real srex_tot(nzm)              !total impact of pt [W/Kg]
      real srex_sens(nzm)             !sensible impact of pt [W/Kg]
      
      real dlg(nzm)                   ! Height above ground (L_ground in formula (24) of the BLM paper). 
      real dl_u(nzm)                  ! Length scale (lb in formula (22) of the BLM paper).
      real tg	                      ! Ground temperaure averadged over urban and rural 
      real emg                        ! Ground emissicity averadged over urban and rural

        
      real sum_trof                 !variable needed for printing results
      real sum_tot                  !variable needed for printing results
      real sum_bui                  !variable needed for printing results

!Local
!-----
      integer iz                     ! Index over mesoscale grid altitudes
      integer izcan,jzcan            ! Index for the urban levels
      integer ican                   ! Index over the number of canyons
      integer istr                   ! Index over streets
      integer iwal                   ! Integer over walls  
      integer iflo                   ! Index over floors
      integer igrd                   ! Index over building ground
      integer irof                   ! Index over roof
      integer ivw                    ! Index over vertical walls
      integer nbui                   ! Total number of buildings
      integer ibui                   ! Index over buildings 
      integer nrat                   ! Number of buildings for temperature averadge
      integer irat                   ! Index over number of buildings 
      integer swwall                 ! Wall coefficient calculation swich
                        
      
      real dircan(2)            ! Canyons direction [rad]
      real lencan(2)            ! Canyons length [m]
      real wcan(2)              ! Canyons width [m]
      real wbui(2)              ! Buildings width [m]
      real angle1d_in(2)        ! Angle of incidence
      real angle_in(2,2)        ! Angle of incidence (four walls)
      real angleb_in(4)         ! Angle of incidence for the building walls   

      real dlg_u(nzm)                ! Height above ground (L_ground in formula (24) of the BLM paper) 
      
      
      real v1can1d(nzcanm)           ! v1 velocity at urban resolution for a given canyon [m/s]
      real v2can1d(nzcanm)           ! v2 velocity at urban resolution for a given canyon [m/s]
      real ptcan1d(nzcanm)           ! potential temperature at urban resolution for a given canyon [K]
      real tempcan1d(nzcanm)         ! temperature at urban resolution for a given canyon [K]
      real pt0can1d(nzcanm)          ! hydrostatic potential temperature at urban resolution for a given canyon [K]
      real prcan1d(nzcanm)           ! pressure at urban resolution for a given canyon [Pa]
      real rhocan1d(nzcanm)          ! density at urban resolution for a given canyon [kg/m3]
      real humcan1d(nzcanm)          ! absolute air humidity at urban resolution for a given canyon
      real v1can(nzcanm,2)           ! v1 velocity at urban resolution [m/s]
      real v2can(nzcanm,2)           ! v2 velocity at urban resolution [m/s]
      real ptcan(nzcanm,2)           ! potential temperature at urban resolution [K]
      real pt0can(nzcanm,2)          ! hydrostatic potential temperature at urban resolution [K]
      real prcan(nzcanm,2)           ! pressure at urban resolution [Pa]
      real rhocan(nzcanm,2)          ! density at urban resolution [kg/m3]
      real humcan(nzcanm,2)          ! absolute air humidity at urban resolution

      real fww(2,nzcanm,nzcanm)        ! view factor from wall to wall 
      real fwg(2,nzcanm)               ! view factor from wall to ground 
      real fgw(2,nzcanm)               ! view factor from ground to wall 
      real fsw(2,nzcanm)               ! view factor from sky to wall 
      real fsg(2)                      ! view factor from sky to ground
      real fww1d(nzcanm,nzcanm)        ! view factor from wall to wall for a given canyon
      real fwg1d(nzcanm)               ! view factor from wall to ground for a given canyon
      real fgw1d(nzcanm)               ! view factor from ground to wall for a given canyon
      real fsw1d(nzcanm)               ! view factor from sky to wall for a given canyon
      real fsg1d                       ! view factor from sky to ground for a given canyon	
      real rswal1d_dir(2,nzcanm)     ! Direct short wave radiation
      real rswal1d(2,nzcanm)         ! Short wave radiation at the wall for a given canyon direction [W/m2]
      real rlwal1d(2,nzcanm)         ! Long wave radiation at the walls for a given canyon direction [W/m2]
      real rsstr1d                   ! Short wave radiation at the canyon for a given canyon direction [W/m2]
      real rlstr1d                   ! Long wave radiation at the ground for a given canyon direction [W/m2]
      real rswal_dir(2,2,nzcanm)     ! Direct short wave
      real rswal(2,2,nzcanm)         ! Short wave radiation at the wall [W/m2]
      real rlwal(2,2,nzcanm)         ! Long wave radiation at the walls [W/m2]
      real rsstr(2)                  ! Short wave radiation at the canyon [W/m2]
      real rlstr(2)                  ! Long wave radiation at the ground [W/m2]
      real rsbwal(4,nzcanm)          ! Short wave radiation at the building walls [W/m2]
      real rsbwal_dir(4,nzcanm)      ! Direct short wave radiation 
      real rlbwal(4,nzcanm)          ! Long  wave radiation at the building walls [W/m2]
      
      real tstr1d(nstrm)                    ! Street temperature for a given direction [K]
      real tmwal(2,nzcanm)                  ! Averadge walls temperatures for radiation     
      real tmwin(2,nzcanm)                  ! Averadge window temperatures for radiation  
      real hrstr(2)             ! Radiative heat flux at the street [W/m2]
      real hsstr(2)             ! Sensible heat flux at the street [W/m2]
      real htot(2)                   ! Total heat flux coming to a surface [W/m2] 
      
      real rad_budget
      external rad_budget  

!                             Urban surfaces fluxes

      real hswalout(4,nzcanm)        ! Outside walls sensible heat flux [W/m2]
      real hswinout(4,nzcanm)        ! Outside window sensible heat flux [W/m2]
      real hsrof                     ! Sensible heat flux at the roof [W/m2]
      
      real uex_str(2)      ! Explicit componenet of the u-velocity flux at the street [m/s*m/s]
      real vex_str(2)      ! Explicit componenet of the v-velocity flux at the street [m/s*m/s]  
      real eex_str(2)      ! Explicit componenet of the tke flux at the street [m/s*m2/s2] 
      real tex_str(2)      ! Explicit componenet of the temperature flux at the street [m/s*K]  
      real uim_str(2)      ! Implicit componenet of the u-velocity flux at the street [m/s] 
      real vim_str(2)      ! Implicit componenet of the v-velocity flux at the street [m/s]
      real eim_str(2)      ! Implicit componenet of the tke flux at the street [m2/s2]
      real tim_str(2)      ! Implicit componenet of the tempearture flux at the street [K]

      real uex_wal(4,nzcanm,nzcanm) ! Explicit componenet of the u-velocity flux at the wall [m/s*m/s]
      real uex_wal1d(4,nzcanm)
      real vex_wal(4,nzcanm,nzcanm) ! Explicit componenet of the v-velocity flux at the wall [m/s*m/s]
      real vex_wal1d(4,nzcanm)
      real tex_wal(4,nzcanm,nzcanm) ! Explicit componenet of the temperature flux at the wall [m/s*K]  
      real tex_wal1d(4,nzcanm)
      real eex_wal(4,nzcanm,nzcanm) ! Explicit componenet of the tke flux at the wall [m/s*m2/s2]
      real eex_wal1d(4,nzcanm)        
      real uim_wal(4,nzcanm,nzcanm) ! Implicit componenet of the u-velocity flux at the wall [m/s]
      real uim_wal1d(4,nzcanm)
      real vim_wal(4,nzcanm,nzcanm) ! Implicit componenet of the v-velocity flux at the wall [m/s]
      real vim_wal1d(4,nzcanm)
      real tim_wal(4,nzcanm,nzcanm) ! Implicit componenet of the tempearture flux at the wall [K]
      real tim_wal1d(4,nzcanm)
      real eim_wal(4,nzcanm,nzcanm) ! Implicit componenet of the tke flux at the wall [m2/s2] 
      real eim_wal1d(4,nzcanm)
      
      real uex_win(4,nzcanm,nzcanm) ! Explicit componenet of the u-velocity flux at the window [m/s*m/s] 
      real uex_win1d(4,nzcanm)
      real vex_win(4,nzcanm,nzcanm) ! Explicit componenet of the v-velocity flux at the window [m/s*m/s]  
      real vex_win1d(4,nzcanm)
      real tex_win(4,nzcanm,nzcanm) ! Explicit componenet of the temperature flux at the window [m/s*K]  
      real tex_win1d(4,nzcanm)
      real eex_win(4,nzcanm,nzcanm) ! Explicit componenet of the tke flux at the window [m/s*m2/s2]
      real eex_win1d(4,nzcanm)        
      real uim_win(4,nzcanm,nzcanm) ! Implicit componenet of the u-velocity flux at the window [m/s]
      real uim_win1d(4,nzcanm)
      real vim_win(4,nzcanm,nzcanm) ! Implicit componenet of the v-velocity flux at the window [m/s]
      real vim_win1d(4,nzcanm)
      real tim_win(4,nzcanm,nzcanm) ! Implicit componenet of the tempearture flux at the window [K]
      real tim_win1d(4,nzcanm)
      real eim_win(4,nzcanm,nzcanm) ! Implicit componenet of the tke flux at the window [m2/s2]
      real eim_win1d(4,nzcanm)
      
      real uex_rof(nzcanm+1)        ! Explicit componenet of the u-velocity flux at the roof [m/s*m/s]	 
      real vex_rof(nzcanm+1)        ! Explicit componenet of the v-velocity flux at the roof [m/s*m/s] 
      real tex_rof(nzcanm+1)        ! Explicit componenet of the temperature flux at the roof [m/s*K]
      real eex_rof(nzcanm+1)        ! Explicit componenet of the tke flux at the roof [m/s*m2/s2]                       
      real uim_rof(nzcanm+1)        ! Implicit componenet of the u-velocity flux at the roof [m/s]
      real vim_rof(nzcanm+1)        ! Implicit componenet of the v-velocity flux at the roof [m/s]
      real tim_rof(nzcanm+1)        ! Implicit componenet of the tempearture flux at the roof [K]
      real eim_rof(nzcanm+1)        ! Implicit componenet of the tke flux at the window [m2/s2]
      
      real uex_hor(2,nzcanm+1)      ! Explicit component of u-velocity flux for horizontal surfaces [m/s*m/s]  
      real vex_hor(2,nzcanm+1)      ! Explicit component of v-velocity flux for horizontal surfaces [m/s*m/s]
      real eex_hor(2,nzcanm+1)      ! Explicit component of tke flux for horizontal surfaces [m/s*m2/s2]
      real tex_hor(2,nzcanm+1)      ! Explicit component of temperature flux for horizontal surfaces [m/s*K]
      real humex_hor(2,nzcanm+1)    ! Explicit component of humidity      

      real uim_hor(2,nzcanm+1)      ! Implicit component of u-velocity flux for horizontal surfaces [m/s]  
      real vim_hor(2,nzcanm+1)      ! Implicit component of v-velocity flux for horizontal surfaces [m/s]
      real eim_hor(2,nzcanm+1)      ! Implicit component of tke flux for horizontal surfaces [m2/s2]
      real tim_hor(2,nzcanm+1)      ! Implicit component of temperature flux for horizontal surfaces [K]
      
      real uex_ver(4,nzcanm)        ! Explicit component of u-velocity flux for vertical surfaces [m/s*m/s]
      real vex_ver(4,nzcanm)        ! Explicit component of v-velocity flux for vertical surfaces [m/s*m/s]
      real eex_ver(4,nzcanm)        ! Explicit component of tke flux for vertical surfaces [m/s*m2/s2]
      real tex_ver(4,nzcanm)        ! Explicit component of temperature flux for vertical surfaces [m/s*K]
      real humex_ver(4,nzcanm)      ! Explicit component of humidity for vertical surfaces      

      real uim_ver(4,nzcanm)        ! Implicit component of u-velocity flux for vertical surfaces [m/s]
      real vim_ver(4,nzcanm)        ! Implicit component of v-velocity flux for vertical surfaces [m/s]
      real eim_ver(4,nzcanm)        ! Implicit component of tke flux for vertical surfaces [m2/s2]
      real tim_ver(4,nzcanm)        ! Implicit component of temperature flux for vertical surfaces [K]
      
      real turb_hor(2,nzcanm+1)     !sensible flux due to horizontal surfaces [W/m2]   
      real tot_hor(2,nzcanm+1)      !total flux due to horizontal surfaces [W/m2]  
      real turb_ver(4,nzcanm,nzcanm)!sensible flux due to vertical surfaces [W/m2]
      real tot_ver(4,nzcanm,nzcanm) !total flux due to vertical surfaces [W/m2]


!                            Mesoscale fluxes

      real uex(nzm)     ! Explicit component of the momentum sources or sinks in the X-direction
      real vex(nzm)     ! Explicit component of the momentum sources or sinks in the Y-direction
      real tex(nzm)     ! Explicit component of the heat sources or sinks
      real humex(nzm)   ! Explicit component of humidity
      real eex(nzm)     ! Explicit component of the TKE sources or sinks
      real uim(nzm)     ! Implicit component of the momentum sources or sinks in the X-direction
      real vim(nzm)     ! Implicit component of the momentum sources or sinks in the Y-direction
      real tim(nzm)     ! Implicit component of the heat sources or sinks
      real eim(nzm)     ! Implicit component of the TKE sources or sinks
      
      real source_tot(nzm)                !total horitontal impact of pt [W/Kg]
      real source_sens(nzm)               !sensible horizontal impact of pt [W/Kg] 

      
      real sf(nzm+1)    ! Surface of air at the "mesoscale grid" cells taking into account the buildings [m2]
      real vl(nzm)      ! Volume of air at the "mesoscale grid" cells taking into account the buildings [m3]



!                            Building variables

      real bw                        ! Width of the building [m]
      real bl                        ! Length of the building [m] 
      integer hrof                      ! Roof hight index
      real tbwal(4,nwalm,nzcanm)     ! Temperature of the building walls [K]
      real tbwin(4,nzcanm)           ! Temperature of the building windows [K]
      real tblev(nzcanm)             ! Temperatures inside a building [K]
      real shumblev(nzcanm)          ! Specific humidities inside a building
      real tbflo(nflom,nzcanm-1)     ! Temperature of the building floors [K]
      real tbgrd(ngrdm)              ! Temperature of the building ground [K]
      real tbrof(nrofm)              ! Temperature of the building roof [K]
      real dirwal(4)                 ! Wall directions for a given building orientation [°]
      
      real hsbout(nzcanm)		!sensible heat emitted outside the room [W]
      real hsbeff(nzcanm)
      real hsbvent(nzcanm)		!sensible heat generated by natural ventilation [W]
      real hlbout(nzcanm)		!latent heat emitted outside the room [W]
      real hsbeqocc(nzcanm)		!sensible heat generated by equipments and occupants [W]
      real hlbeqocc(nzcanm)		!latent heat generated by occupants [W]
      real hlbvent(nzcanm)		!latent heat generated by natural ventilation [W] 
      real hsbcond(nzcanm)		!sensible heat generated by wall conduction [W]
      real hsblev(nzcanm)		!sensible heat flux generated inside the room [W]
      real hlblev(nzcanm)		!latent heat flux generatd inside the room [W] 

	real sum_in
!---------------------------------------------------------------

! Define canyon and building parameters
! -------------------------------------

       dircan(1)=diror
       dircan(2)=diror+pi/2
       lencan(1)=lenor
       lencan(2)=lenor
       wcan(1)=swor_sn
       wcan(2)=swor_we
       wbui(1)=bwor_sn
       wbui(2)=bwor_we
 
      ibui=0
      do izcan=1,nzcan+1		   
        if(ss(izcan).gt.0) then		! Number of buildings with 
           ibui=ibui+1		        ! the corr. levels 
           nlev(ibui)=zcan(izcan)/dzcan
	   nbui=ibui
	end if	  
      end do  !izcan

      !View factors calculation
      
       call view_factors(nzcan,2,wcan,zcan,lencan,       
     &                   fww,fwg,fgw,fsw,fsg)

       
!Calculation of the fluxes induced by buildings
!----------------------------------------------

!!    do ior=1,nor
!!     do ibui=1,nbui
!!    ...
!!      end do !ibui
!!    end do !ior

!Calculate the modified radiation and the streets fluxes 
!-------------------------------------------------------

      do ican=1,2 ! Start the cycle over the canyons
         
       ! Calculation of the mesoscale variables at urban level
	
!!     if(swini.eq.1) then 

        call interpol(nz,nzcan,z,zcan,v1,v1can1d)
        call interpol(nz,nzcan,z,zcan,v2,v2can1d)
        call interpol(nz,nzcan,z,zcan,pt,ptcan1d)
        call interpol(nz,nzcan,z,zcan,pt0,pt0can1d)
        call interpol(nz,nzcan,z,zcan,pr0,prcan1d)
        call interpol(nz,nzcan,z,zcan,rho,rhocan1d)	      
        call interpol(nz,nzcan,z,zcan,hum,humcan1d)

        do izcan=1,nzcan

         v1can(izcan,ican)=v1can1d(izcan)
	 v2can(izcan,ican)=v2can1d(izcan)
	 ptcan(izcan,ican)=ptcan1d(izcan)
	 pt0can(izcan,ican)=pt0can1d(izcan)
	 prcan(izcan,ican)=prcan1d(izcan)
         rhocan(izcan,ican)=rhocan1d(izcan)
	 humcan(izcan,ican)=humcan1d(izcan)
	end do ! izcan

!!     else	

        ! call canopy_model
      
!!     end if

       ! calculation of the modified radiation
  
         do izcan=1,nzcan
         do jzcan=1,nzcan
          fww1d(izcan,jzcan)=fww(ican,izcan,jzcan)
         end do !izcan
         end do !jzcan

         do izcan=1,nzcan               
          fwg1d(izcan)=fwg(ican,izcan)
   	  fgw1d(izcan)=fgw(ican,izcan)
	  fsw1d(izcan)=fsw(ican,izcan)
         end do !izcan

          fsg1d=fsg(ican)
	 
         do istr=1,nstr
          tstr1d(istr)=tstr(ican,istr)    !time n
         end do !istr
     
	 ! Mean wall temperatures calculation for radiation routine
      
         do ivw=1,2
         do izcan=1,nzcan        
          tmwal(ivw,izcan)=0.
          tmwin(ivw,izcan)=0.
         end do !izcan
         end do !ivw      

	 if(ican.eq.1) then  !Test to fix the canyon

	  do izcan=1,nzcan
	   
	   irat=0
	   do ibui=1,nbui
	    if (izcan.le.nlev(ibui)) then
	     irat=irat+1
	     tmwal(1,izcan)=tmwal(1,izcan)+
     &                           twal(3,izcan,ibui,nwal)**4
	     tmwal(2,izcan)=tmwal(2,izcan)+
     &	                         twal(4,izcan,ibui,nwal)**4
	     tmwin(1,izcan)=tmwin(1,izcan)+
     &                           twin(3,izcan,ibui)**4
	     tmwin(2,izcan)=tmwin(2,izcan)+
     &	                         twin(4,izcan,ibui)**4
	  
	    end if
	   end do !ibui

	   nrat=irat
	   if(nrat.eq.0) nrat=1
	   
	   tmwal(1,izcan)=(tmwal(1,izcan)/nrat)**(1/4.)
	   tmwal(2,izcan)=(tmwal(2,izcan)/nrat)**(1/4.)
	   tmwin(1,izcan)=(tmwin(1,izcan)/nrat)**(1/4.)
	   tmwin(2,izcan)=(tmwin(2,izcan)/nrat)**(1/4.)
	  
	  end do !izcan
		

	 else
	 	
	  do izcan=1,nzcan
	  
	   
	   irat=0
	   do ibui=1,nbui
	    if (izcan.le.nlev(ibui)) then
	     irat=irat+1
	     tmwal(1,izcan)=tmwal(1,izcan)+
     &                           twal(1,izcan,ibui,nwal)**4
	     tmwal(2,izcan)=tmwal(2,izcan)+
     &	                         twal(2,izcan,ibui,nwal)**4
	     tmwin(1,izcan)=tmwin(1,izcan)+
     &                           twin(1,izcan,ibui)**4
	     tmwin(2,izcan)=tmwin(2,izcan)+
     &	                         twin(2,izcan,ibui)**4
	    end if
	   end do !ibui

	   nrat=irat
	   if(nrat.eq.0) nrat=1

	   tmwal(1,izcan)=(tmwal(1,izcan)/nrat)**(1/4.)
	   tmwal(2,izcan)=(tmwal(2,izcan)/nrat)**(1/4.)
	   tmwin(1,izcan)=(tmwin(1,izcan)/nrat)**(1/4.)
	   tmwin(2,izcan)=(tmwin(2,izcan)/nrat)**(1/4.)

	  end do !izcan
	 	 
	 end if !ican
	
         call modif_rad(nzcan,zr,deltar,ah,dircan(ican),wcan(ican),
     &                 ss,rs,zcan,sigma,emstr,emwal,
     &                 fww1d,fwg1d,fgw1d,fsw1d,fsg1d,
     &                 nstr,nwal,pb,rl,tstr1d(nstr),tmwal,tmwin,
     &                 albstr,albwal,albwin,pwin,emwin,                      !input
     &                 rswal1d,rsstr1d,rlstr1d,rlwal1d,rswal1d_dir,
     &                 angle1d_in)                                             !output	


	do ivw=1,2
         angle_in(ican,ivw)=angle1d_in(ivw)
        end do
		
        do izcan=1,nzcan
        do ivw=1,2
         rswal(ican,ivw,izcan)=rswal1d(ivw,izcan)
         rswal_dir(ican,ivw,izcan)=rswal1d_dir(ivw,izcan)
	 rlwal(ican,ivw,izcan)=rlwal1d(ivw,izcan)
        end do !ivw
        end do !izcan       
       	
	rsstr(ican)=rsstr1d
        rlstr(ican)=rlstr1d
	

      ! calcultion of the street temperature at time n+1 
 
        hrstr(ican)=rad_budget(albstr,rsstr1d,emstr,rlstr1d,sigma,  ! radiative flux at the street 
     &                         tstr1d(nstr))

	call urbsurflux(1,2,v1can1d(1),v2can1d(1),tstr1d(nstr),
     &                  ptcan1d(1),prcan1d(1),rair,p0,
     &                  pt0can1d(1),dzcan,z0str,grav,vk,           ! fluxes at the street surface
     &                  rhocan1d(1),cp,dircan(ican),
     &                  uex_str(ican),vex_str(ican),tex_str(ican),
     &                  eex_str(ican),uim_str(ican),vim_str(ican),
     &                  tim_str(ican),eim_str(ican))    
     
      
        hsstr(ican)=-rhocan1d(1)*cp*tex_str(ican)
      
	htot(1)=0.
        htot(2)=hrstr(ican)+hsstr(ican)                              ! total heat flux at the street 
        do istr=1,nstr
          tstr1d(istr)=tstr(ican,istr)                               ! time n street temp.
        end do !istr

	swwall=1
        call wall (swwall,nstr,dt,dzstr,kstr,csstr,htot,tstr1d)

	do istr=1,nstr
         tstr(ican,istr)=tstr1d(istr)                               ! time n+1 street temp.
        end do !istr
		
      end do !ican ! End of cycle over the canyons            

      tmstr=0.
      do ican=1,2
         tmstr=tmstr+tstr(ican,nstr)/2                           ! mean street tempetatute
      end do
	
      tg=tg+landuse*tmstr        ! Mean ground temperature (rural+urban)

      emg=emg+landuse*emstr      ! Mean ground emissivity (rural+urban) 	

! Calculation of the building fluxes
! ----------------------------------

      do ibui=1,nbui

       ! Set up the variables 
          
	  bw=wbui(1)
	  bl=wbui(2)

          angleb_in(1)=angle_in(2,1)
          angleb_in(2)=angle_in(2,2)
          angleb_in(3)=angle_in(1,1)
          angleb_in(4)=angle_in(1,2) 
	 
       do izcan=1,nzcan
	 rsbwal(1,izcan)=rswal(2,1,izcan)    !W
	 rsbwal(2,izcan)=rswal(2,2,izcan)    !E
	 rsbwal(3,izcan)=rswal(1,1,izcan)    !S
	 rsbwal(4,izcan)=rswal(1,2,izcan)    !N

	 rsbwal_dir(1,izcan)=rswal_dir(2,1,izcan)    !W
	 rsbwal_dir(2,izcan)=rswal_dir(2,2,izcan)    !E
	 rsbwal_dir(3,izcan)=rswal_dir(1,1,izcan)    !S
	 rsbwal_dir(4,izcan)=rswal_dir(1,2,izcan)    !N
	 
	 rlbwal(1,izcan)=rlwal(2,1,izcan)    !W
	 rlbwal(2,izcan)=rlwal(2,2,izcan)    !E
	 rlbwal(3,izcan)=rlwal(1,1,izcan)    !S
	 rlbwal(4,izcan)=rlwal(1,2,izcan)    !N

	 
	 do iwal=1,nwal
	 do ivw=1,4
	  tbwal(ivw,iwal,izcan)=twal(ivw,izcan,ibui,iwal)  !Time n temperature for walls
	 end do !ivw
	 end do !iwal
	 
	 do ivw=1,4
	  tbwin(ivw,izcan)=twin(ivw,izcan,ibui)    !Time n window temperature
         end do 
	 
	 tblev(izcan)=tlev(izcan,ibui)                                         !time n level temperature
	 shumblev(izcan)=shumlev(izcan,ibui)                                   !time n specific humidity
	 
	 hsbout(izcan)=hsout(izcan,ibui)
	 hsbeff(izcan)=hseff(izcan,ibui)
	 hlbout(izcan)=hlout(izcan,ibui)
	 hsbeqocc(izcan)=hseqocc(izcan,ibui)
	 hlbeqocc(izcan)=hleqocc(izcan,ibui)
	 hsbvent(izcan)=hsvent(izcan,ibui)                                      !time n building fluxes 
	 hlbvent(izcan)=hlvent(izcan,ibui)
	 hsbcond(izcan)=hscond(izcan,ibui)
	 hsblev(izcan)=hslev(izcan,ibui)
	 hlblev(izcan)=hllev(izcan,ibui)
	end do !izcan
	
        do izcan=1,nzcan-1
        do iflo=1,nflo
	  tbflo(iflo,izcan)=tflo(izcan,ibui,iflo)                              !time n floor temperature  
	end do !iflo
	end do !izcan
	 
	do igrd=1,ngrd
	 tbgrd(igrd)=tgrd(ibui,igrd)                                            !ground temperature at time n
	end do !igrd
	
	do irof=1,nrof
	 tbrof(irof)=trof(ibui,irof)                                           !roof temperature at time n
	end do !irof 
       
        dirwal(1)=dircan(2)    !W
	dirwal(2)=dircan(2)    !E                                                !wall orientations   
	dirwal(3)=dircan(1)    !S
	dirwal(4)=dircan(1)    !N
	
	do izcan=1,nlev(ibui)
        do ivw=1,4

	 call urbsurflux(2,2,v1can1d(izcan),v2can1d(izcan),
     &                   tbwal(ivw,nwal,izcan),ptcan1d(izcan),
     &                   prcan1d(izcan),rair,p0,pt0can1d(izcan),dzcan,                   ! fluxes at the vertical walls
     &                   z0wal,grav,vk,rhocan1d(izcan),cp,dirwal(ivw),
     &                   uex_wal1d(ivw,izcan),vex_wal1d(ivw,izcan),
     &                   tex_wal1d(ivw,izcan),eex_wal1d(ivw,izcan),
     &                   uim_wal1d(ivw,izcan),vim_wal1d(ivw,izcan),
     &                   tim_wal1d(ivw,izcan),eim_wal1d(ivw,izcan))

         call urbsurflux(2,1,v1can1d(izcan),v2can1d(izcan),
     &                   tbwin(ivw,izcan),ptcan1d(izcan),
     &                   prcan1d(izcan),rair,p0,pt0can1d(izcan),dzcan,                   ! fluxes at the windows
     &                   z0win,grav,vk,rhocan1d(izcan),cp,dirwal(ivw),
     &                   uex_win1d(ivw,izcan),vex_win1d(ivw,izcan),
     &                   tex_win1d(ivw,izcan),eex_win1d(ivw,izcan),
     &                   uim_win1d(ivw,izcan),vim_win1d(ivw,izcan),
     &                   tim_win1d(ivw,izcan),eim_win1d(ivw,izcan)) 
	     
         hswalout(ivw,izcan)=-rhocan1d(izcan)*cp*tex_wal1d(ivw,izcan)                   ! outdoor sensible flux at the wall
         hswinout(ivw,izcan)=-rhocan1d(izcan)*cp*tex_win1d(ivw,izcan)                   ! outdoor sensible flux at the window

	
	end do !izcan
        end do !ivw
      
       	hrof=nlev(ibui)+1                                                              ! Set the roof hight index


        call urbsurflux(1,2,v1can1d(hrof),v2can1d(hrof),
     &                  tbrof(nrof),ptcan1d(hrof),prcan1d(hrof),
     &                  rair,p0,pt0can1d(hrof),dzcan,z0rof,                            ! fluxes at the roof
     &                  grav,vk,rhocan1d(hrof),cp,diror,
     &                  uex_rof(hrof),vex_rof(hrof),
     &                  tex_rof(hrof),eex_rof(hrof),
     &                  uim_rof(hrof),vim_rof(hrof),
     &                  tim_rof(hrof),eim_rof(hrof))

       hsrof=-rhocan1d(hrof)*cp*tex_rof(hrof)

	do izcan=1,nzcanm
	 tempcan1d(izcan)=ptcan1d(izcan)*(prcan1d(izcan)/p0)**(rair/cp) 
        end do

	call BEM(nlev(ibui),swbui,nhourday,dt,p0,bw,bl,rair,albins,
     &           emins,nwal,nflo,nrof,ngrd,hswalout,hswinout,hsrof, 
     &            latent,p_number,q_number,angleb_in,thickwin,
     &		  sigma,albwal,albwin,emwin,albrof,emrof,rsbwal,
     &		  rsbwal_dir,rlbwal,v1can1d,v2can1d,rhocan1d,
     &            tempcan1d,humcan1d,prcan1d,rs,rl,
     &		  grav,vk,cp,dzwal,cswal,kwal,cswin,dzflo,pwin,
     &		  csflo,kflo,dzgrd,csgrd,kgrd,dzrof,csrof,krof,
     &		  emwal,dzcan,cop,beta,timeon,timeoff,targtemp,
     &            gaptemp,cold_rat,targhum,gaphum,hum_rat,sw_cond,
     &		  tblev,shumblev,tbwal,tbwin,tbflo,tbgrd,tbrof,
     &		  hsbout,hlbout,hsbeqocc,hlbeqocc,hsbvent,hlbvent,
     &		  hsbcond,hsblev,hlblev,hsbeff)

	   
        do izcan=1,nzcan
	 do iwal=1,nwal
	  twal(1,izcan,ibui,iwal)=tbwal(1,iwal,izcan)  !W
	  twal(2,izcan,ibui,iwal)=tbwal(2,iwal,izcan)  !E         time n+1 temp for walls
	  twal(3,izcan,ibui,iwal)=tbwal(3,iwal,izcan)  !S
	  twal(4,izcan,ibui,iwal)=tbwal(4,iwal,izcan)  !N 
	 end do !iwal
	
	 
	 twin(1,izcan,ibui)=tbwin(1,izcan)    !W
	 twin(2,izcan,ibui)=tbwin(2,izcan)    !E            time n+1 temp for windows   
	 twin(3,izcan,ibui)=tbwin(3,izcan)    !S
	 twin(4,izcan,ibui)=tbwin(4,izcan)    !N
	 
	 tlev(izcan,ibui)=tblev(izcan)                       !time n+1 level temperature
	 shumlev(izcan,ibui)=shumblev(izcan)                 !time n+1 specific humidity
	 
	 hsout(izcan,ibui)=hsbout(izcan)
	 hseff(izcan,ibui)=hsbeff(izcan)
	 hlout(izcan,ibui)=hlbout(izcan)
	 hseqocc(izcan,ibui)=hsbeqocc(izcan)
	 hleqocc(izcan,ibui)=hlbeqocc(izcan)
	 hsvent(izcan,ibui)=hsbvent(izcan)                   !time n+1 building fluxes 
	 hlvent(izcan,ibui)=hlbvent(izcan)
	 hscond(izcan,ibui)=hsbcond(izcan)
	 hslev(izcan,ibui)=hsblev(izcan)
	 hllev(izcan,ibui)=hlblev(izcan)        
	end do !izcan 

       	do izcan=1,nzcan-1
	do iflo=1,nflo
	 tflo(izcan,ibui,iflo)=tbflo(iflo,izcan)            !time n+1 floor temperature  
	end do !iflo
	end do !izcan
	
	
	do igrd=1,ngrd
	 tgrd(ibui,igrd)=tbgrd(igrd)                          !ground temperature at time n+1
	end do !igrd
	
	do irof=1,nrof
	 trof(ibui,irof)=tbrof(irof)                          !roof temperature at time n+1
	end do !irof

	do ivw=1,4
	do izcan=1,nzcan
	 uex_wal(ivw,ibui,izcan)=uex_wal1d(ivw,izcan)
	 vex_wal(ivw,ibui,izcan)=vex_wal1d(ivw,izcan)
	 tex_wal(ivw,ibui,izcan)=tex_wal1d(ivw,izcan)
	 eex_wal(ivw,ibui,izcan)=eex_wal1d(ivw,izcan)         !set up the wall fluxes
	 uim_wal(ivw,ibui,izcan)=uim_wal1d(ivw,izcan)
	 vim_wal(ivw,ibui,izcan)=vim_wal1d(ivw,izcan)
	 tim_wal(ivw,ibui,izcan)=tim_wal1d(ivw,izcan)
	 eim_wal(ivw,ibui,izcan)=eim_wal1d(ivw,izcan)
	 
	 uex_win(ivw,ibui,izcan)=uex_win1d(ivw,izcan)
	 vex_win(ivw,ibui,izcan)=vex_win1d(ivw,izcan)
	 tex_win(ivw,ibui,izcan)=tex_win1d(ivw,izcan)
	 eex_win(ivw,ibui,izcan)=eex_win1d(ivw,izcan)         !set up the window fluxes
	 uim_win(ivw,ibui,izcan)=uim_win1d(ivw,izcan)
	 vim_win(ivw,ibui,izcan)=vim_win1d(ivw,izcan)
	 tim_win(ivw,ibui,izcan)=tim_win1d(ivw,izcan)
	 eim_win(ivw,ibui,izcan)=eim_win1d(ivw,izcan)
	end do !izcan
	end do !ivw

      end do !ibui
	
! Averadge the fluxes on the mesoscale grid
!------------------------------------------

        call horver_flux(nzcan,nbui,nlev,pwin,uex_str,vex_str,
     &                   hsout,hsvent,rhocan,cp,dzcan,wbui,
     &                   eex_str,tex_str,uim_str,vim_str,eim_str,
     &                   tim_str,uex_rof,vex_rof,tex_rof,eex_rof,
     &                   uim_rof,vim_rof,tim_rof,eim_rof,
     &                   uex_wal,vex_wal,tex_wal,eex_wal,uim_wal,
     &                   vim_wal,tim_wal,eim_wal,uex_win,vex_win,
     &                   tex_win,eex_win,uim_win,vim_win,tim_win,
     &                   eim_win,uex_hor,vex_hor,eex_hor,tex_hor,
     &                   uim_hor,vim_hor,eim_hor,tim_hor,
     &                   uex_ver,vex_ver,eex_ver,tex_ver,
     &                   uim_ver,vim_ver,eim_ver,tim_ver,
     &                   latent,hlout,hlvent,humex_hor,humex_ver,
     &                   cond_syst,iy,ix,ss,sum_trof,sum_tot,
     &                   sum_bui,nhourday,timepr,time,
     &                   turb_hor,turb_ver,tot_hor,tot_ver)

	
     	call urban_meso(nz,nzcan,z,dz,zcan,pb,ss,wcan,wbui,uex_hor,
     &                  humex_hor,humex_ver,
     &                  vex_hor,eex_hor,tex_hor,uim_hor,vim_hor,
     &                  eim_hor,tim_hor,uex_ver,vex_ver,eex_ver,
     &                  tex_ver,uim_ver,vim_ver,eim_ver,tim_ver,
     &                  uim,vim,tim,eim,uex,vex,tex,eex,sf,vl,
     &                  turb_hor,turb_ver,tot_hor,tot_ver,
     &                  humex,source_tot,source_sens)
      
      
      
      do iz=1,nz 
            srim_v1(iz)=srim_v1(iz)+landuse*uim(iz)
            srim_v2(iz)=srim_v2(iz)+landuse*vim(iz)
            srim_pt(iz)=srim_pt(iz)+landuse*tim(iz)
            srim_tke(iz)=srim_tke(iz)+landuse*eim(iz)
            
	    srex_v1(iz)=srex_v1(iz)+landuse*uex(iz)
            srex_v2(iz)=srex_v2(iz)+landuse*vex(iz)
            srex_pt(iz)=srex_pt(iz)+landuse*tex(iz)
            srex_tke(iz)=srex_tke(iz)+landuse*eex(iz)
            srex_hum(iz)=srex_hum(iz)+landuse*humex(iz)
	    
	    srex_tot(iz)=srex_tot(iz)+landuse*source_tot(iz)
	    srex_sens(iz)=srex_sens(iz)+landuse*source_sens(iz)
      end do ! iz
              
! Compute the length scales
! -------------------------

      call interp_length(nz,z,2,nzcan,zcan,ss,wcan,wbui,
     &                   dlg_u,dl_u)
     
      do iz=1,nz
       dlg(iz)=dlg(iz)+dlg_u(iz)*landuse
      end do
      
      do iz=1,nz
       if(landuse.ne.0.) then
	  dl_u(iz)=dl_u(iz)/landuse
        end if 
       end do 
           
	    
!--------------------------------------------------------------------
      return
      end ! subroutine bep

! ===6================================================================72
! ===6================================================================72  


      subroutine interpol(nz,nzcan,z,zcan,c,ccan)

! ----------------------------------------------------------------------
!  This routine interpolate parameters from the "mesoscale grid" to
!  the "urban grid".
!  See p300 Appendix B.1 of the BLM paper.
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'
      include 'bep.h'
      
! Input:
! ------

! Data relative to the "mesoscale grid"

      integer nz            ! Number of levels
      real z(nzm+1)          ! Altitude of the cell interface
      real c(nzm)            ! Parameter which has to be interpolated

! Data relative to the "urban grid"
      
      integer nzcan           ! Number of levels
      real zcan(nzcanm+1)     ! Height of the urban grid levels (face)


! Output
! ------

      real ccan(nzcanm)        ! Interpolated paramters in the "urban grid"
       
! Local:
! ------
      
      integer izcan,iz
      real ctot,dz
! ----------------------------------------------------------------------


       do izcan=1,nzcan
        ctot=0.
        do iz=1,nz
         dz=max(min(z(iz+1),zcan(izcan+1))-max(z(iz),zcan(izcan)),0.)
         ctot=ctot+c(iz)*dz
        enddo
        ccan(izcan)=ctot/(zcan(izcan+1)-zcan(izcan))
       enddo
       

       return
       end !subroutine interpol
         
! ===6=8===============================================================72       
! ===6=8===============================================================72
      
      subroutine view_factors(nzcan,ncan,wcan,zcan,lencan,       
     &                        fww,fwg,fgw,fsw,fsg) 
     
! -----------------------------------------------------------------------
!     This routine calculates the view factors
!------------------------------------------------------------------------

      implicit none

      include 'dim.h'
      include 'bep.h'

!-----------------------------------------------------------------

! Input
! -----

      integer nzcan            ! Number of levels in the urban grid
      integer ncan             ! Number of canyons 
      real wcan(2)             ! Width of the canyons [m]
      real zcan(nzcanm+1)      ! Height of the urban grid levels [m]
      real lencan(2)           ! Canyons length [m]

!Output
!------

!   fww,fwg,fgw,fsw,fsg are the view factors used to compute the long wave
!   and the short wave radation. They are the part of radiation from a surface
!   or from the sky to another surface.

      
      real fww(2,nzcanm,nzcanm)   ! view factor from wall to wall 
      real fwg(2,nzcanm)          ! view factor from wall to ground 
      real fgw(2,nzcanm)          ! view factor from ground to wall 
      real fsw(2,nzcanm)          ! view factor from sky to wall 
      real fsg(2)                 ! view factor from sky to ground

!Local
!-----

      integer jz,iz
      integer ican
      real hut
      real f1,f2,f12,f23,f123,ftot
      real fprl,fnrm
      real a1,a2,a3,a4,a12,a23,a123

!----------------------------------------------------------------
        
      
!Initialisation
!----------------
      
      do ican=1,2
      do iz=1,nzcanm
      do jz=1,nzcanm
       fww(ican,iz,jz)=0.
      end do
      end do
      end do        

      do ican=1,2
      do iz=1,nzcanm
       fwg(ican,iz)=0.
       fgw(ican,iz)=0.
       fsw(ican,iz)=0.
      end do
      end do
      
      do ican=1,2
       fsg(ican)=0.
      end do
            
      hut=zcan(nzcan+1)
        
	
      do ican=1,ncan
       do jz=1,nzcan      
      
! radiation from wall to wall
       
         do iz=1,nzcan

           f123=fprl(lencan(ican),abs(zcan(jz+1)-zcan(iz  )),wcan(ican))
           f23 =fprl(lencan(ican),abs(zcan(jz+1)-zcan(iz+1)),wcan(ican))
           f12 =fprl(lencan(ican),abs(zcan(jz  )-zcan(iz  )),wcan(ican))
           f2  =fprl(lencan(ican),abs(zcan(jz  )-zcan(iz+1)),wcan(ican))
       
           a123=lencan(ican)*(abs(zcan(jz+1)-zcan(iz  )))
           a12 =lencan(ican)*(abs(zcan(jz  )-zcan(iz  )))
           a23 =lencan(ican)*(abs(zcan(jz+1)-zcan(iz+1)))
           a1  =lencan(ican)*(abs(zcan(iz+1)-zcan(iz  )))
           a2  =lencan(ican)*(abs(zcan(jz  )-zcan(iz+1)))
           a3  =lencan(ican)*(abs(zcan(jz+1)-zcan(jz  )))
       
           ftot=0.5*(a123*f123-a23*f23-a12*f12+a2*f2)/a1
           
           fww(ican,iz,jz)=ftot*a1/a3

         end do !iz
	
! radiation from ground to wall
       
         f12=fnrm(zcan(jz+1),lencan(ican),wcan(ican))
         f1 =fnrm(zcan(jz)  ,lencan(ican),wcan(ican))
       
         a1 = wcan(ican)*lencan(ican)
         
         a12= wcan(ican)*lencan(ican)
       
         a4=(zcan(jz+1)-zcan(jz))*lencan(ican)
       
         ftot=(a12*f12-a12*f1)/a1
                    
         fgw(ican,jz)=ftot*a1/a4
     
!  radiation from sky to wall
     
         f12=fnrm(hut-zcan(jz)  ,lencan(ican),wcan(ican))
         f1 =fnrm(hut-zcan(jz+1),lencan(ican),wcan(ican))
       
         a1 = wcan(ican)*lencan(ican)
       
         a12= wcan(ican)*lencan(ican)
              
         a4 = (zcan(jz+1)-zcan(jz))*lencan(ican)
       
         ftot=(a12*f12-a12*f1)/a1
        
         fsw(ican,jz)=ftot*a1/a4       
       
      end do !jz

      do iz=1,nzcan

! radiation from wall to ground
      
         f12=fnrm(wcan(ican),lencan(ican),zcan(iz+1))
         f1 =fnrm(wcan(ican),lencan(ican),zcan(iz  ))
         
         a1= (zcan(iz+1)-zcan(iz) )*lencan(ican)
       
         a2 = zcan(iz)*lencan(ican)
         a12= zcan(iz+1)*lencan(ican)
         a4 = wcan(ican)*lencan(ican)

         ftot=(a12*f12-a2*f1)/a1        
                    
         fwg(ican,iz)=ftot*a1/a4
        
       end do !iz

! radiation from sky to ground
     
       fsg(ican)=fprl(lencan(ican),wcan(ican),hut)
      
      end do !ican
      
      return
      end !subroutine view_factors

! ===6=8===============================================================72
! ===6=8===============================================================72


      real function fprl(a,b,c)

      implicit none


            
      real a,b,c
      real x,y
      real pi
      parameter (pi=3.1415926535897932384626433832795) 

      x=a/c
      y=b/c
      
      if(a.eq.0.or.b.eq.0.)then
       fprl=0.
      else
       fprl=log( ( (1.+x**2)*(1.+y**2)/(1.+x**2+y**2) )**.5)+  
     &      y*((1.+x**2)**.5)*atan(y/((1.+x**2)**.5))+            
     &      x*((1.+y**2)**.5)*atan(x/((1.+y**2)**.5))-            
     &      y*atan(y)-x*atan(x)
       fprl=fprl*2./(pi*x*y)
      endif
      
      return
      end !function fprl

! ===6=8===============================================================72     
! ===6=8===============================================================72

      real function fnrm(a,b,c)

      implicit none


      real a,b,c
      real x,y,z,a1,a2,a3,a4,a5,a6
      real pi
      parameter (pi=3.1415926535897932384626433832795) 
      
      
      x=a/b
      y=c/b
      z=x**2+y**2
      
      if(y.eq.0.or.x.eq.0)then
       fnrm=0.
      else
       a1=log( (1.+x*x)*(1.+y*y)/(1.+z) )
       a2=y*y*log(y*y*(1.+z)/z/(1.+y*y) )
       a3=x*x*log(x*x*(1.+z)/z/(1.+x*x) )
       a4=y*atan(1./y)
       a5=x*atan(1./x)
       a6=sqrt(z)*atan(1./sqrt(z))
       fnrm=0.25*(a1+a2+a3)+a4+a5-a6
       fnrm=fnrm/(pi*y)
      endif
      
      return
      end !function fnrm
  
! ===6=8===============================================================72         
! ===6=8===============================================================72
     
       subroutine modif_rad(nzcan,zr,deltar,ah,dircan,wcan,ss,rs,
     &                      zcan,sigma,emstr,emwal,fww,fwg,fgw,fsw,fsg,
     &                      nstr,nwal,pb,rl,tstr,twal,twin,
     &                      albstr,albwal,albwin,pwin,emwin,               !input
     &                      rswal,rsstr,rlstr,rlwal,rswal_dir,angle_in)    !output


!------------------------------------------------------------------
!This routine computes the modific ation of the radiation due to
!the presence of buildings along a street canyon.
!-----------------------------------------------------------------

	implicit none
	include 'dim.h'
	include 'bep.h'


!Input
!-----
      integer nzcan             ! Number of vertical layers defined in the urban grid
      real zr                   ! Zenith angle
      real deltar               ! Declination of the sun
      real ah                   ! Hour angle (it should come from the radiation routine)
      real dircan               ! canyon directions for the current urban class
      real wcan                 ! Canyon width of the current urban class
      real ss(nzcanm+1)         ! Probability to have a building with height h
      real rs                   ! solar radiation
      real zcan(nzcanm+1)       ! Height of the urban grid levels
      real sigma
      real emstr                ! Emissivity of street for the current urban class
      real emwal                ! Emissivity of wall for the current urban class
      real emwin                ! Emissivity of the window
      real fww(nzcanm,nzcanm)          ! from wall to wall
      real fwg(nzcanm)                 ! from wall to ground
      real fgw(nzcanm)                 ! from ground to wall
      real fsw(nzcanm)                 ! from sky to wall
      real fsg                         ! from sky to ground
      integer nstr                     ! Number of layers in the ground   
      integer nwal                     ! Number of layers in the walls
      real pb(nzcanm+1)                ! Probability to have a building with an height equal
      real rl                          ! Downward flux of the longwave radiation
      real tstr                        ! Temperature at the external layer of the ground [K]
      real twal(2,nzcanm)              ! Temperature in each layer of the wall [K]
      real twin(2,nzcanm)              ! Temperature of the windows
      real albstr                      ! Albedo of the ground for the current urban class
      real albwal                      ! Albedo of the wall for the current urban class
      real albwin                      ! Albedo of the window for the current urban class
      real pwin                        ! Window proportion

!Output
!------
      real rsstr                        ! Short wave radiation at the canyon
      real rswal(2,nzcanm)              ! Short wave radiation at the walls
      real rswal_dir(2,nzcanm)          ! Direct short wave radiation at the walls
      real rlstr                        ! Long wave radiation at the ground
      real rlwal(2,nzcanm)              ! Long wave radiation at the walls
      real angle_in(2)                  ! Angle of incidence 

!Local
!-----
      real alb_av                       ! Averaged albedo (window and wall)
      integer ivw
      integer izcan  
!--------------------------------------------------------------

	
	call shadow_mas(nzcan,zr,deltar,ah,dircan,wcan,ss,zcan,  
     &                  rs,rswal,rsstr,angle_in)

         do ivw=1,2
         do izcan=1,nzcanm 
          rswal_dir(ivw,izcan)=rswal(ivw,izcan)
         end do
         end do
 
        call  long_rad(sigma,emstr,emwal,fww,fwg,fgw,fsw,fsg,
     &                 nstr,nwal,nzcan,pb,rl,emwin,pwin,twin,
     &                 tstr,twal,rlstr,rlwal)

	alb_av=pwin*albwin+(1-pwin)*albwal
        
       call short_rad(albstr,alb_av,fww,fwg,fgw,nzcan,pb,
     &                rsstr,rswal)
   

! -------------------------------------------------------------------

	return
	end !subroutine modif_rad     
     
! ===6=8===============================================================72         
! ===6=8===============================================================72
      subroutine shadow_mas(nzcan,zr,deltar,ah,dircan,wcan,ss,zcan,  
     &                      rs,rswal,rsstr,angle_in)
        
! ----------------------------------------------------------------------
!         Modification of short wave radiation to take into account
!         the shadow produced by the buildings. The routine takes into
!         account a given canyon direction.
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'
      include 'bep.h'

       
! ----------------------------------------------------------------------
! Input:
! ------

      integer nzcan             ! Number of vertical layers defined in the urban grid
      real ah                   ! Hour angle (it should come from the radiation routine)
      real deltar               ! Declination of the sun
      real dircan               ! canyon directions for the current urban class
      real rs                   ! solar radiation
      real ss(nzcanm+1)         ! Probability to have a building with height h
      real wcan                 ! Canyon width of the current urban class
      real zcan(nzcanm+1)       ! Height of the urban grid levels
      real zr                   ! zenith angle

! ----------------------------------------------------------------------
! Output:
! ------
      real rsstr             ! Short wave radiation at the canyon
      real rswal(2,nzcanm)     ! Short wave radiation at the walls
      real angle_in(2)       !Angle of incidence 

! Local:
! -----
      integer izcan,jzcan
      real aae,aaw,bbb,phix,rd,wsd
      real pi
      parameter (pi=3.1415926535897932384626433832795) 
      
! ----------------------------------------------------------------------

      if(rs.eq.0)then
         
	    rsstr=0.
            do izcan=1,nzcan
               rswal(1,izcan)=0.
               rswal(2,izcan)=0.
            enddo
      
      else            
              
         bbb=asin(cos(deltar)*sin(ah)/sin(zr))
         phix=zr
                 
         
            rsstr=0.
           
            aae=bbb-dircan
            aaw=bbb-dircan+pi
           
            angle_in(2)=aaw
            angle_in(1)=aae            
 
            do izcan=1,nzcan
               rswal(1,izcan)=0.
               rswal(2,izcan)=0.          
              
               do jzcan=1,nzcan           
                  
		  call shade_wall(zcan(izcan),zcan(izcan+1),       
     &                            zcan(jzcan+1),phix,aae,wcan,rd)
                  rswal(1,izcan)=rswal(1,izcan)+rs*rd*ss(jzcan+1)
                  
		  call shade_wall(zcan(izcan),zcan(izcan+1),       
     &                            zcan(jzcan+1),phix,aaw,wcan,rd)
                  rswal(2,izcan)=rswal(2,izcan)+rs*rd*ss(jzcan+1)
               enddo
              
            end do !jzcan
        
            wsd=abs(wcan/sin(aae))

            do jzcan=1,nzcan           
               rd=max(0.,wsd-zcan(jzcan+1)*tan(phix))
	                   
	       rsstr=rsstr+rs*rd*ss(jzcan+1)/wsd
            end do !jzcan

      endif
         
      return
      end !subroutine shadow_mas
      
! ===6=8===============================================================72  
! ===6=8===============================================================72

      subroutine shade_wall(z1,z2,hu,phix,aa,ws,rd)

! ----------------------------------------------------------------------
! This routine computes the effects of a shadow induced by a building of 
! height hu, on a portion of wall between z1 and z2. See equation A10, 
! and correction described below formula A11, and figure A1. Basically rd
! is the ratio between the horizontal surface illuminated and the portion
! of wall. Referring to figure A1, multiplying radiation flux density on 
! a horizontal surface (rs) by x1-x2 we have the radiation energy per 
! unit time. Dividing this by z2-z1, we obtain the radiation flux 
! density reaching the portion of the wall between z2 and z1 
! (everything is assumed in 2D)
! ----------------------------------------------------------------------

      implicit none
      
! Input:
! ------

      real aa                   ! Angle between the sun direction and the face of the wall (A12)
      real hu                   ! Height of the building that generates the shadow
      real phix                 ! Solar zenith angle
      real ws                   ! Width of the street
      real z1                   ! Height of the level z(iz)
      real z2                   ! Height of the level z(iz+1)

! ----------------------------------------------------------------------
! Output:
! ------
      
      real rd                   ! Ratio between (x1-x2)/(z2-z1), see Fig. 1A. 
                                ! Multiplying rd by rs (radiation flux 
                                ! density on a horizontal surface) gives 
                                ! the radiation flux density on the 
                                ! portion of wall between z1 and z2. 

! Local:
! ------
      real x1,x2                ! x1,x2 see Fig. A1.

! ----------------------------------------------------------------------

      x1=min((hu-z1)*tan(phix),max(0.,ws/sin(aa)))
      
      x2=max((hu-z2)*tan(phix),0.)

      rd=max(0.,sin(aa)*(max(0.,x1-x2))/(z2-z1))
     
      return
      end !subroutine shade_wall

! ===6=8===============================================================72     
! ===6=8===============================================================72
      
      subroutine long_rad(sigma,emstr,emwal,fww,fwg,fgw,fsw,fsg,
     &                    nstr,nwal,nzcan,pb,rl,emwin,pwin,twin,
     &                    tstr,twal,rlstr,rlwal)

! ----------------------------------------------------------------------
! This routine computes the effects of the reflections of long-wave 
! radiation in the street canyon by solving the system 
! of 2*nzcan+1 eqn. in 2*nzcan+1
! unkonwn defined in A4, A5 and A6 of the paper (pages 295 and 296).
! The system is solved by solving A X= B,
! with A matrix B vector, and X solution. 
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'
      include 'bep.h'
      
      
! ----------------------------------------------------------------------
! Input:
! -----
      real sigma
      real emstr                         ! Emissivity of street for the current urban class
      real emwal                         ! Emissivity of wall for the current urban class
      real emwin                         ! Emissivity of the window
      real pwin                          ! Window proportion 
      real fww(nzcanm,nzcanm)            ! from wall to wall
      real fwg(nzcanm)                   !  from wall to ground
      real fgw(nzcanm)                   !  from ground to wall
      real fsw(nzcanm)                   !  from sky to wall
      real fsg                           !  from sky to ground
      integer nstr                       ! Number of layers in the ground
      integer nwal                       ! Number of layers in the walls
      integer nzcan                      ! Number of layer in the urban grid
      real pb(nzcanm+1)                  ! Probability to have a building with an height equal
      real rl                            ! Downward flux of the longwave radiation
      real tstr                          ! Temperature at the external layer of the ground [K]
      real twal(2,nzcanm)                ! Temperature in each layer of the wall [K]
      real twin(2,nzcanm)                ! Temperature of the window 
      
! Output:
! ------
      real rlstr                        ! Long wave radiation at the ground
      real rlwal(2,nzcanm)              ! Long wave radiation at the walls


! Local:
! -----
      integer i,j
      real aaa(2*nzcanm+1,2*nzcanm+1)   ! terms of the matrix
      real bbb(2*nzcanm+1)              ! terms of the vector

! ----------------------------------------------------------------------
      
! west wall
	
      do i=1,nzcan
        
         do j=1,nzcan
          aaa(i,j)=0.
         end do
        
         aaa(i,i)=1.        
       
         do j=nzcan+1,2*nzcan
          aaa(i,j)=-(1.-emwal*(1-pwin)-emwin*pwin)*
     &                fww(j-nzcan,i)*pb(j-nzcan+1)
         end do
        
         aaa(i,2*nzcan+1)=-(1.-emstr)*fgw(i)*pb(i+1)

             
        
         bbb(i)=fsw(i)*rl+emstr*fgw(i)*sigma*tstr**4

         do j=1,nzcan
          bbb(i)=bbb(i)+pb(j+1)*sigma*fww(j,i)*    
     &           (emwal*(1-pwin)*twal(2,j)**4+emwin*
     &           pwin*twin(2,j)**4)+                            
     &           fww(j,i)*rl*(1.-pb(j+1))
         
	 end do
       end do !i
       
  
! east wall

      do i=1+nzcan,2*nzcan
        
        do j=1,nzcan
         aaa(i,j)=-(1.-emwal*(1-pwin)-emwin*pwin)*fww(j,i-nzcan)*pb(j+1)
        end do
        
        do j=1+nzcan,2*nzcan
         aaa(i,j)=0.
        end do
        
        aaa(i,i)=1.
        
        aaa(i,2*nzcan+1)=-(1.-emstr)*fgw(i-nzcan)*pb(i-nzcan+1)
        
        bbb(i)=fsw(i-nzcan)*rl+                               
     &         emstr*fgw(i-nzcan)*sigma*tstr**4
       
        do j=1,nzcan
         bbb(i)=bbb(i)+pb(j+1)*sigma*fww(j,i-nzcan)*      
     &           ((1-pwin)*emwal*twal(1,j)**4+pwin*
     &           emwin*twin(1,j)**4)+                                
     &           fww(j,i-nzcan)*rl*(1.-pb(j+1))
         
        end do
       
      end do !i

! street

       do j=1,nzcan
        aaa(2*nzcan+1,j)=-(1.-(emwal*(1-pwin)+emwin*pwin))
     &  *fwg(j)*pb(j+1)
       end do
       
       do j=nzcan+1,2*nzcan
        aaa(2*nzcan+1,j)=-(1.-(emwal*(1-pwin)+emwin*pwin))
     &  *fwg(j-nzcan)*pb(j-nzcan+1)
       end do
       
       aaa(2*nzcan+1,2*nzcan+1)=1.

       bbb(2*nzcan+1)=fsg*rl
	
       do i=1,nzcan

        bbb(2*nzcan+1)=bbb(2*nzcan+1)+sigma*fwg(i)*pb(i+1)*    
     &                 (emwal*(1-pwin)*(twal(1,i)**4+twal(2,i)**4)+
     &                  emwin*pwin*(twin(1,i)**4+twin(2,i)**4))+           
     &                  2.*fwg(i)*(1.-pb(i+1))*rl
      
       end do
       

       call gaussj(aaa,2*nzcan+1,bbb,2*nzcanm+1)

       do i=1,nzcan
        rlwal(1,i)=bbb(i)
       end do
       
       do i=nzcan+1,2*nzcan
        rlwal(2,i-nzcan)=bbb(i)
       end do
       
       rlstr=bbb(2*nzcan+1)

       return
       end !subroutine long_rad
             
! ===6=8===============================================================72
! ===6=8===============================================================72
       subroutine short_rad(albstr,albwal,fww,fwg,fgw,nzcan,pb,
     &                      rsstr,rswal)

! ----------------------------------------------------------------------
! This routine computes the effects of the reflections of short-wave 
! (solar) radiation in the street canyon by solving the system 
! of 2*nzcan+1 eqn. in 2*nzcan+1
! unkonwn defined in A4, A5 and A6 of the paper (pages 295 and 296).
! The system is solved by solving A X= B,
! with A matrix B vector, and X solution. 
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'
      include 'bep.h'
      
! ----------------------------------------------------------------------
! Input:
! -----
      real albstr                        ! Albedo of the ground for the current urban class
      real albwal                        ! Albedo of the wall for the current urban class
      real fww(nzcanm,nzcanm)            ! from wall to wall
      real fwg(nzcanm)                   ! from wall to ground
      real fgw(nzcanm)                   ! from ground to wall                               
      integer nzcan                      ! Number of layer in the urban grid
      real pb(nzcanm+1)                  ! probability to have a building with an height equal


! Output:
! ------
      real rsstr                         ! Short wave radiation at the ground
      real rswal(2,nzcanm)               ! Short wave radiation at the walls


! Local:
! -----
      integer i,j
      real aaa(2*nzcanm+1,2*nzcanm+1)  ! terms of the matrix
      real bbb(2*nzcanm+1)            ! terms of the vector

! ----------------------------------------------------------------------

      
! west wall
       
      do i=1,nzcan
         do j=1,nzcan
            aaa(i,j)=0.
         end do
         
         aaa(i,i)=1.        
         
         do j=nzcan+1,2*nzcan
            aaa(i,j)=-albwal*fww(j-nzcan,i)*pb(j-nzcan+1)
         end do
         
         aaa(i,2*nzcan+1)=-albstr*fgw(i)
         bbb(i)=rswal(1,i)
         
      end do
       
! east wall

      do i=1+nzcan,2*nzcan
         do j=1,nzcan
            aaa(i,j)=-albwal*fww(j,i-nzcan)*pb(j+1)
         end do
         
         do j=1+nzcan,2*nzcan
            aaa(i,j)=0.
         end do
         
        aaa(i,i)=1.
        aaa(i,2*nzcan+1)=-albstr*fgw(i-nzcan)
        bbb(i)=rswal(2,i-nzcan)
        
      end do

! ground

      do j=1,nzcan
         aaa(2*nzcan+1,j)=-albwal*fwg(j)*pb(j+1)
      end do
       
      do j=nzcan+1,2*nzcan
         aaa(2*nzcan+1,j)=-albwal*fwg(j-nzcan)*pb(j-nzcan+1)
      end do
       
      aaa(2*nzcan+1,2*nzcan+1)=1.
      bbb(2*nzcan+1)=rsstr
       
      call gaussj(aaa,2*nzcan+1,bbb,2*nzcanm+1)

      do i=1,nzcan
         rswal(1,i)=bbb(i)
      end do
       
      do i=nzcan+1,2*nzcan
         rswal(2,i-nzcan)=bbb(i) 
      end do
       
      rsstr=bbb(2*nzcan+1)
       
      return
      end !subroutine short_rad
             

! ===6=8===============================================================72
! ===6=8===============================================================72     

	function rad_budget(alb,rs,em,rl,sigma,twal)
	
!-------------------------------------------------------------------
!This function calculates the energy budget for the radiative fluxe
!------------------------------------------------------------------

	real alb	!albedo of the surface
	real rs		!shor wave radiation
	real em		!emissivity of the surface
	real rl 	!lon wave radiation
	real sigma	!parameter (wall is not black body) [W/m2.K4]
	real twal	!wall temperature [K]
	real rad_budget
	
	 rad_budget=(1-alb)*rs+em*rl-em*sigma*twal**4
	
        end

!====6=8==============================================================72 
!====6=8==============================================================72
	subroutine urbsurflux(swsurf,swwin,ua,va,tw,ptout,press,rair,
     &                        p0,pt0,dz,z0,grav,vk,rhoout,cp,dircan,
     &                        uex,vex,tex,eex,uim,vim,tim,eim)
	
	
	implicit none

	
! --------------------------------------------------------------------
! This routine computes the implicit and the explicit fluxe terms
! for a given surface (street, vertical walls, roof and windows).  
! In particular we have implicit and explicit temperature fluxes
! (tex,tim), energy fluxes of tke (eex,eim), horizontal velocities
! fluxes (uex,uim,vex,vim).  	
! --------------------------------------------------------------------

!Input
!-----
	integer swsurf  ! swich for the type of surface (horizontal/vertical)
        integer swwin   ! swich for the type of surface (wall/window)
	real ua		! X-component of horizontal velocity [m/s]
	real va		! Y-component of horizontal velocity [m/s]
	real tw		! external wall boundary temperature [K]
	real ptout	! outdoor air temperature [K]
	real press	! air pressure [Pa]
	real rair	! ideal gas constant [J.kg-1.K-1]
	real p0		! pressure at the see level [Pa]
	real pt0        ! reference potential temperature [K]
	real dz		! vertical grid resolution [m]
        real z0         ! Roughness length [m]
	real grav	! Gravity [m/s2]
        real vk         ! Von Karmann constant
	real rhoout	! air density [kg/m3]
	real cp		! specific heat of air [J/kg.K]
	real dircan     ! direction of the canyon	
!Output
!------
        real uex        ! explicit component flux of u-velocity [m/s*m/s]
        real vex        ! explicit component flux of v-velocity [m/s*m/s] 
        real tex        ! explicit component flux of temperature [K*m/s]
        real eex        ! explicit component flux of tke [m/s*m2/s2]
        real uim        ! implicit component flux of u-velocity [m/s]  
	real vim        ! implicit component flux of u-velocity [m/s]   
	real tim        ! implicit component flux of temperature [K]
	real eim        ! implicit component flux of tke [m2/s2]

!Local
!-----
	real ptw	! external wall boundary potential temperature [K]
	real utot	! Horizontal velocity norm [m/s]
	real uort       ! Orthogonal velocity component [m/s]  
	real hcwal	! heat conduction coefficient of the wall [W/°C.m2]
	real hcwin      ! heat conduction coefficient for the window [W/°C.m2] 
	real zz
	real aa
	real fm		!Parameter inside Louis formulation
	real fh		!Parameter inside Louis formulation
        real ric	!Bulk Richardson number
	real fbuw
        real fbpt
	real ustar
	real tstar
	real c
	real b,cm,ch,rr
        parameter(b=9.4,cm=7.4,ch=5.3,rr=0.74)
	real cdrag                               ! Drag force coefficient
        parameter (cdrag=0.4)
!--------------------------------------------------------------------
	
	
! Computation of the heat transfer coefficient (wind velocoty dependant)


	utot=(ua**2+va**2)**.5	
	uort=abs((cos(dircan)*ua-sin(dircan)*va))
	ptw=tw*(press/p0)**(-rair/cp)
	hcwal=5.678*(1.09+0.23*(utot/0.3048))
	hcwin=2.8		

	if(swsurf.eq.1) then	! horizontal surface

          !----The flux is calculated using the Louis formulation----	

          ! compute the bulk Richardson Number

      	 zz=dz/2.
      	 utot=max(utot,0.01)     
      	 ric=2.*grav*zz*(ptout-ptw)/((ptout+ptw)*(utot**2))         
      	 aa=vk/log(zz/z0)      

         ! determine the parameters fm and fh for stable, neutral and unstable conditions

      	 if(ric.gt.0)then
          fm=1/(1+0.5*b*ric)**2
          fh=fm
      	 else
          c=b*cm*aa*aa*(zz/z0)**.5
          fm=1-b*ric/(1+c*(-ric)**.5)
          c=c*ch/cm
          fh=1-b*ric/(1+c*(-ric)**.5)
     	 end if
      
     	  fbuw=-aa*aa*utot*utot*fm
     	  fbpt=-aa*aa*utot*(ptout-ptw)*fh/rr

      	  ustar=(-fbuw)**.5
      	  tstar=-fbpt/ustar      	

          !Calculation of the implicit and the explicit fluxes
       
          uim=0.
	  vim=0.
	  tim=0.
	  eim=0.
          uex=-ustar*ustar*ua/utot
          vex=-ustar*ustar*va/utot 
          tex=-ustar*tstar 
          eex=-grav/pt0*ustar*tstar*dz
 
       else                    ! vertical surface

       if(swwin.eq.1) then    !window
        
	uim=-cdrag*uort/2.*cos(dircan)*cos(dircan)
        vim=-cdrag*uort/2.*sin(dircan)*sin(dircan) 
	tim=0.
	eim=0.
        uex=cdrag*uort/2.*sin(dircan)*cos(dircan)*va
        vex=cdrag*uort/2.*sin(dircan)*cos(dircan)*ua
	tex=hcwin/(rhoout*cp)*(ptw-ptout)
        eex=cdrag*(abs(uort)**3)/2.
       
       else                   !wall

        uim=-cdrag*uort/2.*cos(dircan)*cos(dircan)
        vim=-cdrag*uort/2.*sin(dircan)*sin(dircan) 
	tim=0.
	eim=0.
        uex=cdrag*uort/2.*sin(dircan)*cos(dircan)*va
        vex=cdrag*uort/2.*sin(dircan)*cos(dircan)*ua
	tex=hcwal/(rhoout*cp)*(ptw-ptout)
        eex=cdrag*(abs(uort)**3)/2.

	
       end if !swwin      
      
      end if !swsurf


! -------------------------------------------------------------------

	return
	end !subroutine buisurflux     
     
! ===6=8===============================================================72         
! ===6=8===============================================================72
      subroutine gaussj(a,n,b,np)

! ----------------------------------------------------------------------
! This routine solve a linear system of n equations of the form
!              A X = B
!  where  A is a matrix a(i,j)
!         B a vector and X the solution
! In output b is replaced by the solution     
! ----------------------------------------------------------------------


! Input:
! -----
      
      integer np
      real a(np,np)

! Output:
! -------
      real b(np)


! Local:
! ------
      integer nm
      parameter (nm=150)

      real big,dum
      integer i,icol,irow
      integer j,k,l,ll,n
      integer ii,jj
      integer ipiv(nm)
      real pivinv


! ----------------------------------------------------------------------
        

      do j=1,n
         ipiv(j)=0.
      enddo
       
      do i=1,n
         big=0.
         do j=1,n
            if(ipiv(j).ne.1)then
               do k=1,n
                  if(ipiv(k).eq.0)then
                     if(abs(a(j,k)).ge.big)then
                        big=abs(a(j,k))
                        irow=j
                        icol=k
                     endif
                  elseif(ipiv(k).gt.1)then
                     pause'singular matrix in gaussj'
                  endif
               enddo
            endif
         enddo
         
         ipiv(icol)=ipiv(icol)+1
         
         if(irow.ne.icol)then
            do l=1,n
               dum=a(irow,l)
               a(irow,l)=a(icol,l)
               a(icol,l)=dum
            enddo
            
            dum=b(irow)
            b(irow)=b(icol)
            b(icol)=dum
          
         endif
         
         if(a(icol,icol).eq.0)pause 'singular matrix in gaussj'
         
         pivinv=1./a(icol,icol)
	 a(icol,icol)=1
         do l=1,n
            a(icol,l)=a(icol,l)*pivinv
         enddo
         
         b(icol)=b(icol)*pivinv
         
         do ll=1,n
            if(ll.ne.icol)then
               dum=a(ll,icol)
               a(ll,icol)=0.
               do l=1,n
                  a(ll,l)=a(ll,l)-a(icol,l)*dum
               enddo
               
               b(ll)=b(ll)-b(icol)*dum
               
            endif
         enddo


      enddo

      return
      end !subroutine gaussj
         
! ===6=8===============================================================72         
! ===6=8===============================================================72
        
	subroutine urban_meso(nz,nzcan,z,dz,zcan,pb,ss,
     &                        wcan,wbui,uex_hor,humex_hor,humex_ver,
     &                        vex_hor,eex_hor,tex_hor,uim_hor,vim_hor,
     &                        eim_hor,tim_hor,uex_ver,vex_ver,eex_ver,
     &                        tex_ver,uim_ver,vim_ver,eim_ver,tim_ver,
     &                        srim_v1,srim_v2,srim_pt,srim_tke,
     &                        srex_v1,srex_v2,srex_pt,srex_tke,sf,vl,
     &                        turb_hor,turb_ver,tot_hor,tot_ver,
     &                        srex_hum,source_tot,source_sens)

! ----------------------------------------------------------------------
!  This routine interpolates the parameters from the "urban grid" to the
!  "mesoscale grid".
!  See p300-301 Appendix B.2 of the BLM paper.  
! ----------------------------------------------------------------------

        implicit none
	include 'bep.h'
	include 'dim.h'

! ----------------------------------------------------------------------

! Input:
! -----

      integer nz                    ! Number of vertical levels at mesoscale
      integer nzcan                 ! Number of vertical levels at urban scale
      real z(nzm+1)                 ! Altitude above the ground of the cell interface
      real dz(nzm)                  ! Vertical space step at mesoscale [m]
      
      real zcan(nzcanm+1)           ! Height of the urban grid level
      
      real pb(nzcanm+1)             ! Probability to have a building with an height equal
      real ss(nzcanm+1)             ! Probability to have a building with height h
      real wcan(2)                  ! Canyons width [m]
      real wbui(2)                  ! Buildings width [m]     

      real uex_hor(2,nzcanm+1)      ! Explicit component of u-velocity flux for horizontal surfaces [m/s*m/s]  
      real vex_hor(2,nzcanm+1)      ! Explicit component of v-velocity flux for horizontal surfaces [m/s*m/s]
      real eex_hor(2,nzcanm+1)      ! Explicit component of tke flux for horizontal surfaces [m/s*m2/s2]
      real tex_hor(2,nzcanm+1)      ! Explicit component of temperature flux for horizontal surfaces [m/s*K]
      real humex_hor(2,nzcanm+1)    ! Explicit component of humidity flux for horizontal surfaces [m/s]     
 
      real uim_hor(2,nzcanm+1)      ! Implicit component of u-velocity flux for horizontal surfaces [m/s]  
      real vim_hor(2,nzcanm+1)      ! Implicit component of v-velocity flux for horizontal surfaces [m/s]
      real eim_hor(2,nzcanm+1)      ! Implicit component of tke flux for horizontal surfaces [m2/s2]
      real tim_hor(2,nzcanm+1)      ! Implicit component of temperature flux for horizontal surfaces [K]
      
      real uex_ver(4,nzcanm)        ! Explicit component of u-velocity flux for vertical surfaces [m/s*m/s]
      real vex_ver(4,nzcanm)        ! Explicit component of v-velocity flux for vertical surfaces [m/s*m/s]
      real eex_ver(4,nzcanm)        ! Explicit component of tke flux for vertical surfaces [m/s*m2/s2]
      real tex_ver(4,nzcanm)        ! Explicit component of temperature flux for vertical surfaces [m/s*K]
      real humex_ver(4,nzcanm)        ! Explicit component of humidity flux for vertical surfaces [m/s]      

      real uim_ver(4,nzcanm)        ! Implicit component of u-velocity flux for vertical surfaces [m/s]
      real vim_ver(4,nzcanm)        ! Implicit component of v-velocity flux for vertical surfaces [m/s]
      real eim_ver(4,nzcanm)        ! Implicit component of tke flux for vertical surfaces [m2/s2]
      real tim_ver(4,nzcanm)        ! Implicit component of temperature flux for vertical surfaces [K]
      
      real turb_hor(2,nzcanm+1)     !sensible flux due to horizontal surfaces [W/m2]   
      real tot_hor(2,nzcanm+1)      !total flux due to horizontal surfaces [W/m2]  
      real turb_ver(4,nzcanm)       !sensible flux due to vertical surfaces [W/m2]
      real tot_ver(4,nzcanm)        !total flux due to vertical surfaces [W/m2]
      
      
!Output:
!------ 
      
      real srim_v1(nzm)               !Implicit source of v1             
      real srim_v2(nzm)               !Implicit source of v2 
      real srim_pt(nzm)               !Implicit source of pt 
      real srim_tke(nzm)              !Implicit source of tke
      real srex_v1(nzm)               !Explicit source of v1 
      real srex_v2(nzm)               !Explicit source of v2
      real srex_pt(nzm)               !Explicit source of pt 
      real srex_tke(nzm)              !Explicit source of tke
      real srex_hum(nzm)              !Explicit component of humidity 
      
      real source_tot(nzm)                !total horitontal impact of pt [W/m2]
      real source_sens(nzm)               !sensible horizontal impact of pt [W/m2] 

      real sf(nzm+1)                  ! Surface of the "mesoscale grid" cells taking into account the buildings
      real vl(nzm)                    ! Volume of the "mesoscale grid" cells taking into account the buildings
       

!Local:
!-----
      integer iz                     ! Index over vertical levels at mesoscale
      integer izcan                  ! Index over vertical levels at urban scale
      integer ican                   ! Index over canyons
      integer jcan
      real sr
      real vtot
      real dzz
      real fact    
      real st,su,sv,se,sh
      real vtb,vta
      real vua,vub
      real vva,vvb
      real veb,vte
      real vhb
      real ht,hs,vt,vs

!---------------------------------------------------------------------


!Initialisation
!--------------

      do iz=1,nzm
       srim_v1(iz)=0.
       srim_v2(iz)=0.
       srim_pt(iz)=0.
       srim_tke(iz)=0.
       srex_v1(iz)=0.
       srex_v2(iz)=0.
       srex_pt(iz)=0.
       srex_tke(iz)=0.
       srex_hum(iz)=0.
       
       source_tot(iz)=0.
       source_sens(iz)=0.       
      end do !iz

      do iz=1,nzm
       sf(iz)=0.
       vl(iz)=0.
      end do !iz
      sf(nzm+1)=0. 


! Surface and volume calculation
!-------------------------------

      do ican=1,2      
         do iz=2,nz+1
            sr=0.
            do izcan=2,nzcan
               if(z(iz).lt.zcan(izcan).and.z(iz).ge.zcan(izcan-1))then
                  sr=pb(izcan)
               end if
            end do
            sf(iz)=sf(iz)+((wcan(ican)+(1.-sr)*wbui(ican))/
     &            (wcan(ican)+wbui(ican)))/2
         end do
      end do

! volume      
      do iz=1,nz
         do ican=1,2

          if(ican.eq.1) then
           jcan=2
          else
           jcan=1
          end if 
          
	  vtot=0.
            do izcan=1,nzcan
           dzz=max(min(zcan(izcan+1),z(iz+1))-max(zcan(izcan),z(iz)),0.)
               vtot=vtot+pb(izcan+1)*dzz
            end do
            vtot=vtot/(z(iz+1)-z(iz))

            vl(iz)=vl(iz)+(1.-vtot*wbui(ican)/(wcan(ican)+wbui(ican)))/2.

c            vl(iz)=vl(iz)+(1.-vtot*
c     &      (wbui(ican)*wbui(jcan))/((wcan(ican)+wbui(jcan))*
c     &      (wbui(jcan)+wcan(ican))))/2.
         end do

      end do

!!!Without buildings!!!!
      sf(1)=1. 
      do iz=1,nz
         sf(iz)=1.
!         vl(iz)=1.
      end do
   
!-----------------------

! horizontal surfaces impact
!---------------------------

      do ican=1,2
      
      if(ican.eq.1) then
       jcan=2
      else
       jcan=1
      end if  
      
c	 fact=1./vl(1)/dz(1)*(wcan(ican)/(wcan(ican)+wbui(jcan))
c     &        -0.5*(wcan(ican)*wcan(jcan))
c     &        /((wcan(ican)+wbui(jcan))*
c     &         (wcan(jcan)+wbui(ican))))
        
         fact=1./vl(1)/dz(1)*wcan(ican)/(wcan(ican)+wbui(ican))

         srex_pt(1)=srex_pt(1)+tex_hor(ican,1)*fact
         srex_v1(1)=srex_v1(1)+uex_hor(ican,1)*fact
         srex_v2(1)=srex_v2(1)+vex_hor(ican,1)*fact 
         srex_tke(1)=srex_tke(1)+eex_hor(ican,1)*fact
         do iz=1,nz
            st=0.
            su=0.
            sv=0.
            se=0.
            sh=0.
	    ht=0.
	    hs=0.
            do izcan=2,nzcan
               if(z(iz).le.zcan(izcan).and.z(iz+1).gt.zcan(izcan))then
                  st=st+tex_hor(ican,izcan)*ss(izcan)
                  su=su+uex_hor(ican,izcan)*ss(izcan)
                  sv=sv+vex_hor(ican,izcan)*ss(izcan)          
                  se=se+eex_hor(ican,izcan)*ss(izcan)
                  sh=sh+humex_hor(ican,izcan)*ss(izcan)
		  ht=ht+tot_hor(ican,izcan)*ss(izcan)
		  hs=hs+turb_hor(ican,izcan)*ss(izcan)
		  
               end if
            end do
             
c            fact=(wbui(ican)*wbui(jcan))/((wcan(ican)+wbui(jcan))*
c     &           (wcan(jcan)+wbui(ican)))/vl(iz)/dz(iz)
  
             fact=wbui(ican)/(wcan(ican)+wbui(ican))/vl(iz)/dz(iz)

            srex_pt(iz)=srex_pt(iz)+st*fact
            srex_v1(iz)=srex_v1(iz)+su*fact
            srex_v2(iz)=srex_v2(iz)+sv*fact
            srex_tke(iz)=srex_tke(iz)+se*fact
            srex_hum(iz)=srex_hum(iz)+sh*fact
	    
	    source_tot(iz)=source_tot(iz)+ht*fact
	    source_sens(iz)=source_sens(iz)+hs*fact

         end do !iz
      end do !ican        

! vertical surface impact
            
      do iz=1,nz               
            vtb=0.
            vta=0.
            vua=0.
            vub=0.
            vva=0.
            vvb=0.
            veb=0.
	    vte=0.
            vhb=0.
	    vt=0.
	    vs=0.
            do izcan=1,nzcan
               
	       dzz=max(min(zcan(izcan+1),z(iz+1))-max(zcan(izcan),z(iz)),0.)
 
c	       fact=dzz*wbui(1)/((wcan(1)+wbui(2))*(wcan(2)+wbui(1)))
                
               fact=dzz/(wcan(1)+wbui(1))
	       
	       vtb=vtb+                                          
     &             (tex_ver(3,izcan)+tex_ver(4,izcan))*fact
	       vhb=vhb+                                          
     &             (humex_ver(3,izcan)+humex_ver(4,izcan))*fact
               vta=vta+                                          
     &              (tim_ver(3,izcan)+tim_ver(4,izcan))*fact
               vua=vua+                                          
     &               (uim_ver(3,izcan)+uim_ver(4,izcan))*fact
               vva=vva+                                          
     &               (vim_ver(3,izcan)+vim_ver(4,izcan))*fact
               vub=vub+                                                          !first canyon (south-north)          
     &               (uex_ver(3,izcan)+uex_ver(4,izcan))*fact
               vvb=vvb+                                          
     &               (vex_ver(3,izcan)+vex_ver(4,izcan))*fact
               veb=veb+                                          
     &               (eex_ver(3,izcan)+eex_ver(4,izcan))*fact
               vt=vt+
     & 	             (tot_ver(3,izcan)+tot_ver(4,izcan))*fact
               vs=vs+
     & 	             (turb_ver(3,izcan)+turb_ver(4,izcan))*fact	       
     
c	       fact=dzz*wbui(2)/((wcan(1)+wbui(2))*(wcan(2)+wbui(1)))

	       fact=dzz/(wcan(2)+wbui(2))
	       
	       vtb=vtb+                                          
     &             (tex_ver(1,izcan)+tex_ver(2,izcan))*fact
	       vhb=vhb+                                         
     &             (humex_ver(1,izcan)+humex_ver(2,izcan))*fact
               vta=vta+                                         
     &              (tim_ver(1,izcan)+tim_ver(2,izcan))*fact
               vua=vua+                                        
     &               (uim_ver(1,izcan)+uim_ver(2,izcan))*fact
               vva=vva+                                          
     &               (vim_ver(1,izcan)+vim_ver(2,izcan))*fact
               vub=vub+                                                            !second canyon (west-east)           
     &               (uex_ver(1,izcan)+uex_ver(2,izcan))*fact
               vvb=vvb+pb(izcan+1)*                                          
     &               (vex_ver(1,izcan)+vex_ver(2,izcan))*fact
               veb=veb+                                          
     &               (eex_ver(1,izcan)+eex_ver(2,izcan))*fact
               vt=vt+
     & 	             (tot_ver(1,izcan)+tot_ver(2,izcan))*fact
               vs=vs+
     & 	            (turb_ver(1,izcan)+turb_ver(2,izcan))*fact
         
	    end do !izcan

            fact=1./vl(iz)/dz(iz)
 
            srex_pt(iz)=srex_pt(iz)+vtb*fact
            srim_pt(iz)=srim_pt(iz)+vta*fact
            srim_v1(iz)=srim_v1(iz)+vua*fact
            srim_v2(iz)=srim_v2(iz)+vva*fact
            srex_v1(iz)=srex_v1(iz)+vub*fact
            srex_v2(iz)=srex_v2(iz)+vvb*fact
            srex_tke(iz)=srex_tke(iz)+veb*fact
            srex_hum(iz)=srex_hum(iz)+vhb*fact
	    
	    source_tot(iz)=source_tot(iz)+vt*fact
	    source_sens(iz)=source_sens(iz)+vs*fact
        
      end do !iz
      
            source_tot(:)=source_tot(:)*dz*vl(:)     
            source_sens(:)=source_sens(:)*dz*vl(:) 
	      
!---------------------------------------------------------------------      
      return
      end !subroutine urban_meso
       
      
! ===6=8===============================================================72 
! ===6=8===============================================================72 

        subroutine horver_flux(nzcan,nbui,nlev,pwin,uex_str,vex_str,
     &                         hsout,hsvent,rhocan,cp,dzcan,wbui,
     &                         eex_str,tex_str,uim_str,vim_str,eim_str,
     &                         tim_str,uex_rof,vex_rof,tex_rof,eex_rof,
     &                         uim_rof,vim_rof,tim_rof,eim_rof,
     &                         uex_wal,vex_wal,tex_wal,eex_wal,uim_wal,
     &                         vim_wal,tim_wal,eim_wal,uex_win,vex_win,
     &                         tex_win,eex_win,uim_win,vim_win,tim_win,
     &                         eim_win,uex_hor,vex_hor,eex_hor,tex_hor,
     &                         uim_hor,vim_hor,eim_hor,tim_hor,
     &                         uex_ver,vex_ver,eex_ver,tex_ver,
     &                         uim_ver,vim_ver,eim_ver,tim_ver,
     &                         latent,hlout,hlvent,humex_hor,
     &                         humex_ver,cond_syst,
     &                         iy,ix,ss,sum_trof,sum_tot,sum_bui,
     &                         nhourday,timepr,time,
     &                         turb_hor,turb_ver,tot_hor,tot_ver)
	
!----------------------------------------------------------------------
!Starting from the different surface fluxes (roof,wall,street, building), 
!this routine computes the corresponding (averadged) fluxes on the 
!vertical and horizontal surfaces. 
!----------------------------------------------------------------------	      
      
        implicit none
	include 'bep.h'
	include 'dim.h'
	
!-------------------------------------------------------------------

! Input:
! -----
      integer nzcan                ! Number of vertical levels inside the urban grid
      integer nbui                 ! Number of buildings
      integer cond_syst            ! Air conditioning system swich (roof level or wall level)
      real pwin                    ! Windows proportion    
      integer nlev(nzcanm)         ! Number of levels of the building 
      real hsout(nzcanm,nzcanm)         ! sensible heat emitted by buildings [W]
      real hsvent(nzcanm,nzcanm)        ! sensible heat generated by natural ventilation [W]
      real hlout(nzcanm,nzcanm)         ! latent heat emitted by buildings [W]
      real hlvent(nzcanm,nzcanm)        ! latent heat generated by natural ventilation [W]    
      real rhocan(nzcanm,2)        ! density at urban resolution [kg/m3]
      real cp                      ! heat capacity at constant pressure [J.kg-1.K-1]
      real latent                  ! latent heat of evaporation [J/Kg]
      real dzcan                   ! Vertical urban grid resolution [m]
      real wbui(2)                 ! Width of the building [m]
      
      integer iy,ix                ! needed for printing results
      real ss(nzcanm+1)            ! Probability to have a building of a given height
      real nhourday	           ! Number of hours from the beginning of the day
      real timepr                  ! print time [s]
      real time                    ! simulation time in [s] (= 0 the starts)
      
      real uex_str(2)              ! Explicit componenet of the u-velocity flux at the street [m/s*m/s]
      real vex_str(2)              ! Explicit componenet of the v-velocity flux at the street [m/s*m/s]  
      real eex_str(2)              ! Explicit componenet of the tke flux at the street [m/s*m2/s2] 
      real tex_str(2)              ! Explicit componenet of the temperature flux at the street [m/s*K]  
      real uim_str(2)              ! Implicit componenet of the u-velocity flux at the street [m/s] 
      real vim_str(2)              ! Implicit componenet of the v-velocity flux at the street [m/s]
      real eim_str(2)              ! Implicit componenet of the tke flux at the street [m2/s2]
      real tim_str(2)              ! Implicit componenet of the tempearture flux at the street [K]
      
      real uex_rof(nzcanm+1)        ! Explicit componenet of the u-velocity flux at the roof [m/s*m/s]	 
      real vex_rof(nzcanm+1)        ! Explicit componenet of the v-velocity flux at the roof [m/s*m/s] 
      real tex_rof(nzcanm+1)        ! Explicit componenet of the temperature flux at the roof [m/s*K]
      real eex_rof(nzcanm+1)        ! Explicit componenet of the tke flux at the roof [m/s*m2/s2]                     
      real uim_rof(nzcanm+1)        ! Implicit componenet of the u-velocity flux at the roof [m/s]
      real vim_rof(nzcanm+1)        ! Implicit componenet of the v-velocity flux at the roof [m/s]
      real tim_rof(nzcanm+1)        ! Implicit componenet of the tempearture flux at the roof [K]
      real eim_rof(nzcanm+1)        ! Implicit componenet of the tke flux at the window [m2/s2]
      
      real uex_wal(4,nzcanm,nzcanm)      ! Explicit componenet of the u-velocity flux at the wall [m/s*m/s]
      real vex_wal(4,nzcanm,nzcanm)      ! Explicit componenet of the v-velocity flux at the wall [m/s*m/s]
      real tex_wal(4,nzcanm,nzcanm)      ! Explicit componenet of the temperature flux at the wall [m/s*K]  
      real eex_wal(4,nzcanm,nzcanm)      ! Explicit componenet of the tke flux at the wall [m/s*m2/s2]     
      real uim_wal(4,nzcanm,nzcanm)      ! Implicit componenet of the u-velocity flux at the wall [m/s]
      real vim_wal(4,nzcanm,nzcanm)      ! Implicit componenet of the v-velocity flux at the wall [m/s]
      real tim_wal(4,nzcanm,nzcanm)      ! Implicit componenet of the tempearture flux at the wall [K]
      real eim_wal(4,nzcanm,nzcanm)      ! Implicit componenet of the tke flux at the wall [m2/s2]
    
      real uex_win(4,nzcanm,nzcanm)      ! Explicit componenet of the u-velocity flux at the window [m/s*m/s] 
      real vex_win(4,nzcanm,nzcanm)      ! Explicit componenet of the v-velocity flux at the window [m/s*m/s]  
      real tex_win(4,nzcanm,nzcanm)      ! Explicit componenet of the temperature flux at the window [m/s*K]  
      real eex_win(4,nzcanm,nzcanm)      ! Explicit componenet of the tke flux at the window [m/s*m2/s2]
      real uim_win(4,nzcanm,nzcanm)      ! Implicit componenet of the u-velocity flux at the window [m/s]
      real vim_win(4,nzcanm,nzcanm)      ! Implicit componenet of the v-velocity flux at the window [m/s]
      real tim_win(4,nzcanm,nzcanm)      ! Implicit componenet of the tempearture flux at the window [K]
      real eim_win(4,nzcanm,nzcanm)      ! Implicit componenet of the tke flux at the window [m2/s2]  

!Output:
!------

      real uex_hor(2,nzcanm+1)      ! Explicit component of u-velocity flux for horizontal surfaces [m/s*m/s]  
      real vex_hor(2,nzcanm+1)      ! Explicit component of v-velocity flux for horizontal surfaces [m/s*m/s]
      real eex_hor(2,nzcanm+1)      ! Explicit component of tke flux for horizontal surfaces [m/s*m2/s2]
      real tex_hor(2,nzcanm+1)      ! Explicit component of temperature flux for horizontal surfaces [m/s*K]
      real humex_hor(2,nzcanm+1)    ! Explicit component of humidity     

      real uim_hor(2,nzcanm+1)      ! Implicit component of u-velocity flux for horizontal surfaces [m/s]  
      real vim_hor(2,nzcanm+1)      ! Implicit component of v-velocity flux for horizontal surfaces [m/s]
      real eim_hor(2,nzcanm+1)      ! Implicit component of tke flux for horizontal surfaces [m2/s2]
      real tim_hor(2,nzcanm+1)      ! Implicit component of temperature flux for horizontal surfaces [K]
 
      real uex_ver(4,nzcanm)        ! Explicit component of u-velocity flux for vertical surfaces [m/s*m/s]
      real vex_ver(4,nzcanm)        ! Explicit component of v-velocity flux for vertical surfaces [m/s*m/s]
      real eex_ver(4,nzcanm)        ! Explicit component of tke flux for vertical surfaces [m/s*m2/s2]
      real tex_ver(4,nzcanm)        ! Explicit component of temperature flux for vertical surfaces [m/s*K]
      real humex_ver(4,nzcanm)      ! Explicit component of humidity

      real uim_ver(4,nzcanm)        ! Implicit component of u-velocity flux for vertical surfaces [m/s]
      real vim_ver(4,nzcanm)        ! Implicit component of v-velocity flux for vertical surfaces [m/s]
      real eim_ver(4,nzcanm)        ! Implicit component of tke flux for vertical surfaces [m2/s2]
      real tim_ver(4,nzcanm)        ! Implicit component of temperature flux for vertical surfaces [K]
      
      real sum_trof                 !variable needed for printing results
      real sum_tot                  !variable needed for printing results
      real sum_bui                  !variable needed for printing results
      
      real turb_hor(2,nzcanm+1)     !sensible flux due to horizontal surfaces [§]   
      real tot_hor(2,nzcanm+1)      !total flux due to horizontal surfaces [W/m2]  
      real turb_ver(4,nzcanm)       !sensible flux due to vertical surfaces [W*m/kg]
      real tot_ver(4,nzcanm)        !total flux due to vertical surfaces [W*m/kg]
      
!Local:
!-----
      integer ican                  ! Index over canyons
      integer izcan                 ! Index over vertical urban levels   
      integer ivw                   ! Index over verical walls
      integer ibui                  ! Index over the number of buildings
      integer hbui                  ! height of the building

      real sum_can1,sum_can2
      real sum_tot1,sum_tot2
      real sum_dif1,sum_dif2     


!-------------------------------------------------------------------

      !Simulation time for plot
           
      !Initialisation
         
      do ican=1,2
      do izcan=1,nzcanm 
      
       uex_hor(ican,izcan)=0.
       uim_hor(ican,izcan)=0.
       vex_hor(ican,izcan)=0.
       vim_hor(ican,izcan)=0.
       tex_hor(ican,izcan)=0.
       tim_hor(ican,izcan)=0.
       eex_hor(ican,izcan)=0.
       eim_hor(ican,izcan)=0.
       humex_hor(ican,izcan)=0.
       
       turb_hor(ican,izcan)=0.
       tot_hor(ican,izcan)=0.
       
      end do !izcan 
       
       uex_hor(ican,nzcanm+1)=0.
       uim_hor(ican,nzcanm+1)=0.
       vex_hor(ican,nzcanm+1)=0.
       vim_hor(ican,nzcanm+1)=0       
       tex_hor(ican,nzcanm+1)=0.
       tim_hor(ican,nzcanm+1)=0.
       eex_hor(ican,nzcanm+1)=0.
       eim_hor(ican,nzcanm+1)=0.
       humex_hor(ican,nzcanm+1)=0.
      end do !ican  

      do ivw=1,4
      do izcan=1,nzcanm
             
       uex_ver(ivw,izcan)=0.
       uim_ver(ivw,izcan)=0.
       vex_ver(ivw,izcan)=0.
       vim_ver(ivw,izcan)=0.
       tex_ver(ivw,izcan)=0.
       tim_ver(ivw,izcan)=0.
       eex_ver(ivw,izcan)=0.
       eim_ver(ivw,izcan)=0.
       humex_ver(ivw,izcan)=0.
      end do !izcan
      end do !ivw
      
      !First level horizontal fluxes
  
      do ican=1,2
       uex_hor(ican,1)=uex_str(ican)
       uim_hor(ican,1)=uim_str(ican)
       vex_hor(ican,1)=vex_str(ican)
       vim_hor(ican,1)=vim_str(ican)
       tex_hor(ican,1)=tex_str(ican)
       tim_hor(ican,1)=tim_str(ican)
       eex_hor(ican,1)=eex_str(ican)
       eim_hor(ican,1)=eim_str(ican)
      end do !ican


      !Roof level horizontal fluxes

      do ican=1,2
      do izcan=2,nzcan+1
       uex_hor(ican,izcan)=ss(izcan)*uex_rof(izcan)/2.
       uim_hor(ican,izcan)=ss(izcan)*uim_rof(izcan)/2.
       vex_hor(ican,izcan)=ss(izcan)*vex_rof(izcan)/2.
       vim_hor(ican,izcan)=ss(izcan)*vim_rof(izcan)/2.     
       tex_hor(ican,izcan)=ss(izcan)*tex_rof(izcan)/2.
       tim_hor(ican,izcan)=ss(izcan)*tim_rof(izcan)/2.
       eex_hor(ican,izcan)=ss(izcan)*eex_rof(izcan)/2.
       eim_hor(ican,izcan)=ss(izcan)*eim_rof(izcan)/2.
       
       turb_hor(ican,izcan)=tex_hor(ican,izcan)*cp*
     &                      rhocan(izcan-1,ican)
      
      end do !izcan
      end do !ior
       	
 
      !Verical fluxes

      do ivw=1,4
      do izcan=1,nzcan
       
       do ibui=1,nbui
       
        uex_ver(ivw,izcan)=uex_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*uex_win(ivw,ibui,izcan)+(1-pwin)*uex_wal(ivw,ibui,izcan))
        vex_ver(ivw,izcan)=vex_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*vex_win(ivw,ibui,izcan)+(1-pwin)*vex_wal(ivw,ibui,izcan))
        eex_ver(ivw,izcan)=eex_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*eex_win(ivw,ibui,izcan)+(1-pwin)*eex_wal(ivw,ibui,izcan))
        tex_ver(ivw,izcan)=tex_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*tex_win(ivw,ibui,izcan)+(1-pwin)*tex_wal(ivw,ibui,izcan))
               
        uim_ver(ivw,izcan)=uim_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*uim_win(ivw,ibui,izcan)+(1-pwin)*uim_wal(ivw,ibui,izcan))
        vim_ver(ivw,izcan)=vim_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*vim_win(ivw,ibui,izcan)+(1-pwin)*vim_wal(ivw,ibui,izcan))
        eim_ver(ivw,izcan)=eim_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*eim_win(ivw,ibui,izcan)+(1-pwin)*eim_wal(ivw,ibui,izcan))
        tim_ver(ivw,izcan)=tim_ver(ivw,izcan)+ss(nlev(ibui)+1)*
     &   (pwin*tim_win(ivw,ibui,izcan)+(1-pwin)*tim_wal(ivw,ibui,izcan))      
       
        turb_ver(ivw,izcan)=tex_ver(ivw,izcan)*cp*
     &                      rhocan(izcan,1)
       
       end do !ibui
       
      end do !izcan
      end do !ivw


      ! Add the fluxes induced by the air-conditioning system
      
      if (cond_syst.eq.1) then    ! Roof level air-conditioning
      
      ! Add the fluxes induced by buildings (horizontals)
         
      do ican=1,2 
       do izcan=1,nzcan
        do ibui=1,nbui
         hbui=nlev(ibui)+1

         tex_hor(ican,hbui)=tex_hor(ican,hbui)+
     &                    ss(hbui)*(hsout(izcan,ibui))
     &                    /(rhocan(izcan,ican)*
     &                    cp*wbui(1)*wbui(2))/2.

         humex_hor(ican,hbui)=humex_hor(ican,hbui)+
     &                        ss(hbui)*(hlout(izcan,ibui))
     &                        /(rhocan(izcan,ican)*
     &                        latent*wbui(1)*wbui(2))/2.

        tot_hor(ican,hbui)=tex_hor(ican,hbui)*cp*rhocan(nlev(ibui),ican)
	
	end do !ibui
       end do !izcan
      end do !ican


      ! Add the fluxes induced by buildings (verticals)
          

      do ivw=1,4
        if(ivw.eq.1.or.ivw.eq.2) then
         do izcan=1,nzcan
          do ibui=1,nbui  
           tex_ver(ivw,izcan)=tex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                        hsvent(izcan,ibui)/
     &                       (rhocan(izcan,2)*cp*dzcan*wbui(2))/4.
     
           tot_ver(ivw,izcan)=tex_ver(ivw,izcan)*cp*rhocan(izcan,1)
	   
          end do 
         end do
        else
         do izcan=1,nzcan
          do ibui=1,nbui  
           tex_ver(ivw,izcan)=tex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                        hsvent(izcan,ibui)
     &                       /(rhocan(izcan,1)*cp*dzcan*wbui(1))/4.
     
           tot_ver(ivw,izcan)=tex_ver(ivw,izcan)*cp*rhocan(izcan,1)
     
          end do 
        end do
       end if 
      end do

      do ivw=1,4
        if(ivw.eq.1.or.ivw.eq.2) then
         do izcan=1,nzcan
          do ibui=1,nbui  
           humex_ver(ivw,izcan)=humex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                       hlvent(izcan,ibui)/
     &                       (rhocan(izcan,2)*latent*dzcan*wbui(2))/4.
         end do 
         end do
        else
         do izcan=1,nzcan  
        do ibui=1,nbui
           humex_ver(ivw,izcan)=humex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                    hlvent(izcan,ibui)
     &                    /(rhocan(izcan,1)*latent*dzcan*wbui(1))/4.
          end do 
        end do
       end if 
      end do
      
      
      else     !Vertical walls air-conditioning
      
      do ivw=1,4
       if(ivw.eq.1.or.ivw.eq.2) then
         do izcan=1,nzcan
          do ibui=1,nbui  
           tex_ver(ivw,izcan)=tex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                        hsvent(izcan,ibui)/
     &                        (rhocan(izcan,2)*cp*dzcan*wbui(2))/4.+
     &                        ss(nlev(ibui)+1)*(hsout(izcan,ibui))
     &                        /(rhocan(izcan,2)*
     &                        cp*wbui(2)*dzcan)/4.
     
           tot_ver(ivw,izcan)=tex_ver(ivw,izcan)*cp*rhocan(izcan,1)    
     
           end do 
        end do
        else
         do izcan=1,nzcan
          do ibui=1,nbui  
           tex_ver(ivw,izcan)=tex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                        hsvent(izcan,ibui)
     &                       /(rhocan(izcan,1)*cp*dzcan*wbui(1))/4.+
     &                       ss(nlev(ibui)+1)*(hsout(izcan,ibui))
     &                       /(rhocan(izcan,1)*
     &                       cp*wbui(1)*dzcan)/4.
     
           tot_ver(ivw,izcan)=tex_ver(ivw,izcan)*cp*rhocan(izcan,1)
     
          end do 
        end do
       end if 
      end do

      do ivw=1,4
        if(ivw.eq.1.or.ivw.eq.2) then
         do izcan=1,nzcan
          do ibui=1,nbui  
           humex_ver(ivw,izcan)=humex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                       hlvent(izcan,ibui)/
     &                       (rhocan(izcan,2)*latent*dzcan*wbui(2))/4.+
     &                       ss(nlev(ibui)+1)*(hlout(izcan,ibui))
     &                       /(rhocan(izcan,2)*
     &                       latent*wbui(2)*dzcan)/2.
         end do 
         end do
        else
         do izcan=1,nzcan  
        do ibui=1,nbui
           humex_ver(ivw,izcan)=humex_ver(ivw,izcan)-ss(nlev(ibui)+1)*
     &                    hlvent(izcan,ibui)
     &                    /(rhocan(izcan,1)*latent*dzcan*wbui(1))/4.+
     &                    ss(nlev(ibui)+1)*(hlout(izcan,ibui))
     &                    /(rhocan(izcan,1)*
     &                    latent*wbui(1)*dzcan)/2.
          end do 
        end do
       end if 
      end do
      

      end if !cond_syst 	
        

!-------------------------------------------------------------------

         return
	 end      

! ===6=8===============================================================72 
! ===6=8===============================================================72 

      subroutine interp_length(nz,z,ncan,nzcan,zcan,ss,wcan,wbui,
     &                         dlg,dl_u) 

! ----------------------------------------------------------------------     
!    Calculation of the length scales
!    See p272-274 formula (22) and (24) of the BLM paper    
! ----------------------------------------------------------------------     
     
      implicit none

      include 'dim.h'
      include 'bep.h'
     
! Input:
! -----    
      
      integer nz                ! Number of levels in the "mesoscal grid"
      real z(nzm+1)             ! Altitude above the ground of the cell interface
      integer ncan              ! Number of canyon directions
      integer nzcan             ! Number of levels in the "urban grid"
      real zcan(nzcanm+1)       ! Height of the urban grid levels
      real ss(nzcanm+1)         ! Probability to have a building with height h
      real wcan(2)              ! Canyons width [m]
      real wbui(2)              ! Buildings width [m]

     
! Output:
! -------   
      
      real dlg(nzm)              ! Height above ground (L_ground in formula (24) of the BLM paper). 
      real dl_u(nzm)             ! Length scale (lb in formula (22) of the BLM paper).


! Local:
! -----
      
      real dlgtmp
      integer id,iz,iz_u
      integer ican
      integer izcan
      real sftot
      real ulu

! ----------------------------------------------------------------------
             
       do iz=1,nz
        ulu=0.
        do ican=1,ncan        
         do izcan=2,nzcan
          if(zcan(izcan).gt.z(iz))then
           ulu=ulu+ss(izcan)/zcan(izcan)/ncan
          end if
         end do
        end do
           
        if(ulu.ne.0)then
          dl_u(iz)=1./ulu
        else
          dl_u(iz)=0.
        end if
       end do !iz
       
       
      do iz=1,nz
        dlg(iz)=0.
         do ican=1,ncan
          sftot=wcan(ican)  
          dlgtmp=wcan(ican)/((z(iz)+z(iz+1))/2.)
           do izcan=1,nzcan
            if((z(iz)+z(iz+1))/2..gt.zcan(izcan))then
             dlgtmp=dlgtmp+ss(izcan)*wbui(ican)/                            
     &               ((z(iz)+z(iz+1))/2.-zcan(izcan))
             sftot=sftot+ss(izcan)*wbui(ican)
            end if
           end do
           dlg(iz)=dlg(iz)+dlgtmp/sftot/ncan
         end do
         dlg(iz)=1./dlg(iz)
        end do


      return
      end !subroutine interp_length
! ===6=8===============================================================72         
! ===6=8===============================================================72

