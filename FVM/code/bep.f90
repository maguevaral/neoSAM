! ===6================================================================72
! ===6================================================================72

      subroutine bep(swini,lmes,nclas,iclasmin,ixs,ixe,iys,iye,sf,vl, &
                     izs,ize,nx,ny,nz,landuse,sigma,vk,tgrd,emgrd, &
                     rho,v1,v2,pt,tke,hum,pthyd,prhyd,dt,dlg,dl_u, &
                     rs,rld,dzc,zr,deltar,ah,rair,cp,grav,p0, &
                     srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
                     srim_tke, &
                     srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
                     srex_tke)


	
	
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------

! This routine computes the effects of buildings on momentum, heat and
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

! ----------------------------------------------------------------------

	
	implicit none
	
	include 'dim.h'
	
	
!Input
!-----
      	
      integer swini                            ! initialisation switch
      integer lmes                             ! message file unit number
      integer nclas                            ! number of landuse classes
      integer iclasmin                         ! initialisation of urban classes
      integer ixs,iys,izs                      ! starting loop indices
      integer ixe,iye,ize                      ! ending loop indices
      integer nx,ny,nz                         ! number of grid points
      real dt                                  ! time step
      real sigma
      real rair
      real cp
      real p0                                  ! pressure at sea level in Pa
      real grav
      real vk                                  ! Von Karmann constant
      real landuse(0:nclasm-1,0:nym+1,0:nxm+1) ! landuse fraction
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! absolute air humidity
      real zr(0:nym+1,0:nxm+1)                 ! solar zenith angle
      real deltar(0:nym+1,0:nxm+1)             ! declenition angle
      real ah(0:nym+1,0:nxm+1)                 ! hour angle
      real rs(0:nym+1,0:nxm+1)		       ! short wave radiation	
      real rld(0:nym+1,0:nxm+1)                ! downword long wave radiation
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes

!Input-Output
!------------

      real tgrd(0:nym+1,0:nxm+1)               ! ground temperature
      real emgrd(0:nym+1,0:nxm+1)              ! ground emissivity
      real dlg(0:nzm+1,0:nym+1,0:nxm+1)        ! length scale lground
      real dl_u(0:nzm+1,0:nym+1,0:nxm+1)       ! length scale lb (takes into account buildings)
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy
      real sf(nzm+1)                           ! Surface of the "mesoscale grid" cells taking into account the buildings
      real vl(nzm)                             ! Volume of the "mesoscale grid" cells taking into account the buildings

!Local
!-----	
      integer nclasurb		   ! number of urban classes
      integer iclasmax
      integer iclas,jclas
      integer ix,iy,iz,jz
      integer id,iz_u,iw_u,ig,ir_u



!Grid parameters

      real dz_u			   ! urban grid resolution
      real z_u(nz_um+1)            ! Height of the urban grid levels (face)
      real z(nzm+1)                ! Altitude above the ground of the cell interfaces.
      real dz(nzm)                 ! Space step of the mesoscale grid
      integer nz_u(0:nclasm-1)     ! Number of layer in the urban grid

 !    Building parameters

      real alag_u(0:nclasm-1)      ! Ground thermal diffusivity [m^2 s^-1]
      real alaw_u(0:nclasm-1)      ! Wall thermal diffusivity [m^2 s^-1]
      real alar_u(0:nclasm-1)      ! Roof thermal diffusivity [m^2 s^-1]
      real csg_u(0:nclasm-1)       ! Specific heat of the ground material [J m^3 K^-1]
      real csw_u(0:nclasm-1)       ! Specific heat of the wall material [J m^3 K^-1]
      real csr_u(0:nclasm-1)       ! Specific heat of the roof material [J m^3 K^-1]
      real twini_u(0:nclasm-1)     ! Temperature inside the buildings behind the wall [K]
      real trini_u(0:nclasm-1)     ! Temperature inside the buildings behind the roof [K]
      real tgini_u(0:nclasm-1)     ! Temperature inside the buildings behind the grounnd [K]

!    Radiation parameters

      real albg_u(0:nclasm-1)      ! Albedo of the ground
      real albw_u(0:nclasm-1)      ! Albedo of the wall
      real albr_u(0:nclasm-1)      ! Albedo of the roof
      real emg_u(0:nclasm-1)       ! Emissivity of ground
      real emw_u(0:nclasm-1)       ! Emissivity of wall
      real emr_u(0:nclasm-1)       ! Emissivity of roof

!    Roughness parameters

      real z0g_u(0:nclasm-1)       ! The ground's roughness length
      real z0r_u(0:nclasm-1)       ! The roof's roughness length

!    Street parameters

      integer nd_u(0:nclasm-1)     ! Number of street direction for each urban class
      real strd_u(ndm,0:nclasm-1)  ! Street length (fix to greater value to the horizontal length of the cells)
      real drst_u(ndm,0:nclasm-1)  ! Street direction [degree]
      real ws_u(ndm,0:nclasm-1)    ! Street width [m]
      real bs_u(ndm,0:nclasm-1)    ! Building width [m]

! Bulding's heights [m]

      real h_b(nz_um,0:nclasm-1)

! The probability that a building has an height h_b      	

      real d_b(nz_um,0:nclasm-1)


      integer ng_u                  ! Number of urban ground levels
      integer nr_u                  ! Number of roof levels
      integer nw_u                  ! Number of wall levels
      real dzg_u(ngm)               ! Space discretisation of the urban ground
      real dzr_u(nrm)               ! Space discretisation of the roof
      real dzw_u(nwm)               ! Space discretisation of the wall      	

      real tgs                      ! Average of the road surface temperatures

!   fww,fwg,fgw,fsw,fsg are the view factors used to compute the long wave
!   and the short wave radation. They are the part of radiation from a surface
!   or from the sky to another surface.

!     Ground,roof,and wall dimensions

      real fww(nz_um,nz_um,ndm,0:nclasm-1)        !  from wall to wall
      real fwg(nz_um,ndm,0:nclasm-1)              !  from wall to ground
      real fgw(nz_um,ndm,0:nclasm-1)              !  from ground to wall
      real fsw(nz_um,ndm,0:nclasm-1)              !  from sky to wall
      real fsg(ndm,0:nclasm-1)                    !  from sky to ground

      real tw_u(0:nclasm-1,2*ndm,nz_um,nwm,0:nxm+1,0:nym+1)  ! Temperature inside the building's wall [K]
      real tr_u(0:nclasm-1,ndm,nz_um+1,nrm,0:nxm+1,0:nym+1)  ! Temperature inside the building's roof [K]
      real tg_u(0:nclasm-1,ndm,ngm,0:nxm+1,0:nym+1)          ! Temperature in the ground [K]
      real sfw(0:nclasm-1,2*ndm,nz_um,0:nxm+1,0:nym+1)       ! sensible heat flux from walls
      real sfr(0:nclasm-1,ndm,nz_um+1,0:nxm+1,0:nym+1)       ! sensible heat flux from roofs
      real sfg(0:nclasm-1,ndm,0:nxm+1,0:nym+1)               ! sensible heat flux from ground (road)


      real sf_u(nzm+1)                               ! Surface of the "mesoscale grid" cells taking into account the buildings
      real vl_u(nzm)                                 ! Volume of the "mesoscale grid" cells taking into account the buildings


! The probability that a building has an height equal to z

      real ss_u(nz_um+1,0:nclasm-1)

! The probability that a building has an height greater or equal to z

      real pb_u(nz_um+1,0:nclasm-1)	

! Variables outputs of the routine param 	

      real alag(ngm)           ! Ground thermal diffusivity at each ground levels
      real alar(nrm)           ! Roof thermal diffusivity at each roof levels
      real alaw(nwm)           ! Wall thermal diffusivity at each wall levels
      real csg(ngm)            ! Specific heat of the ground material at each ground levels
      real csr(nrm)            ! Specific heat of the roof material at each roof levels
      real csw(nwm)            ! Specific heat of the wall material at each wall levels
      real bs(ndm)              ! Building width for the current urban class
      real drst(ndm)            ! street directions for the current urban class
      real strd(ndm)            ! Street lengths for the current urban class
      real ws(ndm)              ! Street widths of the current urban class
      real z0(ndm,nz_um+1)      ! Roughness lengths "profiles"
      real ss(nz_um+1)          ! Probability to have a building with height h
      real pb(nz_um+1)          ! Probability to have a building with an height equal

! Variables needed for the interpolation on the "urban grid"

      real v11D(nzm)
      real v21D(nzm)
      real pt1D(nzm)
      real pt01D(nzm)
      real pr1D(nzm)
      real rho1D(nzm)
      real v1_u(nz_um)
      real v2_u(nz_um)
      real pt_u(nz_um)
      real pt0_u(nz_um)
      real pr_u(nz_um)
      real rho_u(nz_um)

! Variables needed for the computation of the radiation

      real tw1D(2*ndm,nz_um,nwm)   ! temperature in each layer of the wall
      real tg1D(ndm,ngm)           ! temperature in each layer of the ground
      real rlg(ndm)                ! Long wave radiation at the ground
      real rlw(2*ndm,nz_um)        ! Long wave radiation at the walls
      real rsg(ndm)                ! Short wave radiation at the ground
      real rsw(2*ndm,nz_um)        ! Short wave radiation at the walls


! Variables needed for the computation of the surfaces temperature

      real tr1D(ndm,nz_um+1,nrm)   ! temperature in each layer of the roof
      real ptg(ndm)                ! Ground potential temperatures
      real ptr(ndm,nz_um+1)        ! Roof potential temperatures
      real ptw(2*ndm,nz_um)        ! Walls potential temperatures
      real sfw1D(2*ndm,nz_um)      ! sensible heat flux from walls
      real sfg1D(ndm)              ! sensible heat flux from ground (road)
      real sfr1D(ndm,nz_um+1)      ! sensible heat flux from roofs

! Variables needed for the buildings routine

! Explicit and implicit component of the momentum, temperature and TKE sources or sinks on
! vertical surfaces (walls) and horizontal surfaces (roofs and street)
! The fluxes can be computed as follow: Fluxes of X = A*X + B
!  Example: Momentum fluxes on vertical surfaces = uva_u * ua_u + uvb_u

      real uhb_u(ndm,nz_um+1)   ! U (wind component) Horizontal surfaces, B (explicit) term
      real uva_u(2*ndm,nz_um)   ! U (wind component)   Vertical surfaces, A (implicit) term
      real uvb_u(2*ndm,nz_um)   ! U (wind component)   Vertical surfaces, B (explicit) term
      real vhb_u(ndm,nz_um+1)   ! V (wind component) Horizontal surfaces, B (explicit) term
      real vva_u(2*ndm,nz_um)   ! V (wind component)   Vertical surfaces, A (implicit) term
      real vvb_u(2*ndm,nz_um)   ! V (wind component)   Vertical surfaces, B (explicit) term
      real thb_u(ndm,nz_um+1)   ! Temperature        Horizontal surfaces, B (explicit) term
      real tva_u(2*ndm,nz_um)   ! Temperature          Vertical surfaces, A (implicit) term
      real tvb_u(2*ndm,nz_um)   ! Temperature          Vertical surfaces, B (explicit) term
      real ehb_u(ndm,nz_um+1)   ! Energy (TKE)       Horizontal surfaces, B (explicit) term
      real evb_u(2*ndm,nz_um)   ! Energy (TKE)         Vertical surfaces, B (explicit) term

! Variables needed for the urban_mesoscale routine

      real a_v1(nzm)              ! Implicit component of the momentum sources or sinks in the X-direction
      real a_v2(nzm)              ! Implicit component of the momentum sources or sinks in the Y-direction
      real a_v3(nzm)              ! Implicit component of the momentum sources      or sinks in the  Z-direction
      real a_pt(nzm)              ! Implicit component of the heat sources or sinks
      real a_hum(nzm)             ! Implicit component of the humidity sources or sinks
      real a_tke(nzm)             ! Implicit component of the TKE sources or sinks
      real b_v1(nzm)              ! Explicit component of the momentum sources or sinks in the X-direction
      real b_v2(nzm)              ! Explicit component of the momentum sources or sinks in the Y-direction
      real b_v3(nzm)              ! Explicit component of the momentum sources or sinks in the Z-direction
      real b_pt(nzm)              ! Explicit component of the heat sources or sinks
      real b_tke(nzm)             ! Explicit component of the TKE sources or sinks
      real b_hum(nzm)             ! Explicit component of the humidity sources or sinks

! Variables needed for the interp_length routine

      real dlg1D(nzm)              ! Height above ground (L_ground in formula (24) of the BLM paper).
      real dl_u1D(nzm)             ! Length scale (lb in formula (22) of the BLM paper).



!--------------------------------------------------------------
      save nclasurb,iclasmax
      save alag_u,alaw_u,alar_u,csg_u,csw_u,csr_u,twini_u,trini_u
      save dz_u,z_u,nz_u
      save albg_u,albw_u,albr_u,emg_u,emw_u,emr_u
      save z0g_u,z0r_u
      save nd_u,strd_u,drst_u,ws_u,bs_u,nw_u,ng_u,nr_u
      save h_b,d_b,dzg_u,dzr_u,dzw_u,ss_u,pb_u
      save fww,fwg,fgw,fsw,fsg
      save tw_u,tr_u,tg_u
      save sfg,sfr,sfw
!----------------------------------------------------------------

      if (swini.eq.1) then

       call rpurbsoil(lmes,nclas,nz_u, &
                      nclasurb,dz_u,alag_u,alaw_u,alar_u, &
                      csg_u,csw_u,csr_u,twini_u,trini_u,tgini_u, &
                      albg_u,albw_u,albr_u,emg_u,emw_u,emr_u, &
                      z0g_u,z0r_u,nd_u,strd_u,drst_u,ws_u, &
                      bs_u,h_b,d_b,z_u,ng_u,nr_u,nw_u, &
                      dzg_u,dzr_u,dzw_u)

      endif

      iclasmax=iclasmin+nclasurb-1

      do ix=ixs-1,ixe+1
      do iy=iys-1,iye+1

       do iclas=0,nclas-1
		
        if (landuse(iclas,iy,ix).ne.0) then

	 if (iclas.ge.iclasmin.and.iclas.le.iclasmax) then	
	      jclas=iclas-iclasmin

	  if (swini.eq.1) then
	
	   call icBEP(jclas,nd_u,h_b,nz_u,z_u,d_b,strd_u,ws_u, & !Input
      	              ss_u,pb_u,fww,fwg,fgw,fsw,fsg)



!           Initialisation of the wall, roof, ground temperatures and sensible heat fluxes

           call ictemp (nx,ny,tgini_u,twini_u,trini_u,pt,prhyd, &
                        p0,rair,cp,tw_u,tr_u,tg_u,sfw,sfr,sfg)

	  endif


!         Initialise all the implicit and explicit sources to zero.	

	  do iz=1,nzm
           a_v1(iz)=0.
           a_v2(iz)=0.
           a_v3(iz)=0.
           a_pt(iz)=0.
           a_hum(iz)=0.
           a_tke(iz)=0.
           b_v1(iz)=0.
           b_v2(iz)=0.
           b_v3(iz)=0.
           b_pt(iz)=0.
           b_hum(iz)=0.
           b_tke(iz)=0.
          end do !iz	

!         Initialisation of the urban variables

          do iz_u=1,nz_um
           v1_u(iz_u)=0.
           v2_u(iz_u)=0.
           pt_u(iz_u)=0.
           pt0_u(iz_u)=0.
           pr_u(iz_u)=0.
           rho_u(iz_u)=0.
          end do

!         Initialisation of the radiations

          do id=1,ndm
           rsg(id)=0.
           rlg(id)=0.
          end do
	
          do id=1,2*ndm
          do iz_u =1,nz_um
           rsw(id,iz_u)=0.
           rlw(id,iz_u)=0.
          end do
          end do

!         Initialise the sources or sinks on the "urban grid"

          do id=1,2*ndm
	  do iz_u =1,nz_um
           uva_u(id,iz_u)=0.
           uvb_u(id,iz_u)=0.
           vva_u(id,iz_u)=0.
           vvb_u(id,iz_u)=0.	   	
           tva_u(id,iz_u)=0.
           tvb_u(id,iz_u)=0.
           evb_u(id,iz_u)=0.
          end do
          end do
	
          do id=1,ndm
          do iz_u =1,nz_um+1
           uhb_u(id,iz_u)=0.
           vhb_u(id,iz_u)=0.
           thb_u(id,iz_u)=0.
           ehb_u(id,iz_u)=0.
          end do
          end do	

!         Initialise ptg,ptw and ptr

          do id=1,ndm
	   ptg(id)=0.
          end do

          do id=1,ndm
          do iz_u =1,nz_um+1
           ptr(id,iz_u)=0.
          end do
          end do

          do id=1,2*ndm
          do iz_u =1,nz_um	
           ptw(id,iz_u)=0.
          end do
          end do

! Fix some usefull parameters for the computation of the sources or sinks
	
	   z(1)=0.
           do iz=1,nzm
            z(iz+1)=z(iz)+dzc(iz,iy,ix)
           end do

           call param(jclas,nz_u(jclas),nd_u(jclas),ng_u,nr_u,nw_u, &
                      csg_u,csg,alag_u,alag,csr_u,csr, &
                      alar_u,alar,csw_u,csw,alaw_u,alaw, &
                      ws_u,ws,bs_u,bs,z0g_u,z0r_u,z0, &
                      strd_u,strd,drst_u,drst,ss_u,ss,pb_u,pb)


!          Interpolation on the "urban grid"

           do iz=1,nzm
            v11D(iz)=v1(iz,iy,ix)
            v21D(iz)=v2(iz,iy,ix)
            pt1D(iz)=pt(iz,iy,ix)
            pt01D(iz)=pthyd(iz,iy,ix)
            pr1D(iz)=prhyd(iz,iy,ix)
            rho1D(iz)=rho(iz,iy,ix)
           end do

           call interpol(nz,nz_u(jclas),z,z_u,v11D,v1_u)
           call interpol(nz,nz_u(jclas),z,z_u,v21D,v2_u)
           call interpol(nz,nz_u(jclas),z,z_u,pt1D,pt_u)
           call interpol(nz,nz_u(jclas),z,z_u,pt01D,pt0_u)
           call interpol(nz,nz_u(jclas),z,z_u,pr1D,pr_u)
           call interpol(nz,nz_u(jclas),z,z_u,rho1D,rho_u)

!          Compute the modification of the radiation due to the buildings

           do id=1,2*ndm
           do iz_u=1,nz_um
           do iw_u=1,nwm
            tw1D(id,iz_u,iw_u)=tw_u(jclas,id,iz_u,iw_u,ix,iy)
	   end do
           end do
           end do

           do id=1,ndm
           do ig=1,ngm
            tg1D(id,ig)=tg_u(jclas,id,ig,ix,iy)
           end do
	   end do
	
           call modif_rad(jclas,nd_u(jclas),nz_u(jclas),nw_u,ng_u,z_u, &
                          ws,drst,strd,ss,pb,sigma, &
                          tw1D,tg1D,albg_u(jclas),albw_u(jclas), &
                          emw_u(jclas),emg_u(jclas), &
                          fww,fwg,fgw,fsw,fsg, &
                          zr(iy,ix),deltar(iy,ix),ah(iy,ix), &
                          rs(iy,ix),rld(iy,ix),rsw,rsg,rlw,rlg)


!          Compute the surface temperatures

           do id=1,ndm
           do iz_u=1,nz_um+1
           do ir_u=1,nrm
            tr1D(id,iz_u,ir_u)=tr_u(jclas,id,iz_u,ir_u,ix,iy)
           enddo
           enddo
           enddo

         do id=1,2*ndm
	 do iz=1,nz_um
	  sfw1D(id,iz)=sfw(jclas,id,iz,ix,iy)
	 enddo
	 enddo
	
	 do id=1,ndm
	  sfg1D(id)=sfg(jclas,id,ix,iy)
	 enddo
	
	 do id=1,ndm
	 do iz=1,nz_um+1
	  sfr1D(id,iz)=sfr(jclas,id,iz,ix,iy)
	 enddo
	 enddo


      call surf_temp(rair,cp,nz_u(jclas),nd_u(jclas),pr_u,dt,ss, &
          rs(iy,ix),rld(iy,ix),rsg,rlg,rsw,rlw,sigma, &
          ng_u,tg1D,alag,csg,emg_u(jclas),albg_u(jclas),dzg_u,ptg,sfg1D, &
          nr_u,tr1D,alar,csr,emr_u(jclas),albr_u(jclas),dzr_u,ptr,sfr1D, &
          nw_u,tw1D,alaw,csw,emw_u(jclas),albw_u(jclas),dzw_u,ptw,sfw1D)
	


! Compute the implicit and explicit components of the sources or sinks on the "urban grid"

      call buildings(grav,cp,vk,ss,nd_u(jclas),nz_u(jclas), &
                     dz_u,z0,v1_u,v2_u, &
                     pt_u,pt0_u,ptg,ptr,rho_u,ptw,drst, &
                     uva_u,vva_u,uvb_u,vvb_u,tva_u,tvb_u,evb_u, &
                     uhb_u,vhb_u,thb_u,ehb_u)


!
! Calculation of the sensible heat fluxes for the ground, the wall and roof
! Sensible Heat Flux = density * Cp * ( A* potential temperature + B )
! where A and B are the implicit and explicit components of the heat sources or sinks.
!

      do id=1,nd_u(jclas)

         sfg1D(id)=-rho_u(1)*cp*thb_u(id,1)
         do iz=2,nz_u(jclas)
            sfr1D(id,iz)=-rho_u(iz)*cp*thb_u(id,iz)
         enddo

         do iz=1,nz_u(jclas)
            sfw1D(2*id-1,iz)=-rho_u(iz)*cp*(tvb_u(2*id-1,iz)+ &
                 tva_u(2*id-1,iz)*pt_u(iz))
            sfw1D(2*id,iz)=-rho_u(iz)*cp*(tvb_u(2*id,iz)+ &
                 tva_u(2*id,iz)*pt_u(iz))
         enddo
      enddo

! Interpolation on the "mesoscale grid"

       do iz=1,nzm
         dz(iz)=dzc(iz,iy,ix)
       enddo	

      call urban_meso(nd_u(jclas),nz,nz_u(jclas),z,dz, &
                      z_u,pb,ss,bs,ws, &
                      uva_u,vva_u,uvb_u,vvb_u,tva_u,tvb_u,evb_u, &
                      uhb_u,vhb_u,thb_u,ehb_u, &
                    sf_u,vl_u,a_v1,a_v2,a_pt,a_tke,b_v1,b_v2,b_pt,b_tke)

! computation of the mean road temperature tgs (this value could be used
! to replace the surface temperature in the radiation routines, if needed).


      tgs=0.
      do id=1,nd_u(jclas)
         tgs=tgs+tg1D(id,ng_u)/nd_u(jclas)
      enddo

	
! Calculation of the lenght scale taking into account the buildings effects

      do iz=1,nzm
        dlg1D(iz)=dlg(iz,iy,ix)
	dl_u1D(iz)=dl_u(iz,iy,ix)  ! Initialization
      enddo

      call interp_length(nd_u(jclas),nz,nz_u(jclas),z_u,z,ss,ws,bs, &
                         dlg1D,dl_u1D)

!




!-----------------------------------------------------------------------

!We recompute the wall, ground and roof temperatures


         do id=1,2*ndm
         do iz_u=1,nz_um
         do iw_u=1,nwm
          tw_u(jclas,id,iz_u,iw_u,ix,iy)=tw1D(id,iz_u,iw_u)
	 enddo
         enddo
         enddo
	
         do id=1,ndm
          do ig=1,ngm
           tg_u(jclas,id,ig,ix,iy)=tg1D(id,ig)
          enddo
          do iz_u=1,nz_um+1
          do ir_u=1,nrm
           tr_u(jclas,id,iz_u,ir_u,ix,iy)=tr1D(id,iz_u,ir_u)
          enddo
          enddo
         enddo

!We recompute the surface fluxes

         do id=1,2*ndm
	 do iz=1,nz_um
	  sfw(jclas,id,iz,ix,iy)=sfw1D(id,iz)
	 enddo
	 enddo
	
	 do id=1,ndm
	  sfg(jclas,id,ix,iy)=sfg1D(id)
	 enddo
	
	 do id=1,ndm
	 do iz=1,nz_um+1
	  sfr(jclas,id,iz,ix,iy)=sfr1D(id,iz)
	 enddo
	 enddo


! Recomputation of the length scale dlg

          do iz=izs,ize
           dlg(iz,iy,ix)=dlg(iz,iy,ix)+dlg1D(iz)*landuse(iclas,iy,ix)
          end do

	
! Recomputation of the length scale dl_u

           do iz=izs,ize
            if(landuse(iclas,iy,ix).ne.0.) then
	     dl_u(iz,iy,ix)=dl_u1D(iz)/landuse(iclas,iy,ix)
            endif
           end do

!          Recomputation of the ground emissivity and temperature

	   emgrd(iy,ix)=emgrd(iy,ix)+landuse(iclas,iy,ix)*emr_u(jclas)
           tgrd(iy,ix)=tgrd(iy,ix)+tgs*landuse(iclas,iy,ix)

!          Recomputation of the factors sf and vl

           do iz=izs,ize
            sf(iz)=sf(iz)+sf_u(iz)*landuse(iclas,iy,ix)
            vl(iz)=vl(iz)+vl_u(iz)*landuse(iclas,iy,ix)
	   end do



!          Recomputation of the sources

           do iz=izs,ize
            jz=iz-izs+1
            srim_v1(iz,iy,ix)=srim_v1(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*a_v1(iz)
            srim_v2(iz,iy,ix)=srim_v2(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*a_v2(iz)
            srim_v3(iz,iy,ix)=srim_v3(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*a_v3(iz)
            srim_pt(iz,iy,ix)=srim_pt(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*a_pt(iz)
            srim_hum(iz,iy,ix)=srim_hum(iz,iy,ix) &
                              +landuse(iclas,iy,ix)*a_hum(iz)
            srim_tke(iz,iy,ix)=srim_tke(iz,iy,ix) &
                              +landuse(iclas,iy,ix)*a_tke(iz)
	    srex_v1(iz,iy,ix)=srex_v1(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*b_v1(iz)
            srex_v2(iz,iy,ix)=srex_v2(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*b_v2(iz)
            srex_v3(iz,iy,ix)=srex_v3(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*b_v3(iz)
            srex_pt(iz,iy,ix)=srex_pt(iz,iy,ix) &
                             +landuse(iclas,iy,ix)*b_pt(iz)
            srex_hum(iz,iy,ix)=srex_hum(iz,iy,ix) &
                              +landuse(iclas,iy,ix)*b_hum(iz)
            srex_tke(iz,iy,ix)=srex_tke(iz,iy,ix) &
                              +landuse(iclas,iy,ix)*b_tke(iz)
	   end do ! iz

	

          endif !iclas		
	
         endif  !landuse

        enddo     !iclas
	
       enddo     !iy
       end do     !ix

      return
      end   !bep


! ===6================================================================72
! ===6================================================================72
	
	subroutine rpurbsoil(lmes,nclas,nz_u, &                           !Input
                             nclasurb,dz_u,alag_u,alaw_u,alar_u, &
                             csg_u,csw_u,csr_u,twini_u,trini_u,tgini_u, & !Output
                             albg_u,albw_u,albr_u,emg_u,emw_u,emr_u, &
                             z0g_u,z0r_u,nd_u,strd_u,drst_u,ws_u, &
                             bs_u,h_b,d_b,z_u,ng_u,nr_u,nw_u, &
                             dzg_u,dzr_u,dzw_u)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!              Read the parameters for rural soil
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer lmes                             ! message file unit number
      integer nclas                            ! number of landuse classes

! Output
! ------
      integer nclasurb		   ! number of urban classes

!     Grid parameters

      real dz_u			   ! urban grid resolution
      real z_u(nz_um+1)            ! Height of the urban grid levels (face)
      integer nz_u(0:nclasm-1)     ! Number of layer in the urban grid


 !    Building parameters

      real alag_u(0:nclasm-1)      ! Ground thermal diffusivity [m^2 s^-1]
      real alaw_u(0:nclasm-1)      ! Wall thermal diffusivity [m^2 s^-1]
      real alar_u(0:nclasm-1)      ! Roof thermal diffusivity [m^2 s^-1]
      real csg_u(0:nclasm-1)       ! Specific heat of the ground material [J m^3 K^-1]
      real csw_u(0:nclasm-1)       ! Specific heat of the wall material [J m^3 K^-1]
      real csr_u(0:nclasm-1)       ! Specific heat of the roof material [J m^3 K^-1]
      real twini_u(0:nclasm-1)     ! Temperature inside the buildings behind the wall [K]
      real trini_u(0:nclasm-1)     ! Temperature inside the buildings behind the roof [K]
      real tgini_u(0:nclasm-1)     ! Temperature inside the buildings behind the ground [K]

!    Radiation parameters

      real albg_u(0:nclasm-1)      ! Albedo of the ground
      real albw_u(0:nclasm-1)      ! Albedo of the wall
      real albr_u(0:nclasm-1)      ! Albedo of the roof
      real emg_u(0:nclasm-1)       ! Emissivity of ground
      real emw_u(0:nclasm-1)       ! Emissivity of wall
      real emr_u(0:nclasm-1)       ! Emissivity of roof

!    Roughness parameters

      real z0g_u(0:nclasm-1)       ! The ground's roughness length
      real z0r_u(0:nclasm-1)       ! The roof's roughness length

!    Street parameters

      integer nd_u(0:nclasm-1)     ! Number of street direction for each urban class
      real strd_u(ndm,0:nclasm-1)  ! Street length (fix to greater value to the horizontal length of the cells)
      real drst_u(ndm,0:nclasm-1)  ! Street direction [degree]
      real ws_u(ndm,0:nclasm-1)    ! Street width [m]
      real bs_u(ndm,0:nclasm-1)    ! Building width [m]

!     Bulding's heights [m]

      real h_b(nz_um,0:nclasm-1)

!     The probability that a building has an height h_b      	

      real d_b(nz_um,0:nclasm-1)

!     Ground,roof,and wall dimensions

      integer ng_u                  ! Number of urban ground levels
      integer nr_u                  ! Number of roof levels
      integer nw_u                  ! Number of wall levels
      real dzg_u(ngm)               ! Space discretisation of the urban ground
      real dzr_u(nrm)               ! Space discretisation of the roof
      real dzw_u(nwm)               ! Space discretisation of the wall

! Local
! -----
	integer lurb                             ! unit number of the urban landuse file
	integer iline,nline,ilu,iz_u
	integer ig,ir,iw
	parameter (lurb=60)
	integer iclas,id
	integer icol
	real hbmax
	real dtot
	real wrk(20)
	character*256 urbfile                    ! name of the urban landuse file
	character*256 line
! ----------------------------------------------------------------------
!Initialisation:
	do iclas=0,nclasm-1
		tgini_u(iclas)=0.
	enddo	

	nclasurb=0

      urbfile='DATA/surf_flu/urban.par'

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
       read(lurb,*) dz_u
      endif
      if (index(line,'Building parameters').ne.0) then
       read(lurb,*)line
       iclas=0
 30    iclas=iclas+1
        read(lurb,*,ERR=40)(wrk(icol),icol=1,10)
        alag_u(int(wrk(1)))=wrk(2)
        alaw_u(int(wrk(1)))=wrk(3)
        alar_u(int(wrk(1)))=wrk(4)
        csg_u(int(wrk(1)))=wrk(5)
        csw_u(int(wrk(1)))=wrk(6)
        csr_u(int(wrk(1)))=wrk(7)
        twini_u(int(wrk(1)))=wrk(8)
        trini_u(int(wrk(1)))=wrk(9)
	tgini_u(int(wrk(1)))=wrk(10)
      go to 30

40    nclasurb=iclas-1
       if (nclasurb.gt.nclas) then
       write(lmes,*) 'Number of urban classes is too big,'
       write(lmes,*) 'the number of classes in the landuse file'
       write(lmes,*) 'should be at least: ',nclasurb
       stop
       endif
      end if

      if (index(line,'Radiation parameters').ne.0) then
       read(lurb,*)line
         iline=0
50	 iline=iline+1
	 read(lurb,*,ERR=60)(wrk(icol),icol=1,7)
         albg_u(int(wrk(1)))=wrk(2)
	 albw_u(int(wrk(1)))=wrk(3)
         albr_u(int(wrk(1)))=wrk(4)
         emg_u(int(wrk(1)))=wrk(5)
         emw_u(int(wrk(1)))=wrk(6)
         emr_u(int(wrk(1)))=wrk(7)
	 go to 50

60     nline=iline-1

      endif


      if (index(line,'Roughness parameters').ne.0) then
       read(lurb,*)line
        iline=0
70	iline=iline+1
         read(lurb,*,ERR=80)(wrk(icol),icol=1,3)
	 z0g_u(int(wrk(1)))=wrk(2)
	 z0r_u(int(wrk(1)))=wrk(3)
	 go to 70

80     nline=iline-1
	
      endif

      if (index(line,'Street configuration').ne.0) then
       read(lurb,*)line
       iline=0
81     iline=iline+1
         read(lurb,*,ERR=82)(wrk(icol),icol=1,10)
	 nd_u(int(wrk(1)))=wrk(2)
	 strd_u(1,int(wrk(1)))=wrk(3)
	 strd_u(2,int(wrk(1)))=wrk(4)
	 drst_u(1,int(wrk(1)))=wrk(5)
	 drst_u(2,int(wrk(1)))=wrk(6)
	 ws_u(1,int(wrk(1)))=wrk(7)
	 ws_u(2,int(wrk(1)))=wrk(8)
         bs_u(1,int(wrk(1)))=wrk(9)
	 bs_u(2,int(wrk(1)))=wrk(10)	
      goto 81

 82     nline=iline-1

       endif

      if (index(line,'Buldings heights').ne.0) then
       read(lurb,*)line
       iline=0
83     iline=iline+1
         read(lurb,*,ERR=84)(wrk(icol),icol=1,15)
	 h_b(1,int(wrk(1)))=wrk(2)
	 h_b(2,int(wrk(1)))=wrk(3)
	 h_b(3,int(wrk(1)))=wrk(4)
	 h_b(4,int(wrk(1)))=wrk(5)
	 h_b(5,int(wrk(1)))=wrk(6)
	 h_b(6,int(wrk(1)))=wrk(7)
	 h_b(7,int(wrk(1)))=wrk(8)
	 h_b(8,int(wrk(1)))=wrk(9)
	 h_b(9,int(wrk(1)))=wrk(10)
	 h_b(10,int(wrk(1)))=wrk(11)
  	 h_b(11,int(wrk(1)))=wrk(12)
         h_b(12,int(wrk(1)))=wrk(13)
	 h_b(13,int(wrk(1)))=wrk(14)
         h_b(14,int(wrk(1)))=wrk(15)
	goto 83

 84     nline=iline-1

	endif

      if (index(line,'The probability that a building').ne.0) then
       read(lurb,*)line
       iline=0
85     iline=iline+1
        read(lurb,*,ERR=86)(wrk(icol),icol=1,15)
	 d_b(1,int(wrk(1)))=wrk(2)
	 d_b(2,int(wrk(1)))=wrk(3)
	 d_b(3,int(wrk(1)))=wrk(4)
	 d_b(4,int(wrk(1)))=wrk(5)
	 d_b(5,int(wrk(1)))=wrk(6)
	 d_b(6,int(wrk(1)))=wrk(7)
	 d_b(7,int(wrk(1)))=wrk(8)
	 d_b(8,int(wrk(1)))=wrk(9)
	 d_b(9,int(wrk(1)))=wrk(10)
	 d_b(10,int(wrk(1)))=wrk(11)
	 d_b(11,int(wrk(1)))=wrk(12)
	 d_b(12,int(wrk(1)))=wrk(13)
	 d_b(13,int(wrk(1)))=wrk(14)
	 d_b(14,int(wrk(1)))=wrk(15)
	goto 85
 	
 86     nline=iline-1

	endif


      if (index(line,'Ground levels').ne.0) then

       ig=0
 87    ig=ig+1
         read(lurb,*,ERR=88)dzg_u(ig)
       go to 87
 88    ng_u=ig-1
      endif
	

      if (index(line,'Roof levels').ne.0) then
       ir=0
 89    ir=ir+1
         read(lurb,*,ERR=90)dzr_u(ir)
       go to 89
 90    nr_u=ir-1
      endif


      if (index(line,'Wall levels').ne.0) then

       iw=0
 91    iw=iw+1
         read(lurb,*,ERR=92)dzw_u(iw)
        go to 91
 92    nw_u=iw-1
       endif


       goto 10


 20    continue

      close(lurb)

! Computation of the urban levels height

      z_u(1)=0.

      do iz_u=1,nz_um
         z_u(iz_u+1)=z_u(iz_u)+dz_u
      enddo

! Normalisation of the building density

      do iclas=0,nclasm-1
         dtot=0.
         do ilu=1,nz_um
            dtot=dtot+d_b(ilu,iclas)
         enddo	
	 do ilu=1,nz_um
            if (dtot.eq.0.) then
	     d_b(ilu,iclas)=0.
	    else
	     d_b(ilu,iclas)=d_b(ilu,iclas)/dtot
	    endif
	 enddo
      enddo

      return
      end ! rpurbsoil

! ===6================================================================72
! ===6================================================================72


      subroutine view_factors(iurb,nz_u,id,dxy,z,ws, &
                              fww,fwg,fgw,fsg,fsw)

      implicit none

      include 'dim.h'

! -----------------------------------------------------------------------
!     Input
!------------------------------------------------------------------------

      integer iurb            ! Number of the urban class
      integer nz_u            ! Number of levels in the urban grid
      integer id              ! Street direction number
      real ws                 ! Street width
      real z(nz_um+1)         ! Height of the urban grid levels
      real dxy                ! Street lenght


! -----------------------------------------------------------------------
!     Output
!------------------------------------------------------------------------

!   fww,fwg,fgw,fsw,fsg are the view factors used to compute the long wave
!   and the short wave radation. They are the part of radiation from a surface
!   or from the sky to another surface.

      real fww(nz_um,nz_um,ndm,0:nclasm-1)        !  from wall to wall
      real fwg(nz_um,ndm,0:nclasm-1)              !  from wall to ground
      real fgw(nz_um,ndm,0:nclasm-1)              !  from ground to wall
      real fsw(nz_um,ndm,0:nclasm-1)              !  from sky to wall
      real fsg(ndm,0:nclasm-1)                    !  from sky to ground


! -----------------------------------------------------------------------
!     Local
!------------------------------------------------------------------------

      integer jz,iz

      real hut
      real f1,f2,f12,f23,f123,ftot
      real fprl,fnrm
      real a1,a2,a3,a4,a12,a23,a123

! -----------------------------------------------------------------------
!     This routine calculates the view factors
!------------------------------------------------------------------------

      hut=z(nz_u+1)

      do jz=1,nz_u

! radiation from wall to wall

         do iz=1,nz_u

            f123=fprl(dxy,abs(z(jz+1)-z(iz  )),ws)
            f23 =fprl(dxy,abs(z(jz+1)-z(iz+1)),ws)
            f12 =fprl(dxy,abs(z(jz  )-z(iz  )),ws)
            f2  =fprl(dxy,abs(z(jz  )-z(iz+1)),ws)

            a123=dxy*(abs(z(jz+1)-z(iz  )))
            a12 =dxy*(abs(z(jz  )-z(iz  )))
            a23 =dxy*(abs(z(jz+1)-z(iz+1)))
            a1  =dxy*(abs(z(iz+1)-z(iz  )))
            a2  =dxy*(abs(z(jz  )-z(iz+1)))
            a3  =dxy*(abs(z(jz+1)-z(jz  )))

            ftot=0.5*(a123*f123-a23*f23-a12*f12+a2*f2)/a1

            fww(iz,jz,id,iurb)=ftot*a1/a3

         enddo
	
! radiation from ground to wall

         f12=fnrm(z(jz+1),dxy,ws)
         f1 =fnrm(z(jz)  ,dxy,ws)

         a1 = ws*dxy

         a12= ws*dxy

         a4=(z(jz+1)-z(jz))*dxy

         ftot=(a12*f12-a12*f1)/a1

         fgw(jz,id,iurb)=ftot*a1/a4

!  radiation from sky to wall

         f12=fnrm(hut-z(jz)  ,dxy,ws)
         f1 =fnrm(hut-z(jz+1),dxy,ws)

         a1 = ws*dxy

         a12= ws*dxy

         a4 = (z(jz+1)-z(jz))*dxy

         ftot=(a12*f12-a12*f1)/a1

         fsw(jz,id,iurb)=ftot*a1/a4

      enddo

      do iz=1,nz_u

! radiation from wall to ground

         f12=fnrm(ws,dxy,z(iz+1))
         f1 =fnrm(ws,dxy,z(iz  ))

         a1= (z(iz+1)-z(iz) )*dxy

         a2 = z(iz)*dxy
         a12= z(iz+1)*dxy
         a4 = ws*dxy

         ftot=(a12*f12-a2*f1)/a1

         fwg(iz,id,iurb)=ftot*a1/a4

      enddo

! radiation from sky to ground

      fsg(id,iurb)=fprl(dxy,ws,hut)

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
       fprl=log( ( (1.+x**2)*(1.+y**2)/(1.+x**2+y**2) )**.5)+ &
            y*((1.+x**2)**.5)*atan(y/((1.+x**2)**.5))+ &
            x*((1.+y**2)**.5)*atan(x/((1.+y**2)**.5))- &
            y*atan(y)-x*atan(x)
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

	subroutine icBEP(iclas,nd_u,h_b,nz_u,z_u,d_b,strd_u,ws_u, &     !Input
      	                 ss_u,pb_u,fww,fwg,fgw,fsw,fsg)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT  SP 2040 MADRID                  +
!     +                        phone: ++34-9-13-46-62-99               +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!            Initialisation of BEP variables
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'


!Input
!-----
      integer iclas		          ! current landuse classe	
      integer nd_u(0:nclasm-1)            ! Number of street direction for each urban class
      real h_b(nz_um,0:nclasm-1)          ! Bulding's heights [m]
      integer nz_u(0:nclasm-1)            ! Number of layer in the urban grid
      real z_u(nz_um+1)                   ! Height of the urban grid levels (face)
      real d_b(nz_um,0:nclasm-1)          ! The probability that a building has an height h_b
      real strd_u(ndm,0:nclasm-1)         ! Street length (fix to greater value to the horizontal length of the cells)
      real ws_u(ndm,0:nclasm-1)           ! Street width [m]

!Output:
!------
      real ss_u(nz_um+1,0:nclasm-1)       ! The probability that a building has an height equal to z
      real pb_u(nz_um+1,0:nclasm-1)       ! The probability that a building has an height greater or equal to z

!   fww,fwg,fgw,fsw,fsg are the view factors used to compute the long wave
!   and the short wave radation. They are the part of radiation from a surface
!   or from the sky to another surface.

      real fww(nz_um,nz_um,ndm,0:nclasm-1)        !  from wall to wall
      real fwg(nz_um,ndm,0:nclasm-1)              !  from wall to ground
      real fgw(nz_um,ndm,0:nclasm-1)              !  from ground to wall
      real fsw(nz_um,ndm,0:nclasm-1)              !  from sky to wall
      real fsg(ndm,0:nclasm-1)                    !  from sky to ground


!Local:
!-----
      integer ilu,iz_u,id
      real hbmax


!-----------------------------------------------------------------------
	

         hbmax=0.
         nz_u(iclas)=0
         do ilu=1,nz_um
            if(h_b(ilu,iclas).gt.hbmax)hbmax=h_b(ilu,iclas)

	 enddo
 	
	
         do iz_u=1,nz_um
            if(z_u(iz_u+1).gt.hbmax)go to 87
	 enddo
 87      continue

	 nz_u(iclas)=iz_u+1

	    do iz_u=1,nz_u(iclas)
               ss_u(iz_u,iclas)=0.
               do ilu=1,nz_um
                  if(z_u(iz_u).le.h_b(ilu,iclas) &
                     .and.z_u(iz_u+1).gt.h_b(ilu,iclas))then
                        ss_u(iz_u,iclas)=ss_u(iz_u,iclas)+ &
      	                 		 d_b(ilu,iclas)
                  endif
               enddo
            enddo

            pb_u(1,iclas)=1.
            do iz_u=1,nz_u(iclas)
            pb_u(iz_u+1,iclas)=max(0.,pb_u(iz_u,iclas)-ss_u(iz_u,iclas))
            enddo

         do id=1,nd_u(iclas)

            call view_factors(iclas,nz_u(iclas),id,strd_u(id,iclas), &
                              z_u,ws_u(id,iclas), &
                              fww,fwg,fgw,fsg,fsw)

         enddo

	return
	end !icBEP
! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine ictemp (nx,ny,tgini_u,twini_u,trini_u,pthyd,prhyd, &
                         p0,rair,cp,tw_u,tr_u,tg_u,sfw,sfr,sfg)


      implicit none

      include 'dim.h'

! -----------------------------------------------------------------------
!     Input
!------------------------------------------------------------------------
      integer nx,ny                            ! Number of horizontal grid points
      real tgini_u(0:nclasm-1)                 ! Temperature inside the buildings behind the grounnd [K]
      real twini_u(0:nclasm-1)                 ! Temperature inside the buildings behind the wall [K]
      real trini_u(0:nclasm-1)     	       ! Temperature inside the buildings behind the roof [K]
      real prhyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic pressure
      real pthyd(0:nzm+1,0:nym+1,0:nxm+1)      ! hydrostatic potential temperature
      real p0                                  ! pressure at sea level in Pa
      real rair
      real cp

! -----------------------------------------------------------------------
!     Output
!------------------------------------------------------------------------

      real tw_u(0:nclasm-1,2*ndm,nz_um,nwm,0:nxm+1,0:nym+1)  ! Temperature inside the building's wall [K]
      real tr_u(0:nclasm-1,ndm,nz_um+1,nrm,0:nxm+1,0:nym+1)  ! Temperature inside the building's roof [K]
      real tg_u(0:nclasm-1,ndm,ngm,0:nxm+1,0:nym+1)          ! Temperature in the ground [K]
      real sfw(0:nclasm-1,2*ndm,nz_um,0:nxm+1,0:nym+1)        ! sensible heat flux from walls
      real sfr(0:nclasm-1,ndm,nz_um+1,0:nxm+1,0:nym+1)        ! sensible heat flux from roofs
      real sfg(0:nclasm-1,ndm,0:nxm+1,0:nym+1)                ! sensible heat flux from ground (road)

! -----------------------------------------------------------------------
!     Local
!------------------------------------------------------------------------

      integer ix,iy,iz_u,iw,ir,ig,id,iclas

! -----------------------------------------------------------------------
! This routine initialise the temperature for the walls, roofs and ground
!------------------------------------------------------------------------

      do ix=1,nx
      do iy=1,ny
      do iw=1,nwm
      do iz_u=1,nz_um
      do id=1,2*ndm
      do iclas=0,nclasm-1
       tw_u(iclas,id,iz_u,iw,ix,iy)=twini_u(iclas)
      end do
      end do
      end do
      end do
      end do
      end do

      do ix=1,nx
      do iy=1,ny
      do ir=1,nrm
      do iz_u=1,nz_um+1
      do id=1,ndm
      do iclas=0,nclasm-1
       tr_u(iclas,id,iz_u,ir,ix,iy)=trini_u(iclas)
      end do
      end do
      end do
      end do
      end do
      end do

      do ix=1,nx
      do iy=1,ny
      do ig=1,ngm
      do id=1,ndm
      do iclas=0,nclasm-1
       tg_u(iclas,id,ig,ix,iy)=(pthyd(1,iy,ix)+tgini_u(iclas))* &
                                (prhyd(1,iy,ix)/p0)**(rair/cp)

      end do
      end do
      end do
      end do
      end do

      do ix=1,nx
      do iy=1,ny
      do iz_u=1,nz_um
      do id=1,2*ndm
      do iclas=0,nclasm-1
       sfw(iclas,id,iz_u,ix,iy)=0.
      end do
      end do
      end do
      end do
      end do

      do ix=1,nx
      do iy=1,ny
      do iz_u=1,nz_um+1
      do id=1,ndm
      do iclas=0,nclasm-1
       sfr(iclas,id,iz_u,ix,iy)=0.
      end do
      end do
      end do
      end do
      end do


      do ix=1,nx
      do iy=1,ny
      do id=1,ndm
      do iclas=0,nclasm-1
       sfg(iclas,id,ix,iy)=0.
      end do
      end do
      end do
      end do


      return
      end !subroutine ictemp

! ===6=8===============================================================72
! ===6=8===============================================================72
       subroutine param(iurb,nz,nd,ng,nr,nw, &
                        csg_u,csg,alag_u,alag,csr_u,csr, &
                        alar_u,alar,csw_u,csw,alaw_u,alaw, &
                        ws_u,ws,bs_u,bs,z0g_u,z0r_u,z0, &
                        strd_u,strd,drst_u,drst,ss_u,ss,pb_u,pb)

! ----------------------------------------------------------------------
!    This routine prepare some usefull parameters
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer iurb                      ! Current urban class
      integer nz                        ! Number of vertical urban levels in the current class
      integer ng                        ! Number of layers in the ground
      integer nw                        ! Number of layers in the walls
      integer nr                        ! Number of layers in the roofs
      integer nd                        ! Number of street direction for the current urban class
      real alag_u(0:nclasm-1)           ! Ground thermal diffusivity [m^2 s^-1]
      real alar_u(0:nclasm-1)           ! Roof thermal diffusivity [m^2 s^-1]
      real alaw_u(0:nclasm-1)           ! Wall thermal diffusivity [m^2 s^-1]
      real bs_u(ndm,0:nclasm-1)         ! Building width
      real csg_u(0:nclasm-1)            ! Specific heat of the ground material [J m^3 K^-1]
      real csr_u(0:nclasm-1)            ! Specific heat of the roof material [J m^3 K^-1]
      real csw_u(0:nclasm-1)            ! Specific heat of the wall material [J m^3 K^-1]
      real drst_u(ndm,0:nclasm-1)       ! Street direction
      real strd_u(ndm,0:nclasm-1)       ! Street length
      real ws_u(ndm,0:nclasm-1)         ! Street width
      real z0g_u(0:nclasm-1)            ! The ground's roughness length
      real z0r_u(0:nclasm-1)            ! The roof's roughness length
      real ss_u(nz_um+1,0:nclasm-1)     ! The probability that a building has an height equal to "z"
      real pb_u(nz_um+1,0:nclasm-1)     ! The probability that a building has an height greater or equal to "z"

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real alag(ngm)           ! Ground thermal diffusivity at each ground levels
      real alar(nrm)           ! Roof thermal diffusivity at each roof levels
      real alaw(nwm)           ! Wall thermal diffusivity at each wall levels
      real csg(ngm)            ! Specific heat of the ground material at each ground levels
      real csr(nrm)            ! Specific heat of the roof material at each roof levels
      real csw(nwm)            ! Specific heat of the wall material at each wall levels
      real bs(ndm)              ! Building width for the current urban class
      real drst(ndm)            ! street directions for the current urban class
      real strd(ndm)            ! Street lengths for the current urban class
      real ws(ndm)              ! Street widths of the current urban class
      real z0(ndm,nz_um+1)      ! Roughness lengths "profiles"
      real ss(nz_um+1)          ! Probability to have a building with height h
      real pb(nz_um+1)          ! Probability to have a building with an height equal

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer id,ig,ir,iw,iz

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

      do iz=1,nz+1
         ss(iz)=ss_u(iz,iurb)
         pb(iz)=pb_u(iz,iurb)
      end do

       do ig=1,ng
        csg(ig)=csg_u(iurb)
        alag(ig)=alag_u(iurb)
       enddo

       do ir=1,nr
        csr(ir)=csr_u(iurb)
        alar(ir)=alar_u(iurb)
       enddo

       do iw=1,nw
        csw(iw)=csw_u(iurb)
        alaw(iw)=alaw_u(iurb)
       enddo

       do id=1,nd
        z0(id,1)=z0g_u(iurb)
        do iz=2,nz+1
         z0(id,iz)=z0r_u(iurb)
        enddo
       enddo

       do id=1,nd
        ws(id)=ws_u(id,iurb)
        bs(id)=bs_u(id,iurb)
        strd(id)=strd_u(id,iurb)
        drst(id)=drst_u(id,iurb)
       enddo

	
       return
       end !subroutine param

! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine interpol(nz,nz_u,z,z_u,c,c_u)

! ----------------------------------------------------------------------
!  This routine interpolate parameters from the "mesoscale grid" to
!  the "urban grid".
!  See p300 Appendix B.1 of the BLM paper.
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
! Data relative to the "mesoscale grid"
      integer nz            ! Number of levels
      real z(nz+1)          ! Altitude of the cell interface
      real c(nzm)            ! Parameter which has to be interpolated
! Data relative to the "urban grid"
      integer nz_u          ! Number of levels
      real z_u(nz_um+1)     ! Height of the urban grid levels (face)

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real c_u(nz_um)        ! Interpolated paramters in the "urban grid"

! LOCAL:
! ----------------------------------------------------------------------
      integer iz_u,iz
      real ctot,dz

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

       do iz_u=1,nz_u
        ctot=0.
        do iz=1,nz
         dz=max(min(z(iz+1),z_u(iz_u+1))-max(z(iz),z_u(iz_u)),0.)
         ctot=ctot+c(iz)*dz
        enddo
        c_u(iz_u)=ctot/(z_u(iz_u+1)-z_u(iz_u))
       enddo

       return
       end !subroutine interpol

! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine modif_rad(iurb,nd,nz_u,nw,ng,z,ws,drst,strd,ss,pb, &
                           sigma,tw,tg,albg,albw,emw,emg, &
                           fww,fwg,fgw,fsw,fsg, &
                           zr,deltar,ah, &
                           rs,rl,rsw,rsg,rlw,rlg)

! ----------------------------------------------------------------------
! This routine computes the modification of the short wave and
!  long wave radiation due to the buildings.
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer iurb              ! current urban class
      integer nd                ! Number of street direction for the current urban class
      integer ng                ! number of layers in the ground
      integer nw                ! number of layers in the walls
      integer nz_u              ! Number of layer in the urban grid
      real sigma
      real z(nz_um+1)           ! Height of the urban grid levels
      real ws(ndm)              ! Street widths of the current urban class
      real drst(ndm)            ! street directions for the current urban class
      real strd(ndm)            ! Street lengths for the current urban class
      real ss(nz_um+1)          ! probability to have a building with height h
      real pb(nz_um+1)          ! probability to have a building with an height equal
      real tw(2*ndm,nz_um,nwm)  ! Temperature in each layer of the wall [K]
      real tg(ndm,ngm)          ! Temperature in each layer of the ground [K]
      real albg                 ! Albedo of the ground for the current urban class
      real albw                 ! Albedo of the wall for the current urban class
      real emg                  ! Emissivity of ground for the current urban class
      real emw                  ! Emissivity of wall for the current urban class
      real fww(nz_um,nz_um,ndm,0:nclasm-1)        !  from wall to wall
      real fwg(nz_um,ndm,0:nclasm-1)              !  from wall to ground
      real fgw(nz_um,ndm,0:nclasm-1)              !  from ground to wall
      real fsw(nz_um,ndm,0:nclasm-1)              !  from sky to wall
      real fsg(ndm,0:nclasm-1)                    !  from sky to ground
      real ah                   ! Hour angle (it should come from the radiation routine)
      real zr                   ! zenith angle
      real deltar               ! Declination of the sun
      real rs                   ! solar radiation
      real rl                   ! downward flux of the longwave radiation
! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real rlg(ndm)             ! Long wave radiation at the ground
      real rlw(2*ndm,nz_um)     ! Long wave radiation at the walls
      real rsg(ndm)             ! Short wave radiation at the ground
      real rsw(2*ndm,nz_um)     ! Short wave radiation at the walls

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------

      integer id,iz

!  Calculation of the shadow effects
!      ah=0.001
      call shadow_mas(nd,nz_u,zr,deltar,ah,drst,ws,ss,z, &
                      rs,rsw,rsg)

! Calculation of the reflection effects
!            rl=350.

      do id=1,nd

         call long_rad(iurb,nz_u,nw,ng,id,emw,emg,sigma, &
                       fwg,fww,fgw,fsw,fsg,tg,tw,rlg,rlw,rl,pb)

         call short_rad(iurb,nz_u,id,albw,albg,fwg,fww,fgw,rsg,rsw,pb)

      enddo
!cccccccccccc

!         rsg(1)=rs
!         rlg(1)=rl
!         do iz=1,nz_um
!          rsw(1,iz)=rs
!          rsw(2,iz)=rs
!          rlw(1,iz)=rl
!          rlw(2,iz)=rl
!         enddo

!ccccccccccccccccc
      return
      end !subroutine modif_rad


! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine shadow_mas(nd,nz_u,zr,deltar,ah,drst,ws,ss,z, &
                            rs,rsw,rsg)

! ----------------------------------------------------------------------
!         Modification of short wave radiation to take into account
!         the shadow produced by the buildings
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'


! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer nd                ! Number of street direction for the current urban class
      integer nz_u              ! number of vertical layers defined in the urban grid
      real ah                   ! Hour angle (it should come from the radiation routine)
      real deltar               ! Declination of the sun
      real drst(ndm)            ! street directions for the current urban class
      real rs                   ! solar radiation
      real ss(nz_um+1)          ! probability to have a building with height h
      real ws(ndm)              ! Street width of the current urban class
      real z(nz_um+1)           ! Height of the urban grid levels
      real zr                   ! zenith angle

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real rsg(ndm)             ! Short wave radiation at the ground
      real rsw(2*ndm,nz_um)     ! Short wave radiation at the walls

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer id,iz,jz
      real aae,aaw,bbb,phix,rd,rtot,wsd
      real pi
      parameter (pi=3.1415926535897932384626433832795)

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

      if(rs.eq.0)then
         do id=1,nd
            rsg(id)=0.
            do iz=1,nz_u
               rsw(2*id-1,iz)=0.
               rsw(2*id,iz)=0.
            enddo
         enddo
      else
!test
         bbb=asin(cos(deltar)*sin(ah)/sin(zr))
         phix=zr

         do id=1,nd

            rsg(id)=0.

            aae=bbb-drst(id)
            aaw=bbb-drst(id)+pi

            do iz=1,nz_u
               rsw(2*id-1,iz)=0.
               rsw(2*id,iz)=0.

               do jz=1,nz_u
                  call shade_wall(z(iz),z(iz+1),z(jz+1),phix,aae, &
                       ws(id),rd)
                  rsw(2*id-1,iz)=rsw(2*id-1,iz)+rs*rd*ss(jz+1)
                  call shade_wall(z(iz),z(iz+1),z(jz+1),phix,aaw, &
                       ws(id),rd)
                  rsw(2*id,iz)=rsw(2*id,iz)+rs*rd*ss(jz+1)
               enddo

            enddo

            wsd=abs(ws(id)/sin(aae))

            do jz=1,nz_u
               rd=max(0.,wsd-z(jz+1)*tan(phix))
               rsg(id)=rsg(id)+rs*rd*ss(jz+1)/wsd
            enddo

            rtot=0.

            do iz=1,nz_u
               rtot=rtot+(rsw(2*id,iz)+rsw(2*id-1,iz))* &
                          (z(iz+1)-z(iz))
            enddo

            rtot=rtot+rsg(id)*ws(id)

         enddo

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

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      real aa                   ! Angle between the sun direction and the face of the wall (A12)
      real hu                   ! Height of the building that generates the shadow
      real phix                 ! Solar zenith angle
      real ws                   ! Width of the street
      real z1                   ! Height of the level z(iz)
      real z2                   ! Height of the level z(iz+1)

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real rd                   ! Ratio between (x1-x2)/(z2-z1), see Fig. 1A.
                                ! Multiplying rd by rs (radiation flux
                                ! density on a horizontal surface) gives
                                ! the radiation flux density on the
                                ! portion of wall between z1 and z2.
! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      real x1,x2                ! x1,x2 see Fig. A1.

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

      x1=min((hu-z1)*tan(phix),max(0.,ws/sin(aa)))

      x2=max((hu-z2)*tan(phix),0.)

      rd=max(0.,sin(aa)*(max(0.,x1-x2))/(z2-z1))

      return
      end !subroutine shade_wall

! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine long_rad(iurb,nz_u,nw,ng,id,emw,emg,sigma, &
                          fwg,fww,fgw,fsw,fsg,tg,tw,rlg,rlw,rl,pb)

! ----------------------------------------------------------------------
! This routine computes the effects of the reflections of long-wave
! radiation in the street canyon by solving the system
! of 2*nz_u+1 eqn. in 2*nz_u+1
! unkonwn defined in A4, A5 and A6 of the paper (pages 295 and 296).
! The system is solved by solving A X= B,
! with A matrix B vector, and X solution.
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'


! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      real sigma
      real emg                                    ! Emissivity of ground for the current urban class
      real emw                                    ! Emissivity of wall for the current urban class
      real fww(nz_um,nz_um,ndm,0:nclasm-1)        !  from wall to wall
      real fwg(nz_um,ndm,0:nclasm-1)              !  from wall to ground
      real fgw(nz_um,ndm,0:nclasm-1)              !  from ground to wall
      real fsw(nz_um,ndm,0:nclasm-1)              !  from sky to wall
      real fsg(ndm,0:nclasm-1)                    !  from sky to ground
      integer id                                  ! Current street direction
      integer iurb                                ! Current urban class
      integer ng                                  ! Number of layers in the ground
      integer nw                                  ! Number of layers in the walls
      integer nz_u                                ! Number of layer in the urban grid
      real pb(nz_um+1)                            ! Probability to have a building with an height equal
      real rl                                     ! Downward flux of the longwave radiation
      real tg(ndm,ngm)                            ! Temperature in each layer of the ground [K]
      real tw(2*ndm,nz_um,nwm)                    ! Temperature in each layer of the wall [K]


! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real rlg(ndm)                   ! Long wave radiation at the ground
      real rlw(2*ndm,nz_um)           ! Long wave radiation at the walls

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer i,j
      real*8 aaa(2*nz_um+1,2*nz_um+1)   ! terms of the matrix
      real*8 bbb(2*nz_um+1)             ! terms of the vector

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

! west wall

      do i=1,nz_u

        do j=1,nz_u
         aaa(i,j)=0.
        enddo

        aaa(i,i)=1.

        do j=nz_u+1,2*nz_u
         aaa(i,j)=-(1.-emw)*fww(j-nz_u,i,id,iurb)*pb(j-nz_u+1)
        enddo

        aaa(i,2*nz_u+1)=-(1.-emg)*fgw(i,id,iurb)*pb(i+1)



        bbb(i)=fsw(i,id,iurb)*rl+emg*fgw(i,id,iurb)*sigma*tg(id,ng)**4

        do j=1,nz_u
         bbb(i)=bbb(i)+pb(j+1)*emw*sigma*fww(j,i,id,iurb)* &
                tw(2*id,j,nw)**4+ &
                fww(j,i,id,iurb)*rl*(1.-pb(j+1))
        enddo

       enddo

! east wall

       do i=1+nz_u,2*nz_u

        do j=1,nz_u
         aaa(i,j)=-(1.-emw)*fww(j,i-nz_u,id,iurb)*pb(j+1)
        enddo

        do j=1+nz_u,2*nz_u
         aaa(i,j)=0.
        enddo

        aaa(i,i)=1.

        aaa(i,2*nz_u+1)=-(1.-emg)*fgw(i-nz_u,id,iurb)*pb(i-nz_u+1)

        bbb(i)=fsw(i-nz_u,id,iurb)*rl+ &
               emg*fgw(i-nz_u,id,iurb)*sigma*tg(id,ng)**4

        do j=1,nz_u
         bbb(i)=bbb(i)+pb(j+1)*emw*sigma*fww(j,i-nz_u,id,iurb)* &
                 tw(2*id-1,j,nw)**4+ &
                 fww(j,i-nz_u,id,iurb)*rl*(1.-pb(j+1))
        enddo

       enddo

! ground

       do j=1,nz_u
        aaa(2*nz_u+1,j)=-(1.-emw)*fwg(j,id,iurb)*pb(j+1)
       enddo

       do j=nz_u+1,2*nz_u
        aaa(2*nz_u+1,j)=-(1.-emw)*fwg(j-nz_u,id,iurb)*pb(j-nz_u+1)
       enddo

       aaa(2*nz_u+1,2*nz_u+1)=1.

       bbb(2*nz_u+1)=fsg(id,iurb)*rl

       do i=1,nz_u
        bbb(2*nz_u+1)=bbb(2*nz_u+1)+emw*sigma*fwg(i,id,iurb)*pb(i+1)* &
                       (tw(2*id-1,i,nw)**4+tw(2*id,i,nw)**4)+ &
                       2.*fwg(i,id,iurb)*(1.-pb(i+1))*rl
       enddo




       call gaussj(aaa,2*nz_u+1,bbb,2*nz_um+1)



       do i=1,nz_u
        rlw(2*id-1,i)=bbb(i)
       enddo

       do i=nz_u+1,2*nz_u
        rlw(2*id,i-nz_u)=bbb(i)
       enddo

       rlg(id)=bbb(2*nz_u+1)

       return
       end !subroutine long_rad

! ===6=8===============================================================72
! ===6=8===============================================================72

       subroutine short_rad(iurb,nz_u,id,albw, &
                            albg,fwg,fww,fgw,rsg,rsw,pb)

! ----------------------------------------------------------------------
! This routine computes the effects of the reflections of short-wave
! (solar) radiation in the street canyon by solving the system
! of 2*nz_u+1 eqn. in 2*nz_u+1
! unkonwn defined in A4, A5 and A6 of the paper (pages 295 and 296).
! The system is solved by solving A X= B,
! with A matrix B vector, and X solution.
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      real albg                                   ! Albedo of the ground for the current urban class
      real albw                                   ! Albedo of the wall for the current urban class
      real fww(nz_um,nz_um,ndm,0:nclasm-1)        !  from wall to wall
      real fwg(nz_um,ndm,0:nclasm-1)              !  from wall to ground
      real fgw(nz_um,ndm,0:nclasm-1)              !  from ground to wall
      integer id                                  ! current street direction
      integer iurb                                ! current urban class
      integer nz_u                                ! Number of layer in the urban grid
      real pb(nz_um+1)                            ! probability to have a building with an height equal

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real rsg(ndm)             ! Short wave radiation at the ground
      real rsw(2*ndm,nz_um)     ! Short wave radiation at the walls

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer i,j
      real*8 aaa(2*nz_um+1,2*nz_um+1)  ! terms of the matrix
      real*8 bbb(2*nz_um+1)            ! terms of the vector

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------


! west wall

      do i=1,nz_u
         do j=1,nz_u
            aaa(i,j)=0.
         enddo

         aaa(i,i)=1.

         do j=nz_u+1,2*nz_u
            aaa(i,j)=-albw*fww(j-nz_u,i,id,iurb)*pb(j-nz_u+1)
         enddo

         aaa(i,2*nz_u+1)=-albg*fgw(i,id,iurb)
         bbb(i)=rsw(2*id-1,i)

      enddo

! east wall

      do i=1+nz_u,2*nz_u
         do j=1,nz_u
            aaa(i,j)=-albw*fww(j,i-nz_u,id,iurb)*pb(j+1)
         enddo

         do j=1+nz_u,2*nz_u
            aaa(i,j)=0.
         enddo

        aaa(i,i)=1.
        aaa(i,2*nz_u+1)=-albg*fgw(i-nz_u,id,iurb)
        bbb(i)=rsw(2*id,i-nz_u)

      enddo

! ground

      do j=1,nz_u
         aaa(2*nz_u+1,j)=-albw*fwg(j,id,iurb)*pb(j+1)
      enddo

      do j=nz_u+1,2*nz_u
         aaa(2*nz_u+1,j)=-albw*fwg(j-nz_u,id,iurb)*pb(j-nz_u+1)
      enddo

      aaa(2*nz_u+1,2*nz_u+1)=1.
      bbb(2*nz_u+1)=rsg(id)

      call gaussj(aaa,2*nz_u+1,bbb,2*nz_um+1)

      do i=1,nz_u
         rsw(2*id-1,i)=bbb(i)
      enddo

      do i=nz_u+1,2*nz_u
         rsw(2*id,i-nz_u)=bbb(i)
      enddo

      rsg(id)=bbb(2*nz_u+1)

      return
      end !subroutine short_rad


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

!      include 'wind.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer np
      real*8 a(np,np)

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real*8 b(np)

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer nm
      parameter (nm=150)

      real*8 big,dum
      integer i,icol,irow
      integer j,k,l,ll,n
      integer ii,jj
      integer ipiv(nm)
      real*8 pivinv

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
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

      subroutine gaussj_new(a,n,b,np)

! ----------------------------------------------------------------------
! This routine solve a linear system of n equations of the form
!              A X = B
!  where  A is a matrix a(i,j)
!         B a vector and X the solution
! In output b is replaced by the solution
! ----------------------------------------------------------------------

      implicit none

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer np
      real*8 a(np,np)

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real*8 b(np)

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer nmax,p,q
      parameter (nmax=150)

      real big,dum
      integer i,icol,irow
      integer j,k,l,ll,n
      integer ipiv(nmax)
      integer ii,jj
      real pivinv

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------



      do j=1,n
         ipiv(j)=0.
      enddo

      do i=1,n
         big=0.
         do j=1,n
            if(ipiv(j).ne.1)then
               do k=1,n
                  ipiv(k)=0.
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

      subroutine surf_temp(rair,cp,nz_u,nd,pr,dt,ss,rs,rl,rsg,rlg,rsw, &
                           rlw,sigma, &
                           ng,tg,alag,csg,emg,albg,dzg_u,ptg,sfg, &
                           nr,tr,alar,csr,emr,albr,dzr_u,ptr,sfr, &
                           nw,tw,alaw,csw,emw,albw,dzw_u,ptw,sfw)


! ----------------------------------------------------------------------
! Computation of the surface temperatures for walls, ground and roofs
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer nz_u              ! Number of vertical layers defined in the urban grid
      integer nd                ! Number of street direction for the current urban class
      integer ng                ! Number of layers in the ground
      integer nr                ! Number of layers in the roofs
      integer nw                ! Number of layers in the walls
      real sigma
      real rair
      real cp
      real alag(ngm)            ! Ground thermal diffusivity for the current urban class [m^2 s^-1]
      real alar(nrm)            ! Roof thermal diffusivity for the current urban class [m^2 s^-1]
      real alaw(nwm)            ! Wall thermal diffusivity for the current urban class [m^2 s^-1]
      real albg                 ! Albedo of the ground for the current urban class
      real albr                 ! Albedo of the roof for the current urban class
      real albw                 ! Albedo of the wall for the current urban class
      real csg(ngm)             ! Specific heat of the ground material of the current urban class [J m^3 K^-1]
      real csr(nrm)             ! Specific heat of the roof material for the current urban class [J m^3 K^-1]
      real csw(nwm)             ! Specific heat of the wall material for the current urban class [J m^3 K^-1]
      real dt                   ! Time step
      real emg                  ! Emissivity of ground for the current urban class
      real emr                  ! Emissivity of roof for the current urban class
      real emw                  ! Emissivity of wall for the current urban class
      real pr(nz_um)            ! Air pressure
      real rs                   ! Solar radiation
      real rl                   ! Downward flux of the longwave radiation
      real rlg(ndm)             ! Long wave radiation at the ground
      real rlw(2*ndm,nz_um)     ! Long wave radiation at the walls
      real rsg(ndm)             ! Short wave radiation at the ground
      real rsw(2*ndm,nz_um)     ! Short wave radiation at the walls
      real sfg(ndm)             ! Sensible heat flux from ground (road)
      real sfr(ndm,nz_um+1)     ! Sensible heat flux from roofs
      real sfw(2*ndm,nz_um)     ! Sensible heat flux from walls
      real ss(nz_um+1)          ! Probability to have a building with height h
      real tg(ndm,ngm)          ! Temperature in each layer of the ground [K]
      real tr(ndm,nz_um+1,nrm ) ! Temperature in each layer of the roof [K]
      real tw(2*ndm,nz_um,nwm)  ! Temperature in each layer of the wall [K]
      real dzg_u(ngm)           ! Space discretisation of the urban ground
      real dzr_u(nrm)           ! Space discretisation of the roof
      real dzw_u(nwm)           ! Space discretisation of the wall      	


! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real ptg(ndm)             ! Ground potential temperatures
      real ptr(ndm,nz_um+1)     ! Roof potential temperatures
      real ptw(2*ndm,nz_um)     ! Walls potential temperatures

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer id,ig,ir,iw,iz
      real rcp
      real gfg(ndm)             ! Heat flux transferred from the surface of the ground (road) toward the interior
      real gfr(ndm,nz_um+1)     ! Heat flux transferred from the surface of the roof toward the interior
      real gfw(2*ndm,nz_um)     ! Heat flux transfered from the surface of the walls toward the interior
      real rtg(ndm)             ! Total radiation at ground(road) surface (solar+incoming long+outgoing long)
      real rtr(ndm,nz_um+1)     ! Total radiation at roof surface (solar+incoming long+outgoing long)
      real rtw(2*ndm,nz_um)     ! Radiation at walls surface (solar+incoming long+outgoing long)
      real tg_tmp(ngm)
      real tr_tmp(nrm)
      real tw_tmp(nwm)


! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------
      rcp=rair/cp
  	


      do id=1,nd

!      Calculation for the ground surfaces

       do ig=1,ng
        tg_tmp(ig)=tg(id,ig)
       end do

       call soil_temp(rcp,ng,dzg_u,tg_tmp,ptg(id),alag,csg, &
                      sigma,rsg(id),rlg(id),pr(1), &
                      dt,emg,albg, &
                      rtg(id),sfg(id),gfg(id))


       do ig=1,ng
        tg(id,ig)=tg_tmp(ig)
       end do

!      Calculation for the roofs surfaces

       do iz=2,nz_u

        if(ss(iz).gt.0.)then
	
         do ir=1,nr
          tr_tmp(ir)=tr(id,iz,ir)
         end do

         call soil_temp(rcp,nr,dzr_u,tr_tmp,ptr(id,iz), &
                        alar,csr,sigma,rs,rl,pr(iz),dt,emr,albr, &
                        rtr(id,iz),sfr(id,iz),gfr(id,iz))

         do ir=1,nr
          tr(id,iz,ir)=tr_tmp(ir)
         end do

        end if

       end do !iz

!      Calculation for the walls surfaces

       do iz=1,nz_u

        do iw=1,nw
         tw_tmp(iw)=tw(2*id-1,iz,iw)
        end do
	
        call soil_temp(rcp,nw,dzw_u,tw_tmp,ptw(2*id-1,iz),alaw, &
                       csw,sigma, &
                       rsw(2*id-1,iz),rlw(2*id-1,iz), &
                       pr(iz),dt,emw, &
                 albw,rtw(2*id-1,iz),sfw(2*id-1,iz),gfw(2*id-1,iz))

        do iw=1,nw
         tw(2*id-1,iz,iw)=tw_tmp(iw)
        end do

        do iw=1,nw
         tw_tmp(iw)=tw(2*id,iz,iw)
        end do

        call soil_temp(rcp,nw,dzw_u,tw_tmp,ptw(2*id,iz),alaw, &
                       csw,sigma, &
                       rsw(2*id,iz),rlw(2*id,iz), &
                       pr(iz),dt,emw, &
                albw,rtw(2*id,iz),sfw(2*id,iz),gfw(2*id,iz))

         do iw=1,nw
          tw(2*id,iz,iw)=tw_tmp(iw)
         end do

        end do !iz
	
      end do !id

      return
      end !subroutine surf_temp

! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine soil_temp(rcp,nz,dz,temp,pt,ala,cs,sigma, &
                           rs,rl,press,dt,em,alb,rt,sf,gf)

! ----------------------------------------------------------------------
! This routine solves the Fourier diffusion equation for heat in
! the material (wall, roof, or ground). Resolution is done implicitely.
! Boundary conditions are:
! - fixed temperature at the interior
! - energy budget at the surface
! ----------------------------------------------------------------------

      implicit none



! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer nz                ! Number of layers
      real rcp
      real ala(nz)              ! Thermal diffusivity in each layers [m^2 s^-1]
      real alb                  ! Albedo of the surface
      real sigma
      real cs(nz)               ! Specific heat of the material [J m^3 K^-1]
      real dt                   ! Time step
      real em                   ! Emissivity of the surface
      real press                ! Pressure at ground level
      real rl                   ! Downward flux of the longwave radiation
      real rs                   ! Solar radiation
      real sf                   ! Sensible heat flux at the surface
      real temp(nz)             ! Temperature in each layer [K]
      real dz(nz)               ! Layer sizes [m]


! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real gf                   ! Heat flux transferred from the surface toward the interior
      real pt                   ! Potential temperature at the surface
      real rt                   ! Total radiation at the surface (solar+incoming long+outgoing long)

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer iz
      real a(nz,3)
      real alpha
      real c(nz)
      real cddz(nz+2)
      real tsig

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

      tsig=temp(nz)
      alpha=(1.-alb)*rs+em*rl-em*sigma*(tsig**4)+sf

! Compute cddz=2*cd/dz

      cddz(1)=ala(1)/dz(1)
      do iz=2,nz
         cddz(iz)=2.*ala(iz)/(dz(iz)+dz(iz-1))
      enddo
!        cddz(nz+1)=ala(nz+1)/dz(nz)

      a(1,1)=0.
      a(1,2)=1.
      a(1,3)=0.
      c(1)=temp(1)

      do iz=2,nz-1
         a(iz,1)=-cddz(iz)*dt/dz(iz)
         a(iz,2)=1+dt*(cddz(iz)+cddz(iz+1))/dz(iz)
         a(iz,3)=-cddz(iz+1)*dt/dz(iz)
         c(iz)=temp(iz)
      enddo

      a(nz,1)=-dt*cddz(nz)/dz(nz)
      a(nz,2)=1.+dt*cddz(nz)/dz(nz)
      a(nz,3)=0.
      c(nz)=temp(nz)+dt*alpha/cs(nz)/dz(nz)

      call invert(nz,a,c,temp)

      pt=temp(nz)*(press/1.e+5)**(-rcp)

      rt=(1.-alb)*rs+em*rl-em*sigma*(tsig**4)

      gf=-cddz(nz)*(temp(nz)-temp(nz-1))*cs(nz)

      return
      end !subroutine soil_temp

! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine invert(n,a,c,x)

! ----------------------------------------------------------------------
!        Inversion and resolution of a tridiagonal matrix
!                   A X = C
! ----------------------------------------------------------------------

      implicit none

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
       integer n
       real a(n,3)              !  a(*,1) lower diagonal (Ai,i-1)
                                !  a(*,2) principal diagonal (Ai,i)
                                !  a(*,3) upper diagonal (Ai,i+1)
       real c(n)

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
       real x(n)

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
       integer i

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

       do i=n-1,1,-1
          c(i)=c(i)-a(i,3)*c(i+1)/a(i+1,2)
          a(i,2)=a(i,2)-a(i,3)*a(i+1,1)/a(i+1,2)
       enddo

       do i=2,n
          c(i)=c(i)-a(i,1)*c(i-1)/a(i-1,2)
       enddo

       do i=1,n
          x(i)=c(i)/a(i,2)
       enddo

       return
       end !subroutine invert


! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine buildings(grav,cp,vk,ss,nd,nz,dz,z0,ua_u, &
                           va_u,pt_u,pt0_u, &
                           ptg,ptr,da_u,ptw, &
                           drst,uva_u,vva_u,uvb_u,vvb_u, &
                           tva_u,tvb_u,evb_u, &
                           uhb_u,vhb_u,thb_u,ehb_u)

! ----------------------------------------------------------------------
! This routine computes the sources or sinks of the different quantities
! on the urban grid. The actual calculation is done in the subroutines
! called flux_wall, and flux_flat.
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer nd                ! Number of street direction for the current urban class
      integer nz                ! number of vertical space steps
      real grav
      real cp
      real vk                   ! Von Karmann constant
      real ua_u(nz_um)          ! Wind speed in the x direction on the urban grid
      real va_u(nz_um)          ! Wind speed in the y direction on the urban grid
      real da_u(nz_um)          ! air density on the urban grid
      real drst(ndm)            ! Street directions for the current urban class
      real dz
      real pt_u(nz_um)          ! Potential temperature on the urban grid
      real pt0_u(nz_um)         ! reference potential temperature on the urban grid
      real ptg(ndm)             ! Ground potential temperatures
      real ptr(ndm,nz_um+1)     ! Roof potential temperatures
      real ptw(2*ndm,nz_um)     ! Walls potential temperatures
      real ss(nz_um+1)          ! probability to have a building with height h
      real z0(ndm,nz_um+1)      ! Roughness lengths "profiles"


! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
! Explicit and implicit component of the momentum, temperature and TKE sources or sinks on
! vertical surfaces (walls) and horizontal surfaces (roofs and street)
! The fluxes can be computed as follow: Fluxes of X = A*X + B
!  Example: Momentum fluxes on vertical surfaces = uva_u * ua_u + uvb_u

      real uhb_u(ndm,nz_um+1)   ! U (wind component) Horizontal surfaces, B (explicit) term
      real uva_u(2*ndm,nz_um)   ! U (wind component)   Vertical surfaces, A (implicit) term
      real uvb_u(2*ndm,nz_um)   ! U (wind component)   Vertical surfaces, B (explicit) term
      real vhb_u(ndm,nz_um+1)   ! V (wind component) Horizontal surfaces, B (explicit) term
      real vva_u(2*ndm,nz_um)   ! V (wind component)   Vertical surfaces, A (implicit) term
      real vvb_u(2*ndm,nz_um)   ! V (wind component)   Vertical surfaces, B (explicit) term
      real thb_u(ndm,nz_um+1)   ! Temperature        Horizontal surfaces, B (explicit) term
      real tva_u(2*ndm,nz_um)   ! Temperature          Vertical surfaces, A (implicit) term
      real tvb_u(2*ndm,nz_um)   ! Temperature          Vertical surfaces, B (explicit) term
      real ehb_u(ndm,nz_um+1)   ! Energy (TKE)       Horizontal surfaces, B (explicit) term
      real evb_u(2*ndm,nz_um)   ! Energy (TKE)         Vertical surfaces, B (explicit) term

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      integer id,iz

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

      do id=1,nd

!        Calculation at the ground surfaces


         call flux_flat(dz,z0(id,1),ua_u(1),va_u(1),pt_u(1),pt0_u(1), &
                        ptg(id),uhb_u(id,1),grav,vk, &
                        vhb_u(id,1),thb_u(id,1),ehb_u(id,1))


!        Calculation at the roof surfaces
         do iz=2,nz
            if(ss(iz).gt.0)then
               call flux_flat(dz,z0(id,iz),ua_u(iz), &
                        va_u(iz),pt_u(iz),pt0_u(iz), &
                        ptr(id,iz),uhb_u(id,iz),grav,vk, &
                        vhb_u(id,iz),thb_u(id,iz),ehb_u(id,iz))
            endif

	
	 end do
	
!        Calculation at the wall surfaces
         do iz=1,nz
            call flux_wall(ua_u(iz),va_u(iz),pt_u(iz),da_u(iz), &
                         ptw(2*id-1,iz),cp, &
                         uva_u(2*id-1,iz),vva_u(2*id-1,iz), &
                         uvb_u(2*id-1,iz),vvb_u(2*id-1,iz), &
                         tva_u(2*id-1,iz),tvb_u(2*id-1,iz), &
                         evb_u(2*id-1,iz),drst(id))

            call flux_wall(ua_u(iz),va_u(iz),pt_u(iz),da_u(iz), &
                         ptw(2*id,iz),cp, &
                         uva_u(2*id,iz),vva_u(2*id,iz), &
                         uvb_u(2*id,iz),vvb_u(2*id,iz), &
                         tva_u(2*id,iz),tvb_u(2*id,iz), &
                         evb_u(2*id,iz),drst(id))
         end do

      end do

      return
      end !subroutine buildings

! ===6=8===============================================================72
! ===6=8===============================================================7

      subroutine flux_flat(dz,z0,ua,va,pt,pt0,ptg, &
                           uhb,grav,vk,vhb,thb,ehb)

! ----------------------------------------------------------------------
!           Calculation of the flux at the ground
!           Formulation of Louis (Louis, 1979)
! ----------------------------------------------------------------------

      implicit none



! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      real dz                   ! first vertical level
      real grav
      real vk                   ! Von Karmann constant
      real pt                   ! potential temperature
      real pt0                  ! reference potential temperature
      real ptg                  ! ground potential temperature
      real ua                   ! wind speed
      real va                   ! wind speed
      real z0                   ! Roughness length

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
! Explicit component of the momentum, temperature and TKE sources or sinks on horizontal
!  surfaces (roofs and street)
! The fluxes can be computed as follow: Fluxes of X = B
!  Example: Momentum fluxes on horizontal surfaces =  uhb_u
      real uhb                  ! U (wind component) Horizontal surfaces, B (explicit) term
      real vhb                  ! V (wind component) Horizontal surfaces, B (explicit) term
      real thb                  ! Temperature        Horizontal surfaces, B (explicit) term
      real tva                  ! Temperature          Vertical surfaces, A (implicit) term
      real tvb                  ! Temperature          Vertical surfaces, B (explicit) term
      real ehb                  ! Energy (TKE)       Horizontal surfaces, B (explicit) term


! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      real aa
      real al
      real buu
      real c
      real fbuw
      real fbpt
      real fh
      real fm
      real ric
      real tstar
      real ustar
      real utot
      real wstar
      real zz

      real b,cm,ch,rr,tol
      parameter(b=9.4,cm=7.4,ch=5.3,rr=0.74,tol=.001)

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------


! computation of the ground temperature

      utot=(ua**2+va**2)**.5


!!!! Louis formulation
!
! compute the bulk Richardson Number

      zz=dz/2.

!        if(tstar.lt.0.)then
!         wstar=(-ustar*tstar*grav*hii/pt)**(1./3.)
!        else
!         wstar=0.
!        endif
!
!      if (utot.le.0.7*wstar) utot=max(0.7*wstar,0.00001)

      utot=max(utot,0.01)

      ric=2.*grav*zz*(pt-ptg)/((pt+ptg)*(utot**2))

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
      endif

      fbuw=-aa*aa*utot*utot*fm
      fbpt=-aa*aa*utot*(pt-ptg)*fh/rr

      ustar=(-fbuw)**.5
      tstar=-fbpt/ustar

      al=(vk*grav*tstar)/(pt*ustar*ustar)

      buu=-grav/pt0*ustar*tstar

      uhb=-ustar*ustar*ua/utot
      vhb=-ustar*ustar*va/utot
      thb=-ustar*tstar
      ehb=buu

      return
      end !subroutine flux_flat

! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine flux_wall(ua,va,pt,da,ptw,cp,uva,vva,uvb,vvb, &
                                   tva,tvb,evb,drst)

! ----------------------------------------------------------------------
! This routine computes the surface sources or sinks of momentum, tke,
! and heat from vertical surfaces (walls).
! ----------------------------------------------------------------------

      implicit none



! INPUT:
! -----
      real drst                 ! street directions for the current urban class
      real da                   ! air density
      real pt                   ! potential temperature
      real ptw                  ! Walls potential temperatures
      real ua                   ! wind speed
      real va                   ! wind speed
      real cp


! OUTPUT:
! ------
! Explicit and implicit component of the momentum, temperature and TKE sources or sinks on
! vertical surfaces (walls).
! The fluxes can be computed as follow: Fluxes of X = A*X + B
!  Example: Momentum fluxes on vertical surfaces = uva_u * ua_u + uvb_u
      real uva                  ! U (wind component)   Vertical surfaces, A (implicit) term
      real uvb                  ! U (wind component)   Vertical surfaces, B (explicit) term
      real vva                  ! V (wind component)   Vertical surfaces, A (implicit) term
      real vvb                  ! V (wind component)   Vertical surfaces, B (explicit) term
      real tva                  ! Temperature          Vertical surfaces, A (implicit) term
      real tvb                  ! Temperature          Vertical surfaces, B (explicit) term
      real evb                  ! Energy (TKE)         Vertical surfaces, B (explicit) term

! LOCAL:
! -----
      real hc
      real u_ort
      real vett
      real cdrag                               ! Drag force coefficient
      parameter (cdrag=0.4)

! -------------------------
! END VARIABLES DEFINITIONS
! -------------------------

      vett=(ua**2+va**2)**.5

      u_ort=abs((cos(drst)*ua-sin(drst)*va))

      uva=-cdrag*u_ort/2.*cos(drst)*cos(drst)
      vva=-cdrag*u_ort/2.*sin(drst)*sin(drst)

      uvb=cdrag*u_ort/2.*sin(drst)*cos(drst)*va
      vvb=cdrag*u_ort/2.*sin(drst)*cos(drst)*ua

      hc=5.678*(1.09+0.23*(vett/0.3048))

!dex         tvb=hc*ptw/da/cp
!dex         tva=-hc/da/cp
! en explicite
      tvb=hc*ptw/da/cp-hc/da/cp*pt !c
      tva = 0.                  !c

      evb=cdrag*(abs(u_ort)**3)/2.

      return
      end !subroutine flux_wall

! ===6=8===============================================================72

! ===6=8===============================================================72

        subroutine urban_meso(nd,nz,nz_u,z,dz,z_u,pb,ss,bs,ws, &
                              uva_u,vva_u,uvb_u,vvb_u,tva_u,tvb_u,evb_u, &
                              uhb_u,vhb_u,thb_u,ehb_u, &
                              sf,vl,a_u,a_v,a_t,a_e,b_u,b_v,b_t,b_e)

! ----------------------------------------------------------------------
!  This routine interpolates the parameters from the "urban grid" to the
!  "mesoscale grid".
!  See p300-301 Appendix B.2 of the BLM paper.
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
! Data relative to the "mesoscale grid"
      integer nz                ! number of vertical space steps
      real z(nzm+1)              ! Altitude above the ground of the cell interface
      real dz(nzm)               ! Vertical space steps

! Data relative to the "uban grid"
      integer nz_u              ! Number of layer in the urban grid
      integer nd                ! Number of street direction for the current urban class
      real bs(ndm)              ! Building widths of the current urban class
      real ws(ndm)              ! Street widths of the current urban class
      real z_u(nz_um+1)         ! Height of the urban grid levels
      real pb(nz_um+1)          ! Probability to have a building with an height equal
      real ss(nz_um+1)          ! Probability to have a building with height h
      real uhb_u(ndm,nz_um+1)   ! U (x-wind component) Horizontal surfaces, B (explicit) term
      real uva_u(2*ndm,nz_um)   ! U (x-wind component) Vertical surfaces, A (implicit) term
      real uvb_u(2*ndm,nz_um)   ! U (x-wind component) Vertical surfaces, B (explicit) term
      real vhb_u(ndm,nz_um+1)   ! V (y-wind component) Horizontal surfaces, B (explicit) term
      real vva_u(2*ndm,nz_um)   ! V (y-wind component) Vertical surfaces, A (implicit) term
      real vvb_u(2*ndm,nz_um)   ! V (y-wind component) Vertical surfaces, B (explicit) term
      real thb_u(ndm,nz_um+1)   ! Temperature        Horizontal surfaces, B (explicit) term
      real tva_u(2*ndm,nz_um)   ! Temperature          Vertical surfaces, A (implicit) term
      real tvb_u(2*ndm,nz_um)   ! Temperature          Vertical surfaces, B (explicit) term
      real ehb_u(ndm,nz_um+1)   ! Energy (TKE)       Horizontal surfaces, B (explicit) term
      real evb_u(2*ndm,nz_um)   ! Energy (TKE)         Vertical surfaces, B (explicit) term

! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
! Data relative to the "mesoscale grid"
      real sf(nzm+1)             ! Surface of the "mesoscale grid" cells taking into account the buildings
      real vl(nzm)               ! Volume of the "mesoscale grid" cells taking into account the buildings
      real a_u(nzm)              ! Implicit component of the momentum sources or sinks in the X-direction
      real a_v(nzm)              ! Implicit component of the momentum sources or sinks in the Y-direction
      real a_t(nzm)              ! Implicit component of the heat sources or sinks
      real a_e(nzm)              ! Implicit component of the TKE sources or sinks
      real b_u(nzm)              ! Explicit component of the momentum sources or sinks in the X-direction
      real b_v(nzm)              ! Explicit component of the momentum sources or sinks in the Y-direction
      real b_t(nzm)              ! Explicit component of the heat sources or sinks
      real b_e(nzm)              ! Explicit component of the TKE sources or sinks

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      real dzz
      real fact
      integer id,iz,iz_u
      real se,sr,st,su,sv
      real uet(nz)                ! Contribution to TKE due to walls
      real veb,vta,vtb,vte,vtot,vua,vub,vva,vvb


! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

! initialisation

      do iz=1,nz
         a_u(iz)=0.
         a_v(iz)=0.
         a_t(iz)=0.
         a_e(iz)=0.
         b_u(iz)=0.
         b_v(iz)=0.
         b_t(iz)=0.
         b_e(iz)=0.
         uet(iz)=0.
      end do

! horizontal surfaces
      sf(1)=0.
      do iz=1,nz
         sf(iz)=0.
         vl(iz)=0.
      enddo

      do id=1,nd
         do iz=2,nz+1
            sr=0.
            do iz_u=2,nz_u
               if(z(iz).lt.z_u(iz_u).and.z(iz).ge.z_u(iz_u-1))then
                  sr=pb(iz_u)
               endif
            enddo
            sf(iz)=sf(iz)+((ws(id)+(1.-sr)*bs(id))/(ws(id)+bs(id)))/nd
         enddo
      enddo

! volume
      do iz=1,nz
         do id=1,nd
            vtot=0.
            do iz_u=1,nz_u
               dzz=max(min(z_u(iz_u+1),z(iz+1))-max(z_u(iz_u),z(iz)),0.)
               vtot=vtot+pb(iz_u+1)*dzz
            enddo
            vtot=vtot/(z(iz+1)-z(iz))
            vl(iz)=vl(iz)+(1.-vtot*bs(id)/(ws(id)+bs(id)))/nd
         enddo
      enddo
!!!!!!!!!!!!
!      sf(1)=1.
!      do iz=1,nz
!         sf(iz)=1.
!         vl(iz)=1.
!      enddo

! horizontal surface impact

      do id=1,nd
         fact=1./vl(1)/dz(1)*ws(id)/(ws(id)+bs(id))/nd
         b_t(1)=b_t(1)+thb_u(id,1)*fact
         b_u(1)=b_u(1)+uhb_u(id,1)*fact
         b_v(1)=b_v(1)+vhb_u(id,1)*fact
         b_e(1)=b_e(1)+ehb_u(id,1)*fact*(z_u(2)-z_u(1))

         do iz=1,nz
            st=0.
            su=0.
            sv=0.
            se=0.
            do iz_u=2,nz_u
               if(z(iz).le.z_u(iz_u).and.z(iz+1).gt.z_u(iz_u))then
                  st=st+ss(iz_u)*thb_u(id,iz_u)
                  su=su+ss(iz_u)*uhb_u(id,iz_u)
                  sv=sv+ss(iz_u)*vhb_u(id,iz_u)
                  se=se+ss(iz_u)*ehb_u(id,iz_u)*(z_u(iz_u+1)-z_u(iz_u))
               endif
            enddo
            fact=bs(id)/(ws(id)+bs(id))/vl(iz)/dz(iz)/nd
            b_t(iz)=b_t(iz)+st*fact
            b_u(iz)=b_u(iz)+su*fact
            b_v(iz)=b_v(iz)+sv*fact
            b_e(iz)=b_e(iz)+se*fact
         enddo
      enddo

! vertical surface impact

      do iz=1,nz
         uet(iz)=0.
         do id=1,nd
            vtb=0.
            vta=0.
            vua=0.
            vub=0.
            vva=0.
            vvb=0.
            veb=0.
	    vte=0.
            do iz_u=1,nz_u
               dzz=max(min(z_u(iz_u+1),z(iz+1))-max(z_u(iz_u),z(iz)),0.)
               fact=dzz/(ws(id)+bs(id))
               vtb=vtb+pb(iz_u+1)* &
                     (tvb_u(2*id-1,iz_u)+tvb_u(2*id,iz_u))*fact
               vta=vta+pb(iz_u+1)* &
                    (tva_u(2*id-1,iz_u)+tva_u(2*id,iz_u))*fact
               vua=vua+pb(iz_u+1)* &
                     (uva_u(2*id-1,iz_u)+uva_u(2*id,iz_u))*fact
               vva=vva+pb(iz_u+1)* &
                     (vva_u(2*id-1,iz_u)+vva_u(2*id,iz_u))*fact
               vub=vub+pb(iz_u+1)* &
                     (uvb_u(2*id-1,iz_u)+uvb_u(2*id,iz_u))*fact
               vvb=vvb+pb(iz_u+1)* &
                     (vvb_u(2*id-1,iz_u)+vvb_u(2*id,iz_u))*fact
               veb=veb+pb(iz_u+1)* &
                     (evb_u(2*id-1,iz_u)+evb_u(2*id,iz_u))*fact
            enddo
            fact=1./vl(iz)/dz(iz)/nd
            b_t(iz)=b_t(iz)+vtb*fact
            a_t(iz)=a_t(iz)+vta*fact
            a_u(iz)=a_u(iz)+vua*fact
            a_v(iz)=a_v(iz)+vva*fact
            b_u(iz)=b_u(iz)+vub*fact
            b_v(iz)=b_v(iz)+vvb*fact
            b_e(iz)=b_e(iz)+veb*fact
            uet(iz)=uet(iz)+vte*fact
         enddo
      enddo



      return
      end !subroutine urban_meso

! ===6=8===============================================================72
! ===6=8===============================================================72
! ===6=8===============================================================72

      subroutine interp_length(nd,nz,nz_u,z_u,z,ss,ws,bs, &
                              dlg,dl_u)

! ----------------------------------------------------------------------
!    Calculation of the length scales
!    See p272-274 formula (22) and (24) of the BLM paper
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! ----------------------------------------------------------------------
! INPUT:
! ----------------------------------------------------------------------
      integer nz                ! Number of levels in the "mesoscal grid"
      real z(nzm+1)              ! Altitude above the ground of the cell interface
      integer nd                ! Number of street direction for the current urban class
      integer nz_u              ! Number of levels in the "urban grid"
      real z_u(nz_um+1)         ! Height of the urban grid levels
      real bs(ndm)              ! Building widths of the current urban class
      real ss(nz_um+1)          ! Probability to have a building with height h
      real ws(ndm)              ! Street widths of the current urban class


! ----------------------------------------------------------------------
! OUTPUT:
! ----------------------------------------------------------------------
      real dlg(nzm)              ! Height above ground (L_ground in formula (24) of the BLM paper).
      real dl_u(nzm)             ! Length scale (lb in formula (22) of the BLM paper).

! ----------------------------------------------------------------------
! LOCAL:
! ----------------------------------------------------------------------
      real dlgtmp
      integer id,iz,iz_u
      real sftot
      real ulu

! ----------------------------------------------------------------------
! END VARIABLES DEFINITIONS
! ----------------------------------------------------------------------

        do iz=1,nz
        ulu=0.
        do id=1,nd
         do iz_u=2,nz_u
          if(z_u(iz_u).gt.z(iz))then
           ulu=ulu+ss(iz_u)/z_u(iz_u)/nd
          endif
         enddo
        enddo

        if(ulu.ne.0)then
          dl_u(iz)=1./ulu
         else
          dl_u(iz)=0.
         endif
        enddo


      do iz=1,nz
        dlg(iz)=0.
         do id=1,nd
          sftot=ws(id)
          dlgtmp=ws(id)/((z(iz)+z(iz+1))/2.)
           do iz_u=1,nz_u
            if((z(iz)+z(iz+1))/2..gt.z_u(iz_u))then
             dlgtmp=dlgtmp+ss(iz_u)*bs(id)/ &
                     ((z(iz)+z(iz+1))/2.-z_u(iz_u))
             sftot=sftot+ss(iz_u)*bs(id)
            endif
           enddo
           dlg(iz)=dlg(iz)+dlgtmp/sftot/nd
         enddo
         dlg(iz)=1./dlg(iz)
        enddo

       return
       end !subroutine interp_length

! ===6=8===============================================================72
! ===6=8===============================================================72









