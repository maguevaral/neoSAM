! ===6================================================================72
! ===6================================================================72

       subroutine FvmToTapom(swini,nx,ny,nz,                                 &
                             time_fvm,date0_fvm,hour0_fvm,                   &
                             v1_fvm,v2_fvm,v3_fvm,                           &
                             rho_fvm,pt_fvm,p_fvm,                           &
                             tke_fvm,hum_fvm,cdz_fvm,                        &
                             ustar_fvm,tstar_fvm,                            &
                             time,idate,                                     &
                             cdz,u,v,w,pt,temp,ah,rh,pr,da,                 &
                             us,al,ws,tcorr)




!----------------------------------------------------------------------
      implicit none
      include 'dim.h'
!----------------------------------------------------------------------

!Input
!-----
       integer swini
       integer nx,ny,nz
       real time_fvm      
       integer date0_fvm                        ! date of the run starting time (yyyymmdd)
       integer hour0_fvm                        ! hour of the run starting time
       real v1_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real v2_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real v3_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real rho_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real pt_fvm(0:nzm+1,0:nym+1,0:nxm+1)     !General FVM arrays
       real pr_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real tke_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real hum_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real cdz_fvm(0:nzm+1,0:nym+1,0:nxm+1)
       real ustar_fvm(0:nym+1,0:nxm+1)
       real tstar_fvm(0:nym+1,0:nxm+1)
       real rs_fvm(0:nym+1,0:nxm+1)


!Output
!------
       real time
       integer idate
       real cdz(nzm,nym,nxm)       
       real u(nzm,nym,nxm)
       real v(nzm,nym,nxm)
       real w(nzm,nym,nxm)
       real pt(nzm,nym,nxm)
       real temp(nzm,nym,nxm)
       real ah(nzm,nym,nxm)
       real rh(nzm,nym,nxm)
       real pr(nzm,nym,nxm)
       real da(nzm,nym,nxm)
       real us(nym,nxm)
       real al(nym,nxm)
       real ws(nym,nxm)
       real tcorr

! Local
! -----
       integer ix,iy,iz
       real ts(nym,nxm)
       real tke(nzm,nym,nxm)
       real hi(nym,nxm)             ! inversion height
       real heaflu(nym,nxm)         ! heat flux
       real ztop
       real p0
       parameter(p0=100000)
       real cp
       parameter(cp=1004)
       real r
       parameter(r=287)
       real grav
       parameter(grav=9.81)
       real vkar
       parameter(vkar=0.4)
       real esat
       real qsat

!----------------------------------------------------------------------

!--------------------------------------------------------------------------------
! Initialisation
!--------------------------------------------------------------------------------

       if (swini.eq.1) then       

       end if

!--------------------------------------------------------------------------------
! Current calulation
!--------------------------------------------------------------------------------

       if (swini.eq.0) then       
 
! Time managment
! --------------

?????

!Mesh
!----


! Meteorological parameters
! -------------------------
	
	u(:,:,:)=v1_fvm(1:nzm,1:nym,1:nxm)
	v(:,:,:)=v2_fvm(1:nzm,1:nym,1:nxm)
	w(:,:,:)=v3_fvm(1:nzm,1:nym,1:nxm)
	pt(:,:,:)=pt_fvm(1:nzm,1:nym,1:nxm)
	ah(:,:,:)=hum_fvm(1:nzm,1:nym,1:nxm)
	pr(:,:,:)=pr_fvm(1:nzm,1:nym,1:nxm)	
	da(:,:,:)=rho_fvm(1:nzm,1:nym,1:nxm)
	tke(:,:,:)=tke_fvm(1:nzm,1:nym,1:nxm)
	cdz(:,:,:)=cdz_fvm(1:nzm,1:nym,1:nxm)
	us(:,:)= ustar_fvm(1:nym,1:nxm)	
	ts(:,:)= tstar_fvm(1:nym,1:nxm)


        temp=pt*(pr/p0)**(r/cp)
	
        do ix=1,nx
        do iy=1,ny
        do iz=1,nz
         esat=(0.61078e+3)*exp(17.2694*(temp(iz,iy,ix)-273.16)/ &
              (temp(iz,iy,ix)-35.86))
         qsat=0.622*esat/(pr(iz,iy,ix)-esat)
         rh(iz,iy,ix)=100.*ah(iz,iy,ix)/qsat
        end do
        end do
        end do


	al=(vkar*grav*ts)/(pt(1,:,:)*us*us)


	
        call calcws (nx,ny,nz,dzc,grav,vkar,tke,pt,us, &
                     al,ws,hi,heaflu)

       end if
       
!--------------------------------------------------------------------------------
! End
!--------------------------------------------------------------------------------

       if (swini.eq.-1) then       
         

       end if

!-------------------------------------------------------------------


      return
      end

! ===6=8==============================================================72
! ===6=8==============================================================72

       subroutine calcws (nx,ny,nz,dzc,grav,vkar,tke,pt,us, &
                          al,ws,hi,heaflu)

! ---------------------------------------------------------------------
!               Calculate the convective velocity scale
! ---------------------------------------------------------------------

       implicit none

       include 'dim.h'

! Input:       
       integer nx,ny                ! number of grid cells in the horizontal
       integer nz                   ! number of levels
       real dzc(nzm,nym,nxm)        ! vertical space step
       real grav                    ! gravitation constant
       real vkar                    ! Von Karman constant
       real tke(nzm,nym,nxm)        ! kinetic turbulent energy
       real pt(nzm,nym,nxm)         ! potential temperature
       real us(nym,nxm)             ! friction velocity ("u star")
       real al(nym,nxm)             ! inverse of the Monin-Obukhov lenght

! Output:
       real ws(nym,nxm)             ! convective velocity scale ("w star")
       real hi(nym,nxm)             ! inversion layer height
       real heaflu(nym,nxm)         ! heat flux


! Local:
       integer ix,iy,iz
       integer izl
       real emin
       real coang
       real zl                     ! mixing layer height

! ---------------------------------------------------------------------

       tke=max(0.,tke)

!     Calculating the inversion height
!     --------------------------------

       do ix=1,nx
       do iy=1,ny

        emin=tke(1,iy,ix)*0.10

        if (tke(nz,iy,ix).gt.0.0001) then
         print*,'ERROR in calcws: z grid overflow!'
         print*,'Execution aborted'
         print*,'---'
         stop
        end if


        iz=nz
 10     iz=iz-1
        if (tke(iz,iy,ix).le.emin.and.iz.gt.1) go to 10
 
        izl=iz

	zl=dzc(1,iy,ix)/2.
	if (iz.gt.1) then
         do iz=2,izl
	  zl=zl+dzc(iz,iy,ix)/2.+dzc(iz-1,iy,ix)/2.
	 end do
	end if
	        
        coang=(tke(izl,iy,ix)-tke(izl+1,iy,ix))/dzc(iz,iy,ix)

        if (coang.ne.0.) then
	 hi(iy,ix)=zl-(emin-tke(izl,iy,ix))/coang
	else
	 hi(iy,ix)=0.
	end if
	
	hi(iy,ix)=max(hi(iy,ix),30.)

       end do
       end do


!     Calculation of the latent heat flux at the ground and the
!     convective velocity scale
!     ---------------------------------------------------------

       do ix=1,nx
       do iy=1,ny
        heaflu(iy,ix)=pt(2,iy,ix)*us(iy,ix)**3./vkar/grav*al(iy,ix)
        if (heaflu(iy,ix).le.0.) then
         ws(iy,ix)=(grav*hi(iy,ix)/pt(2,iy,ix)* &
                   (-heaflu(iy,ix)))**(1./3.)
        else
         ws(iy,ix)=0.
        end if
       end do
       end do


       return
       end

! ===6================================================================72
! ===6================================================================72
