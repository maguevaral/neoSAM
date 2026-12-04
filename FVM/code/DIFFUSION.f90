! ===6================================================================72
! ===6================================================================72

      subroutine DIFFUSION (swini,lpar,lmes, &
                            nx,ny,nz,nc,ixs,ixe,iys,iye,izs,ize, &
                            snx,sny,snz,vc, &
                            ibc,ibcfix,ibczgr,ibcwal,ibciao,ibccol, &
                            dt,rho,cdx,cdy,cdz, &
                            v1for,v2for,v3for,ptfor,humfor,forrat, &
                            v1,v2,v3,pt,hum,tke,cc, &
                            srim_v1,srim_v2,srim_v3,srim_pt,srim_hum, &
                            srim_tke,srim_cc, &
                            srex_v1,srex_v2,srex_v3,srex_pt,srex_hum, &
                            srex_tke,srex_cc)

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                       Compute the diffusion
! ----------------------------------------------------------------------

       implicit none

       include 'dim.h'

! Input
! -----
      integer swini                            ! initialisation switch
      integer lpar                             ! parameter file unit number
      integer lmes                             ! message file unit number
      integer nx,ny,nz                         ! number of grid points
      integer nc                               ! number of tracers
      integer ixs,ixe                          ! starting and ending loop indices
      integer iys,iye                          ! starting and ending loop indices
      integer izs,ize                          ! starting and ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      integer ibcfix                           ! fixed boundary test value (fixed pressure, zero gradient velocity)
      integer ibczgr                           ! zero gradient boundary test value
      integer ibcwal                           ! wall boundary test value
      integer ibciao                           ! input and output boundary test value (input=fixed velocity, output=fixed pressure)
      integer ibccol                           ! column boundary test value (zero gradient pressure, fixed values computed by a column)
      real dt                                  ! time step
      real cdx(0:nzm+1,0:nym+1,nxm+1)          ! diffusion coefficent on the face in the X-direction
      real cdy(0:nzm+1,nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Y-direction
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Z-direction
      real snx(3,0:nzm+1,0:nym+1,nxm+1)        ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real v1for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v2for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real v3for(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing wind velocity
      real ptfor(0:nzm+1,0:nym+1,0:nxm+1)      ! forcing potential temperature
      real humfor(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing absolute air humidity
      real forrat(0:nzm+1,0:nym+1,0:nxm+1)     ! forcing ratio

! Input-Output
! ------------
      real v1(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v2(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real v3(0:nzm+1,0:nym+1,0:nxm+1)         ! wind velocity
      real pt(0:nzm+1,0:nym+1,0:nxm+1)         ! potential temperature
      real hum(0:nzm+1,0:nym+1,0:nxm+1)        ! humidity
      real tke(0:nzm+1,0:nym+1,0:nxm+1)        ! turbulent kinetic energy
      real cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)     ! passive scalar
      real srim_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for wind velocity
      real srim_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! implicit source for potential temperature
      real srim_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for humidity
      real srim_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! implicit source for turbulent kinetic energy
      real srim_cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)! implicit source for tracers
      real srex_v1(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v2(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_v3(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for wind velocity
      real srex_pt(0:nzm+1,0:nym+1,0:nxm+1)    ! explicit source for potential temperature
      real srex_hum(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for humidity
      real srex_tke(0:nzm+1,0:nym+1,0:nxm+1)   ! explicit source for turbulent kinetic energy
      real srex_cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)! explicit source for tracers

! Local
! -----
      integer ix,iy,iz,ic
      integer ns                               ! number of species
      integer jxs,jys,jzs                      ! starting loop indices
      integer jxe,jye,jze                      ! ending loop indices
      integer ibcdif(0:nzm+1,0:nym+1,0:nxm+1)  ! boundary conditions switch
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)     ! mixing ratio
      real srim(nsm,0:nzm+1,0:nym+1,0:nxm+1)   ! implicit sources for mixing ratio
      real srex(nsm,0:nzm+1,0:nym+1,0:nxm+1)   ! explicit sources for mixing ratio

       integer jz,jy,jx
       
! ----------------------------------------------------------------------

	
! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then

        srim_v1=0. ; srim_v2=0. ; srim_v3=0. ; srim_pt=0. ; srim_hum=0 ; srim_tke=0.
        srex_v1=0. ; srex_v2=0. ; srex_v3=0. ; srex_pt=0. ; srex_hum=0 ; srex_tke=0.

        srim_cc=0. ; srex_cc=0.

      endif ! swini


! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

       ns=6          ! number of species which should be diffused
       ns=6+nc          ! number of species which should be diffused

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        rt(1,iz,iy,ix)=v1(iz,iy,ix)
        rt(2,iz,iy,ix)=v2(iz,iy,ix)
        rt(3,iz,iy,ix)=v3(iz,iy,ix)
        rt(4,iz,iy,ix)=pt(iz,iy,ix)
        rt(5,iz,iy,ix)=hum(iz,iy,ix)
        rt(6,iz,iy,ix)=tke(iz,iy,ix)
        do ic=1,nc
         rt(6+ic,iz,iy,ix)=cc(ic,iz,iy,ix)
        enddo
       end do
       end do
       end do

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        srim(1,iz,iy,ix)=srim_v1(iz,iy,ix)
        srim(2,iz,iy,ix)=srim_v2(iz,iy,ix)
        srim(3,iz,iy,ix)=srim_v3(iz,iy,ix)
        srim(4,iz,iy,ix)=srim_pt(iz,iy,ix)
        srim(5,iz,iy,ix)=srim_hum(iz,iy,ix)
        srim(6,iz,iy,ix)=srim_tke(iz,iy,ix)	
        srex(1,iz,iy,ix)=srex_v1(iz,iy,ix)
        srex(2,iz,iy,ix)=srex_v2(iz,iy,ix)
        srex(3,iz,iy,ix)=srex_v3(iz,iy,ix)
        srex(4,iz,iy,ix)=srex_pt(iz,iy,ix)
        srex(5,iz,iy,ix)=srex_hum(iz,iy,ix)
        srex(6,iz,iy,ix)=srex_tke(iz,iy,ix)
       end do
       end do
       end do
	
       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        ibcdif(iz,iy,ix)=0
        if (ibc(iz,iy,ix).eq.ibcfix) then
         ibcdif(iz,iy,ix)=1
        end if
        if (ibc(iz,iy,ix).eq.ibczgr) then
         ibcdif(iz,iy,ix)=1
        end if
        if (ibc(iz,iy,ix).eq.ibciao) then
         ibcdif(iz,iy,ix)=1
        end if
        if (ibc(iz,iy,ix).eq.ibcwal) then
         ibcdif(iz,iy,ix)=1
        end if
        if (ibc(iz,iy,ix).eq.ibccol) then
         ibcdif(iz,iy,ix)=1
        end if
       end do  !iz
       end do  !iy
       end do  !ix


       call dif3D (ns,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                   snx,sny,snz,vc,ibcdif, &
                   cdx,cdy,cdz,dt,rho,srim,srex, &                    ! Input
                   rt)                                                ! Input-Output
	
		
       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        v1(iz,iy,ix)=rt(1,iz,iy,ix)
        v2(iz,iy,ix)=rt(2,iz,iy,ix)
        v3(iz,iy,ix)=rt(3,iz,iy,ix)
        pt(iz,iy,ix)=rt(4,iz,iy,ix)
        hum(iz,iy,ix)=rt(5,iz,iy,ix)
        tke(iz,iy,ix)=rt(6,iz,iy,ix)
        do ic=1,nc
         cc(ic,iz,iy,ix)=rt(6+ic,iz,iy,ix)
        enddo
       end do
       end do
       end do


	
       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        srim_v1(iz,iy,ix)=0.
        srim_v2(iz,iy,ix)=0.
        srim_v3(iz,iy,ix)=0.
        srim_pt(iz,iy,ix)=0.
        srim_hum(iz,iy,ix)=0.
        srim_tke(iz,iy,ix)=0.	
        srex_v1(iz,iy,ix)=0.
        srex_v2(iz,iy,ix)=0.
        srex_v3(iz,iy,ix)=0.
        srex_pt(iz,iy,ix)=0.
        srex_hum(iz,iy,ix)=0.
        srex_tke(iz,iy,ix)=0.	
       end do
       end do
       end do

       v1=(1.-forrat)*v1+forrat*v1for
       v2=(1.-forrat)*v2+forrat*v2for
       v3=(1.-forrat)*v3+forrat*v3for
       
      endif ! swini

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then

      end if !swini


      return ! DIFFUSION
      end

! ===6================================================================72
! ===6================================================================72

      subroutine dif3D (ns,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                        snx,sny,snz,vc,ibc, &
                        cdx,cdy,cdz,dt,rho,srim,srex, &                 ! Input
                        rt)                                             ! Input-Output

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!
! ----------------------------------------------------------------------
!                 Calculation of the diffusion
! ----------------------------------------------------------------------

      implicit none

      include 'dim.h'

! Input
! -----
      integer ns                               ! number of species
      integer nx,ny,nz                         ! number of grid points
      integer ixs,ixe                          ! starting and ending loop indices
      integer iys,iye                          ! starting and ending loop indices
      integer izs,ize                          ! starting and ending loop indices
      integer ibc(0:nzm+1,0:nym+1,0:nxm+1)     ! boundary conditions switch
      real dt                                  ! time step
      real snx(3,0:nzm+1,0:nym+1,nxm+1)        ! surface * normal of the control volumes
      real sny(3,0:nzm+1,nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real snz(3,nzm+1,0:nym+1,0:nxm+1)        ! surface * normal of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real cdx(0:nzm+1,0:nym+1,nxm+1)          ! diffusion coefficent on the face in the X-direction
      real cdy(0:nzm+1,nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Y-direction
      real cdz(nzm+1,0:nym+1,0:nxm+1)          ! diffusion coefficent on the face in the Z-direction
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        ! air density
      real srim(nsm,0:nzm+1,0:nym+1,0:nxm+1)   ! implicit sources for mixing ratio
      real srex(nsm,0:nzm+1,0:nym+1,0:nxm+1)   ! explicit sources for mixing ratio


! Input-Output
! ------------
      real rt(nsm,0:nzm+1,0:nym+1,0:nxm+1)     ! mixing ratio


! Local
! -----
      integer swini
      integer is
      integer ix,iy,iz
      integer itol
      integer itmax
      integer iter
      real tol
      real err
      real rt3D(0:nzm+1,0:nym+1,0:nxm+1)              ! mixing ratio (temporary array)
      real b(0:nzm+1,0:nym+1,0:nxm+1)                 ! second (explicit) term of the diffusion equation
      real am(-1:1,-1:1,-1:1,0:nzm+1,0:nym+1,0:nxm+1) ! matrix of the Laplacien
      real gx(-1:1,-1:1,-1:0,0:nzm+1,0:nym+1,nxm+1)   ! coefficient for the gradient * normal calculation
      real gy(-1:1,-1:0,-1:1,0:nzm+1,nym+1,0:nxm+1)   !
      real gz(-1:0,-1:1,-1:1,nzm+1,0:nym+1,0:nxm+1)   !


      save gx,gy,gz
      save swini
      data swini/1/

! ----------------------------------------------------------------------

!     Initialisation
!!       if (swini.eq.1) then
        call grdcoef3D(nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                       ibc,vc,snx,sny,snz,gx,gy,gz)
        swini=0
       
!!       end if  ! swini

!     Compute the Laplacian matrix
       call matlap('XYZ',nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                   ibc,vc,snx,sny,snz,cdx,cdy,cdz,gx,gy,gz,am)

!    Solve the diffusion for each species
      do is=1,ns

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
	am(0,0,0,iz,iy,ix)=am(0,0,0,iz,iy,ix) &
                          +(rho(iz,iy,ix)*srim(is,iz,iy,ix) &            ! implicit source term
                           -rho(iz,iy,ix)/dt)
       end do  ! iz
       end do  ! iy
       end do  ! ix

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        rt3D(iz,iy,ix)=rt(is,iz,iy,ix)
        b(iz,iy,ix)=(-rho(iz,iy,ix)*srex(is,iz,iy,ix) &                   ! explicit source term
                     -rho(iz,iy,ix)*rt3D(iz,iy,ix)/dt)
       end do  ! iz
       end do  ! iy
       end do  ! ix

       itol=1
       tol=0.001
       itmax=500

       call linbcg(nx,ny,nz,ixs,ixe,iys,iye,izs,ize,b,am,rt3D, &
                   itol,tol,itmax,iter,err)

       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        am(0,0,0,iz,iy,ix)=am(0,0,0,iz,iy,ix) &
                          -(rho(iz,iy,ix)*srim(is,iz,iy,ix) &            ! implicit source term
                           -rho(iz,iy,ix)/dt)
       end do  ! iz
       end do  ! iy
       end do  ! ix

       do ix=ixs,ixe
       do iy=iys,iye
       do iz=izs,ize
        rt(is,iz,iy,ix)=rt3D(iz,iy,ix)
       end do  ! iz
       end do  ! iy
       end do  ! ix
	
	
      end do ! is
      return
      end

! ===6================================================================72
! ===6================================================================72
