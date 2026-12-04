! ===6================================================================72
! ===6================================================================72

      subroutine TRACER (swini,lpar,lmes, &
                         nx,ny,nz,nc,ixs,ixe,iys,iye,izs,ize, &
                         snx,sny,snz,sx,sy,sz,vc,dxc,dyc,dzc, &
                         dtext,cc,cc_dep,time)


!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                    Tracer initialisation
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'

! Input:
      integer swini                            ! initialisation switch
      integer lpar                             ! logical unit of the parameter file
      integer lmes                             ! logical unit of the message file
      integer nx,ny,nz                         ! number of grid points
      integer ixs,ixe                          ! starting and ending loop indices
      integer iys,iye                          ! starting and ending loop indices
      integer izs,ize                          ! starting and ending loop indices
      real snx(3,nzm,nym,nxm+1)                ! surface * normal of the control volumes
      real sny(3,nzm,nym+1,nxm)                ! surface * normal of the control volumes
      real snz(3,nzm+1,nym,nxm)                ! surface * normal of the control volumes
      real sx(nzm,nym,nxm+1)
      real sy(nzm,nym+1,nxm)
      real sz(nzm+1,nym,nxm)                   ! surface of the control volumes
      real vc(0:nzm+1,0:nym+1,0:nxm+1)         ! volume of the control volumes
      real dxc(0:nzm+1,0:nym+1,0:nxm+1)
      real dyc(0:nzm+1,0:nym+1,0:nxm+1)
      real dzc(0:nzm+1,0:nym+1,0:nxm+1)        ! space step of the control volumes
      real dtext                               ! time step in the simulation
      real time
! Input-Output:
      real cc(ncm,0:nzm+1,0:nym+1,0:nxm+1)         ! passive scalar
      integer nc                               ! number of tracers
      real cc_dep(ncm,0:nym+1,0:nxm+1)         ! tracer deposited


! Local:
      integer nord                             ! order of the numerical scheme
      parameter (nord=1)
      integer isteep                           ! steepening option
      parameter (isteep=0)
      integer swdir                            ! direction calculation switch (1->X, 2->Y, 3->Z)
      integer ix,iy,iz,ic
      integer ns                               ! number of species
      integer nt                               ! number of transport time step to reach dtext
      integer it
      real rt(ncm,0:nzm+1,0:nym+1,0:nxm+1)     ! mixing ratio
      real vdep(ncm)                                  ! deposition velocity
      real fax(nzm,nym,nxm+1)
      real fay(nzm,nym+1,nxm)                  !
      real faz(nzm+1,nym,nxm)
      real rho(0:nzm+1,0:nym+1,0:nxm+1)        !
      real dt                                  ! time step used for the deposition
      real cadv                                ! Maximum courant number for transport time step
      real dtmin                               ! minimum possible time step
      integer t_exp
      save fax,fay,faz
      real c_init(ncm)                         ! initial concentrations
      save t_exp
! ----------------------------------------------------------------------

! ----------------------------------------------------------------------
! Initialisation
! ----------------------------------------------------------------------

      if (swini.eq.1) then
	t_exp=0

       call rptracer(lpar,nc,c_init)
! initialize concetrations
       do ic=1,nc
       do ix=0,nx+1
       do iy=0,ny+1
       do iz=0,nz+1
        cc(ic,iz,iy,ix)=c_init(ic)
       end do
       end do
       end do
       enddo

! initialize deposited concentrations

       do ic=1,nc
       do ix=0,nxm+1
       do iy=0,nym+1
        cc_dep(ic,iy,ix)=0.
       enddo
       enddo
      enddo	

!      Calculation of the deposition velocity

! 1,3 small particles
! 2,4 big particles
      vdep(1)=1.6e-2
      vdep(2)=1.01
      vdep(3)=1.6e-2
      vdep(4)=1.01

!      Calculation of the deposition fluxes

       do ix=1,nx+1
       do iy=1,ny
       do iz=1,nz
        fax(iz,iy,ix)=0.
       end do
       end do
       end do

       do ix=1,nx
       do iy=1,ny+1
       do iz=1,nz
        fay(iz,iy,ix)=0.
       end do
       end do
       end do


      end if

! ----------------------------------------------------------------------
! Each time steps
! ----------------------------------------------------------------------

      if (swini.eq.0) then

      if(time.gt.3600*3.and.t_exp.eq.0)then
       t_exp=1

! ad hoc modifications

! tracers 1,2 small explosion
!!!       do iz=1,19
!!!        cc(1,iz,15,25)=100.
!!!        cc(2,iz,15,25)=100.
!!!       enddo
!!!       do iz=19,23
!!!        cc(1,iz,15,25)=2500.
!!!        cc(2,iz,15,25)=2500.
!!!       enddo
! tracers 3,4 big explosion
!!!       do iz=1,27
!!!        cc(3,iz,15,25)=100.
!!!        cc(4,iz,15,25)=100.
!!!       enddo
!!!       do iz=27,30
!!!        cc(3,iz,15,25)=2500.
!!!        cc(4,iz,15,25)=2500.
!!!       enddo

      endif



! since the deposition velocity depends on the size of the particle,
! I perform a loop over all the particles changing at each time the depositon velocity

       do ic=1,nc

        do ix=0,nx+1
        do iy=0,ny+1
        do iz=0,nz+1
	  rt(1,iz,iy,ix)=cc(ic,iz,iy,ix)
	  rho(iz,iy,ix)=1.
        end do
        end do
        end do

        do ix=1,nx
        do iy=1,ny
        do iz=1,nz+1
         faz(iz,iy,ix)=snz(3,iz,iy,ix)*vdep(ic)
        end do
        end do
        end do

        cadv=1.
        dtmin=0.01
        call deltadve (lmes,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                       dtmin,dtext,fax,fay,faz,rho,vc,cadv,nt,dt)

        do it=1,nt
	
         swdir=3
       call adv1D (swdir,1,nx,ny,nz,ixs,ixe,iys,iye,izs,ize, &
                     fax,fay,faz,sx,sy,sz,vc,dxc,dyc,dzc, &
                     dt,isteep,nord,rho,rt)

        end do

        do ix=0,nx+1
        do iy=0,ny+1
        do iz=0,nz+1
	 cc(ic,iz,iy,ix)=rt(1,iz,iy,ix)
        end do
        end do
        end do

! add deposited values
!

       	do ix=0,nx+1
        do iy=0,ny+1
         cc_dep(ic,iy,ix)=cc_dep(ic,iy,ix)+ &
                vdep(ic)*cc(ic,1,iy,ix)*dt
        enddo
        enddo


      enddo


      end if

! ----------------------------------------------------------------------
! Last step
! ----------------------------------------------------------------------

      if (swini.eq.-1) then


      end if !swini


      return
      end

! ===6================================================================72
! ===6================================================================72

      subroutine rptracer(lpar,nc,c_init)
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Martilli,     CIEMAT, Spain                           +
!     +                        phone: ++34- 913466299                  +
!     +                        email:alberto.martilli@ciemat.es        +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

! ----------------------------------------------------------------------
!                    Tracer initialisation
! ----------------------------------------------------------------------

      implicit none
      include 'dim.h'

! Input:

      integer lpar                             ! logical unit of the parameter file
! Output
      integer nc                               ! number of tracers
      real c_init(ncm)                         ! initial values for tracers
! Local
      integer ic
      character*256 line
      character*256 sub(256)
      integer nsub

      integer lnblnk                           ! intrinsic function: gives the last non-blank position in a character chain
      integer iargc                            ! intrinsic function: gives the number of argument in the executable command

       rewind(lpar)

 10   read(lpar,'(A256)',END=20) line

       if (index(line,'Number of tracers').ne.0) then
        read(lpar,*) nc
       end if

      go to 10

 20   continue
      do ic=1,ncm
       c_init(ic)=0.
      enddo
      rewind(lpar)

 110   read(lpar,'(A256)',END=120) line

       if (index(line,'Initial tracer concentration').ne.0. &
           .and.nc.gt.0) then
        do ic=1,nc
         read(lpar,*,err=150) c_init(ic)
        enddo
        goto 120
150    write(*,*) &
       'number of initial concentrations less than number of tracers'
       write(*,*)'I will take it as zero'
       end if

      go to 110
120   continue

        return
        end

! ===6================================================================72
! ===6================================================================72
