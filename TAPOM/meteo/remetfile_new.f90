! ===6=8==============================================================72
! ===6=8==============================================================72

        subroutine remetfile_new(metfile,ih,u,v,w,da,ah,rh,pt,temp,pr,  &
	                         us,al,ws,cdz)
	
	
!---------------------------------------------------------------------
!                       Read the meteorological input file
!--------------------------------------------------------------------	


!--------------------------------------------------------------------
      use cdf             
      implicit none
      include 'dim.h'   
!--------------------------------------------------------------------



!Input
!-----
       character*100 metfile                      ! FVM input files name
       integer ih                                 ! current hour


!Output
!------
       real u(0:nzm+1,0:nym+1,0:nxm+1)
       real v(0:nzm+1,0:nym+1,0:nxm+1)
       real w(0:nzm+1,0:nym+1,0:nxm+1)
       real da(0:nzm+1,0:nym+1,0:nxm+1)
       real ah(0:nzm+1,0:nym+1,0:nxm+1)
       real rh(0:nzm+1,0:nym+1,0:nxm+1)
       real pt(0:nzm+1,0:nym+1,0:nxm+1)
       real temp(0:nzm+1,0:nym+1,0:nxm+1)
       real pr(0:nzm+1,0:nym+1,0:nxm+1)
       real dp(0:nzm+1,0:nym+1,0:nxm+1)
       real prhyd(0:nzm+1,0:nym+1,0:nxm+1)
       
       real us(nym,nxm)
       real al(nym,nxm)
       real ws(nym,nxm)
       real cdz(nzm+1,nym,nxm)
        
!Local
!-----
      integer nx,ny,nz
      
      real dzc_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real v1_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real v2_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real v3_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real rho_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real ahum_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real prhyd_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real dp_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real pt_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real cdz_fvm(0:nzm+1,0:nym+1,0:nxm+1)
      real tke_fvm(0:nzm+1,0:nym+1,0:nxm+1)

      
      real ustar_fvm(0:nym+1,0:nxm+1)
      real tstar_fvm(0:nym+1,0:nxm+1)
      
      real dzc(1:nzm,1:nym,1:nxm)
      real tke(1:nzm,1:nym,1:nxm)
      real ts(1:nym,1:nxm)
      real esat
      real qsat
      
             
      real hi(nym,nxm)             ! inversion layer height
      real heaflu(nym,nxm)         ! heat flux
     
     integer ix,iy,iz
     character*256 tunits                     ! time units in forcing file 
!Constants
!---------

       real p0
       parameter(p0=100000)
       real cp
       parameter(cp=1004)
       real r
       parameter(r=287)
       real vkar
       parameter(vkar=0.4)
       real grav
       parameter(grav=9.81) 
       
   
!------------------------------------------------------------------
       
  
	   
     call cdfbegin(metfile,caller='forfile',create=.false.,readonly=.true.)
       
      if (.not.cdfdimyes('x')) then
        write(*,*),'ERROR: x-dimension not found!'
        stop
      end if
      if (.not.cdfdimyes('y')) then
        write(*,*),'ERROR: y-dimension not found!'
        stop
      end if
      if (.not.cdfdimyes('z')) then
        write(*,*),'ERROR: z-dimension not found!'
        stop
      end if

      call cdfdimget('x',nx)
      call cdfdimget('y',ny)
      call cdfdimget('z',nz)
       
      nx=nx-2
      ny=ny-2        !Remove gost cells    
      nz=nz-2


!Mesh variable
!--------------

	call cdfvarget('dzc',dzc_fvm(0:nz+1,0:ny+1,0:nx+1))


!Define time variable
!--------------------

        call cdfattget('time','units',tunits)     ! get time units
        call cdftime('time',tunits)               ! define time variable
	
!Calculate it
!------------	


!Read variables
!--------------

        call cdfvarget('v1',v1_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)
        call cdfvarget('v2',v2_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)
        call cdfvarget('v3',v3_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)		      	
       	call cdfvarget('rho',rho_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)
       	call cdfvarget('pt',pt_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)
	call cdfvarget('prhyd',prhyd_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)
       	call cdfvarget('dp',dp_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)		      
       	call cdfvarget('tke',tke_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)
       	call cdfvarget('hum',ahum_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)
        call cdfvarget('cdz',cdz_fvm(0:nz+1,0:ny+1,0:nx+1), &
                       tindex=ih)		      
! Read the surface-layer turbulence scales (friction velocity and
! temperature scale). The original SAM host files store them under the
! names 'ustar' and 'tstar'. The FVM model of this repository writes the
! same physical quantities under the shorter names 'ust' and 'tst'
! (see FVM/code/PRINTRES.f90, where 'ust' has long_name='ustar' and
! 'tst' has long_name='tstar'). Try the canonical names first, then
! fall back to the FVM names; stop with an explicit error if neither
! variant is present in the host file.
        if (cdfvaryes('ustar')) then
           call cdfvarget('ustar',ustar_fvm(0:ny+1,0:nx+1), &
                          tindex=ih)
        else if (cdfvaryes('ust')) then
           call cdfvarget('ust',ustar_fvm(0:ny+1,0:nx+1), &
                          tindex=ih)
        else
           write(*,*) "ERROR: friction velocity not found: expected"
           write(*,*) "       'ustar' or 'ust' in the host file"
           stop
        end if
        if (cdfvaryes('tstar')) then
           call cdfvarget('tstar',tstar_fvm(0:ny+1,0:nx+1), &
                          tindex=ih)
        else if (cdfvaryes('tst')) then
           call cdfvarget('tst',tstar_fvm(0:ny+1,0:nx+1), &
                          tindex=ih)
        else
           write(*,*) "ERROR: temperature scale not found: expected"
           write(*,*) "       'tstar' or 'tst' in the host file"
           stop
        end if


     call cdfend()
     
     
!Convert to Tapom variables
!--------------------------- 

            u=v1_fvm
	    v=v2_fvm
	    w=v3_fvm
	    da=rho_fvm
	    ah=ahum_fvm
            prhyd=prhyd_fvm
	    dp=dp_fvm
	    pr=prhyd_fvm+dp_fvm
	    pt=pt_fvm
	    temp=pt*(pr/p0)**(r/cp)    
 !          write(6,*) prhyd
!	   stop


            do ix=0,nx+1
            do iy=0,ny+1
            do iz=0,nz+1
             esat=(0.61078e+3)*exp(17.2694*(temp(iz,iy,ix)-273.16)/ &
                  (temp(iz,iy,ix)-35.86))
             qsat=0.622*esat/(pr(iz,iy,ix)-esat)
             rh(iz,iy,ix)=100.*ah(iz,iy,ix)/qsat
            end do
            end do
            end do
	    
	    us(:,:)=ustar_fvm(1:ny,1:nx)
	    cdz(:,:,:)=cdz_fvm(1:nz+1,1:ny,1:nx)
	    
	    ts(:,:)= tstar_fvm(1:ny,1:nx)
            al=(vkar*grav*ts)/(pt(1,1:ny,1:nx)*us*us)
! Guard against 0/0 = NaN: when the host model reports no friction
! velocity (us == 0, e.g. an FVM forcing file whose 'ust' is identically
! zero) the ratio above evaluates to 0/0 and yields NaN, which would
! poison the Monin-Obukhov inverse length al and the convective velocity
! ws derived from it.  Neutral stability (al = 0) is the safe fallback.
            where (al.ne.al) al=0.0
	    
	    tke(:,:,:)=tke_fvm(1:nzm,1:nym,1:nxm)
	    dzc(:,:,:)=dzc_fvm(1:nzm,1:nym,1:nxm)
	    call calcws (nx,ny,nz,dzc,grav,vkar,tke,pt,us, &
                         al,ws,hi,heaflu)
   
!------------------------------------------------------------------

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
