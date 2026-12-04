! ===6================================================================72
! ===6================================================================72

       subroutine intpro (swbc,zint,nz,c,z,cint)
!
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     +    by A. Clappier,     EPFL, CH 1015 Lausanne                  +
!     +                        phone: ++41-(0)21-693-61-60             +
!     +                        email:alain.clappier@epfl.ch            +
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

!     -------------------------------------------------------------------
!                        Profile interpolation
!     -------------------------------------------------------------------    

! Input
       integer swbc            ! boundary condition switch
       integer nz              ! point number of the profile
       real c(nz)              ! value on each points
       real z(nz)              ! coordinate of each points
       real zint               ! coordinate of the interpolated point

! Output       
       real cint               ! interpolated value

! Local
       integer iz,izinf,izsup
       
!    --------------------------------------------------------------------


       iz=0
  10   iz=iz+1
       if (zint.gt.z(iz).and.iz.lt.nz) go to 10
      
       izinf=iz-1
       izsup=iz

       if (zint.ge.z(1).and.zint.le.z(nz)) then      
        cint=((z(izsup)-zint)*c(izinf)
     &       +(zint-z(izinf))*c(izsup))/(z(izsup)-z(izinf))
       else
! control number
        if (swbc.eq.0) then
	 cint=-999.
	end if
! constant value
        if (swbc.eq.1) then
         if (zint.lt.z(1)) cint=c(1)
         if (zint.gt.z(nz)) cint=c(nz)
	end if
! linear
	if (swbc.eq.2) then
	 if (zint.lt.z(1)) cint=
         if (zint.gt.z(nz)) cint=
       end if

       return
       end

! ===6================================================================72
! ===6================================================================72
