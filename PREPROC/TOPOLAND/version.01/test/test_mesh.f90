program test
  use constants
  use mesh
  implicit none

  character(len=256) :: nml
  character(len=256) :: f1,f2,f3
  type (t_mesh) :: m1,m2,m3

  nml='hcmc.nml'
  f1='mesh1.cdf'
  f2='mesh2.cdf'
  f3='mesh3.cdf'

  ! read mesh from namelist and generate (xy-regular)
  call meshnml(m1,nml)
  call meshgenerate(m1)
  call meshinfo(m1)

  ! copy mesh and generate staggered version
  call meshcopy(m1,m2)
  m2%staggered=.true.
  m2%nx=m2%nx+1
  m2%ny=m2%ny+1
  call meshgenerate(m2)
  call meshinfo(m2)

  ! write mesh and read back in
  call meshwrite(m1,f1,.true.)
  call meshwrite(m2,f2,.true.)
  call meshread(m3,f1)

  ! generate a mesh wich is lat/lon-regular
  m3%typ=m_reglatlon
  call meshgenerate(m3)
  call meshwrite(m3,f3,.true.)
  call meshdelete(m3)
  call meshread(m3,f3)
  call meshinfo(m3)
  
  ! delete some meshes
  call meshdelete(m1)
  call meshdelete(m2)
  call meshdelete(m3)

end program test
