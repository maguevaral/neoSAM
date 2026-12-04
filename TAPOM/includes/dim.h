!        implicit double precision (a-h,o-z)

! grid dimension
        integer nxm,nym,nzm
        parameter (nxm=34,nym=30,nzm=12)
        integer nmax
        parameter (nmax=93) ! nmax=max(nxm,nym,nzm)

! number of chemical species: gas phase RACM (76) + aerosols ISORROPIA (40)
        integer nsm
        parameter (nsm=116)
        
! number of weighting functions, wavelength and altitude dependent
        integer njm
        parameter (njm=50)

! number of time steps for the meteorological input data (trpchem.par)
        integer nhm
        parameter (nhm=75)

! number of level in the z-profile
        integer npm
        parameter (npm=300)

! number of emission files
        integer nfm
        parameter (nfm=50)

! dry deposition parameters
        integer nsmax,nlumax,ngmx,ngmy,lavg
        parameter (nsmax=nsm)  !)
        parameter (ngmx=nxm)   !) - used in CIT's routine
        parameter (ngmy=nym)   !)
!    max number of land use classes:
        parameter (nlumax=32)        
!    elements in hourly average ground-level conc array:
        parameter (lavg=nxm*nym*nsm)

! number of cells with emissions (max(ground,stack))
        integer ncm
        parameter (ncm=3782)
