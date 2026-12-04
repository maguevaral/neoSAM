c        implicit double precision (a-h,o-z)

c grid dimension
        integer nxm,nym,nzm
        parameter (nxm=1,nym=1,nzm=1)
        integer nmax
        parameter (nmax=1) ! nmax=max(nxm,nym,nzm)
        
c number of aerosol species (39)
        integer laero
        parameter (laero=39)
        
c number of chemical species: gas phase RACM (74) + HCl + gas phase SOA (8) + aerosol MADE (39)
        integer nsm
        parameter (nsm=92+laero)
        
c number of gas phase reactions: gas phase RACM (236) 
        integer mpvoc
        parameter (mpvoc=236)

c number of weighting functions, wavelength and altitude dependent
        integer njm
        parameter (njm=50)

c number of time steps for the meteorological input data (trpchem.par)
        integer nhm
        parameter (nhm=50)

c number of level in the z-profile
        integer npm
        parameter (npm=300)

c number of emission files
        integer nfm
        parameter (nfm=50)

c dry deposition parameters
        integer nsmax,nlumax,ngmx,ngmy,lavg
        parameter (nsmax=nsm)  !)
        parameter (ngmx=nxm)   !) - used in CIT's routine
        parameter (ngmy=nym)   !)
c    max number of land use classes:
        parameter (nlumax=32)        
c    elements in hourly average ground-level conc array:
        parameter (lavg=nxm*nym*nsm)

c number of cells with emissions (max(ground,stack))
        integer ncm
        parameter (ncm=3000)

c number of aerosol emission species
        integer eminum
        parameter (eminum=9)
