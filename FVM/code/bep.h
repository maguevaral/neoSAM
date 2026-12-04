!Urban surfaces parameters
!-------------------------
	
	integer nzcanm
	parameter (nzcanm=8) ! Maximum number of vertical levels at urban resolution
        integer nstrm
	parameter (nstrm=10)  ! Maximum number of levels inside the street canyon 
        integer nwalm
	parameter (nwalm=10)  ! Maximum number of levels inside the walls
        integer nflom         
	parameter (nflom=10)  ! Maximum number of levels inside the floor
	integer ngrdm         
	parameter (ngrdm=10)  ! Maximum number of levels inside the ground
	integer nrofm         
	parameter (nrofm=10)  ! Maximum number of levels inside the roof


	real hsequ		!maximal heat generated from equipments 
!!	parameter (hsequ=40.)   !per unit of floor area [W/m2]

	real hsocc		!sensible heat generatede by a person [W/Person]
!!	parameter (hsocc=54.7)  !!Source Kikegawa's paper
        parameter (hsocc=160.)  !!Source Boundary Layer Climates,page 195

	real hlocc		!latent heat generatede by a person [W/Person]
!!	parameter (hlocc=64.0)  !!Source Kikegawa's paper
        parameter (hlocc=1.96e6/86400.)!!Source Boundary Layer Climates,page 225

	real perflocom		  !Peak number of occupants per unit
!!	parameter (perflocom=0.2) !of floor area [Person/m²] in a commercial cell
        parameter (perflocom=0.0375) !of floor area [Person/m²] in a commercial cell
        real perflores		      !Peak number of occupants per unit of floor area
!!	parameter (perflores=0.5/22.5)![Person/m²] in a residential cell
        parameter (perflores=0.00625)![Person/m²] in a residential cell
	real ventrate		 !Total ventilation rate in the room
	parameter (ventrate=1.0)
	real n1			!refraction index of the air
	real n2			!refraction index of the glass
	parameter(n1=1.,n2=1.5)


