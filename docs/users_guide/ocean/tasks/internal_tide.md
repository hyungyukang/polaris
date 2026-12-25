(ocean-internal-tide)=

# internal tide

The internal tide tasks are the two-dimensional (x–z) internal tide test
case of
[Marsaleix et al. (2008)](https://doi.org/10.1016/j.ocemod.2007.07.005) and
[Demange et al. (2019)](https://doi.org/10.1016/j.jcp.2019.108875).  A tilted
sea surface in a closed, stratified basin sets off a barotropic seiche with a
period of about 12 hours.  As it flows over a steep ridge, it generates
internal tides.  Compared with the RK4 reference, the barotropic energy lost
with a split time integrator measures how much its time stepping dissipates.

There is one task for each time integrator:

- ``ocean/planar/internal_tide/rk4`` — the unsplit fourth-order Runge-Kutta
  scheme, the reference solution
- ``ocean/planar/internal_tide/split_explicit`` — the split-explicit scheme

Both tasks share the `init` step.

## supported models

These tasks support both MPAS-Ocean and Omega.

(ocean-internal-tide-tasks)=

## rk4 and split_explicit

### description

Each task runs the model for 12 days and plots the total barotropic
mechanical energy of Demange et al. (2019),

$$
E(t) = \int \frac{1}{2} \rho_0 \left(H + \eta\right) \bar{u}^2 \, dA
     + \int \frac{1}{2} \rho_0 g \eta^2 \, dA,
$$

relative to its initial value.  Here, $\bar{u}$ is the thickness-weighted
vertical mean of the velocity, $H + \eta$ the depth of the water column and
$\eta$ the sea-surface height relative to its domain mean.  The `analysis`
step writes the kinetic, potential and total energy to
`barotropic_energy.csv` and plots the total in `barotropic_energy.png`.

With the default config options, both models retain 89% of the initial energy
after 12 days with `rk4`, close to the roughly 88% in Marsaleix et al. (2008).
With `split_explicit`, they retain 26% after 1 day and less than one millionth
after 12 days (9 × 10⁻⁷ in MPAS-Ocean and 7 × 10⁻⁷ in Omega).  This strong
decay is the dissipation of the time stepping that the test is designed to
show, not a failed run.

### mesh

The mesh is planar, 4800 km by 10 km with 3-km resolution (1600 by 4
cells), with solid boundaries in x and periodic in y.  These are set by
config options `internal_tide:lx`, `internal_tide:ly` and
`internal_tide:resolution`.  The flow is uniform in y, so the result does
not depend on `ly`, and the default is the narrowest mesh (4 rows of cells).
Solid boundaries in y would make the flow next to them differ from the rest
and change the barotropic energy by an amount that grows as the domain
narrows.

### vertical grid

The 50 layers are 100 m thick when the sea surface is at rest.  Bottom cells
are partial cells exactly as deep as the bathymetry, with no minimum
thickness.

The bathymetry has a Gaussian ridge in the middle of the domain,

$$
h(x) = h_{max} - h_{ridge} \exp\left(-\left(\frac{x - x_{mid}}{w}\right)^2
\right),
$$

where $h_{max}$ is `vertical_grid:bottom_depth` (5000 m).  The height
$h_{ridge}$ and width $w$ of the ridge are set by config options
`internal_tide:ridge_height` (1000 m) and `internal_tide:ridge_width` (15 km).
The defaults are the bathymetry of both papers.

The initial sea-surface perturbation is all in the top layer, and only the
top layer moves with the sea surface (`vertCoordMovementWeights` is 1 for the
top layer and 0 below).  MPAS-Ocean sets the same weights itself with
`config_vert_coord_movement = 'fixed'`.

```cfg
# Options related to the vertical grid
[vertical_grid]

# the type of vertical grid
grid_type = uniform

# Number of vertical levels
vert_levels = 50

# Depth of the bottom of the ocean away from the ridge (m)
bottom_depth = 5000.0

# The type of vertical coordinate (e.g. z-level, z-star).  The resting layers
# are those of z-star, but the init step puts the initial sea-surface
# perturbation in the top layer and only lets the top layer move (see the
# User's Guide)
coord_type = z-star

# Whether to use "partial" or "full", or "None" to not alter the topography
partial_cell_type = None

# The minimum fraction of a layer for partial cells
min_pc_fraction = 0.1
```

### initial conditions

The sea surface rises linearly from $-A$ at the western boundary to $+A$ at
the eastern one, with $A$ given by `internal_tide:ssh_amplitude` (1 m).  The
fluid is at rest.

The stratification is horizontally uniform, with a density that increases
with depth at `internal_tide:density_gradient` (2 × 10⁻⁴ kg m⁻⁴).  It is set
by temperature alone through the linear equation of state, with a
temperature of `internal_tide:surface_temperature` (10 °C) at $z = 0$ and a
constant salinity of 35 PSU.  The Coriolis parameter is zero.

### forcing

N/A

### time step and run duration

The run duration is 12 days (`internal_tide:run_duration`).  The `rk4` task
uses a 10-s time step (`internal_tide:rk4_dt`).  The `split_explicit` task
uses a 1080-s baroclinic time step (`internal_tide:split_explicit_dt`) and a
6-s barotropic time step (`internal_tide:btr_dt`).

### config options

```cfg
# config options for the ocean component
[ocean]

# Equation of state -drho/dT
eos_linear_alpha = 0.2

# Equation of state drho/dS
eos_linear_beta = 0.8

# Equation of state constant term (Omega's default).  With S = 35 PSU, the
# density is about 1026 kg m^-3, the reference density of seawater in both
# models.
eos_linear_rhoref = 1000.0


# config options for the internal tide tasks
[internal_tide]

# the size of the domain in km in the x and y directions.  The domain is
# periodic in y and the flow is uniform in y, so ly only needs to be wide
# enough for the minimum of 4 rows of cells
lx = 4800.0
ly = 10.0

# distance between cell centers (km)
resolution = 3.0

# height (m) of the Gaussian ridge in the middle of the domain above
# vertical_grid:bottom_depth, which must be greater than the height
ridge_height = 1000.0

# e-folding half-width of the Gaussian ridge (km)
ridge_width = 15.0

# amplitude (m) of the initial sea-surface height, which rises linearly from
# -amplitude at the western boundary to +amplitude at the eastern one
ssh_amplitude = 1.0

# temperature at z = 0 (degC)
surface_temperature = 10.0

# vertical density gradient (kg m^-4) of the horizontally uniform
# stratification, set by temperature through the linear equation of state
density_gradient = 2.0e-4

# constant salinity (PSU)
salinity = 35.0

# biharmonic (del4) viscosity (m^4/s)
nu4 = 1.0e6

# time step (s) of the rk4 task
rk4_dt = 10.0

# baroclinic time step (s) of the split_explicit task
split_explicit_dt = 1080.0

# barotropic time step (s) of the split_explicit task
btr_dt = 6.0

# run duration (days)
run_duration = 12.0

# output interval (hours) of the fields used to compute the barotropic energy
output_interval = 3.0
```

Momentum is dissipated only by biharmonic viscosity (`nu4`, not scaled with
the mesh), and there is no Laplacian viscosity, tracer diffusion, vertical
mixing or bottom drag.

Omega's linear equation of state has no reference temperature or salinity,
so `eos_linear_rhoref` is the density at 0 °C and 0 PSU.

The `output_interval` sets how often the model writes the 3D velocity and
layer thickness needed for $\bar{u}$.  At the default of 3 hours, the output
of a run is about 1.2 GB.

### cores

The number of cores is determined by `ocean:goal_cells_per_core` and
`ocean:max_cells_per_core` (or the GPU equivalents for Omega on GPUs).
