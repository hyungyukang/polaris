(dev-ocean-internal-tide)=

# internal_tide

The internal tide tasks in `polaris.tasks.ocean.internal_tide` are the
two-dimensional internal tide test case of Marsaleix et al. (2008) and
Demange et al. (2019) (see {ref}`ocean-internal-tide`), with one task for
each time integrator.

(dev-ocean-internal-tide-framework)=

## framework

The config options for the internal tide tasks are described in
{ref}`ocean-internal-tide` in the User's Guide.  Both tasks share one config
file, `internal_tide.cfg`, and one `init` step.

### init

The class {py:class}`polaris.tasks.ocean.internal_tide.init.Init` defines a
step for creating the mesh and initial condition shared by both tasks.

A planar hexagonal mesh, non-periodic in x and periodic in y, is made with
{py:func}`mpas_tools.planar_hex.make_planar_hex_mesh()` and culled.  The
bathymetry and sea-surface height are computed from the x coordinate,
centered between the western and eastern boundaries.  The vertical
coordinate comes from {py:func}`polaris.ocean.vertical.init_vertical_coord()`
with z-star resting layers, after which the sea-surface perturbation is moved
into the top layer and `vertCoordMovementWeights` is set to 1 for the top
layer and 0 below.  The temperature is computed from the elevation of the
layer midpoints.

### forward

The class {py:class}`polaris.tasks.ocean.internal_tide.forward.Forward`
defines a step for running the ocean model with the time integrator of its
task.  The time steps, run duration and output interval come from config
options in
{py:meth}`polaris.tasks.ocean.internal_tide.forward.Forward.dynamic_model_config()`,
so they can be changed before the step runs.  The model writes the sea-surface
height, normal velocity and layer thickness (for Omega, pseudo-thickness and
specific volume) to `output.nc`.  Any `output.nc` from an earlier run is
removed before the model starts, since Omega would append to it.

### analysis

The class {py:class}`polaris.tasks.ocean.internal_tide.analysis.Analysis`
defines a step that computes the barotropic kinetic and potential energy at
each output time and plots their sum relative to its initial value.  The
initial energy is computed from `init.nc`, since neither model writes output
at the start of the run.

The barotropic velocity on each edge is the vertical mean of the normal
velocity, weighted by the edge layer thickness (the mean of the two adjacent
cells) over the layers that are valid in both cells.  The kinetic energy sums
$\rho_0 (H + \eta)_e \bar{u}_e^2 A_e$ over edges, where
$A_e = d_{c,e} d_{v,e} / 2$, the same discretization as the models' cell
kinetic energy.

(dev-ocean-internal-tide-tasks)=

## rk4 and split_explicit

The class {py:class}`polaris.tasks.ocean.internal_tide.InternalTide` defines
both tasks, each with the shared `init` step, a `forward` step and an
`analysis` step.  A 12-day run is too long for regression testing, so neither
task is in a suite.  Unit tests of the energy calculation and the bathymetry
are in `tests/ocean/internal_tide`.
