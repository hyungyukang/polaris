import os

from polaris.mesh.planar import compute_planar_hex_nx_ny
from polaris.ocean.model import OceanModelStep, get_time_interval_string

# the names of the time integrators in each model
TIME_INTEGRATORS = {
    'rk4': {'mpas-ocean': 'RK4', 'omega': 'RungeKutta4'},
    'split_explicit': {
        'mpas-ocean': 'split_explicit',
        'omega': 'SplitExplicitRK2',
    },
}


class Forward(OceanModelStep):
    """
    A step for performing forward ocean component runs as part of internal
    tide tasks

    Attributes
    ----------
    time_integrator : str
        The time integrator, ``'rk4'`` or ``'split_explicit'``
    """

    def __init__(self, component, init, time_integrator, indir):
        """
        Create a new step

        Parameters
        ----------
        component : polaris.Component
            The component the step belongs to

        init : polaris.tasks.ocean.internal_tide.init.Init
            The shared step that creates the initial state

        time_integrator : str
            The time integrator, ``'rk4'`` or ``'split_explicit'``

        indir : str
            the directory the step is in, to which ``name`` will be appended
        """
        super().__init__(
            component=component,
            name='forward',
            indir=indir,
            ntasks=None,
            min_tasks=None,
            openmp_threads=1,
            update_eos=True,
            graph_target=f'{init.path}/culled_graph.info',
        )
        self.time_integrator = time_integrator

        # make sure output is double precision
        self.add_yaml_file('polaris.ocean.config', 'output.yaml')

        self.add_horiz_mesh_input_file(
            work_dir_target=f'{init.path}/culled_mesh.nc'
        )
        self.add_vert_coord_input_file(
            work_dir_target=f'{init.path}/vert_coord.nc'
        )
        self.add_init_input_file(work_dir_target=f'{init.path}/init.nc')

        # the output has no tracers, so it is validated on the fields the
        # analysis uses
        self.add_output_file(
            filename='output.nc',
            validate_vars=['ssh', 'normalVelocity', 'layerThickness'],
        )

    def compute_cell_count(self):
        """
        Compute the approximate number of cells in the mesh, used to constrain
        resources

        Returns
        -------
        cell_count : int or None
            The approximate number of cells in the mesh
        """
        section = self.config['internal_tide']
        nx, ny = compute_planar_hex_nx_ny(
            section.getfloat('lx'),
            section.getfloat('ly'),
            section.getfloat('resolution'),
        )
        return nx * ny

    def runtime_setup(self):
        """
        Remove the output of an earlier run, which Omega would append to, as
        MPAS-Ocean truncates it
        """
        super().runtime_setup()
        output_filename = os.path.join(self.work_dir, 'output.nc')
        if os.path.exists(output_filename):
            os.remove(output_filename)

    def dynamic_model_config(self, at_setup):
        """
        Add model config options, namelist, streams and yaml files using config
        options or template replacements that need to be set both during step
        setup and at runtime

        Parameters
        ----------
        at_setup : bool
            Whether this method is being run during setup of the step, as
            opposed to at runtime
        """
        super().dynamic_model_config(at_setup=at_setup)

        config = self.config
        section = config['internal_tide']
        model = config.get('ocean', 'model')

        dt = section.getfloat(f'{self.time_integrator}_dt')
        output_seconds = 3600.0 * section.getfloat('output_interval')

        replacements = dict(
            time_integrator=TIME_INTEGRATORS[self.time_integrator][model],
            dt=get_time_interval_string(seconds=dt),
            btr_dt=get_time_interval_string(
                seconds=section.getfloat('btr_dt')
            ),
            run_duration=get_time_interval_string(
                days=section.getfloat('run_duration')
            ),
            nu4=section.getfloat('nu4'),
            output_interval=get_time_interval_string(seconds=output_seconds),
            output_freq=f'{int(output_seconds)}',
        )
        self.add_yaml_file(
            'polaris.tasks.ocean.internal_tide',
            'forward.yaml',
            template_replacements=replacements,
        )
