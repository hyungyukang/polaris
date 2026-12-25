import matplotlib.pyplot as plt
import numpy as np

from polaris.ocean.model import OceanIOStep, get_time_since_start
from polaris.ocean.vertical.ztilde import Gravity, RhoSw
from polaris.viz import mplstyle_context


class Analysis(OceanIOStep):
    """
    A step for computing and plotting the time series of the total barotropic
    mechanical energy (Demange et al. 2019)

    Attributes
    ----------
    time_integrator : str
        The time integrator of the forward run, ``'rk4'`` or
        ``'split_explicit'``
    """

    def __init__(self, component, init, forward, indir):
        """
        Create the step

        Parameters
        ----------
        component : polaris.Component
            The component the step belongs to

        init : polaris.tasks.ocean.internal_tide.init.Init
            The shared step that creates the initial state

        forward : polaris.tasks.ocean.internal_tide.forward.Forward
            The forward step whose output is analyzed

        indir : str
            the directory the step is in, to which ``name`` will be appended
        """
        super().__init__(component=component, name='analysis', indir=indir)
        self.time_integrator = forward.time_integrator

        self.add_input_file(
            filename='mesh.nc', work_dir_target=f'{init.path}/culled_mesh.nc'
        )
        self.add_input_file(
            filename='init.nc', work_dir_target=f'{init.path}/init.nc'
        )
        self.add_vert_coord_input_file(
            work_dir_target=f'{init.path}/vert_coord.nc'
        )
        self.add_input_file(
            filename='output.nc',
            work_dir_target=f'{forward.path}/output.nc',
        )

        self.add_output_file('barotropic_energy.csv')
        self.add_output_file('barotropic_energy.png')

    def run(self):
        """
        Run this step of the task
        """
        config = self.config
        logger = self.logger

        ds_mesh = self.open_model_dataset('mesh.nc', config=config)
        ds_init = self.open_model_dataset('init.nc', config=config)
        ds_vert_coord = self.open_vert_coord_dataset(ds_init)
        ds = self.open_model_dataset('output.nc', config=config)

        area_cell = ds_mesh.areaCell.values
        edges = _EdgeGeometry(ds_mesh, ds_vert_coord.maxLevelCell.values)

        # the initial velocity is zero, and the model writes no output at the
        # start of the run, so the initial energy is potential energy computed
        # from the initial condition
        time = np.concatenate(([0.0], get_time_since_start(ds, units='days')))
        kinetic = np.zeros(len(time))
        potential = np.zeros(len(time))
        mean_ssh = np.zeros(len(time))
        potential[0], mean_ssh[0] = _potential_energy(
            ds_init.ssh.isel(Time=0).values, area_cell
        )
        for index in range(ds.sizes['Time']):
            ds_time = ds.isel(Time=index)
            potential[index + 1], mean_ssh[index + 1] = _potential_energy(
                ds_time.ssh.values, area_cell
            )
            kinetic[index + 1] = edges.kinetic_energy(
                ds_time.layerThickness.values,
                ds_time.normalVelocity.values,
                day=time[index + 1],
            )
        logger.info(
            f'domain-mean SSH (removed before computing the potential '
            f'energy) ranges from {mean_ssh.min():g} to {mean_ssh.max():g} m'
        )

        total = kinetic + potential
        initial = total[0]
        logger.info(f'E / E(0) at day {time[-1]:g}: {total[-1] / initial:.6g}')

        np.savetxt(
            'barotropic_energy.csv',
            np.column_stack(
                (time, kinetic, potential, total, total / initial)
            ),
            delimiter=',',
            header='time (days),kinetic energy (J),potential energy (J),'
            'total energy (J),total energy / initial total energy',
            comments='',
        )

        _plot_energy(time, total, config, self.time_integrator)


class _EdgeGeometry:
    """
    The edge connectivity, areas and valid layers needed to compute the
    barotropic kinetic energy
    """

    def __init__(self, ds_mesh, max_level_cell):
        cells_on_edge = ds_mesh.cellsOnEdge.values - 1
        # boundary edges have only one cell and carry no flow
        self.interior = np.all(cells_on_edge >= 0, axis=1)
        cells_on_edge = np.where(cells_on_edge >= 0, cells_on_edge, 0)
        self.cell0 = cells_on_edge[:, 0]
        self.cell1 = cells_on_edge[:, 1]

        # a layer on an edge is valid if it is valid in both adjacent cells
        max_level_edge = np.minimum(
            max_level_cell[self.cell0], max_level_cell[self.cell1]
        )
        self.max_level_edge = np.where(self.interior, max_level_edge, 0)

        # the area of the rhombus around each edge, which sums to the domain
        # area.  sum(area_edge * u**2) over the normal velocities approximates
        # the integral of |u|**2 / 2, as in the kinetic energy of the models.
        self.area_edge = 0.5 * ds_mesh.dcEdge.values * ds_mesh.dvEdge.values

    def kinetic_energy(self, layer_thickness, normal_velocity, day):
        """
        Compute the barotropic kinetic energy, the integral of
        rho_0 (H + eta) ubar**2 / 2, where ubar is the thickness-weighted
        vertical mean of the velocity
        """
        levels = np.arange(layer_thickness.shape[1])
        valid = levels[np.newaxis, :] < self.max_level_edge[:, np.newaxis]
        # only layers below the seafloor and boundary edges may be missing
        thickness_edge = np.where(
            valid,
            0.5
            * (
                layer_thickness[self.cell0, :] + layer_thickness[self.cell1, :]
            ),
            0.0,
        )
        velocity = np.where(valid, normal_velocity, 0.0)
        missing = np.logical_not(
            np.isfinite(thickness_edge) & np.isfinite(velocity)
        )
        if np.any(missing):
            edge, level = np.argwhere(missing)[0]
            raise ValueError(
                f'The layer thickness or normal velocity is missing in '
                f'{np.count_nonzero(missing)} valid edge layers at day '
                f'{day:g}, the first at edge {edge}, level {level}'
            )
        depth_edge = thickness_edge.sum(axis=1)
        transport = (thickness_edge * velocity).sum(axis=1)
        ubar = np.where(
            depth_edge > 0.0,
            transport / np.where(depth_edge > 0.0, depth_edge, 1.0),
            0.0,
        )
        return RhoSw * np.sum(self.area_edge * depth_edge * ubar**2)


def _potential_energy(ssh, area_cell):
    """
    Compute the barotropic potential energy, the integral of
    rho_0 g eta**2 / 2, where eta is the deviation of the SSH from its
    domain mean, and return it along with that mean
    """
    mean_ssh = np.sum(area_cell * ssh) / np.sum(area_cell)
    eta = ssh - mean_ssh
    return 0.5 * RhoSw * Gravity * np.sum(area_cell * eta**2), mean_ssh


def _plot_energy(time, total, config, time_integrator):
    """
    Plot the total barotropic energy relative to its initial value, on a log
    axis for the split-explicit scheme, which loses orders of magnitude more
    energy than RK4
    """
    section = config['internal_tide']
    with mplstyle_context():
        fig, ax = plt.subplots(figsize=(8, 5), dpi=100)
        ax.plot(time, total / total[0], color='black', lw=2.0)
        if time_integrator == 'split_explicit':
            ax.set_yscale('log')
        ax.set_xlabel('time (days)')
        ax.set_ylabel('barotropic mechanical energy / initial')
        ax.set_xlim(0.0, time[-1])
        ax.grid(True, which='major', color='0.85')
        ax.set_title(
            f'{config.get("ocean", "model")}, '
            f'{_get_time_step_label(config, time_integrator)}, '
            f'{section.getfloat("resolution"):g} km'
        )
        fig.tight_layout()
        fig.savefig('barotropic_energy.png')
        plt.close(fig)


def _get_time_step_label(config, time_integrator):
    """
    Describe the time integrator and time step of the forward run
    """
    section = config['internal_tide']
    dt = section.getfloat(f'{time_integrator}_dt')
    label = f'{time_integrator} dt = {dt:g} s'
    if time_integrator == 'split_explicit':
        label = f'{label}, btr dt = {section.getfloat("btr_dt"):g} s'
    return label
