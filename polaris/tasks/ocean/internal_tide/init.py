import numpy as np
import xarray as xr
from mpas_tools.mesh.conversion import convert, cull
from mpas_tools.planar_hex import make_planar_hex_mesh

from polaris.coriolis import add_coriolis_to_dataset
from polaris.mesh.planar import compute_planar_hex_nx_ny
from polaris.ocean.model import OceanIOStep
from polaris.ocean.vertical import init_vertical_coord
from polaris.ocean.vertical.diagnostics import (
    compute_zint_zmid_from_layer_thickness,
)


class Init(OceanIOStep):
    """
    A step for creating the mesh and initial condition for the internal tide
    tasks
    """

    def __init__(self, component, indir):
        """
        Create the step

        Parameters
        ----------
        component : polaris.Component
            The component the step belongs to

        indir : str
            the directory the step is in, to which ``name`` will be appended
        """
        super().__init__(component=component, name='init', indir=indir)

    def setup(self):
        super().setup()
        self.add_output_files_for_ocean_model_input(
            horiz_mesh_filename='culled_mesh.nc',
            base_mesh_filename='base_mesh.nc',
            graph_filename='culled_graph.info',
        )

    def run(self):
        """
        Run this step of the task
        """
        config = self.config
        logger = self.logger
        section = config['internal_tide']

        nx, ny = compute_planar_hex_nx_ny(
            section.getfloat('lx'),
            section.getfloat('ly'),
            section.getfloat('resolution'),
        )
        dc = 1e3 * section.getfloat('resolution')
        ds_mesh = make_planar_hex_mesh(
            nx=nx, ny=ny, dc=dc, nonperiodic_x=True, nonperiodic_y=False
        )
        self.write_model_dataset(ds_mesh, 'base_mesh.nc', config)

        ds_mesh = cull(ds_mesh, logger=logger)
        ds_mesh = convert(
            ds_mesh, graphInfoFileName='culled_graph.info', logger=logger
        )
        ds_mesh = add_coriolis_to_dataset(config, ds_mesh)
        self.write_horiz_mesh_dataset(ds_mesh, 'culled_mesh.nc', config)

        ds = ds_mesh.copy()
        x_cell = ds.xCell.drop_attrs()

        # the ridge and the sea-surface tilt are centered between the western
        # and eastern boundaries
        x_min = ds.xVertex.min().values
        x_max = ds.xVertex.max().values
        x_mid = 0.5 * (x_min + x_max)

        ds['bottomDepth'] = _compute_bottom_depth(config, x_cell, x_mid)
        ds['ssh'] = (
            section.getfloat('ssh_amplitude')
            * (x_cell - x_mid)
            / (x_mid - x_min)
        )

        init_vertical_coord(config, ds)
        _move_ssh_to_top_layer(ds)

        temperature = section.getfloat('surface_temperature') + (
            section.getfloat('density_gradient')
            / config.getfloat('ocean', 'eos_linear_alpha')
            * ds.zMid.where(ds.cellMask, ds.refZMid)
        )
        ds['temperature'] = temperature.transpose(
            'Time', 'nCells', 'nVertLevels'
        )
        ds['salinity'] = section.getfloat('salinity') * xr.ones_like(
            ds.temperature
        )

        ds['normalVelocity'] = (
            ('Time', 'nEdges', 'nVertLevels'),
            np.zeros((1, ds.sizes['nEdges'], ds.sizes['nVertLevels'])),
        )

        # temperature and salinity must be set before this call:
        # write_vert_coord_dataset converts restingThickness to
        # RefPseudoThickness via pseudothickness_from_ds, which requires T/S
        self.write_vert_coord_dataset(ds, 'vert_coord.nc', config)
        self.write_initial_state_dataset(ds, 'init.nc', config)


def _compute_bottom_depth(config, x_cell, x_mid):
    """
    Compute the bottom depth, with a Gaussian ridge in the middle of the domain
    """
    section = config['internal_tide']
    max_depth = config.getfloat('vertical_grid', 'bottom_depth')
    ridge_height = section.getfloat('ridge_height')
    ridge_width = 1e3 * section.getfloat('ridge_width')

    return max_depth - ridge_height * np.exp(
        -(((x_cell - x_mid) / ridge_width) ** 2)
    )


def _move_ssh_to_top_layer(ds):
    """
    Put the whole initial sea-surface perturbation in the top layer, leaving
    the other layers at their resting thickness, and only let the top layer
    move with the sea surface during the run
    """
    z_index = xr.DataArray(
        np.arange(ds.sizes['nVertLevels']), dims=['nVertLevels']
    )
    is_top = z_index == ds.minLevelCell - 1
    layer_thickness = ds.restingThickness + xr.where(is_top, ds.ssh, 0.0)
    ds['layerThickness'] = layer_thickness.transpose(
        'Time', 'nCells', 'nVertLevels'
    )
    ds['GeomZInterface'], ds['zMid'] = compute_zint_zmid_from_layer_thickness(
        layer_thickness=ds.layerThickness,
        bottom_depth=ds.bottomDepth,
        min_level_cell=ds.minLevelCell - 1,
        max_level_cell=ds.maxLevelCell - 1,
    )
    ds['vertCoordMovementWeights'] = xr.where(z_index == 0, 1.0, 0.0)
