"""
Unit tests for the barotropic energy of the internal tide tasks.
"""

import numpy as np
import pytest
from mpas_tools.planar_hex import make_planar_hex_mesh

from polaris.ocean.vertical.ztilde import Gravity, RhoSw
from polaris.tasks.ocean.internal_tide.analysis import (
    _EdgeGeometry,
    _potential_energy,
)

LAYER_THICKNESS = np.array([10.0, 20.0, 30.0])


@pytest.fixture(name='mesh', scope='module')
def _mesh():
    """A small, doubly periodic mesh, so that it has no boundary edges."""
    return make_planar_hex_mesh(
        nx=6, ny=4, dc=1.0e3, nonperiodic_x=False, nonperiodic_y=False
    )


def _state(mesh, layer_velocity):
    """Layer thickness and normal velocity of a flow uniform in x and y."""
    n_cells = mesh.sizes['nCells']
    layer_thickness = np.tile(LAYER_THICKNESS, (n_cells, 1))
    normal_velocity = np.outer(np.cos(mesh.angleEdge.values), layer_velocity)
    return layer_thickness, normal_velocity


def test_kinetic_energy_uses_thickness_weighted_mean(mesh):
    """
    The kinetic energy of a uniform flow is that of its barotropic part
    """
    layer_velocity = np.array([0.3, -0.1, 0.2])
    layer_thickness, normal_velocity = _state(mesh, layer_velocity)
    max_level_cell = np.full(mesh.sizes['nCells'], 3)
    edges = _EdgeGeometry(mesh, max_level_cell)

    depth = LAYER_THICKNESS.sum()
    ubar = (LAYER_THICKNESS * layer_velocity).sum() / depth
    area = mesh.areaCell.values.sum()
    expected = 0.5 * RhoSw * depth * ubar**2 * area
    assert edges.kinetic_energy(
        layer_thickness, normal_velocity, day=1.0
    ) == pytest.approx(expected, rel=1e-10)


def test_kinetic_energy_ignores_layers_below_seafloor(mesh):
    """
    Missing or meaningless values below the seafloor do not contribute
    """
    layer_velocity = np.array([0.3, -0.1, 0.2])
    layer_thickness, normal_velocity = _state(mesh, layer_velocity)
    max_level_cell = np.full(mesh.sizes['nCells'], 2)
    edges = _EdgeGeometry(mesh, max_level_cell)

    expected = edges.kinetic_energy(
        layer_thickness[:, :2], normal_velocity[:, :2], day=1.0
    )
    layer_thickness[:, 2] = np.nan
    normal_velocity[:, 2] = np.nan
    assert expected > 0.0
    assert edges.kinetic_energy(
        layer_thickness, normal_velocity, day=1.0
    ) == pytest.approx(expected, rel=1e-14)


@pytest.mark.parametrize('field', ['thickness', 'velocity'])
def test_kinetic_energy_rejects_missing_valid_values(mesh, field):
    """
    A missing value in a layer above the seafloor is an error, not zero flow
    """
    layer_thickness, normal_velocity = _state(mesh, np.array([0.3, 0.1, 0.2]))
    edges = _EdgeGeometry(mesh, np.full(mesh.sizes['nCells'], 3))
    if field == 'thickness':
        layer_thickness[4, 1] = np.nan
    else:
        normal_velocity[4, 1] = np.nan
    with pytest.raises(ValueError, match='missing .* at day 2.5'):
        edges.kinetic_energy(layer_thickness, normal_velocity, day=2.5)


def test_boundary_edges_carry_no_energy(mesh):
    """
    Edges with a single cell are left out even if they have missing values
    """
    layer_thickness, normal_velocity = _state(mesh, np.array([0.3, 0.1, 0.2]))
    walled = mesh.copy(deep=True)
    walled.cellsOnEdge[0, 1] = 0
    max_level_cell = np.full(mesh.sizes['nCells'], 3)
    edges = _EdgeGeometry(walled, max_level_cell)

    normal_velocity[0, :] = 0.0
    expected = _EdgeGeometry(mesh, max_level_cell).kinetic_energy(
        layer_thickness, normal_velocity, day=1.0
    )
    normal_velocity[0, :] = np.nan
    assert edges.kinetic_energy(
        layer_thickness, normal_velocity, day=1.0
    ) == pytest.approx(expected, rel=1e-14)


def test_potential_energy_removes_area_weighted_mean():
    """
    Only the deviation from the area-weighted mean SSH has potential energy
    """
    area_cell = np.array([1.0, 3.0])
    ssh = np.array([5.0, 1.0])
    energy, mean_ssh = _potential_energy(ssh, area_cell)
    assert mean_ssh == pytest.approx(2.0)
    # deviations of 3 and -1
    assert energy == pytest.approx(
        0.5 * RhoSw * Gravity * (1.0 * 9.0 + 3.0 * 1.0)
    )
