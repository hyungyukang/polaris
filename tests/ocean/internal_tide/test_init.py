"""
Unit tests for the bathymetry of the internal tide tasks.
"""

import numpy as np
import pytest
import xarray as xr

from polaris.config import PolarisConfigParser
from polaris.tasks.ocean.internal_tide.init import _compute_bottom_depth


@pytest.mark.parametrize(
    'height, width', [(None, None), (2000.0, 15.0), (1000.0, 60.0)]
)
def test_ridge_height_and_width(height, width):
    """
    The config options set the height and e-folding half-width of the ridge
    """
    config = PolarisConfigParser()
    config.add_from_package(
        'polaris.tasks.ocean.internal_tide', 'internal_tide.cfg'
    )
    if height is None:
        # the bathymetry of Marsaleix et al. (2008) and Demange et al. (2019)
        height, width = 1000.0, 15.0
    else:
        config.set('internal_tide', 'ridge_height', f'{height}')
        config.set('internal_tide', 'ridge_width', f'{width}')

    x_mid = 2.4e6
    offset = 1e3 * width * np.array([-20.0, -1.0, 0.0, 1.0, 20.0])
    x_cell = xr.DataArray(x_mid + offset, dims=['nCells'])
    bottom_depth = _compute_bottom_depth(config, x_cell, x_mid)

    flank = 5000.0 - height * np.exp(-1.0)
    expected = [5000.0, flank, 5000.0 - height, flank, 5000.0]
    assert bottom_depth.values == pytest.approx(expected, rel=1e-12)
