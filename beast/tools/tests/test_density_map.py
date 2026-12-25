import numpy as np
import pytest
from astropy.table import Table

from beast.tools.density_map import DensityMap


def _make_map(n_ra, n_dec):
    """Map of 1 deg x 1 deg tiles starting at ra = 10, dec = 40"""
    ra_grid = np.linspace(10.0, 10.0 + n_ra, n_ra + 1)
    dec_grid = np.linspace(40.0, 40.0 + n_dec, n_dec + 1)
    rows = [
        (i, j, 100.0 * i + j, ra_grid[i], ra_grid[i + 1], dec_grid[j], dec_grid[j + 1])
        for i in range(n_ra)
        for j in range(n_dec)
    ]
    names = ["i_ra", "i_dec", "value", "min_ra", "max_ra", "min_dec", "max_dec"]
    tile_data = Table(rows=rows, names=names)
    tile_data.meta["ra_grid"] = ra_grid
    tile_data.meta["dec_grid"] = dec_grid
    return DensityMap(tile_data)


@pytest.mark.parametrize("n_ra, n_dec", [(2, 5), (5, 2), (3, 3)])
def test_tile_for_position(n_ra, n_dec):
    """
    Every tile center should be found in its own tile, also when the number
    of tiles in RA and DEC is different.
    """
    dm = _make_map(n_ra, n_dec)
    tile_data = dm.tile_data
    for k in range(len(tile_data)):
        ra = 0.5 * (tile_data["min_ra"][k] + tile_data["max_ra"][k])
        dec = 0.5 * (tile_data["min_dec"][k] + tile_data["max_dec"][k])
        assert dm.tile_for_position(ra, dec) == k


def test_tile_for_position_outside_map():
    """
    Positions outside the map are assigned to the nearest edge tile
    """
    dm = _make_map(5, 2)
    tile_data = dm.tile_data
    k = dm.tile_for_position(12.5, 42.3)
    assert (tile_data["i_ra"][k], tile_data["i_dec"][k]) == (2, 1)
    k = dm.tile_for_position(15.3, 39.2)
    assert (tile_data["i_ra"][k], tile_data["i_dec"][k]) == (4, 0)
