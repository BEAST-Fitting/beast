import h5py
import numpy as np

from beast.tools.read_beast_data import read_sed_data


def test_read_sed_data_nofA(tmp_path):
    filename = tmp_path / "nofA_seds.hd5"
    grid = np.array(
        [(1.0, 3.1, 10.0)],
        dtype=[("Av", "f8"), ("Rv", "f8"), ("M_ini", "f8")],
    )

    with h5py.File(filename, "w") as hdf:
        hdf["grid"] = grid

    data = read_sed_data(str(filename))

    assert set(data) == {"Av", "Rv", "M_ini"}
