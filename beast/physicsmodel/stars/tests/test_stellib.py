import numpy as np

from beast.physicsmodel.stars import stellib


def test_interp_metallicity_weights(monkeypatch):
    monkeypatch.setattr(
        stellib,
        "__interp__",
        lambda _T0, _g0, _T, _g, _dT_max, _eps: (
            np.array([0, 1, 2, 3]),
            np.array([1.0, 0.0, 0.0, 0.0]),
        ),
    )

    T = np.full(8, 4.0)
    g = np.full(8, 4.0)
    Z = np.repeat([0.01, 0.02], 4)

    _, weights = stellib.interp(4.0, 4.0, 0.014, 0.0, T, g, Z)

    np.testing.assert_allclose(weights, [0.6, 0.4])
