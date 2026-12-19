import numpy as np
from helium_entropy.mechanisms import ell, length, predict


def test_chord():
    x = np.array([0.25, 1, 2, 4])
    np.testing.assert_allclose(ell(x), [0.25, 1, 4 / 3, 2])
    np.testing.assert_allclose(length(x, 0), 2 * ell(x))
    assert length(0.25, 0.5) == 1 and length(0.249, 0.5) == 0


def test_prediction():
    assert (
        abs(
            predict(dict(a=37.4072, b=19.8536, qr=1.92875, gap=8.57081), 4)["dilute"]
            - 0.717
        )
        < 0.001
    )
