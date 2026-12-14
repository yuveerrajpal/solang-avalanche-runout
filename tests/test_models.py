import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from models import voellmy_block


def test_no_drag():
    x = np.linspace(0, 5000, 1001)
    z = np.where(x < 1000, 1000 - 0.7 * x, 300 - 0.05 * (x - 1000))
    mu = 0.25

    x_stop, _, _ = voellmy_block(x, z, 0, mu, xi=1e12)

    expected = 3250.0
    assert abs(x_stop - expected) < 1, f"got {x_stop}, expected {expected}"
    return x_stop, expected


if __name__ == "__main__":
    got, expected = test_no_drag()
    print(f"Test passed: model stops at {got:.2f} m, expected {expected:.2f} m")