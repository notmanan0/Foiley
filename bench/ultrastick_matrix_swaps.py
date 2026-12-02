"""Ultra Stick 25e single-entry swaps. Run with Python and NumPy from any directory."""
import json
from pathlib import Path

import numpy as np


CASE = Path(__file__).resolve().parents[1] / "docs/flight-dynamics/ultrastick25e/results.json"
STATES = ["v", "p", "r", "phi"]


def modal_properties(matrix):
    pole, = [z for z in np.linalg.eigvals(matrix) if z.imag > 1e-7]
    return pole, -pole.real / abs(pole), 2 * np.pi / pole.imag


def swaps(base, target, mass):
    """Use identity mass for explicit A, or the paper's M for M xdot = A' x."""
    rows = []
    for row, col in np.ndindex(base.shape):
        if np.isclose(base[row, col], target[row, col], rtol=0, atol=1e-12):
            continue
        hybrid = base.copy()
        hybrid[row, col] = target[row, col]
        pole, zeta, period = modal_properties(np.linalg.solve(mass, hybrid))
        rows.append((row, col, base[row, col], target[row, col], pole, zeta, period))
    return rows


def main():
    case = json.loads(CASE.read_text())["matched"]
    stability = np.array(case["Foiley"]["a_lat"])
    alpha = np.radians(case["alpha"])
    c, s = np.cos(alpha), np.sin(alpha)
    # Stability to body axes at level, zero-bank, zero-sideslip trim.
    # p_s = c*p_b + s*r_b, and phi_dot_b = p_b + tan(alpha)*r_b.
    transform = np.eye(4)
    transform[1:3, 1:3] = [[c, -s], [s, c]]
    transform[3, 3] = 1 / c
    foiley = transform @ stability @ np.linalg.inv(transform)
    # Published Eqs. 19 and 26. Heading has a zero feedback column.
    mass = np.eye(4)
    mass[1, 2], mass[2, 1] = -0.157, -0.086
    identified_prime = np.array([
        [-0.64, 0.46, -18.21, 9.50],
        [-2.02, -12.47, 4.05, 0],
        [1.30, 0.86, -3.09, 0],
        [0, 1, 0.03, 0],
    ])
    flight = np.linalg.solve(mass, identified_prime)
    base_pole, baseline, _ = modal_properties(foiley)
    np.testing.assert_allclose([base_pole.real, base_pole.imag],
                               [case["Foiley"]["real"], case["Foiley"]["imag"]])
    np.testing.assert_allclose(foiley[3], [0, 1, np.tan(alpha), 0], atol=1e-12)
    for name, matrix in [("Foiley", foiley), ("Flight identification", flight)]:
        print(name, np.array2string(matrix, precision=4), modal_properties(matrix), sep="\n")
    for name, base, target, inertia in [
        ("Explicit A", foiley, flight, np.eye(4)),
        ("Before inertia coupling", mass @ foiley, identified_prime, mass),
    ]:
        print(name)
        for row, col, start, end, pole, zeta, period in swaps(base, target, inertia):
            print(f"{STATES[row]} <- {STATES[col]:3} {start:9.4f} {end:9.4f} "
                  f"zeta {zeta:.4f} delta {zeta-baseline:+.4f} "
                  f"decay {-pole.real:.4f}/s period {period:.4f}s")
    hybrid = foiley.copy()
    hybrid[2, [0, 2]] = flight[2, [0, 2]]
    print("Joint yaw acceleration from v and r", modal_properties(hybrid))


if __name__ == "__main__":
    main()
