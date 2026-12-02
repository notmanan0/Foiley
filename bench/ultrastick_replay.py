"""Replay UMN Thor Flight 20 open-loop rudder doublets against lateral A matrices.

Argument 1 is the laboratory MATLAB flight log. Optional subsequent arguments
are native Foiley projects at the matched flight condition.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import least_squares
from scipy.signal import lsim

from ultrastick_matrix_swaps import CASE


def body_axes(matrix, alpha_deg):
    alpha = np.deg2rad(alpha_deg)
    c, s = np.cos(alpha), np.sin(alpha)
    transform = np.eye(4)
    transform[1:3, 1:3] = [[c, -s], [s, c]]
    transform[3, 3] = 1 / c
    return transform @ matrix @ np.linalg.inv(transform)


def decay_fit(yaw):
    """Fit a decaying sinusoid and constant offset after rudder release."""
    t = np.arange(len(yaw)) * 0.02

    def residual(parameters):
        decay, frequency = parameters
        envelope = np.exp(-decay * t)
        basis = np.column_stack((np.ones_like(t), envelope * np.cos(frequency*t), envelope * np.sin(frequency*t)))
        amplitudes = np.linalg.lstsq(basis, yaw, rcond=None)[0]
        return basis @ amplitudes - yaw

    fit = least_squares(residual, [1.5, 5.0], bounds=([0.05, 2.0], [5.0, 10.0]))
    decay, frequency = fit.x
    return dict(decay_per_s=decay, period_s=2*np.pi/frequency, bound_active=bool(np.any(fit.active_mask)))


def replay(log, projects, *, body_matrices=None):
    case = json.loads(CASE.read_text())["matched"]
    baseline = body_axes(case["Foiley"]["a_lat"], case["alpha"])
    mass = np.eye(4)
    mass[1, 2], mass[2, 1] = -0.157, -0.086
    flight = np.linalg.solve(mass, [
        [-0.64, 0.46, -18.21, 9.50], [-2.02, -12.47, 4.05, 0],
        [1.30, 0.86, -3.09, 0], [0, 1, 0.03, 0],
    ])
    # Same published rudder B column in every replay to isolate A.
    rudder = np.linalg.solve(mass, [2.98, 6.52, -26.42, 0])
    hybrid = baseline.copy()
    hybrid[2, [0, 2]] = flight[2, [0, 2]]
    models = {"baseline": baseline, "two_identified_entries": hybrid, "identified": flight}
    for path in projects:
        polar = json.loads(path.read_text())["plane_polars"][-1]
        matrix = body_axes(polar["points"][0]["stability"]["a_lat"], polar["def"]["range"]["from"])
        models[str(path)] = matrix
        # Aircraft-specific diagnostic. Replace only the measured dimensional
        # moment derivative, then solve the inertia coupling for both rates.
        moments = mass @ matrix
        moments[2, 2] = -3.09
        models[f"{path} + measured Nr"] = np.linalg.solve(mass, moments)

    if body_matrices:
        models.update(body_matrices)
    data = loadmat(log, simplify_cells=True)
    mode_changes = np.diff(data["mode"].astype(int))
    results = []
    for start in np.flatnonzero(mode_changes == 1) + 1:
        # The flight card specifies rudder at +8 s and aileron at +12 s.
        # Require the whole fixed scoring window, airspeed within 2 m/s of
        # nominal on average, and constant aileron throughout the window.
        sample = slice(start + 400, start + 575)
        reference = slice(start + 375, start + 400)
        speed = np.mean(data["ias"][sample])
        if len(data["mode"][sample]) != 175 or not np.all(data["mode"][sample]) or abs(speed - 19) > 2:
            continue
        if np.ptp(data["da_l"][sample]) > np.deg2rad(0.1):
            continue
        dt = 0.02
        time = np.arange(175) * dt
        command = data["dr"][sample] - np.mean(data["dr"][reference])
        delayed = np.interp(time - 0.05, time, command, left=0)
        wn = 50.27
        _, surface, _ = lsim(([wn**2], [1, 2 * 0.8 * wn, wn**2]), delayed, time)
        observed = np.column_stack([data[k][sample] - np.mean(data[k][reference]) for k in ("p", "r")])
        # Perturbations about the half-second pre-input mean. The excursion
        # already present at onset is measured, including bank and sideslip.
        initial = np.array([data[k][sample][0] - np.mean(data[k][reference]) for k in ("aos", "p", "r", "phi")])
        initial[0] *= speed
        errors = {}
        for label, matrix in models.items():
            _, predicted, _ = lsim((matrix, rudder[:, None], np.eye(4)[1:3], np.zeros((2, 1))), surface, time, X0=initial)
            errors[label] = np.sqrt(np.mean((predicted - observed)**2, axis=0)).tolist()
        # Release at +9.52 s. Start the free fit six samples later to
        # allow the actuator transient to settle. The final sample is <11.5 s.
        free_yaw = data["r"][start + 482:start + 575]
        results.append(dict(start_s=float(data["time"][start]), speed_m_s=speed,
                            free_yaw_fit=decay_fit(free_yaw), rmse_p_r_rad_s=errors))
    if not results:
        raise ValueError("No complete in-range open-loop rudder doublets")
    return results


if __name__ == "__main__":
    print(json.dumps(replay(sys.argv[1], map(Path, sys.argv[2:])), indent=2))
