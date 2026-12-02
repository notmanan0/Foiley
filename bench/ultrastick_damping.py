"""Attribute a change in Dutch-roll decay at fixed trim. Arguments: old project,
new fixed-trim project, and JSON lines from the ultrastick_damping Rust example.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from ultrastick_matrix_swaps import modal_properties
from ultrastick_replay import body_axes


def project_data(path):
    polar = json.loads(path.read_text())["plane_polars"][-1]
    inertia = polar["def"]["inertia"]
    mass = np.eye(4)
    mass[1, 2] = -inertia["ixz"] / inertia["ixx"]
    mass[2, 1] = -inertia["ixz"] / inertia["izz"]
    matrix = body_axes(polar["points"][0]["stability"]["a_lat"], polar["def"]["range"]["from"])
    return mass, mass @ matrix


def symmetric_attribution(values):
    """Average each substitution's marginal effect over every substitution order."""
    n = (len(values) - 1).bit_length()
    assert len(values) == 1 << n
    result = np.zeros((n, len(values[0])))
    for i in range(n):
        bit = 1 << i
        for mask in range(1 << n):
            if not mask & bit:
                weight = 1 / (n * math.comb(n - 1, mask.bit_count()))
                result[i] += weight * (values[mask | bit] - values[mask])
    np.testing.assert_allclose(result.sum(axis=0), values[-1] - values[0], atol=1e-12)
    return result


def main(old, new, data):
    mass, base = project_data(old)
    mass_new, updated = project_data(new)
    np.testing.assert_allclose(mass, mass_new)

    def mode(prime):
        pole, zeta, period = modal_properties(np.linalg.solve(mass, prime))
        return np.array([-pole.real, zeta, period])

    positions = list(np.ndindex(3, 3))
    values = []
    for mask in range(1 << len(positions)):
        prime = base.copy()
        for i, entry in enumerate(positions):
            if mask & (1 << i):
                prime[entry] = updated[entry]
        values.append(mode(prime))
    rows = []
    for entry, effect in zip(positions, symmetric_attribution(values)):
        i, j = entry
        rows.append(dict(term="YLN"[i] + "vpr"[j], old=base[entry], new=updated[entry],
                         decay=effect[0], damping_ratio=effect[1], period=effect[2]))
    raw = data.read_bytes()
    encoding = "utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    blocks = [json.loads(line) for line in raw.decode(encoding).splitlines()]
    old_loads = np.array(blocks[0]["derivatives"])
    for b in blocks:
        prime = base.copy()
        prime[:3, :3] += np.array(b["derivatives"]) - old_loads
        b["mode"] = mode(prime).tolist()
        if b["mask"] == 7 and b["part"] == "both" and b["core_widths"] == 2:
            np.testing.assert_allclose(prime, updated, atol=1e-6, rtol=0)
    causal = symmetric_attribution([np.array(b["mode"]) for b in blocks[:8]])
    print(json.dumps(dict(mode_order=["decay_per_s", "damping_ratio", "damped_period_s"],
                          derivatives=rows, endpoint_change=(values[-1]-values[0]).tolist(),
                          influence_block_attribution=dict(zip(["tail_to_fin", "fin_to_tail", "other"], causal.tolist())),
                          runs=blocks), indent=2))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
