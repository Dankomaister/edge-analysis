"""OVITO Python modifier for edge-analysis unwrapped.xyz trajectories."""

import numpy as np


def modify(frame, data):
    particles = data.particles_
    if particles.count == 0:
        return

    # X markers have no source row. Recover the order of the carbon rows
    # only, even when OVITO sorted particles by ID.
    source = np.asarray(particles["source_row"])
    carbons = np.flatnonzero(source > 0)
    rows = carbons[np.argsort(source[carbons])]
    neighbors = np.asarray(particles["neighbors"])[rows] - 1
    # Keep one copy of each bond and skip the zero padding (now -1).
    i, slot = np.nonzero(neighbors > np.arange(len(rows))[:, None])
    a = rows[i]
    b = rows[neighbors[i, slot]]

    bonds = particles.create_bonds(count=len(a))
    bonds.create_property("Topology", data=np.column_stack((a, b)))
    if data.cell is not None and data.cell.pbc[0]:
        # OVITO adds the bond image shift to b, while delta_vector subtracts it.
        _, shift = particles.delta_vector(a, b, data.cell, return_pbcvec=True)
        bonds.create_property("Periodic Image", data=-shift)
