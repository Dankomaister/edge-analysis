"""OVITO Python modifier for edge-analysis unwrapped.xyz trajectories."""

import numpy as np


def modify(frame, data):
    particles = data.particles_
    if particles.count == 0:
        return

    # source_row is the one-based input position across all species, or zero
    # for X markers. Sorting carbons by it restores the original sheet order
    # even when OVITO has reordered particles by explicit atom ID.
    input_positions = np.asarray(particles["source_row"])
    carbons = np.flatnonzero(input_positions > 0)
    sheet_to_particle = carbons[np.argsort(input_positions[carbons])]
    # Convert one-based sheet indices to zero-based indices for NumPy.
    neighbors = np.asarray(particles["neighbors"])[sheet_to_particle] - 1
    # Keep one copy of each bond and skip the zero padding (now -1).
    i, slot = np.nonzero(neighbors > np.arange(len(sheet_to_particle))[:, None])
    a = sheet_to_particle[i]
    b = sheet_to_particle[neighbors[i, slot]]

    bonds = particles.create_bonds(count=len(a))
    bonds.create_property("Topology", data=np.column_stack((a, b)))
    if data.cell is not None and data.cell.pbc[0]:
        # OVITO adds the bond image shift to b, while delta_vector subtracts it.
        _, shift = particles.delta_vector(a, b, data.cell, return_pbcvec=True)
        bonds.create_property("Periodic Image", data=-shift)
