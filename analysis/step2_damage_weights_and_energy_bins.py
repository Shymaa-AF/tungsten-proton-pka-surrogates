"""
===============================================================================
SCRIPT: step2_damage_weights_and_energy_bins.py  (previously model.py)
===============================================================================
WHAT THIS SCRIPT DOES:
  1. Defines the 4 proton energies (3, 16, 20, 30 MeV), the 6 energy cutoffs
     (90, 100, 500, 1000, 5000, 10000 eV), and the 13 primary recoil-energy
     bins from 90 eV to 1,000,000 eV (1 MeV).
  2. Calculates the 4 recoil weight functions for any tungsten recoil kinetic
     energy E (in eV): Count (=1), Kinetic energy (=E), NRT displacements
     (Norgett-Robinson-Torrens 1975), and arc displacements (Nordlund 2018).
  3. Transfers the 844-bin SPECTRA-PKA neutron spectrum onto the 13-bin grid
     using 24-point Gauss-Legendre integration split cleanly at the NRT
     formula corners (E = 100.19 eV and E = 254.79 eV for Ed = 90 eV).

WHERE IT IS USED NEXT:
  - Imported directly by step3_analyze_srim_and_compute_metrics.py to weight
    both the SRIM proton recoils and the SPECTRA-PKA neutron reference using
    the exact same Lindhard/NRT/arc equations.
===============================================================================
"""
# Import the NumPy math library and give it the short name "np"
import numpy as np

# List the 4 recoil weighting methods compared in the paper
LABELS = ["Count", "Kinetic energy", "NRT", "arc"]
# List the 4 proton beam energies (in MeV)
ENERGIES = [3, 16, 20, 30]
# List the 6 lower recoil-energy cutoffs (in eV)
CUTS = [90, 100, 500, 1000, 5000, 10000]
# Define the 14 bin edges (in eV) that create the 13 primary energy bins from 90 eV to 1,000,000 eV
EDGES = np.array([90, 100, 200, 500, 1000, 2000, 5000, 10000, 20000,
                  50000, 100000, 200000, 500000, 1000000])
# Store the primary 13-bin grid ("base") and a coarser merged grid ("merged")
GRIDS = {"base": EDGES, "merged": EDGES[np.isin(EDGES, [*CUTS, 50000, 100000, 1000000])]}
# Create 24 Gauss-Legendre quadrature nodes and weights for smooth integration inside each neutron bin
NODES, QUAD = np.polynomial.legendre.leggauss(24)
# Set tungsten atomic number (Z = 74) and natural atomic mass (A = 183.84)
Z, A = 74, 183.84
# Calculate the Lindhard characteristic energy EL (in eV) for W-on-W recoils (~1,997,853 eV)
EL = 30.724 * Z**2 * np.sqrt(2 * Z**(2/3)) * 2
# Calculate the Lindhard electronic-loss constant K for W-on-W recoils (~0.1733725)
K = 0.0793 * Z**(2/3) * Z**0.5 * (2*A)**1.5 / ((2*Z**(2/3))**0.75 * A**2)


# Calculate all 4 weights (Count, Kinetic energy, NRT, arc) for any recoil kinetic energy E (in eV)
def weight_functions(energy, ed=90):
    # Convert kinetic energy into dimensionless Lindhard energy e = E / EL
    e = energy / EL
    # Compute damage energy Td (energy available for atomic displacements after subtracting electronic loss)
    damage = energy / (1 + K * (3.4008*e**(1/6) + 0.40244*e**0.75 + e))
    # Divide damage energy by the NRT linear threshold L = 2 * Ed / 0.8 (225 eV when Ed = 90 eV)
    relative = damage / (2*ed/.8)
    # Apply the NRT displacement formula: 0 for Td < Ed, 1 for Ed <= Td < L, and Td / L for Td >= L
    nrt = np.where(damage < ed, 0, np.maximum(1, relative))
    # Apply the Nordlund (2018) arc-dpa formula for tungsten (b = -0.56, c = 0.12) to estimate surviving defects
    arc = nrt * (0.88 * np.maximum(1, relative)**(-0.56) + 0.12)
    # Return all 4 weights stacked in one array: [Count (=1), Kinetic energy (=E), NRT, arc]
    return np.array([np.ones_like(energy), energy, nrt, arc])


# Find the exact recoil kinetic energy E that gives a chosen damage energy Td (via 50-step binary search)
def kinetic_boundary(damage_energy):
    low, high = 0., 500.
    for _ in range(50):
        energy = (low + high) / 2
        e = energy / EL
        damage = energy / (1 + K * (3.4008*e**(1/6) + 0.40244*e**0.75 + e))
        if damage < damage_energy:
            low = energy
        else:
            high = energy
    return (low + high) / 2


# Pre-calculate the two NRT branch-change kinetic energies for Ed = 90 eV (~100.19 eV and ~254.79 eV)
BRANCHES = [kinetic_boundary(x) for x in [90, 225]]


# Rebin the 844-bin SPECTRA-PKA neutron spectrum onto our 13-bin grid and apply all 4 weights
def rebin(source, edges, model, ed=90):
    # Find kinetic-energy branch points for the requested Ed (90 eV or 70 eV)
    branches = [kinetic_boundary(x) for x in [ed, 2*ed/.8]]
    # Use log-uniform density within neutron bins ("log") or linear-uniform density ("linear")
    transform, inverse = (np.log, np.exp) if model == "log" else (lambda x: x, lambda x: x)
    # Allocate empty 4 x (num_bins) output table
    result = np.zeros((4, len(edges)-1))
    # Unpack neutron bin lower energy (low), upper energy (high), and recoil rate (mass)
    low, high, mass = source.T
    # Keep only non-zero neutron bins overlapping energies above the lowest target edge (90 eV)
    valid = (mass > 0) & (high > edges[0])
    low, high, mass = low[valid], high[valid], mass[valid]
    # Compute width of each neutron source bin in transformed coordinates
    widths = transform(high) - transform(low)
    # Loop over every target energy bin [left, right]
    for i, (left, right) in enumerate(zip(edges[:-1], edges[1:])):
        # Split the target bin at any NRT formula corner falling inside it
        points = [left, *(x for x in branches if left < x < right), right]
        # Integrate each smooth sub-interval [lower, upper]
        for lower, upper in zip(points[:-1], points[1:]):
            # Find overlap [a, b] with every neutron source bin
            a, b = np.maximum(lower, low), np.minimum(upper, high)
            inside = b > a
            # Transform overlap bounds into log (or linear) coordinates
            u, v = transform(a[inside]), transform(b[inside])
            # Place 24 Gauss-Legendre integration nodes across each overlap [u, v]
            t = (u[:, None] + v[:, None] + (v-u)[:, None]*NODES)/2
            # Compute fraction of each source bin's recoil rate falling into this overlap
            shares = mass[inside] * (v-u) / widths[inside]
            # Evaluate weights at nodes, integrate with QUAD, and accumulate into target bin i
            result[:, i] += (weight_functions(inverse(t), ed) @ QUAD / 2) @ shares
    # Sanity check: surviving arc displacements must never exceed total NRT displacements
    assert np.all(result[3] <= result[2] + 1e-12)
    return result
