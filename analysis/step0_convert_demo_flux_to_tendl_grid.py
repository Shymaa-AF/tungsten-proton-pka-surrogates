"""
===============================================================================
SCRIPT: step0_convert_demo_flux_to_tendl_grid.py  (previously convert_DEMO_flux.py)
===============================================================================
WHAT THIS SCRIPT DOES:
  1. Reads the public 616-group DEMO fusion first-wall neutron flux file
     (616_DEMO-HCPB-FW.txt) and reverses it to ascending energy order.
  2. Reads the 1,025-group TENDL-2023 tungsten energy grid from W180s.asc
     through W186s.asc and verifies all 5 isotopes share the exact same grid.
  3. Converts the 616-group flux onto the 1,025-group TENDL-2023 grid using
     constant lethargy (log-energy) density and writes the converted flux files.

WHERE ITS OUTPUTS ARE USED NEXT:
  - Used as the optional pre-step before running SPECTRA-PKA / Step 1.
===============================================================================
"""
# Import Path to handle file and folder paths cleanly
from pathlib import Path
# Import the NumPy math library and give it the short name "np"
import numpy as np
# Import hashlib to calculate the SHA-256 fingerprint of the input file
import hashlib

# Find the folder where this Python script is saved
p=Path(__file__).resolve().parent

# Look for the DEMO 616-group neutron flux file (checking the double .txt.txt name first)
src=p/'616_DEMO-HCPB-FW.txt.txt'
# If that filename does not exist, use the standard single .txt filename instead
if not src.exists(): src=p/'616_DEMO-HCPB-FW.txt'

# Read all lines from the flux file and convert every non-empty numeric line (skipping the "hcpb..." text line) into a float
lines=src.read_text().splitlines(); vals=[float(x) for x in lines if x.strip() and not x.startswith('hcpb')]

# Verify the file contains 1,234 numbers total (617 energy edges + 616 fluxes + 1 scaling factor) and that the last number is 1
assert len(vals)==1234 and vals[-1]==1

# Take the first 617 energy edges and reverse them from descending to ascending order; do the same for the 616 group fluxes
edges=np.array(vals[:617])[::-1]; flux=np.array(vals[617:1233])[::-1]

# Verify that energy edges strictly increase from low to high and that no flux value is negative
assert np.all(np.diff(edges)>0) and np.all(flux>=0)

# Loop over all 5 natural tungsten isotopes (W-180, W-182, W-183, W-184, W-186) to read and check their TENDL energy grids
for a in [180,182,183,184,186]:
 # Open the TENDL-2023 recoil matrix file (for example W180s.asc)
 with (p/f'W{a}s.asc').open() as f:
  # Read the first header line, extract the number of energy boundaries n (1,026 boundaries = 1,025 groups), and start an empty list v
  header=next(f); n=int(header.split()[-4]); v=[]
  # Keep reading lines until we collect both the n incident-energy boundaries and the n recoil-energy boundaries (2*n numbers total)
  while len(v)<2*n: v.extend(map(float,next(f).split()))
  # Split v into incident grid g and recoil grid r, converting both from MeV to eV (multiply by 1,000,000)
  g=np.array(v[:n])*1e6; r=np.array(v[n:])*1e6
  # Verify that grid g strictly increases and that the incident grid g and recoil grid r are identical
  assert np.all(np.diff(g)>0) and np.array_equal(g,r)
  # Save the W-180 energy grid as our target 1,025-group grid
  if a==180: target=g
  # Verify that W-182, W-183, W-184, and W-186 all use the exact same target grid as W-180
  else: assert np.array_equal(target,g)

# Group integrated flux, uniform per unit lethargy inside original bins.
# Convert both the 616-group source edges and the 1,025-group target edges into natural log(E) (lethargy coordinates)
x=np.log(edges); y=np.log(target)

# For every target bin and source bin pair, compute the overlap fraction in log(E) space (how much of each source bin falls inside each target bin)
weights=np.maximum(0,np.minimum(y[1:,None],x[None,1:])-np.maximum(y[:-1,None],x[None,:-1]))/np.diff(x)

# Multiply the overlap matrix by the 616 source fluxes to get the converted 1,025-group flux vector
out=weights@flux

# Verify that total neutron flux is conserved after rebinning (relative difference smaller than 1e-12)
assert np.isclose(out.sum(),flux.sum(),rtol=1e-12)

# Save a 3-column ascending table (E_low_eV, E_high_eV, group flux) to DEMO_HCPB_FW_TENDL2023_1025_groups.txt
np.savetxt(p/'DEMO_HCPB_FW_TENDL2023_1025_groups.txt',np.column_stack((target[:-1],target[1:],out)),fmt='%.12E',header='E_low_eV E_high_eV group_integrated_flux_original_units')

# Open a second output file formatted in FISPACT/SPECTRA-PKA arbitrary-flux style (descending energy order)
with (p/'DEMO_HCPB_FW_TENDL2023_arb_flux.txt').open('w') as f:
 # Write all 1,026 target energy edges in descending order (high energy to low energy)
 for z in target[::-1]: f.write(f'{z:.12E}\n')
 # Write a blank separator line between the energy edges and the flux values
 f.write('\n')
 # Write all 1,025 converted group fluxes in descending energy order
 for z in out[::-1]: f.write(f'{z:.12E}\n')
 # Write the trailing flux scaling factor (1.0) and a description line
 f.write('1.0\nDEMO-HCPB-FW TENDL2023 grid converted using constant lethargy density\n')

# Print summary of the original 616-group flux: bin count, min energy, max energy, total flux, and non-zero bins
print('source',len(flux),edges[0],edges[-1],flux.sum(),np.count_nonzero(flux))
# Print summary of the converted 1,025-group flux plus the relative conservation error
print('target',len(out),target[0],target[-1],out.sum(),np.count_nonzero(out),'relative error',abs(out.sum()-flux.sum())/flux.sum())
# Print the SHA-256 checksum of the input flux file for provenance tracking
print('sha256',hashlib.sha256(src.read_bytes()).hexdigest())
