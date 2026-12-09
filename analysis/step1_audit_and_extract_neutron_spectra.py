"""
===============================================================================
SCRIPT: step1_audit_and_extract_neutron_spectra.py  (previously audit_neutron.py)
===============================================================================
WHAT THIS SCRIPT DOES:
  1. Takes the DEMO 616-group neutron flux file (evidence/616_DEMO-HCPB-FW.txt)
     and checks that reversing its descending energy groups matches the
     corrected SPECTRA-PKA output (evidence/natW_DEMO_TENDL2023_Ed90_v2.out.txt).
  2. Extracts the 5 isotope-specific elastic scattering spectra (W180, W182,
     W183, W184, W186) from the SPECTRA-PKA output and weights them by natural
     tungsten abundances to create data/neutron_elastic.csv.
  3. Optionally (if --matrix-directory with W180s.asc..W186s.asc is given),
     independently folds the raw TENDL-2023 neutron recoil matrices against
     the DEMO flux to verify the SPECTRA-PKA elemental W reference and writes
     data/neutron_independent_fold.csv and data/neutron_reference_reassembly.csv.

WHERE ITS OUTPUTS ARE USED NEXT:
  - data/neutron_elastic.csv is read by step3_analyze_srim_and_compute_metrics.py
    for the elastic-only sensitivity check in Section 3.3.
  - data/neutron_independent_fold.csv and data/neutron_reference_reassembly.csv
    verify the neutron reference reported in Section 3.3 and Appendix A.
===============================================================================
"""
# Import standard Python libraries for command-line inputs, iteration, file paths, and regex text matching
import argparse
from itertools import islice
from pathlib import Path
import re
# Import NumPy for numerical array operations
import numpy as np


# Define a function that reads a SPECTRA-PKA .out.txt file and extracts the 616-group flux and W recoil tables
def load_output(path):
    # Read the full text of the SPECTRA-PKA output file
    text = path.read_text(errors='replace')
    # Empty list to store the 616 incident neutron energy groups and fluxes
    groups = []
    # Skip the first 3 header lines and read the 3-column incident flux table until it ends
    for line in text.splitlines()[3:]:
        fields=line.split()
        if len(fields)!=3:
            break
        groups.append([float(x) for x in fields])
    # Empty dictionary to store extracted recoil tables (elastic, estimated capture, and elemental W total)
    blocks = {}
    # Split the output file into sections at each "### index <number>" heading
    for block in re.split(r'^ *### index +\d+',text,flags=re.M)[1:]:
        lines = block.splitlines()
        label = lines[1].strip()
        # Keep only tungsten elastic, tungsten capture (n,g), and the summed elemental W table
        if not (re.search(r'\(n,(?:elastic|g)\).*\[ W\d+ \] from \[ W\d+ \]',label)
                or label == '#  elemental recoil matrix of W'):
            continue
        # Extract the first 3 numeric columns (E_low_MeV, E_high_MeV, PKA_rate_per_atom_s) from each data row
        rows=[]
        for line in lines[4:]:
            fields=line.split()
            if len(fields) not in (8,9) or fields[0].startswith('#'):
                continue
            rows.append([float(x) for x in fields[:3]])
        # Convert the extracted rows into a NumPy 2D array
        array=np.array(rows)
        # Store elastic isotope spectra under keys "W180".."W186"
        if 'elastic' in label:
            blocks[re.search(r'\[ (W\d+) \]',label)[1]]=array
        # Store estimated capture spectra under keys "capture_W180".."capture_W186"
        elif 'estimated (n,g)' in label:
            blocks['capture_'+re.findall(r'\[ (W\d+) \]',label)[-1]]=array
        # Store the summed elemental W table under key "total"
        else:
            blocks['total']=array
    # Return the 616-group neutron flux array and the dictionary of recoil tables
    return np.array(groups),blocks


# Define a function to read the first 1,233 numbers from the public 616-group DEMO flux file
# (617 descending energy boundaries in eV + 616 corresponding group-integrated fluxes)
def read_flux_file(path):
    return np.array([float(x) for x in islice((line.strip() for line in path.open() if line.strip()),1233)])


# Define a function to independently fold one raw TENDL-2023 isotope recoil matrix (.asc) with the DEMO neutron flux
def fold_matrix(path, flux_file):
    # Read the 1,233 flux numbers
    numbers=read_flux_file(flux_file)
    # Reverse the descending boundaries and group fluxes into ascending energy order
    bins=np.c_[numbers[1:617][::-1],numbers[:616][::-1],numbers[617:][::-1]]
    # Convert incident neutron energy boundaries from eV to MeV
    bins[:,:2] *= 1e-6
    # Verify exact length and strictly increasing bin edges
    assert len(numbers)==1233 and np.all(bins[:,0]<bins[:,1])
    # Open the TENDL-2023 .asc recoil matrix file
    with path.open() as stream:
        # Skip the first header line
        next(stream)
        # Read the 1,026 TENDL energy grid boundaries (1,025 groups)
        boundary=[]
        while len(boundary)<1026:
            boundary.extend(map(float,next(stream).split()))
        edges=np.array(boundary)
        # Compute linear energy overlap between the 616 DEMO flux bins and the 1,025 TENDL incident bins
        lower=np.maximum(bins[:,None,0],edges[None,:-1])
        upper=np.minimum(bins[:,None,1],edges[None,1:])
        # Remap the 616-group DEMO flux onto the 1,025-group TENDL incident grid
        flux=(np.maximum(upper-lower,0)/(bins[:,None,1]-bins[:,None,0])).T@bins[:,2]
        # Dictionary to store folded recoil spectra for each direct W-producing reaction channel (MT number)
        channels={}
        mt=None
        current=None
        # Scan the rest of the .asc file for direct W-producing recoil matrices
        for line in stream:
            fields=line.split()
            # Header or separator line: check whether a new recoil matrix block starts here
            if len(fields)!=4 or not fields[0].isdigit():
                mt=None
                if len(fields)>=9 and fields[1:3]==['recoil','matrix']:
                    mt=int(fields[3])
                    # Keep elastic (MT 2), (n,2n)/(n,3n)/(n,4n) (MT 16,17,37), and discrete/continuum inelastic (MT 51-91)
                    if mt in (2,16,17,37) or 51<=mt<=91:
                        current=np.zeros(len(edges)-1)
                        channels[mt]=current
                    else:
                        mt=None
                continue
            # Data row inside a kept matrix: multiply cross section (barns) * incident flux * 1e-24 (cm^2/barn)
            if mt is not None:
                i,j=int(fields[0])-1,int(fields[1])-1
                current[j]+=float(fields[2])*flux[i]*1e-24
    # Return the TENDL bin edges and dictionary of folded W recoil channels
    return edges,channels


# Define a helper to match SPECTRA-PKA printed bin lower edges to the nearest TENDL matrix edge index
def map_bins(edges, expected):
    right=np.clip(np.searchsorted(edges,expected[:,0]),1,len(edges)-1)
    index=np.where(abs(edges[right]-expected[:,0])<abs(edges[right-1]-expected[:,0]),right,right-1)
    assert np.allclose(edges[index],expected[:,0],rtol=5e-7,atol=0)
    return index


# Main execution block when running this script from the command line
if __name__=='__main__':
    # Parse command-line file paths
    parser=argparse.ArgumentParser()
    parser.add_argument('corrected',type=Path)
    parser.add_argument('early',type=Path)
    parser.add_argument('flux',type=Path)
    parser.add_argument('--matrix-directory',type=Path)
    parser.add_argument('--destination',type=Path,required=True)
    args=parser.parse_args()

    # Load both the corrected (v2) and earlier rejected (v1) SPECTRA-PKA outputs
    flux,blocks=load_output(args.corrected)
    early_flux,early=load_output(args.early)
    # Verify that the flux has 616 groups and matches the reversed public DEMO flux file
    assert len(flux)==616
    raw=read_flux_file(args.flux)
    ascending=np.c_[raw[1:617][::-1],raw[:616][::-1],raw[617:][::-1]]
    assert np.allclose(ascending[:,:2]*1e-6,flux[:,:2],rtol=5e-5,atol=0)
    assert np.allclose(ascending[:,2],flux[:,2],rtol=5e-5,atol=0)
    print('first and corrected total',early['total'][:,2].sum(),blocks['total'][:,2].sum())

    # Define the 5 natural tungsten isotopes and their archived atomic fractions
    keys=['W180','W182','W183','W184','W186']
    abundance=[.0012,.265,.1431,.3064,.2843]
    # Use the elemental W energy grid as the master bin structure
    grid=blocks['total']
    # Align each isotope's elastic recoil table to the master grid and multiply by its natural abundance
    combined=[]
    for key,fraction in zip(keys,abundance):
        arr=blocks[key]
        j=np.searchsorted(grid[:,0],arr[:,0])
        assert np.allclose(grid[j,:2],arr[:,:2],atol=0,rtol=1e-7)
        rate=np.zeros(len(grid))
        rate[j]=fraction*arr[:,2]
        combined.append(rate)
    # Sum all 5 abundance-weighted elastic spectra to obtain natural-W elastic recoils
    elastic=np.sum(combined,axis=0)
    print('abundance-weighted elastic rate',elastic.sum(),'fraction',elastic.sum()/grid[:,2].sum())
    print('elastic excess from output rounding',np.maximum(elastic-grid[:,2],0).sum()/grid[:,2].sum())
    assert np.abs(np.maximum(elastic-grid[:,2],0)).sum()/grid[:,2].sum()<1e-3
    # Save the abundance-weighted elastic recoil spectrum to data/neutron_elastic.csv
    np.savetxt(args.destination,np.column_stack([grid[:,:2],elastic,*combined]),header='E_low_MeV,E_high_MeV,elastic_W_per_atom_s,W180,W182,W183,W184,W186',comments='',delimiter=',')

    # If the user also supplied the raw TENDL-2023 .asc matrix folder, run the independent fold verification
    if args.matrix_directory:
        summary=[]
        direct=np.zeros(len(grid))
        capture=np.zeros(len(grid))
        # Fold each isotope matrix, compare elastic against SPECTRA-PKA, and sum all direct W channels + archived capture
        for key,fraction in zip(keys,abundance):
            edges,channels=fold_matrix(args.matrix_directory/f'{key}s.asc',args.flux)
            expected=blocks[key]
            prediction=channels[2][map_bins(edges,expected)]
            indices=map_bins(edges,grid[1:])
            summed=np.sum(list(channels.values()),axis=0)
            direct[1:]+=fraction*summed[indices]
            gamma=blocks['capture_'+key]
            j=np.searchsorted(grid[:,0],gamma[:,0])
            assert np.allclose(grid[j,:2],gamma[:,:2],atol=0,rtol=5e-7)
            capture[j]+=fraction*gamma[:,2]
            residual=np.abs(prediction-expected[:,2]).sum()/expected[:,2].sum()
            summary.append([key,fraction,prediction.sum(),expected[:,2].sum(),residual,
                            sum(x.sum() for x in channels.values())*fraction])
        # Write per-isotope fold verification summary to data/neutron_independent_fold.csv
        np.savetxt(args.destination.with_name('neutron_independent_fold.csv'),summary,fmt='%s',
                   header='isotope,atomic_fraction,elastic_fold_per_isotope_atom_s,archived_elastic_per_isotope_atom_s,elastic_relative_L1,direct_W_recoil_fold_per_natural_W_atom_s',
                   comments='',delimiter=',')
        # Reassemble direct W channels + archived capture term and compare bin-by-bin with the archived elemental W total
        combined=direct+capture
        total=grid[:,2]
        print('Reassembled total and normalized L1 residual',combined.sum(),
              np.abs(combined-total).sum()/total.sum(),'capture',capture.sum(), 'direct',direct.sum())
        # Save bin-by-bin reassembly table to data/neutron_reference_reassembly.csv
        np.savetxt(args.destination.with_name('neutron_reference_reassembly.csv'),
                   np.c_[grid[:,:2],total,direct,capture,combined,combined-total],
                   header='E_low_MeV,E_high_MeV,archived_W,independent_direct_W,archived_capture_W,reassembled_W,residual_W',
                   comments='',delimiter=',')
        for row in summary:
            print(*row)
