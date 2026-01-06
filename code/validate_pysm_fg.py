"""
Validation script to test PySM foreground output maps.
Creates mollview figures and power spectrum plots.
"""

import healpy as hp
import numpy as np
import matplotlib.pyplot as plt
import os
import yaml
from pathlib import Path
from glob import glob


def load_params(params):
    """Load parameters from a YAML file path."""
    if isinstance(params, (str, Path)):
        with open(params, 'r') as f:
            loaded = yaml.safe_load(f)
            return loaded if loaded is not None else {}
    return {}


def parse_instr_params(instr):
    """Parse instrument parameters from nested format."""
    if not instr:
        return [], np.array([]), np.array([]), np.array([])
    
    first_value = next(iter(instr.values()), None)
    if isinstance(first_value, dict):
        channel_names = list(instr.keys())
        instr_freqs = np.array([instr[ch].get('central_freq_GHz', instr[ch].get('freq')) 
                                for ch in channel_names])
        instr_beams = np.array([instr[ch].get('beam_fwhm_arcmin', instr[ch].get('beam')) 
                                for ch in channel_names])
        instr_nside = np.array([instr[ch].get('nside', 512) 
                                for ch in channel_names])
    else:
        channel_names = instr.get('channel_names', [])
        instr_freqs = np.array(instr.get('freqs', []))
        instr_beams = np.array(instr.get('beams', []))
        instr_nside = np.array(instr.get('nsides', []))
    
    return channel_names, instr_freqs, instr_beams, instr_nside


def get_fg_label(fg_params_path):
    """Extract the first string from the foreground params filename."""
    filename = Path(fg_params_path).stem
    return filename.split('_')[0]


def make_mollview_figures(map_file, output_dir, ch_name, component=None):
    """
    Create mollview figures for I, Q, U maps as 3 subplots.
    
    Parameters
    ----------
    map_file : str or Path
        Path to the FITS map file
    output_dir : str or Path
        Output directory for figures
    ch_name : str
        Channel name
    component : str, optional
        Component name ('dust', 'sync', or None for total)
    """
    # Read the map
    fg_map = hp.read_map(map_file, field=[0, 1, 2])
    
    # Create output directory
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Stokes labels
    stokes = ['I', 'Q', 'U']
    
    # Component label for filename
    comp_str = f"_{component}" if component else ""
    
    # Create figure with 3 subplots
    fig = plt.figure(figsize=(18, 5))
    
    for i, s in enumerate(stokes):
        hp.mollview(fg_map[i], title=f"{ch_name}{comp_str} {s}", 
                    cmap='coolwarm', norm='hist', sub=(1, 3, i+1), fig=fig.number)
        hp.graticule(lw=0.2, ls='--', c='w')
    
    plt.tight_layout()
    filename = f"mollview_{ch_name}{comp_str}_IQU.png"
    filepath = output_path / filename
    plt.savefig(filepath, dpi=150, bbox_inches='tight')
    plt.close(fig)
    
    print(f"  Saved mollview figure for {ch_name}{comp_str}")


def compute_debeamed_spectra(map_file, beam_fwhm, lmax=None):
    """
    Compute debeamed EE and BB power spectra from a polarization map.
    
    Parameters
    ----------
    map_file : str or Path
        Path to the FITS map file
    beam_fwhm : float
        Beam FWHM in arcmin
    lmax : int, optional
        Maximum multipole
        
    Returns
    -------
    ells : ndarray
        Multipole values
    cl_ee : ndarray
        Debeamed EE power spectrum
    cl_bb : ndarray
        Debeamed BB power spectrum
    """
    # Read the map
    fg_map = hp.read_map(map_file, field=[0, 1, 2])
    nside = hp.get_nside(fg_map)
    
    if lmax is None:
        lmax = 2 * nside
    
    # Compute power spectra (returns TT, EE, BB, TE, EB, TB)
    cls = hp.anafast(fg_map, lmax=lmax)
    cl_ee = cls[1]  # EE
    cl_bb = cls[2]  # BB
    
    # Compute beam window function
    bl = hp.gauss_beam(np.deg2rad(beam_fwhm / 60.), lmax=lmax, pol=True)
    bl_E = bl[:, 1]  # E-mode beam
    bl_B = bl[:, 2]  # B-mode beam
    
    # Debeam the spectra (avoid division by zero)
    bl_E_sq = bl_E ** 2
    bl_B_sq = bl_B ** 2
    
    # Set minimum value to avoid numerical issues
    bl_E_sq[bl_E_sq < 1e-30] = 1e-30
    bl_B_sq[bl_B_sq < 1e-30] = 1e-30
    
    cl_ee_debeamed = cl_ee / bl_E_sq
    cl_bb_debeamed = cl_bb / bl_B_sq
    
    ells = np.arange(len(cl_ee))
    
    return ells, cl_ee_debeamed, cl_bb_debeamed


def plot_spectra(spectra_dict, output_dir, component, spec_type):
    """
    Plot power spectra for all frequencies on the same plot.
    
    Parameters
    ----------
    spectra_dict : dict
        Dictionary with channel names as keys and (ells, cl) tuples as values
    output_dir : str or Path
        Output directory for figures
    component : str
        Component name ('total', 'dust', 'sync')
    spec_type : str
        Spectrum type ('EE' or 'BB')
    """
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    fig, ax = plt.subplots(figsize=(10, 7))
    
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(spectra_dict)))
    
    for (ch_name, (ells, cl)), color in zip(spectra_dict.items(), colors):
        # Compute D_ell = ell*(ell+1)*C_ell / (2*pi)
        dell_factor = ells * (ells + 1) / (2 * np.pi)
        dell = dell_factor * cl
        
        # Plot only 2 <= ell <= 300
        mask = (ells >= 2) & (ells <= 300)
        ax.loglog(ells[mask], dell[mask], label=ch_name, color=color, lw=1.5)
    
    ax.set_xlabel(r'$\ell$', fontsize=14)
    ax.set_ylabel(r'$D_\ell^{' + spec_type + r'}$ [$\mu K^2$]', fontsize=14)
    ax.set_title(f'{component.capitalize()} Foreground {spec_type} Power Spectrum (Debeamed)', fontsize=14)
    ax.legend(loc='best', fontsize=10, ncol=2)
    ax.set_xlim([2, 300])
    
    filename = f"spectra_{component}_{spec_type}.png"
    filepath = output_path / filename
    plt.savefig(filepath, dpi=150, bbox_inches='tight')
    plt.close(fig)
    
    print(f"  Saved {spec_type} spectrum plot for {component}")


def main(fg_params_path, instr_params_path, input_dir, output_dir):
    """
    Main function to validate PySM foreground maps.
    
    Parameters
    ----------
    fg_params_path : str or Path
        Path to foreground parameters YAML file
    instr_params_path : str or Path
        Path to instrument parameters YAML file
    input_dir : str or Path
        Directory containing the input maps
    output_dir : str or Path
        Output directory for validation products
    """
    # Load parameters
    instr_params = load_params(instr_params_path)
    
    # Parse instrument parameters
    channel_names, instr_freqs, instr_beams, instr_nside = parse_instr_params(instr_params)
    
    # Get foreground label
    fg_label = get_fg_label(fg_params_path)
    
    # Create validation output directory
    validation_dir = Path(output_dir) / "validation"
    validation_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"Validating PySM foreground maps...")
    print(f"Input directory: {Path(input_dir).absolute()}")
    print(f"Validation output: {validation_dir.absolute()}")
    print(f"Foreground label: {fg_label}")
    print(f"Channels: {channel_names}")
    print("-" * 60)
    
    # Components to process
    components = [None, 'dust', 'sync']  # None = total
    component_labels = ['total', 'dust', 'sync']
    
    # Store spectra for plotting
    spectra_ee = {label: {} for label in component_labels}
    spectra_bb = {label: {} for label in component_labels}
    
    # Process each channel
    for ch_name, freq, beam, nside in zip(channel_names, instr_freqs, instr_beams, instr_nside):
        print(f"\nProcessing channel: {ch_name} ({freq} GHz)...")
        
        for comp, comp_label in zip(components, component_labels):
            # Construct filename
            if comp:
                filename = f"sobs_{fg_label}_{comp}_{ch_name}_nside{int(nside):04d}.fits"
            else:
                filename = f"sobs_{fg_label}_{ch_name}_nside{int(nside):04d}.fits"
            
            map_file = Path(input_dir) / filename
            
            if not map_file.exists():
                print(f"  Warning: {filename} not found, skipping...")
                continue
            
            # Create mollview figures
            print(f"  Creating mollview figures for {comp_label}...")
            make_mollview_figures(map_file, validation_dir / "mollview", ch_name, comp)
            
            # Compute debeamed spectra
            print(f"  Computing power spectra for {comp_label}...")
            ells, cl_ee, cl_bb = compute_debeamed_spectra(map_file, beam)
            
            # Store for combined plot
            spectra_ee[comp_label][ch_name] = (ells, cl_ee)
            spectra_bb[comp_label][ch_name] = (ells, cl_bb)
    
    # Create combined spectrum plots
    print("\n" + "-" * 60)
    print("Creating combined power spectrum plots...")
    
    spectra_dir = validation_dir / "spectra"
    
    for comp_label in component_labels:
        if spectra_ee[comp_label]:
            plot_spectra(spectra_ee[comp_label], spectra_dir, comp_label, 'EE')
            plot_spectra(spectra_bb[comp_label], spectra_dir, comp_label, 'BB')
    
    print("-" * 60)
    print(f"Validation complete!")
    print(f"Mollview figures saved to: {validation_dir / 'mollview'}")
    print(f"Spectrum plots saved to: {spectra_dir}")


if __name__ == "__main__":
    fg_params_path    = f"../resources/medium_complexity.yaml"
    instr_params_path = f"../resources/instr_params_baselineEHF_pessimistic.yaml"
    input_dir         = f"../output/pysm_fg"
    output_dir        = f"../output/pysm_fg"
    
    main(fg_params_path, instr_params_path, input_dir, output_dir)
