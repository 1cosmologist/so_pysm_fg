"""
Script to generate PySM foreground simulations for SO channels.
Generates total foreground, dust-only, and synchrotron-only maps.
"""

import healpy as hp
import numpy as np
import pysm3
import pysm3.units as u
import os
import yaml
from pathlib import Path


def load_params(params):
    """
    Load parameters from a dictionary or YAML file path.
    
    Parameters
    ----------
    params : dict or str or Path
        Either a dictionary of parameters or a path to a YAML file
        
    Returns
    -------
    dict
        Dictionary of parameters
    """
    if params is None:
        return {}
    elif isinstance(params, dict):
        return params
    elif isinstance(params, (str, Path)):
        with open(params, 'r') as f:
            loaded = yaml.safe_load(f)
            return loaded if loaded is not None else {}
    else:
        raise ValueError(f"params must be a dict or path to YAML file, got {type(params)}")


def parse_instr_params(instr):
    """
    Parse instrument parameters from either nested or flat format.
    
    Parameters
    ----------
    instr : dict
        Instrument parameters dictionary
        
    Returns
    -------
    channel_names : list
        List of channel names
    instr_freqs : ndarray
        Array of frequencies in GHz
    instr_beams : ndarray
        Array of beam FWHMs in arcmin
    instr_nside : ndarray
        Array of HEALPix nside values
    """
    # Default values
    default_channels = ['LF021', 'LF039', 'MF093', 'MF145', 'HF225', 'HF280']
    default_freqs = [21., 39., 93., 145., 225., 280.]
    default_beams = [91., 63., 30., 17., 11., 9.]
    default_nsides = [512, 512, 512, 512, 512, 512]
    
    if not instr:
        # Use defaults
        return default_channels, np.array(default_freqs), np.array(default_beams), np.array(default_nsides)
    
    # Check if it's nested format (first value is a dict)
    first_value = next(iter(instr.values()), None)
    if isinstance(first_value, dict):
        # Nested format - extract from per-channel dictionaries
        channel_names = list(instr.keys())
        instr_freqs = np.array([instr[ch].get('central_freq_GHz', instr[ch].get('freq')) 
                                     for ch in channel_names])
        instr_beams = np.array([instr[ch].get('beam_fwhm_arcmin', instr[ch].get('beam')) 
                                     for ch in channel_names])
        instr_nside = np.array([instr[ch].get('nside', 512) 
                                     for ch in channel_names])
    else:
        # Flat format
        channel_names = instr.get('channel_names', default_channels)
        instr_freqs = np.array(instr.get('freqs', default_freqs))
        instr_beams = np.array(instr.get('beams', default_beams))
        instr_nside = np.array(instr.get('nsides', default_nsides))
    
    return channel_names, instr_freqs, instr_beams, instr_nside


def get_fg_label(fg_params_path):
    """
    Extract the first string from the foreground params filename.
    
    Parameters
    ----------
    fg_params_path : str or Path
        Path to the foreground parameters YAML file
        
    Returns
    -------
    str
        First part of the filename (e.g., 'medium' from 'medium_complexity.yaml')
    """
    filename = Path(fg_params_path).stem  # Get filename without extension
    return filename.split('_')[0]


def create_sky_model(preset_strings, nside):
    """
    Create a PySM Sky object with the given preset strings.
    
    Parameters
    ----------
    preset_strings : list
        List of PySM preset strings (e.g., ['d10', 's5', 'co3'])
    nside : int
        HEALPix nside parameter
        
    Returns
    -------
    pysm3.Sky
        PySM Sky object
    """
    sky = pysm3.Sky(nside=nside, preset_strings=preset_strings)
    return sky


def generate_fg_map(sky, freq, beam_fwhm):
    """
    Generate foreground Q and U maps for a given frequency channel.
    
    Parameters
    ----------
    sky : pysm3.Sky
        PySM Sky object
    freq : float
        Frequency in GHz
    beam_fwhm : float
        Gaussian beam FWHM in arcmin
        
    Returns
    -------
    fg_map : ndarray
        Foreground TQU map in uK_CMB units, shape (3, npix)
    """
    # Get emission at the specified frequency in uK_CMB
    fg_map = sky.get_emission(freq * u.GHz)
    fg_map = fg_map.to(u.uK_CMB, equivalencies=u.cmb_equivalencies(freq * u.GHz))
    
    # Convert to numpy array
    fg_map = fg_map.value
    
    # Smooth with beam
    if beam_fwhm > 0:
        datapath = os.environ.get('SKYTOOLS_DATA')
        fg_map = hp.smoothing(fg_map, fwhm=np.deg2rad(beam_fwhm / 60.), 
                              use_weights=True, datapath=datapath)
    
    return fg_map


def rotate_map_galactic_to_celestial(fg_map):
    """
    Rotate map from galactic to celestial (equatorial) coordinates.
    
    Parameters
    ----------
    fg_map : ndarray
        Input map in galactic coordinates, shape (3, npix) or (npix,)
        
    Returns
    -------
    rotated_map : ndarray
        Map rotated to celestial coordinates
    """
    # Create rotator from galactic to celestial coordinates
    rotator = hp.Rotator(coord=['G', 'C'])
    
    # Rotate the map using alm-based rotation
    datapath = os.environ.get('SKYTOOLS_DATA')
    rotated_map = rotator.rotate_map_alms(fg_map, use_pixel_weights=True, datapath=datapath)
    
    return rotated_map


def save_fg_map(fg_map, output_dir, fg_label, ch_name, freq, beam, nside, component=None):
    """
    Save foreground map to FITS file.
    
    Parameters
    ----------
    fg_map : ndarray
        Foreground TQU map, shape (3, npix)
    output_dir : str or Path
        Output directory
    fg_label : str
        Foreground label for filename
    ch_name : str
        Channel name
    freq : float
        Frequency in GHz
    beam : float
        Beam FWHM in arcmin
    nside : int
        HEALPix nside
    component : str, optional
        Component name ('dust', 'sync', or None for total)
    """
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Create filename
    if component:
        filename = f"sobs_{fg_label}_{component}_{ch_name}_nside{nside:04d}.fits"
    else:
        filename = f"sobs_{fg_label}_{ch_name}_nside{nside:04d}.fits"
    
    filepath = output_path / filename
    
    # Create header with metadata
    header = [
        ('UNITS', 'uK_CMB', 'Map units'),
        ('CHANNEL', ch_name, 'Channel name'),
        ('FREQ', freq, 'Frequency in GHz'),
        ('BEAM', beam, 'Beam FWHM in arcmin'),
        ('COORD', 'C', 'Coordinate system (Celestial)'),
        ('PYSM', pysm3.__version__, 'PySM version'),
    ]
    if component:
        header.append(('COMP', component, 'Foreground component'))
    
    hp.write_map(filepath, fg_map, overwrite=True, dtype=np.float32, 
                extra_header=header)
    
    return filepath


def main(fg_params_path, instr_params_path, output_dir):
    """
    Main function to generate PySM foreground maps.
    
    Parameters
    ----------
    fg_params_path : str or Path
        Path to foreground parameters YAML file
    instr_params_path : str or Path
        Path to instrument parameters YAML file
    output_dir : str or Path
        Output directory for maps
    """
    # Load parameters
    fg_params = load_params(fg_params_path)
    instr_params = load_params(instr_params_path)
    
    # Parse instrument parameters
    channel_names, instr_freqs, instr_beams, instr_nside = parse_instr_params(instr_params)
    
    # Get foreground label from first preset string
    fg_label = get_fg_label(fg_params_path)
    
    # Get all preset strings for total foreground
    all_presets = list(fg_params.values())
    
    # Get dust and synchrotron presets
    dust_preset = fg_params.get('dust', 'd10')
    sync_preset = fg_params.get('synchrotron', 's5')
    
    print(f"Generating PySM foreground simulations...")
    print(f"Output directory: {Path(output_dir).absolute()}")
    print(f"Foreground label: {fg_label}")
    print(f"All preset strings: {all_presets}")
    print(f"Dust preset: {dust_preset}")
    print(f"Synchrotron preset: {sync_preset}")
    print(f"Channels: {channel_names}")
    print(f"Frequencies: {instr_freqs} GHz")
    print(f"Nsides: {instr_nside}")
    print("-" * 60)
    
    # Get maximum nside for sky models
    max_nside = int(instr_nside.max())
    
    # Create sky models at max nside
    print("Creating sky models...")
    sky_total = create_sky_model(all_presets, max_nside)
    sky_dust = create_sky_model([dust_preset], max_nside)
    sky_sync = create_sky_model([sync_preset], max_nside)
    
    # Create rotator for galactic to celestial coordinate transformation
    print("Setting up coordinate rotation (Galactic -> Celestial)...")
    
    # Generate maps for each frequency channel
    n_channels = len(channel_names)
    for i, (ch_name, freq, beam, nside) in enumerate(zip(channel_names, instr_freqs, 
                                                          instr_beams, instr_nside)):
        print(f"Processing channel {i+1}/{n_channels}: {ch_name} ({freq} GHz)...")
        
        # Generate total foreground map
        print(f"  Generating total foreground...")
        fg_total = generate_fg_map(sky_total, freq, beam)
        fg_total_rot = rotate_map_galactic_to_celestial(fg_total)
        save_fg_map(fg_total_rot, output_dir, fg_label, ch_name, freq, beam, nside)
        
        # Generate dust-only map
        print(f"  Generating dust foreground...")
        fg_dust = generate_fg_map(sky_dust, freq, beam)
        fg_dust_rot = rotate_map_galactic_to_celestial(fg_dust)
        save_fg_map(fg_dust_rot, output_dir, fg_label, ch_name, freq, beam, nside, component='dust')
        
        # Generate synchrotron-only map
        print(f"  Generating synchrotron foreground...")
        fg_sync = generate_fg_map(sky_sync, freq, beam)
        fg_sync_rot = rotate_map_galactic_to_celestial(fg_sync)
        save_fg_map(fg_sync_rot, output_dir, fg_label, ch_name, freq, beam, nside, component='sync')
    
    print("-" * 60)
    print(f"Completed foreground map generation!")
    print(f"Total maps generated: {n_channels * 3} (total + dust + sync for each channel)")


if __name__ == "__main__":    
    fg_params_path    = f"../resources/medium_complexity.yaml"
    instr_params_path = f"../resources/instr_params_baselineEHF_pessimistic.yaml"
    output_dir        = f"../output/pysm_fg"
    
    main(fg_params_path, instr_params_path, output_dir)
