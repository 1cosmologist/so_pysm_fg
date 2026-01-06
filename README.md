# SO PySM Foreground Simulations

This repository generates polarized foreground simulations for Simons Observatory (SO) frequency channels using [PySM3](https://pysm3.readthedocs.io/).

## Project Structure

```
so_pysm_fg/
├── code/
│   ├── generate_pysm_fg.py    # Main simulation script
│   └── validate_pysm_fg.py    # Validation and plotting script
├── resources/
│   ├── medium_complexity.yaml                      # PySM preset strings
│   └── instr_params_baselineEHF_pessimistic.yaml   # SO instrument parameters
├── output/
│   └── pysm_fg/
│       ├── sobs_medium_*.fits        # Output FITS maps
│       └── validation/
│           ├── mollview/             # Map visualization figures
│           └── spectra/              # Power spectrum plots
└── README.md
```

## Simulation Script

### `generate_pysm_fg.py`

Generates full-sky foreground maps for SO channels including:

- **Total foreground**: All components (dust, synchrotron, CO, AME, free-free)
- **Dust-only**: Thermal dust emission
- **Synchrotron-only**: Synchrotron emission

#### Features

- Reads PySM preset strings from YAML configuration
- Supports nested instrument parameter format (per-channel dictionaries)
- Generates TQU maps in **μK_CMB** units
- Applies Gaussian beam smoothing at each channel's resolution
- Rotates maps from **Galactic to Celestial (Equatorial)** coordinates using `healpy.Rotator.rotate_map_alms`
- Saves maps as FITS files with metadata headers

#### Usage

```bash
cd code
python generate_pysm_fg.py
```

Or import and call with custom paths:

```python
from generate_pysm_fg import main

main(
    fg_params_path="../resources/medium_complexity.yaml",
    instr_params_path="../resources/instr_params_baselineEHF_pessimistic.yaml",
    output_dir="../output/pysm_fg"
)
```

#### Configuration Files

**Foreground Model (`medium_complexity.yaml`):**
```yaml
dust: 'd10'
synchrotron: 's5'
co: 'co3'
ame: 'a1'
freefree: 'f1'
```

**Instrument Parameters (`instr_params_baselineEHF_pessimistic.yaml`):**
```yaml
LF027:
  central_freq_GHz: 27.
  beam_fwhm_arcmin: 91.
  nside: 512
# ... additional channels
```

#### Output Files

Maps are saved with the naming convention:
```
sobs_{fg_label}_{ch_name}_nside{nside}.fits           # Total foreground
sobs_{fg_label}_dust_{ch_name}_nside{nside}.fits      # Dust only
sobs_{fg_label}_sync_{ch_name}_nside{nside}.fits      # Synchrotron only
```

FITS headers include: `UNITS`, `CHANNEL`, `FREQ`, `BEAM`, `COORD`, `PYSM` (version), and `COMP` (component).

---

## Validation Script

### `validate_pysm_fg.py`

Validates the output maps by creating visualizations and computing power spectra.

#### Features

- **Mollview Figures**: I, Q, U maps displayed as 3-panel figures with histogram normalization
- **Power Spectra**: Debeamed EE and BB spectra for all channels

#### Usage

```bash
cd code
python validate_pysm_fg.py
```

---

## Validation Results

### Map Visualizations

The mollview figures show the I (temperature), Q, and U (polarization) Stokes parameters for each channel and component. Maps use a `coolwarm` colormap with histogram normalization to enhance dynamic range visualization.

#### Total Foreground Maps

| Channel | Mollview (I, Q, U) |
|---------|-------------------|
| LF027 (27 GHz) | ![LF027 Total](output/pysm_fg/validation/mollview/mollview_LF027_IQU.png) |
| LF039 (39 GHz) | ![LF039 Total](output/pysm_fg/validation/mollview/mollview_LF039_IQU.png) |
| MF093 (93 GHz) | ![MF093 Total](output/pysm_fg/validation/mollview/mollview_MF093_IQU.png) |
| MF145 (145 GHz) | ![MF145 Total](output/pysm_fg/validation/mollview/mollview_MF145_IQU.png) |
| HF225 (225 GHz) | ![HF225 Total](output/pysm_fg/validation/mollview/mollview_HF225_IQU.png) |
| HF280 (280 GHz) | ![HF280 Total](output/pysm_fg/validation/mollview/mollview_HF280_IQU.png) |
| HF346 (346 GHz) | ![HF346 Total](output/pysm_fg/validation/mollview/mollview_HF346_IQU.png) |

#### Dust Maps

| Channel | Mollview (I, Q, U) |
|---------|-------------------|
| LF027 (27 GHz) | ![LF027 Dust](output/pysm_fg/validation/mollview/mollview_LF027_dust_IQU.png) |
| MF145 (145 GHz) | ![MF145 Dust](output/pysm_fg/validation/mollview/mollview_MF145_dust_IQU.png) |
| HF280 (280 GHz) | ![HF280 Dust](output/pysm_fg/validation/mollview/mollview_HF280_dust_IQU.png) |

#### Synchrotron Maps

| Channel | Mollview (I, Q, U) |
|---------|-------------------|
| LF027 (27 GHz) | ![LF027 Sync](output/pysm_fg/validation/mollview/mollview_LF027_sync_IQU.png) |
| MF145 (145 GHz) | ![MF145 Sync](output/pysm_fg/validation/mollview/mollview_MF145_sync_IQU.png) |
| HF280 (280 GHz) | ![HF280 Sync](output/pysm_fg/validation/mollview/mollview_HF280_sync_IQU.png) |

---

### Power Spectra

Power spectra are computed using `healpy.anafast` and debeamed using the Gaussian beam window function for each channel. Spectra are plotted as $D_\ell = \ell(\ell+1)C_\ell / 2\pi$ in units of $\mu K^2$.

#### Total Foreground Spectra

| EE Power Spectrum | BB Power Spectrum |
|-------------------|-------------------|
| ![Total EE](output/pysm_fg/validation/spectra/spectra_total_EE.png) | ![Total BB](output/pysm_fg/validation/spectra/spectra_total_BB.png) |

#### Dust Spectra

| EE Power Spectrum | BB Power Spectrum |
|-------------------|-------------------|
| ![Dust EE](output/pysm_fg/validation/spectra/spectra_dust_EE.png) | ![Dust BB](output/pysm_fg/validation/spectra/spectra_dust_BB.png) |

#### Synchrotron Spectra

| EE Power Spectrum | BB Power Spectrum |
|-------------------|-------------------|
| ![Sync EE](output/pysm_fg/validation/spectra/spectra_sync_EE.png) | ![Sync BB](output/pysm_fg/validation/spectra/spectra_sync_BB.png) |

---

## Dependencies

- `numpy`
- `healpy`
- `pysm3`
- `matplotlib`
- `pyyaml`

## Environment Variables

- `SKYTOOLS_DATA`: Path to HEALPix pixel weights for accurate spherical harmonic transforms

## Notes

- Maps are generated at nside=512 by default (configurable per channel)
- Coordinate system: Output maps are in **Celestial (Equatorial)** coordinates
- All maps include full TQU (temperature and polarization) information
