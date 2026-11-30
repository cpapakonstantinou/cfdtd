# Viewing the Outputs

Every structured output (DFT planes and volumes, time frames, material masks, custom
monitor boxes, near-to-far faces, temperature) is an HDF5 file. Next to each
`<name>.h5` the solver writes `<name>.xmf`, an XDMF description of the same data, so
the file opens directly in ParaView or VisIt. Turn this off with

```ini
[output]
xdmf = false
```

## The output tree

| Directory | Content |
|---|---|
| `reports/` | text tables, see [Reports](#reports), and `run.log` |
| `fields/` | frequency-domain data: DFT planes, boxes and volumes, the near-to-far faces |
| `frames/` | time-domain data: movie frames `Efield_<plane>_<number>.h5` (the number last, so ParaView loads them as a series) and the probe traces |
| `materials/` | the material index maps (`MaterialIndex_*`), the geometry report |
| `state/` | application state dumps (temperatures; the restart file later) |

A directory the run does not write to is not kept. `resolved_config.ini` is in the root.

## Reports

Every text report starts with two comment lines, the program and configuration file, then the
column names; `resolved_config.ini` holds every setting of the run.

```
# 3D-FDTD 9e76cd2 run.ini
# lambda_nm	q_sca	q_abs	q_ext
7.850000e+02	...
```

`numpy.loadtxt(path)` and gnuplot skip them; with pandas,
`pandas.read_csv(path, comment="#", sep=r"\s+", header=None)`, or with the names,
`pandas.read_csv(path, sep="\t", skiprows=1).rename(columns=lambda c: c.lstrip("# "))`.

Column names are snake_case with the unit last: `lambda_nm`, `e_peak_v_m`, `input_fluence_j_m2`.

| File | Content |
|---|---|
| `cross_sections.txt` | scattering, absorption and extinction efficiencies per wavelength |
| `cross_sections_harmonic.txt` | the same at the harmonic, hydrodynamic runs |
| `cross_sections_sigma.txt` | with the absorption from sigma \|E\|^2, `[output] sigma_absorption` |
| `art_tfsf_<n>.txt` | T, R, A from the flux boxes at step n; `art_tfsf_harmonic_<n>.txt`, `art_tfsf_sigma.txt` |
| `art_<n>.txt`, `art_sigma.txt` | T, R, A from the planes of periodic runs |
| `harmonic_efficiency.txt` | harmonic conversion efficiency from the flux boxes; `harmonic_efficiency_art.txt` from the ART-TFSF estimate, `harmonic_efficiency_periodic.txt` from the planes |
| `multipoles_<method>.txt` | multipole moments, `exact` or `lwa`; `multipoles_<method>_full_current.txt` at the harmonic |
| `multipoles_<method>_cross_sections.txt` | the cross section of each multipole |
| `source_signal.txt` | the source signal and its carrier, one row per step from the DFT start |
| `source_spectrum.txt` | the source spectrum the DFTs are normalised by |
| `far_field_forward.txt`, `far_field_backward.txt`, `near_field.txt` | Ex and Ez, amplitude and phase, at one point |
| `aux_grid_ex.txt` ... `aux_grid_hz.txt` | the fields of the 1D auxiliary grid, one row per frame, one column per cell along y |
| `run.log` | the end of the run, with the elapsed time |

The probe traces are `frames/probe_<x>_<y>_<z>.txt`, one row per step, the tracker spectra
`frames/tracker_<n>.txt`, with the same comment lines.

## Console output

Every line the commands and the solver print starts with a key. A table is one key: its first
line holds the comma-separated column names, the next lines the rows, so

```sh
grep '^qcoeff:' run.out | cut -d' ' -f2- > cross_sections.csv
```

gives a CSV file with a header. Messages are `key: text`, warnings `warning: text`, errors go to
stderr as `error: text`. A line from a rank other than 0 has the rank after the key, `key[3]: text`.

| Key | Table or message |
|---|---|
| `start` | version, command, configuration, output directory and rank layout |
| `domain`, `subdomain`, `planes`, `flux_y` | cells of the domain and of every rank, plot planes, flux-box planes |
| `n_avg`, `nonlinear` | refractive index of every material over the spectrum; the χ of every nonlinear slot |
| `grid`, `time`, `resolution`, `layout`, `peak`, `memory`, `bytes`, `census` | the geometry report, also in `materials/geometry_report.txt` |
| `trace` | the fields at the plot-plane crossing every `[run] trace_interval` steps |
| `qcoeff`, `qcoeff_nl`, `q_area`, `q_norm`, `faces`, `art_area` | the cross sections and their normalisation areas |
| `arrays` | the peak array memory of the run |
| `run`, `setup`, `sources`, `monitors`, `state` | messages |


## Layout of the HDF5 files

| Dataset | Content |
|---|---|
| `x`, `y`, `z` | real field components (time frames, masks) |
| `x_re`, `x_im`, ... | real and imaginary part of a complex component (DFT outputs) |
| `Ex_re`, `Hy_im`, ... | the tangential fields on a near-to-far face |

Arrays are stored with x varying fastest: a volume is `[z][y][x]`, an `XY` plane `[y][x]`, an
`XZ` plane `[z][x]`, a `YZ` plane `[z][y]`. A plane therefore shows the right way round as an
image, its first axis across and its second up.

File attributes: `domain_size`, the physical domain in cells, `[nx, ny, nz]`; `plane`, `XY`, `XZ`
or `YZ`, or `face`, `x`, `y` or `z`; `position`, the cell of a plane along its normal; and on the
frequency-domain fields the attributes of the next section. In Python:

```python
import h5py, matplotlib.pyplot as plt
with h5py.File("fields/E_500nm_XZ.h5") as f:
    ex = f["x_re"][()] + 1j * f["x_im"][()]   # indexed [z][x]
plt.imshow(abs(ex), origin="lower")           # x across, z up
```

`numpy.transpose(a)` gives the solver order, `[x][y][z]` or `[x][z]`.

## Frequency-domain fields: what the values are

Every frequency-domain field, the plane and volume maps, the custom DFT boxes, the near-to-far
faces, the tracker spectra and the near- and far-field point files, holds the DFT of the field
divided by the DFT of the incident field, E_inc, so its values have no unit and read against the
incident field. Each frequency is k times a pump point ω_j of `[spectrum]`: k = 1 in the pump band,
the harmonic order in the harmonic band, twice that in the hydrodynamic `E_nonlinear_` and
`H_nonlinear_` maps.

| Frequency | Value | Reads as |
|---|---|---|
| pump band, k = 1 | E(ω_j) / E_inc(ω_j) | the field over the incident field at the same frequency, 1 being the incident field |
| harmonic, k > 1 | E(kω_j) / (\|E_inc\|_peak e^{i k arg E_inc(ω_j)}) | a fraction of the peak incident spectral amplitude of the pump band |

- A harmonic is not the response to one pump frequency, so the whole harmonic band takes one
  amplitude, the largest of the pump points: the band keeps the spectral shape of the harmonic.
- The phase k arg E_inc(ω_j) is the one a harmonic inherits from where the pulse sits on the run's
  clock, the delay of the pulse; the pump band loses the same delay to E_inc(ω_j). Phases within a
  map, between cells and components, are unchanged.
- A linear run may have a harmonic band too: its harmonic maps are then the pump's own content at
  kω, on the same scale as a harmonic, the floor a harmonic of the same pulse must rise above.
- With `[output] phase_normalize = false` only amplitudes are divided.

H divides by the same E_inc, so H maps are in A/m per V/m. Each HDF5 file says which it holds:

| Attribute | |
|---|---|
| `wavelength` | of the field [m] |
| `normalization` | `incident_field` or `pump_field` |
| `harmonic_order` | k |
| `reference_wavelength` | of the pump point whose \|E_inc\| divides [m] |
| `reference_amplitude_v_s_m` | that \|E_inc\| [V s/m] |
| `reference_phase_rad` | the phase taken off |
| `dt_s` | the time step [s] |
| `description` | one line, also in the comment of the `.xmf` file |

The spectral amplitude in V s/m, the DFT times dt, and the raw DFT sum of the solver, are

```python
with h5py.File("fields/E_420nm_XY.h5") as f:
    ez = f["z_re"][()] + 1j * f["z_im"][()]
    a = f.attrs["reference_amplitude_v_s_m"] * np.exp(1j * f.attrs["reference_phase_rad"])
    ez_si = ez * a                     # V s/m
    ez_raw = ez_si / f.attrs["dt_s"]   # the solver's sum over the steps of E exp(i w t)
```

The text files carry the same values: the tracker
spectra end with the columns `order`, `reference_amplitude_v_s_m` and `reference_phase_rad`, and
`near_field.txt` and `far_field_*.txt` give magnitudes and phases of these values.

The multipole moments, `multipoles_*.txt`, are integrals of the same normalised field and take the
same scale: per unit E_inc(ω_j) on the pump band, per unit peak incident spectral amplitude on the
harmonic band. Their cross sections, `multipoles_*_cross_sections.txt`, are then m² on both bands:

- pump band: the scattering cross section of each multipole, Alaee et al. 2018, Eq. 1;
- harmonic band: the harmonic energy radiated per unit frequency over the incident spectral fluence
  at the peak pump point. The radiated harmonic energy is
  W = 2 n / η₀ · A² · Σ_m C(Ω_m) w_m, with A the `reference_amplitude_v_s_m` of a harmonic field
  file, or `dft_abs` · dt of the strongest pump row of `source_spectrum.txt`, n the index of the
  first medium and w_m the band weights in Hz; for the full current it matches
  `scattered_energy_j` of `harmonic_efficiency.txt` to the multipole truncation.

The fractions `f_pd`, `f_md`, `f_pq`, `f_mq` do not depend on the scale. The moments integrate over
the structure's materials, the `[geometry] material`, the shell and the anapole's gap fill, in every
run; `_full_current` adds the nonlinear polarisation and exists in nonlinear runs only, a linear run
having none.

The time-domain frames are not normalised: they are the fields in V/m at the time of the frame.

## ParaView

Open the `.xmf` file (reader: *XDMF Reader*) and press *Apply*; every dataset is a point
array of a uniform grid with the cell size of the run. Combine the real and imaginary
parts with the *Calculator* filter, for example `sqrt(x_re^2 + x_im^2)` for |E_x|.

ParaView's X, Y and Z are the solver's x, y and z, with the run's cell size along each. A
plane is a grid one point thick at its `position` along its normal, so the `XY`, `XZ` and `YZ`
files of a run open together where they cut the domain, and over the volume outputs. The faces
of the near-to-far box sit at 0 along their normal.

## Movies without a display

`tools/frames_movie.py RUN_DIR` renders the frames of one plane as an MP4 on the machine that ran
the job: Python with `numpy`, `h5py` and `matplotlib`, and `ffmpeg` on the PATH or from the
`imageio-ffmpeg` package; without either it writes PNG frames. The time of each frame comes from
`resolved_config.ini`, the structure outline from `materials/`. `-q` picks a component or |E|,
`-f` a range of frame numbers, `-c` a window of cells, `--band 3 -w <pump wavelength>` the third
harmonic alone, over whole pulses. Frames are read one at a time, so memory does not grow with the
run; `--band` holds the selected frames, about 15 bytes a cell and frame, so crop with `-c`. `-h`
lists the options.
