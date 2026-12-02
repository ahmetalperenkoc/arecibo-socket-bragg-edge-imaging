# Bragg-edge imaging analysis of the Arecibo Telescope cable sockets

This repository contains the MATLAB pipeline and analysis inputs (fixed
wavelength windows, masks, wire-axis annotations and the Zn cross section) for
the Bragg-edge imaging (BEI) analysis of the recovered Arecibo Telescope socket
sections M8N and B12W. The pipeline reproduces the BEI maps and
alignment-angle distributions in Fig. 2, C to E, and fig. S1 of the
accompanying paper. It starts from the public normalized TIFF stacks on ONCat
and reads no precomputed maps or histograms.

The neutron diffraction analysis of the same specimens is in the companion
repository
[arecibo-socket-neutron-diffraction](https://github.com/ahmetalperenkoc/arecibo-socket-neutron-diffraction).

## Data

The input data are the normalized BEI transmission stacks on ORNL ONCat:

- **Bragg edge imaging (BEI) of B12W and M8N socket sections of the Arecibo
  telescope**: [10.14461/oncat.data/3422267](https://doi.org/10.14461/oncat.data/3422267)

The neutron computed tomography and radiography of the same sections are also
public but are not used by this pipeline:

- **Neutron computed tomography of B12W and M8N socket sections of the Arecibo
  telescope**: [10.14461/oncat.data/3422268](https://doi.org/10.14461/oncat.data/3422268)
- **Neutron radiographs of B12W and M8N socket sections of the Arecibo
  telescope**: [10.14461/oncat.data/3422269](https://doi.org/10.14461/oncat.data/3422269)

The BEI download is a zip file of about 8 GB (9.2 GB extracted). It contains six
run folders, `normalized_sample_Run_<run>_obs_<open beam run>`, each with 1469
normalized TIFF frames (512 x 512 pixels) and `stack/x_axis.txt`, which gives
the wavelength of each frame. The zip file nests these folders several levels
deep (`<download id>/SNS/SNAP/IPTS-28316/shared/normalized-apr-2026/`); the
pipeline finds them at any depth, so the zip file can be extracted as it is.

## Requirements

- MATLAB R2022a or newer (tested with R2025b)
- Image Processing Toolbox
- about 3 GB of free memory while each run is processed, and about 10 GB of
  disk space for the extracted data

## Run

1. Download the BEI dataset from ONCat
   ([10.14461/oncat.data/3422267](https://doi.org/10.14461/oncat.data/3422267)).
2. Extract the zip file into a folder named `data` in this repository:

   ```text
   arecibo-socket-bragg-edge-imaging/
   |-- data/
   |   `-- <download id>/SNS/SNAP/IPTS-28316/shared/normalized-apr-2026/
   |       |-- normalized_sample_Run_54866_obs_54865/
   |       |-- ...
   |       `-- normalized_sample_Run_54903_obs_54882/
   |-- run_reproduction.m
   `-- ...
   ```

3. Open the repository folder in MATLAB and run:

   ```matlab
   run_reproduction
   ```

   To keep the data elsewhere, pass the folder that contains the extracted
   download instead: `run_reproduction('D:\oncat\bei')`.

On a desktop computer the run takes a few minutes (2 to 6 minutes in our tests). The script creates:

```text
results/
|-- recomputed_analysis.mat
|-- recomputed_map_statistics.csv
|-- recomputed_histograms.csv
`-- figures/
    |-- Figure2_BEI_panels.png
    |-- Figure2_BEI_panels.pdf
    |-- FigureS1.png
    `-- FigureS1.pdf
```

`recomputed_histograms.csv` holds the alignment-angle fractions plotted in
Fig. 2, D and E, and fig. S1D (5-degree bins; `ROI` is `full_valid_zinc` or,
for M8N-R1, `socket_back`). `recomputed_map_statistics.csv` summarizes each
measured/theoretical edge-height map. `data/` and `results/` are ignored by
Git.

## Relation to the Materials and Methods

The three analyzed Zn Bragg edges are $\{10\bar{1}2\}$, $\{10\bar{1}1\}$ and
$\{10\bar{1}0\}$, at about 3.375, 4.183 and 4.616 angstrom (written `{10-12}`,
`{10-11}` and `{10-10}` in the configuration files). Their fixed pre-edge and
post-edge wavelength windows are listed in `config/edge_windows.csv`.

For each edge and pixel, the code calculates

```text
R_hkl = (mean post-edge transmission - mean pre-edge transmission)
        / theoretical edge height of randomly oriented Zn
```

The theoretical transmission follows Beer-Lambert attenuation with the total
cross section of randomly oriented Zn calculated with NCrystal (reference 3)
and tabulated in `reference/secciones_Zn_c.txt` (column 1, wavelength in
angstrom; column 6, total cross section in barn), the Zn number density
`N_Zn = 0.066` atoms per barn-cm, and specimen thicknesses of 21.77 mm for
B12W and 21.55 mm for M8N (`config/run_metadata.csv`).

For the directional analysis, each valid `R_hkl` map is smoothed within its Zn
mask with a Gaussian filter (sigma = 1.2 pixels). The local feature direction
is taken perpendicular to the image gradient, expressed relative to the
annotated wire axis, and wrapped to -90 to 90 degrees. Only the strongest 30%
of nonzero gradient magnitudes are retained. The directions are binned in
5-degree increments and normalized to an alignment-angle fraction. The
socket-back region of M8N-R1 is processed with the same workflow.

All images are flipped vertically at load time to match the coordinate system
of the masks and wire-axis annotations; no horizontal flip is applied. Pixels
with negative measured edge height are excluded. As a check that the data and
annotations match, the code stops if the valid-pixel region of any run differs
from its saved mask.

## Annotations

`config/annotations/run_<run>_masks.mat` holds the struct `masks` with five
512 x 512 logical masks: `fullValidMask` (pixels with finite, positive mean
transmission), `validZincMask`, `wireMask`, `pureZnMask` and `socketBackMask`
(nonempty for M8N-R1 only). `run_<run>_wire_axis.mat` holds the struct
`wireAxis`: two points `p1` and `p2` on the wire axis (pixels, x to the right
and y down in the flipped image), the axis angle `angleDeg` derived from them,
and a description of the coordinate system.

## Method references

The neutron-transmission texture analysis implemented in this pipeline builds
on the methods described in:

1. Malamud, F. et al. An optimized single-crystal to polycrystal model of the
   neutron transmission of textured polycrystalline materials. *J. Appl.
   Crystallogr.* **56**, 143-154 (2023).
   https://doi.org/10.1107/S1600576722011323
2. Santisteban, J. R. et al. Texture imaging of zirconium based components by
   total neutron cross-section experiments. *J. Nucl. Mater.* **425**, 218-227
   (2012). https://doi.org/10.1016/j.jnucmat.2011.06.043

The Zn cross section was calculated with:

3. Cai, X.-X. & Kittelmann, T. NCrystal: A library for thermal neutron
   transport. *Comput. Phys. Commun.* **246**, 106851 (2020).
   https://doi.org/10.1016/j.cpc.2019.07.015

## Repository contents

- `run_reproduction.m`: single entry point
- `src/reproduce_analysis.m`: TIFF loading, BEI maps and orientation analysis
- `src/make_figures.m`: figure generation
- `config/run_metadata.csv`: run numbers, open-beam runs and specimen thicknesses
- `config/edge_windows.csv`: fixed wavelength windows
- `config/annotations/`: masks and wire-axis annotations
- `reference/secciones_Zn_c.txt`: cross section of randomly oriented Zn,
  calculated with NCrystal

## Acknowledgments

This research used resources at the High Flux Isotope Reactor and the
Spallation Neutron Source, DOE Office of Science User Facilities operated by
Oak Ridge National Laboratory. Beam time was allocated to MARS (CG1D) and SNAP
(BL3) under proposal numbers IPTS-27829 and IPTS-28316, respectively.

## Citation

Machine-readable citation metadata are provided in `CITATION.cff`.

A. A. Koç and F. Malamud, *Bragg-edge imaging analysis of the Arecibo Telescope
cable sockets*, version 2.0.0 (2026),
https://github.com/ahmetalperenkoc/arecibo-socket-bragg-edge-imaging.

Users of the neutron-imaging data should also cite the ONCat dataset or
datasets listed above.

## License

The source code and accompanying analysis inputs in this repository, including
the masks, wire-axis annotations, wavelength-window definitions, configuration
files and Zn cross-section table, are licensed under the BSD 3-Clause License.
See `LICENSE`.

Copyright (c) 2026, Ahmet Alperen Koç and Florencia Malamud.
