<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="manual/figures/mpm-geomechanics-icon-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="manual/figures/mpm-geomechanics-icon-light.png">
    <img alt="MPM-Geomechanics icon" src="manual/figures/mpm-geomechanics-icon-light.png" width="45" style="vertical-align: middle; margin-bottom: 4px; margin-right: 8px;">
  </picture>
  MPM-Geomechanics
</h1>

<em>An open-source simulator for large-deformation geomechanics</em>

[![CI](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/c-cpp.yml/badge.svg)](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/c-cpp.yml)
[![MSBuild](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/msbuild.yml/badge.svg)](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/msbuild.yml)
[![CMake-Linux](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/cmake-linux.yml/badge.svg)](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/cmake-linux.yml)
[![CMake-Windows](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/cmake-windows.yml/badge.svg)](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/cmake-windows.yml)
[![Documentation](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/doxygen.yml/badge.svg)](https://github.com/fabricix/MPM-Geomechanics/actions/workflows/doxygen.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## Motivation

MPM-Geomechanics is a program that allows us to model the behavior of geo-materials, like soil and rock, when these materials are subjected to different initial and boundary conditions. Currently, the geo-materials are present in several areas of the society, like for example in the slopes and excavation process in mining industry activities, or in the study of risk associated to naturals disasters.

The objective of this repository is to provide a platform for developing the MPM for the study of geomechanical problems involving large deformations and distortions.

## Program features

The main features of the program in the actuality are:

* Three-dimensional explicit dynamic formulation
* Shared-memory parallelization using OpenMP
* Body-based modeling with pre-defined bodies and particle lists
* Constitutive models for soil and rock materials
* Softening and hardening constitutive models
* Frictional contact algorithm using STL surfaces and the Slave-Master scheme
* Seismic boundary conditions
* Prescribed velocity in bodies
* Hydro-mechanical formulation using mixture approach

## Documentation and Compilation

To generate the documentation locally with **Doxygen**, run the following command from the project root:

```bash
doxygen Doxyfile
```
The documentation will be saved in the `/docs/` folder, with the main entry point at: `/docs/index.html`. You can open this file in any web browser. For the online documentation, visit: [MPM-Geomechanics](https://fabricix.github.io/MPM-Geomechanics/)

## Compiled binaries

1. Go to the [Actions page](https://github.com/fabricix/MPM-Geomechanics/actions).
2. Select the latest run of the **MSBuild** workflow for Window, or **CI** for Linux.
3. At the bottom, you will find the available artifacts under the **Artifacts** section.
4. Download the `compiled-binaries` artifact to get the compiled code.

## Examples

### Mine slope failure
In this example we show the use of an STL mesh for modelling the topography and material points for representing the failed mass.

<img src="/examples/mine-slope/simple-mine-slope.gif" alt="Simple mine slope failure" width="640">

See the input file [mine-slope.json](https://github.com/fabricix/MPM-Geomechanics/blob/main/examples/mine-slope/mine-slope.json) inside to the example folder.

### Slope failure

In this example an soil slope failure is simulated using an elastoplastic material:

<img src="/examples/slope-failure/slope-failure-test.gif" alt="Slope failure" width="640">

For more details of this simulation see the input file [slope-failure.json](https://github.com/fabricix/MPM-Geomechanics/blob/main/tests/slope-failure/slope-failure.json)

### Excavation

In this example a staged excavation sequence is simulated by deactivating excavated bodies at their scheduled excavation times:

<img src="/tests/excavation/excavation-test.gif" alt="Excavation" width="640">

For more details of this simulation see the input file [excavation.json](https://github.com/fabricix/MPM-Geomechanics/blob/main/tests/excavation/excavation.json)

### Exponential softening model to simulate fracturing process in rock

Fracturing induced by exponential softening over the tensile strength. The yellow body is subjected to an initial velocity. The withe body is elastic.

<img src="/examples/exponential-softening/exponential-softening-test.gif" alt="Exponential softening fracture test" width="640">
An elasto-plastic body impacts over an elastic body. The exponential softening used over the tensile strength, in order to reproduce the fracturing process in the body.

See [exponential-softening.json](https://github.com/fabricix/MPM-Geomechanics/blob/main/tests/exponential-softening/exponential-softening.json) input file for simulation details.

In the next example we tested the refinement mesh behavior. The fixed (left-bottom) and free boundary (right-up) conditions are tested too.

<img src="/examples/exponential-softening/refined%20mesh%20test/exponential-softening-refined.gif" alt="Refined mesh exponential softening test" width="640">

See [exponential-softening-refined.json](/examples/exponential-softening/refined%20mesh%20test/exponential-softening-refined.json) input file for simulation details.

## Contributing

The way to contribution is to clone the repo and submit pull requests from your branches. If you are an external contributor, please fork the repository and submit a pull request from your fork.

If you are interested to collaborate with this project, please contact to contact@mpmgeomechanics.com. There are relevant topics for developing, here there are a few of them:

- Unsaturated models for clay and sand (CASM-X) [(Bui et al.,2008)](https://doi.org/10.1002/nag.688)
- Contact method using STL meshes [(Zhang et al., 2023)](https://www.sciencedirect.com/science/article/abs/pii/S0266352X23001684) :white_check_mark:
- Penalty contact method for penetration in STL meshes :white_check_mark:
- One direction hydro-mechanical coupling :white_check_mark:
- Explicit fully hydro-mechanical coupling :white_check_mark: [(Liu et al., 2017)](https://doi.org/10.1016/j.powtec.2017.02.022
)
- Axisymmetric formulation [(Nairn & Guilkey, 2015)](https://www.cof.orst.edu/cof/wse/faculty/Nairn/papers/AxisymGIMP.pdf)
- Implicit formulation [(Nair & Roy, 2012)](https://doi.org/10.1080/15376494.2010.550082)
- Semi-implicit formulation [(Kularathna et al., 2021)](https://doi.org/10.1002/nag.3207)
- Convected particle domain interpolation [(Sadeghirad et al., 2011)](https://onlinelibrary.wiley.com/doi/10.1002/nme.3110)
- Thermo-mechanics formulation [(Zhan et al., 2024)](https://ui.adsabs.harvard.edu/link_gateway/2024CGeot.17006313Z/doi:10.1016/j.compgeo.2024.106313)
- First update stress scheme USF :construction:,
- Last update stress scheme USL :white_check_mark:
- Modified stress update MUSL :white_check_mark: [(Buzzi et al., 2008)](https://www.newcastle.edu.au/__data/assets/pdf_file/0015/22236/Caveats-on-the-implementation-of-the-generalized-material-point-method.pdf)
- Damage constitutive models [(Homel & Herbold, 2016)](https://onlinelibrary.wiley.com/doi/abs/10.1002/nme.5317)
- Viscous constitutive models
- Critical state constitutive models [(Sheng et al., 2000)](https://www.newcastle.edu.au/__data/assets/pdf_file/0015/22560/45_Aspects-of-finite-element-implementation-of-critical-state-models.pdf)
- MPI implementation for process optimization [(Ku & Kim, 2023)](https://doi.org/10.1007/s40571-022-00480-y)

## Disclaimer of Liability

This simulator is provided for academic and research purposes. It is distributed "as is", without any warranties of any kind, express or implied, including but not limited to warranties of merchantability or fitness for a particular purpose.
The use of this simulator and the interpretation of its results are the sole responsibility of the user. The developers and the affiliated institution shall not be held liable for any direct or indirect damages, economic losses, or consequences resulting from the use of this software.

## Citation

If you use MPM-Geomechanics in your research or engineering projects, please cite it using the following BibTeX entry:

```bibtex
@software{Fernandez_MPM-Geomechanics_2026,
  author       = {Fernández, Fabricio and Peres, Matheus and Molina Villablanca, Ignacio},
  title        = {{MPM-Geomechanics}},
  version      = {1.4.0},
  year         = {2026},
  month        = dec,
  url          = {https://github.com/fabricix/MPM-Geomechanics},
  doi          = {10.5281/zenodo.19613007}
}