# MaCh3 <img src="Doc/mach3logo.png" alt="MaCh3" align="center" width="100"/>

The Markov Chain 3 flavour is a framework born in 2013 as a Bayesian MCMC
fitter for [T2K](https://t2k-experiment.org/pl/) oscillation analysis. It has
now been used for multiple T2K Oscillation analyses at both the Near and Far
detectors throughout the years. The framework is also utilized by the
[DUNE](https://www.dunescience.org/) and [HK](https://www-sk.icrr.u-tokyo.ac.jp/en/hk/)
oscillation analysis groups. Additionally, it supports joint fits between T2K
and NOvA, as well as T2K and SK's atmospheric data.

The framework has also evolved to allow non-MCMC modules to interrogate the
likelihoods implemented.

[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://github.com/mach3-software/MaCh3/blob/develop/LICENSE.txt)
[![DOI](https://zenodo.org/badge/331049416.svg)](https://doi.org/10.5281/zenodo.7608367)
[![Release](https://img.shields.io/github/release/mach3-software/MaCh3.svg)](https://github.com/mach3-software/MaCh3/releases/latest)
[![Container Image](https://img.shields.io/badge/Container-Image-brightgreen)](https://github.com/mach3-software/MaCh3/pkgs/container/mach3)
[![Code - Documented](https://img.shields.io/badge/Code-Documented-2ea44f)](https://mach3-software.github.io/MaCh3/index.html)
[![Build CI](https://github.com/mach3-software/MaCh3/actions/workflows/CIBuild.yml/badge.svg)](https://github.com/mach3-software/MaCh3/actions/workflows/CIBuild.yml)
[![CodeFactor](https://www.codefactor.io/repository/github/mach3-software/mach3/badge/develop)](https://www.codefactor.io/repository/github/mach3-software/mach3/overview/develop)

## Famous Plots
Example of plots made using MaCh3 apparent in scientific publications, for more see [here](https://mach3-software.github.io/MaCh3/ResultsPublications.html)

<img width="200" alt="Delta" src="https://github.com/user-attachments/assets/ac267b79-999d-4911-8e6e-1932147d440b" />
<img width="200" alt="Jarlskog" src="https://github.com/user-attachments/assets/67624cfd-89f0-4897-a9d2-485d295ac4c2" />

## Cite 📚
When using MaCh3 you must cite our doi from Zenodo. The bibtex file can be found by exporting the citation from this link: [on Zenodo](https://zenodo.org/records/7608367) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7608367.svg)](https://doi.org/10.5281/zenodo.7608367).
Some BibTeX styles abbreviate the author name `The MaCh3 Collaboration` as `T. M. Collaboration`. To prevent this, wrap the collaboration name in an extra pair of braces so that BibTeX treats it as a single entity.

Use:

```bibtex
author = "{The MaCh3 Collaboration}",
```

instead of:

```bibtex
author = {The MaCh3 Collaboration},
```

## Help and Guidelines 📄
- [Tutorial](https://github.com/mach3-software/MaCh3Tutorial)
- [Documentation](https://mach3-software.github.io/MaCh3/index.html)
- [Indico](https://indico.global/category/1289/) If you need a password, please reach out to MaCh3-leadership for access.
- [How to contribute](https://github.com/mach3-software/MaCh3/blob/develop/.github/CONTRIBUTING.md)
- [Slack](https://t2k-experiment.slack.com/archives/C06EM0C6D7W/p1705599931356889)
- [Discussions](https://github.com/mach3-software/MaCh3/discussions)
- [Benchmark](https://mach3-software.github.io/MaCh3Tutorial/)

## How to Compile 🛠️
MaCh3 follows standard cmake pattern. By default you should get most optimal build setting although below we list many configurable options:
```bash
mkdir build;
cd build;
cmake ../
make -jN [Where N is number of threads]
make install
```

Don't forget to:
```bash
source bin/setup.MaCh3.sh
```

If the build fails, check your [system/environment requirements](#system-requirements).

## Building against MaCh3 🔗
To include MaCh3 in your cmake project you can use following syntax
```cmake
CPMFindPackage(
  NAME MaCh3
  GIT_TAG "blarb"
  GITHUB_REPOSITORY mach3-software/MaCh3
)
```
Where "blarb" is the MaCh3 version. You can find a list of releases [here](https://mach3-software.github.io/MaCh3/ReleaseNotes.html)  
If you compiled MaCh3 and sourced it you can simply call
```cmake
find_package(MaCh3)
```

Once you found MaCh3 you might want to link your library against MaCh3. You can do this as follows:
```cmake
target_link_libraries(blarb MaCh3::All)
```

Some functionalities rely on setting `Env{MACH3}` which should point to path experiment specific MaCh3. This way MaCh3 can easily find `Env{MACH3}/inputs/SomeInput.root` for example.

## Python 🐍

MaCh3 has an optional python interface (pyMaCh3) which provides much of the same functionality as the c++ interface. The recommended way of building the pyMaCh3 module is using pip. After checking out the MaCh3 repository, from the root directory (the one containing pyproject.toml) simply run:

```bash
pip install .
```

This will give you a pyMaCh3 module with all functionality of core MaCh3. You can implement any experiment specific code by extending the base classes purely in python. MaCh3 also provides functionality to bind your c++ based experiment specific code so you can maintain all the speed benifits of c++ with the ease of use of python. Details on how to do this are given in the wiki [here](https://github.com/mach3-software/MaCh3/wiki/Python-Binding).

You can also find documentation for the pyMaCh3 module [here](https://mach3-software.github.io/MaCh3/pyMaCh3/mainpage.html).

## CUDA 
If the system has access to GPU, MaCh3 will enable GPU functionality automatically. If you would like to CPU only despite having access to [CUDA](https://developer.nvidia.com/cuda-toolkit)
```bash
mkdir build; cd build;
cmake ../ -DMaCh3_GPU_ENABLED=OFF
```
MaCh3 supports quite a high range of CUDA architectures if something doesn't work on your GPU let us know. MaCh3 supports only NVIDIA GPUs.

## Oscillator <img src="https://github.com/dbarrow257/NuOscillator/blob/main/Docs/NuOscillatorLogo.png" alt="NuOsc" align="center" width="100"/>
MaCh3 has access to several neutrino oscillation calculators via [NuOscillator](https://github.com/dbarrow257/NuOscillator/tree/main) framework.

Following neutrino oscillation calculators are available:

| Oscillator          | Hardware   | Source      | Model      | Note                                                                                         | Reference |
|---------------------|------------|-------------|------------|----------------------------------------------------------------------------------------------|-----------|
| CUDAProb3Linear     | CPU/GPU    | Beam        | PMNS       | Good balance of speed and applicability across the parameter space.                         |           |
| CUDAProb3           | CPU/GPU    | Atm         | PMNS       | Fast atmospheric oscillation calculations with several options for adjusting the Earth model. | [Ref](https://doi.org/10.1016/j.cpc.2018.07.022) |
| ProbGPULinear       | GPU        | Beam        | PMNS       | GPU implementation of the Prob3++ approach.                                                  | [Ref](http://dx.doi.org/10.3204/DESY-PROC-2014-05/23) |
| Prob3++             | CPU        | Beam/Atm    | PMNS       | General-purpose three-flavour oscillation calculator.                                        |           |
| NuFastLinear        | CPU        | Beam        | PMNS       | Very fast beam probability calculations, optimised for parameter ranges relevant to current and future experiments. | [Ref](https://doi.org/10.48550/arXiv.2405.02400) |
| NuFastEarth         | CPU        | Atm         | PMNS       | Very fast atmospheric oscillation calculations through the Earth.                            | [Ref](https://arxiv.org/abs/2511.04735) |
| OscProb             | CPU        | Beam/Atm    | <details><summary>PMNS + extensions</summary>Non-Standard Interactions (NSI), Scalar NSI (SNSI), Sterile Neutrinos (+1, +2, +3), Neutrino Decay, Decoherence, Non-Unitarity (NUNM), Lorentz Invariance Violation (LIV), Sidereal LIV, Open Quantum Systems (OPS).</details> | Broad support for extensions of the standard three-flavour oscillation framework. | [Ref](https://doi.org/10.5281/zenodo.6347002) |
| NuSQUIDSLinear      | CPU        | Beam        | <details><summary>PMNS + extensions</summary>Non-Standard Interactions (NSI), Decoherence, Lorentz Invariance Violation (LIV).</details> | Propagates neutrino ensembles using quantum kinetic equations. | [Ref](https://doi.org/10.1016/j.cpc.2022.108346) |
| GLoBESLinear        | CPU        | Beam        | PMNS       | Widely used in neutrino phenomenology, easy to implement extensions. | [Ref](https://doi.org/10.1016/j.cpc.2005.01.003) |
| CHIC                | CPU        | Beam/Atm    | PMNS       | Fast analytical probability calculations with analytical derivatives | [Ref](https://arxiv.org/abs/2512.16427) |
| OscLib              | CPU        | Beam        | <details><summary>PMNS + extensions</summary>Non-Standard Interactions (NSI).</details> | Similar to OscProb, but with fewer available extensions. | [Ref](https://github.com/cafana/OscLib) |
| nuOscillationLinear | CPU        | Beam        | PMNS       | Designed for short-baseline reactor neutrino applications, Earth matter effects are not included. | [Ref](https://arxiv.org/html/2401.13215v2) |



If nothing is specified in cmake build then `NuFastLinear_ENABLED` and `CUDAProb3_ENABLED` will be used. To control which oscillation calculators you want to use here is syntax:

```bash
cmake ../ -DCUDAProb3Linear_ENABLED=ON -DCUDAProb3_ENABLED=ON -DProbGPULinear_ENABLED=ON -DProb3pp_ENABLED=ON -DNuFastLinear_ENABLED=ON -DNuFastEarth_ENABLED=ON -DOscProb_ENABLED=ON -DNuSQUIDSLinear_ENABLED=ON -DGLoBESLinear_ENABLED=ON -DCHIC_ENABLED=ON -DOscLib_ENABLED=ON
```
You can specify more than one engine, and MaCh3 support different engines for different samples.
For example, you can use NuFast for beam samples and CUDAProb3 for atmospheric samples.

## Fitting algorithms
The following fitting algorithms are available:

| Algorithm    | Reference        | Variants     |Need Ext Lib  |
|--------------|------------------|--------------|--------------|
| MR2T2        | [Ref](https://doi.org/10.1063/1.1699114)          | <details><summary>Extensions </summary> Adaptive MR2T2, Multi-Canonical MR2T2, Temperature-Annealed MR2T2, (variants may be combined) </details> | No       |
| DelayedMR2T2 | [Ref](https://doi.org/10.1007/s11222-006-9438-0)  | Same as in MR2T2 | No       |
| MINUIT2      | [Ref](https://cds.cern.ch/record/2296388/)        | -                | Yes      |
| PSO          | [Ref](https://doi.org/10.1162/EVCO_r_00180)       | -                | No       |

To find more information about each we recomend reading [here](https://mach3-software.github.io/MaCh3/group__FittingAlgorithms.html).

## Debug
Several debugging options are available which are heavy for RAM and performance and, therefore not used by default. To enable it:
```bash
cmake ../ -DMaCh3_DEBUG_ENABLED=<ON,OFF>
```
There are several debug modes, to enable more detailed but very heavy specific debug levels. Level 1 is the default debug activated by the above.

```bash
cmake ../ -DMaCh3_DEBUG_ENABLED=<ON,OFF> -DDEBUG_LEVEL=<1,2,3>
```
## Logger
Several logging options are available. By default, MaCh3 uses `INFO` level logging.
You can enable more verbose logging by specifying the desired level during configuration:
```bash
cmake ../ -DLOG_LEVEL="TRACE"
```
You can find more [here](https://github.com/mach3-software/MaCh3/blob/develop/cmake/Modules/Logger.cmake).

## Other CMake Options

| Option                               | Meaning                                                                         | Default |
| ------                               | -------                                                                         | -------  |
| `MaCh3_NATIVE_ENABLED`               | Enables native CPU optimizations for improved performance. Not recommended on clusters with multiple CPU configurations due to potential compatibility issues.   | Off |
| `DMaCh3_MULTITHREAD_ENABLED`         | Enables multihreading (via OMP) in whole codebase   | On |
| `MaCh3_NuOsc_GPU_ENABLED`            | By default MaCh3 will use NuOscillator with GPU if MaCh3 is compiled with GPU, this flag allows disabling GPU for NuOscillator even if MaCh3 has GPU enabled     | On |
| `MaCh3_LOW_MEMORY_STRUCTS_ENABLED`   | This will use float/short int for many structures | Off |

## System Requirements
MaCh3 requires a C++ compiler (e.g. [gcc](https://gcc.gnu.org)), [CMake](https://cmake.org), and [ROOT](https://root.cern/). Based on several tests, recommended versions are:
```bash
  GCC:   >= 8.5   [lower versions may work]
  C++:   >= 17
  CMake: >= 3.14
  ROOT:  >= 6.20
```

If you don't already have the correct dependencies, you can install them in a variety of ways, e.g. building from source, via a package manager. If you have access to `cvmfs`, the easiest solution is probably to source an [LCG release](https://lcgdocs.web.cern.ch/lcgdocs/lcgreleases/introduction/). For example, on an x86_64 Alma9 machine:
```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_108/x86_64-el9-gcc15-opt/setup.sh
```
Alternatively, you can create a conda environment which *should* provide a ready-to-go environment. If you have micromamba, you can do:
```bash
micromamba env create -n MaCh3 -c conda-forge root cmake
```
and if you don't have micromamba installed, you can follow the instructions [here](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html).

Before you build MaCh3 following the instructions at the [start](#building-against-mach3) of this README, make sure to activate the environment:
```bash
micromamba activate MaCh3
```
and do this everytime you begin from a fresh terminal and want to use MaCh3.

> [!TIP]
> For MacOS users: the conda environment approach has been validated to work for MacOS. Other avenues are likely to be more difficult.

Other external libraries, which currently include:
1. [yaml-cpp](https://github.com/jbeder/yaml-cpp)
2. [spdlog](https://github.com/gabime/spdlog)
3. [argparse](https://github.com/p-ranav/argparse)

are being handled through [CPM](https://github.com/cpm-cmake/CPM.cmake).

### Supported operational systems
| Name        | Status |
|-------------|--------|
| Alma9       | ✅     |
| Rocky9      | ✅     |
| Ubi9        | ✅     |
| Ubuntu22.04 | ✅     |
| Ubuntu25.04 | ✅     |
| Fedora34    | ✅     |
| CentOS7     | ❔     |
| MacOS       | ❔     |
| Windows     | ❌     |

✅ - Part of CI/CD <br>
❔ - Not part of CI/CD but used by some users/developers so it might work <br>
❌ - Not supported and no plans right now <br>

### Supported compilers
| Name        | Status |
|-------------|--------|
| GNU         | ✅     |
| CLANG       | ❔     |
| INTELLLVM   | ❔     |
| MSVC        | ❌     |

✅ - Fully working with every feature fully tested by CI/CD <br>
❔ - Not every feature may work, only compilation being tested by CI/CD <br>
❌ - Not supported and no plans right now <br>


<img width="1800" height="340" alt="mach3_banner" src="https://github.com/user-attachments/assets/8dcd0595-27e0-4b5f-a673-455d69fce03a" />
