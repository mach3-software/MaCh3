# MaCh3 documentation

## Introduction

The Markov Chain 3 flavour is a framework born in 2013 as a Bayesian MCMC fitter for [T2K](https://t2k-experiment.org/pl/) oscillation analysis.
It has now been used for multiple T2K Oscillation analyses both at the Near and Far detectors throughout the years and is also used by the DUNE and HK oscillation analysis groups as well as for joint fits between T2K and NOvA and T2K and SK's atmospheric data.

The framework has also evolved to allow non MCMC modules to interrogate the likelihoods implemented.

If something is unclear please contact us via
- [Slack](https://t2k-experiment.slack.com/archives/C06EM0C6D7W/p1705599931356889)
- [Discussions](https://github.com/mach3-software/MaCh3/discussions)
- [Indico](https://indico.global/category/1289/) If you need a password, please reach out to MaCh3-leadership for access.

<video controls autoplay loop muted playsinline style="width: 50%;">
    <source src="https://raw.githubusercontent.com/KSkwarczynski/Python/main/MaCh3/animation/MCMC_Example.mp4" type="video/mp4">
</video>

Markov-Chain Monte Carlo sampling

## Start Here

::::{grid} 1 1 2 2
:gutter: 4
:class-container: mach3-home-grid

:::{grid-item-card} User guide
:link: user-guide/index
:link-type: doc

{material-outlined}`menu_book;3em;sd-text-primary`

Learn the framework's core concepts, configure analyses, and run MaCh3.
Find guidance on Bayesian fitting, MCMC diagnostics, and computing environments.

:::

:::{grid-item-card} Tutorials
:link: tutorials/index
:link-type: doc

{material-outlined}`school;3em;sd-text-primary`

Get started with hands-on examples from the MaCh3 tutorial, from running your
first fit to developing samples and systematic uncertainties.

:::

:::{grid-item-card} C++ API reference
:link: cpp-api
:link-type: doc

{material-outlined}`code;3em;sd-text-primary`

Browse classes, functions, and source directories. Explore the public C++ API
and its automatically generated inheritance and collaboration diagrams.
Read the {doc}`API topics <api-groups/index>` for Doxygen group overviews.

:::

:::{grid-item-card} pyMaCh3
:link: pymach3/index
:link-type: doc

{material-outlined}`terminal;3em;sd-text-primary`

Use MaCh3 from Python. Read module guides and examples alongside the API
reference generated from the Python bindings.

:::

::::

::::{grid} 1 2 2 4
:gutter: 3

:::{grid-item-card} Results and publications
:link: user-guide/publications
:link-type: doc
:::

:::{grid-item-card} Release notes
:link: user-guide/release-notes
:link-type: doc
:::

:::{grid-item-card} Bibliography
:link: bibliography
:link-type: doc
:::

:::{grid-item-card} Doxygen documentation
:link: ../legacy/develop/index.html
:::

::::

## Recent results & publications

- 15+ papers using MaCh3
- 33+ theses and dissertations
- 2013 → present
- Most Recent Publication: The T2K Collaboration. Updated T2K measurement of neutrino oscillation parameters with the first data from the Gadolinium-loaded far detector.
- Most Recent PhD: Naseem Khan — Prototyping of and sensitivity studies for a gaseous argon near detector for the deep underground neutrino experiment.

[See the full list of results and publications](user-guide/publications.md)

```{toctree}
:hidden:
:maxdepth: 2
:caption: Documentation

user-guide/index
tutorials/index
cpp-api
pymach3/index
```

```{toctree}
:hidden:
:caption: Project Info

user-guide/publications
user-guide/release-notes
bibliography
```
