# Building the documentation

The documentation build needs Python 3.13 or newer, compiled pyMaCh3 bindings
and their ROOT/MaCh3 runtime libraries, Doxygen 1.9.8 or newer, Graphviz
(`dot`), BibTeX, and Perl. CI uses Python 3.14 and Doxygen 1.18.0,
and installs CMake with the system package manager.
Doxygen 1.9.8 (Ubuntu 24.04) requires the
`bibtex` and `perl` executables to generate the API bibliography.
On Ubuntu, install the system dependencies with:

```sh
sudo apt-get install doxygen graphviz texlive-binaries perl
```

On macOS, install Doxygen, Graphviz, and a TeX distribution providing
BibTeX (Perl is supplied by macOS):

```sh
brew install doxygen graphviz
brew install --cask basictex
```

After installing BasicTeX, ensure `/Library/TeX/texbin` is on your `PATH`.

From the repository root, create a Python environment and install the Sphinx
extensions. Use the same Python interpreter to build the bindings and the
documentation:

```sh
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install "cmake>=3.24,<4" numpy -r Doc/unified_docs/requirements.txt
cmake -S . -B build-docs \
  -DMaCh3_PYTHON_ENABLED=ON \
  -DPython_EXECUTABLE="$VIRTUAL_ENV/bin/python" \
  -DMaCh3_GPU_ENABLED=OFF \
  -DNuFastLinear_ENABLED=ON
cmake --build build-docs --parallel 4
cmake --install build-docs
export PYTHONPATH="$PWD/build-docs${PYTHONPATH:+:$PYTHONPATH}"
export LD_LIBRARY_PATH="$PWD/build-docs/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export MACH3_EXECUTABLE="$PWD/build-docs/bin/mach3"
python -c "from pyMaCh3 import manager, samples, splines, fitters, parameters, plotting"
sphinx-build -W --keep-going -b html -c Doc/unified_docs Doc/unified_docs/_src Doc/unified_docs/_build/html
```

ROOT and the normal MaCh3 build prerequisites must already be installed.
Do not use a different Python version for the bindings and Sphinx.
The build deliberately fails if pyMaCh3 cannot be imported; the Python API
reference is generated from real bindings, not mocks.
The [CLI guide](../cli.md) also executes this build's `mach3 --help` and each
discovered subcommand's help. `MACH3_EXECUTABLE` selects the executable; otherwise
it must be available as `mach3` on `PATH`. `MACH3_PLUGINS` is removed from these
help subprocesses so the reference consistently documents built-in commands.
Missing executables, unsuccessful help commands, and runtime errors fail the
documentation build. On macOS, if the executable cannot locate its libraries,
also set `DYLD_LIBRARY_PATH` to the build's `lib` directory.

Guide images live in `Doc/unified_docs/_src/user-guide/images/`; paths are
relative to their Markdown files so they also work in editor previews. MyST's
`html_image` extension resolves HTML image tags and copies images into the site.

Exhale runs Doxygen during the Sphinx build and writes XML to `Doc/unified_docs/_build/xml/`
for Breathe to consume. The generated API pages are written to `Doc/unified_docs/_src/api/`
and are not committed.
After upgrading Doxygen or upstream moves or removes headers, delete the
generated `Doc/unified_docs/_src/api/` directory before rebuilding to avoid retaining obsolete
Exhale pages.
Sphinx's nitpicky mode is disabled, so not every unresolved reference produces
a warning. References that explicitly request warnings are still checked.
The internal `M3::detail` namespace is excluded from Doxygen output.

The [API topics](../../api-groups/index.rst) pages use Breathe's
`doxygengroup` directive to show the group descriptions from
`Doc/unified_docs/_src/Definitions.dox`. Update those Doxygen comments rather than
copying the descriptions into the Sphinx pages. The legacy Doxygen site uses
its own copy at `Doc/MaCh3Web/Definitions.dox`; keep their group descriptions
in sync when updating them. The directives render only
the descriptions to avoid duplicating API declarations. The
`api_navigation` extension reads group membership from the Doxygen XML and
generates links to the corresponding Exhale pages below each description.
The links update automatically when group membership changes. Add a page and
toctree entry under `Doc/unified_docs/_src/api-groups/` for any new group.

Doxygen records class inheritance and collaboration relationships in the XML.
Exhale adds Breathe's graph option to every generated class and struct page,
and Sphinx renders available diagrams with Graphviz. These diagrams are
regenerated automatically on every documentation build; no per-class pages
or diagram files need to be maintained by hand.
The generated class and struct pages include public, protected, and private
members, including undocumented members.
Diagrams use SVG with the same monospace font stack as PyData's API signatures,
so labels use the reader's available fonts rather than a font baked into a PNG.
The matching Graphviz font stack is configured in `Doc/unified_docs/conf.py`.
The diagram canvas is transparent. `diagram-theme.js` styles the embedded SVG
boxes and labels using PyData's active theme colours, updates them when the
theme changes, and brightens dark relationship colours while preserving their
distinctions. Default blue arrows become black in light mode and white in dark
mode. Without JavaScript, the original Graphviz styling remains.
Exhale's collapsible API hierarchies use `sphinxcontrib-jquery` to supply
their JavaScript dependency independently of the theme.

## Automatic C++ API navigation

The C++ API landing page links to the API topics and the code reference.
The code reference starts with **By source directory**, followed by Exhale's
hierarchy views.
The left sidebar groups API entities by the directory containing their declaring
header, including nested source directories. For example, classes declared in
`Fitters/Algorithms/` appear beneath **C++ API > Code reference > Fitters > Algorithms**.
Each directory has one overview page with section headings for classes, structs,
unions, enums, functions, variables, type aliases, and macros, rather than
separate category pages. Individual entries retain their own API pages.
Only nonempty sections appear,
and entries are sorted alphabetically within each category. Namespaces, Doxygen
pages, and the directory-grouped source-file index have separate sections.
Entities without a known declaring file appear under **Other API entities**.

The local `api_navigation` Sphinx extension runs after Exhale, using its parsed
Doxygen file locations and generated page names to create nested toctrees.
New entities and source directories appear automatically; no class lists need
maintenance. Existing API pages, cross-reference targets, diagrams, and the
landing page's hierarchy views are preserved. Generated navigation lives under
`Doc/unified_docs/_src/api/_navigation/` and is ignored along with the rest of `Doc/unified_docs/_src/api/`.

For classes and structs with nested types, the extension also uses Doxygen XML
to select their public, protected, and private members by name. This prevents
Breathe from registering nested types twice: the parent page links to each
nested type's own page instead. Member lists update automatically with the XML.

The normal `sphinx-build` command runs this step both locally and in CI.
To run its tests separately:

```sh
python -B -m unittest discover -s Doc/unified_docs/_ext -p 'test_*.py' -v
```

## Schema-driven configuration reference

The [configuration reference](../configuration.md) is a proof of concept built
with the local `config_reference` extension. Its JSON Schema is written in
YAML at `Doc/unified_docs/_src/schemas/fitter-config.schema.yaml`; MyST `config-reference`
directives take a schema filename and a top-level property name. They render
linked setting entries with types, constraints, descriptions, and YAML examples,
including nested properties, dynamic map keys, and arrays of objects. Edit property
descriptions, types, and examples in the schema rather than maintaining
duplicate reference entries. Sphinx rebuilds the reference from that file.

The sanitized example at `Doc/unified_docs/_src/examples/FitterConfig.yaml` is validated with
`jsonschema` in the documentation extension tests, including CI. The tests also
check coverage of example fields and selected invalid configurations. This
does not add validation to MaCh3 itself or make the provisional schema an
authoritative specification. Review inferred constraints before production use.

## Automatic Python API reference

The [pyMaCh3 guides](../../pymach3/index.rst) use `sphinx-automodapi` to
import the compiled modules and generate individual API pages through
autodoc. New public members appear when the bindings are rebuilt. Add a
reStructuredText guide using `automodapi` and a toctree entry when introducing
a module. The templates in
`Doc/unified_docs/_templates/autosummary_core/` use the Python domain explicitly.
Each module reference also includes an automatically generated class
inheritance diagram.
Generated pages in `Doc/unified_docs/_src/pymach3/generated/` are not committed; remove that
directory before rebuilding after renaming or removing Python API objects.
Keep binding docstrings in `python/*.h` up to date; autodoc does not automatically
copy the underlying C++ Doxygen comments.

Reference Python entries using fully qualified roles, for example
`` {py:class}`pyMaCh3._pyMaCh3.manager.Manager` `` or
`` {py:meth}`pyMaCh3._pyMaCh3.manager.YamlNode.data` ``.

## Publishing with GitHub Pages

The Documentation workflow calls the reusable Sphinx workflow to build the
checked-out MaCh3 revision and its Python bindings in the MaCh3 container,
then builds Sphinx using the same interpreter. The Sphinx workflow can also be
run manually to produce an artifact without publishing.
It builds Doxygen 1.18.0 because AlmaLinux's older Doxygen misparses C++17
attributes in some public headers.
The container supplies the build environment, not the version of pyMaCh3 to
document. Every successful build uploads a `SphinxHTML` artifact for review,
including on pull requests.
For publishing, the Documentation workflow calls the reusable assembly
workflow after both the Sphinx and legacy Doxygen builds succeed.

To enable deployment for a repository:

1. In **Settings > Pages**, choose **GitHub Actions** as the build source.
2. Push to `develop` or run the Documentation workflow manually on `develop`.

Successful non-PR builds of `develop` and release tags matching `v*` deploy,
using the `github-pages` environment; deployments are automatic, including after
the workflow is merged into `develop`. A weekly scheduled build also refreshes
the development documentation. Tags must have the form `vMAJOR.MINOR.PATCH`
or `vMAJOR.MINOR.PATCH-PRERELEASE`, following the existing release convention.
Each tag builds its own C++ source and Python bindings; tags predating the Sphinx
migration are not rebuilt with today's guides. To retry a release that includes
this versioned workflow, run the Documentation workflow manually with that tag
selected. If the `github-pages`
environment restricts deployment branches, allow `develop` and release tags.
No personal access token is required. The deployment job reports the published
URL. For a project repository, the site is normally hosted at
`https://<owner>.github.io/<repository>/`.

### Versions and legacy documentation

Each Sphinx build is published under `develop/` or its release tag, for example
`v2.8.0/`. The site root redirects to the highest published stable Sphinx release,
or to development documentation until a stable release is available. Prereleases
appear in the selector but do not replace a stable release as the default.
The version selector combines Sphinx releases with entries from the legacy
Doxygen site's selector. The **develop (Doxygen)** entry points to a fresh
Doxygen build, updated with each successful `develop` deployment and the weekly
build. Each new release also has a separately selectable Doxygen build; older
entries refer to historical archives. Doxygen entries open
their homepage because their URLs do not match Sphinx page paths. Switching between
Sphinx versions preserves the page and fragment when the page exists, otherwise
opens the selected version's homepage. Search is scoped to the selected version.

The manifest at the site root, `versions.json`, is shared by all Sphinx versions.
New releases appear in older Sphinx selectors without rebuilding those releases.
The historical entries are maintained in
`Doc/unified_docs/_static/legacy-versions.json`; update this list if additional
historical Doxygen archives become available. New Doxygen releases are added
automatically.

Published HTML and the manifest are persisted in the `docs-site` branch.
Deployments restore that branch, replace only the version being built, update
the manifest and root redirect, and deploy the complete tree. Do not delete this
branch: it stores the release snapshots, not the seven-day review artifacts.
The assembly job needs `contents: write` for this branch, and the deployment job
needs Pages and ID-token permissions. Repository rules must permit the Actions
bot to update `docs-site`.
Publishing workflows are serialized to prevent concurrent updates from losing
versions; pull-request builds use separate queues. Before publishing, superseded
`develop` builds are skipped if their commit no longer matches the branch head,
so an old build cannot replace newer docs. Tag snapshots are not skipped by this
check. The queue retains pending releases rather than replacing them with newer
runs. Site assembly uploads an artifact in one job, and a separate job deploys
it once assembly has finished; each run attempt uses a distinct artifact name.

For the first deployment in the upstream `mach3-software/MaCh3` repository, CI
preserves the existing `.Archive/` directories at their original paths.
Forks link to the upstream historical archives instead of duplicating them.
Each repository publishes its own current Doxygen site under `legacy/develop/`
and tagged Doxygen releases under `legacy/<tag>/`.
The Doxygen navigation link points to the repository's current development
site. It becomes available after a development documentation deployment.

For local builds, the selector shows the current development build and legacy
versions. Set `DOCS_VERSION` and `DOCS_VERSIONS_URL` when building to select a
different label and a shared manifest URL. Serve HTML over HTTP rather than
opening `file://` URLs so the browser can fetch the JSON manifest:

```sh
python -m http.server --directory Doc/unified_docs/_build/html 8000
```

The original Doxygen build remains available; it no longer publishes separately,
so the workflows do not compete. The Documentation workflow builds both Sphinx
and Doxygen for release tags and publishes them together. The Doxygen workflow
can still be run manually to produce an artifact without publishing. The existing upstream
Doxygen archive is also linked from the Sphinx sidebar.

GitHub Pages serves the static site, including Sphinx's browser-side search.
Read the Docs' server-side search and page-ranking configuration are not used.
The custom search scorer demotes C++ API pages and Python API entries relative
to similarly relevant guide pages; API entries remain searchable. Python guide
text and headings are not demoted. It extends Sphinx's default scorer, retaining
Sphinx's built-in weights for object names, titles, and search terms.
