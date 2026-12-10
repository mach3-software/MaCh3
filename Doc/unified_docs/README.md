# Documentation development

Sphinx source pages live in `_src/`; configuration, extensions, templates, and
static assets remain in `Doc/unified_docs/`.

The User Guide's [Docs section](_src/user-guide/docs/index.md) explains how to build
the combined C++/Python site, publish it on GitHub Pages, and link to C++ API
entities from MyST pages. A real, importable pyMaCh3 build is required for the
Python API reference. The site includes a version selector for Sphinx releases
and archived Doxygen documentation; publishing details are in the same guide.
The [CLI guide](_src/user-guide/cli.md) captures help from the compiled `mach3`
executable; set `MACH3_EXECUTABLE` if it is not on your `PATH`.
The [configuration reference](_src/user-guide/configuration.md) demonstrates
automatically rendered JSON Schema documentation and example validation.
Run the publishing tests with
`python -B -m unittest discover -s .github/CIscripts -p 'test_*.py' -v`
from the repository root.

The Sphinx bibliography is `_src/bibliography.bib`; cite its entries in MyST with
`{cite:p}\`luengo2020survey\``. The [Bibliography](_src/bibliography.md) page lists
all entries. The legacy Doxygen site uses its own copy at
`../MaCh3Web/bibliography.bib`; keep both copies in sync when updating it.
