project = "MaCh3"
copyright = "%Y, MaCh3 Collaboration"
author = "MaCh3 Collaboration"

import os
import re
import sys
from pathlib import Path

from exhale.utils import makeCustomSpecificationsMapping

sys.path.append(str(Path('_ext').resolve())) # for custom extensions

extensions = [
    "myst_parser", # enables parsing of Markdown files with MyST syntax
    "sphinx_design", # provides layout components such as cards and grids
    "sphinx.ext.mathjax", # renders LaTeX mathematics in the browser
    "sphinxcontrib.bibtex", # adds citations and bibliographies from BibTeX files
    
    # C++ API 
    "breathe", # reads doxygen XML and makes it available to Sphinx
    "exhale", # generate doxygen XML and auto generates the C++ API pages
    "sphinx.ext.graphviz", # renders class inheritance and collaboration diagrams
    "sphinxcontrib.jquery", # supplies JavaScript needed by Exhale’s collapsible hierarchies
    
    # Python API    
    "sphinx_automodapi.automodapi", # auto generates Python API
    "sphinx.ext.napoleon", # supports Google and NumPy style docstrings
    
    # Custom extensions
    "api_navigation", # groups generated API pages by source directory
    "cli_help", # runs mach3 --help and its subcommands to generate the CLI reference
    "config_reference", # auto generate docs from config schema
]

# for auto CLI documentation generation
mach3_executable = os.environ.get("MACH3_EXECUTABLE", "mach3")

primary_domain = None # default is Python, set to None to force domains to be specified
nitpicky = True # Warn about all references where the target cannot be found

breathe_projects = {"MaCh3": "./xml"} # generated xml from exhale+Doxygen will be found in ./xml
breathe_default_project = "MaCh3"

bibtex_bibfiles = ["bibliography.bib"]

# Python API documentation settings
autodoc_class_signature = "separated" # generate __init__ signature
napoleon_preprocess_types = True # needed for processing type annotations in docstrings
automodapi_toctreedirnm = "pymach3/generated" # directory for generated Python API documentation

# match our sphinx style (PyData) fonts in Graphviz diagrams (e.g. inheritance graphs)
graphviz_output_format = "svg"
graphviz_font = (
    "ui-monospace, Cascadia Code, Source Code Pro, Menlo, Consolas, "
    "DejaVu Sans Mono, monospace"
)
graphviz_dot_args = [
    f"-Gfontname={graphviz_font}",
    f"-Nfontname={graphviz_font}",
    f"-Efontname={graphviz_font}",
]

# Breathe specifications for C++ classes and structs
# Function passed via exhale's customSpecificationsMapping setting
def breathe_specifications(kind):
    if kind in ("class", "struct"):
        return [
            ":members:", # include class members
            ":protected-members:", # include protected members
            ":private-members:", # include private members
            ":undoc-members:",  # include undocumented members
            ":allow-dot-graphs:", # allow inheritance and collaboration diagrams
        ]
    return []


exhale_args = {
    "containmentFolder": "./api", # directory for generated C++ API documentation
    "rootFileName": "library_root.rst", # file name of root/index 
    "rootFileTitle": "Code reference", # title (shown on webpage)
    "doxygenStripFromPath": "..", # strip this path from Doxygen file paths
    "createTreeView": True, # makes generated hierachies collapsable
    # custom specifications for C++ classes and structs (see above)
    "customSpecificationsMapping": makeCustomSpecificationsMapping(
        breathe_specifications
    ),
    "exhaleExecutesDoxygen": True, # run Doxygen during Sphinx build
    # Doxygen configuration
    "exhaleDoxygenStdin": """
        PROJECT_NAME = MaCh3
        GENERATE_HTML = NO
        GENERATE_XML = YES
        GENERATE_TODOLIST = NO
        HAVE_DOT = YES
        CLASS_GRAPH = YES
        COLLABORATION_GRAPH = YES
        XML_OUTPUT = xml
        CITE_BIB_FILES = bibliography.bib
        INPUT = ../CLI ../Doc/MaCh3Web/Definitions.dox ../Fitters ../Manager ../NuDock ../Parameters ../Samples ../Splines ../Utils/Plotting
        FILE_PATTERNS = *.h *.hh *.hpp *.hxx *.dox
        RECURSIVE = YES
        EXCLUDE_SYMBOLS = std::* M3::detail::*
        EXTRACT_ALL = YES
        EXTRACT_PRIVATE = YES
        EXTRACT_STATIC = YES
        FULL_PATH_NAMES = YES
        ENABLE_PREPROCESSING = YES
        MACRO_EXPANSION = YES
        PREDEFINED = _noexcept_:= _restrict_:= _MaCh3_Safe_Include_Start_:= _MaCh3_Safe_Include_End_:= ClassDef(name,version)= MULTITHREAD
        QUIET = YES
    """,
}

myst_enable_extensions = [
    "dollarmath", # my inline math like $a^2 + b^2 = c^2$
    "amsmath", # enables LaTeX math
    "colon_fence", # allows ::: instead of ``` to denote directives
]

nitpick_ignore = [
    ("py:class", "pybind11_builtins.pybind11_object"),
    ("py:class", "pyMaCh3._pyMaCh3.splines._ResponseFunctionBase"),
    ("py:class", "numpy.ndarray"),
    ("py:class", "numpy.float32"),
    ("py:class", "numpy.float64"),
    ("cpp:class", "std::string"),
    ("cpp:class", "std::vector"),
    ("cpp:class", "TObject"),
    ("cpp:identifier", "M3"),
    ("cpp:identifier", "M3::Utils"),
    ("cpp:identifier", "M3::Plotting"),
    ("cpp:identifier", "M3::rand"),
    ("std:ref", "_nu_dock_factory_8h_1a9e5eb57352d19ee0660059fafb4fffd1"),
    ("std:ref", "_get_penalty_term_module_8hpp"),
]
nitpick_ignore_regex = [
    (
        r"cpp:.*",
        r"^(?:(?:std|ROOT)(?:::.*)?|T[A-Z0-9][A-Za-z0-9_:]*)$",
    ),
    (
        r"cpp:.*",
        r"^(?:YAML(?:::.*)?|nlohmann(?:::.*)?|NuDock|ArgumentParser|FLOAT_T|SplineMonolithGPU|spdlog(?:::.*)?|size_t|Color_t|Long64_t|Style_t|Width_t|ELineStyle|kCyan|kGreen|kDashed|kSolid|kDotted|kTSpline3)$",
    ),
]

exclude_patterns = ["_build", "README.md"] # exclude these when looking for source files
html_theme = "pydata_sphinx_theme"
html_title = "MaCh3 Documentation" # name shown in the browser title bar
html_show_sourcelink = False # do not show the "View page source" link
html_search_scorer = "_static/search-scorer.js" # javascript for search scoring
html_favicon = "_static/mach3logo.png"
html_static_path = ["_static"] # path to static files like CSS and JS
html_css_files = ["custom.css"]
templates_path = ["_templates"]
html_js_files = ["version-switcher.js", "diagram-theme.js"]
html_context = {
    "docs_version": os.environ.get("DOCS_VERSION", "develop"),
    "docs_versions_url": os.environ.get("DOCS_VERSIONS_URL", ""),
}
html_theme_options = {
    "logo": {
        "image_light": "_static/mach3logo.png",
        "image_dark": "_static/mach3logo.png",
    },
    "github_url": "https://github.com/mach3-software/MaCh3",
    "navbar_start": ["navbar-logo"],
    "navbar_end": ["docs-version-switcher", "theme-switcher", "navbar-icon-links"],
    "show_nav_level": 1,
}


# Some pybind11 signatures retain C++ names for types registered later.
binding_type_aliases = {
    "pyMaCh3.m_parameters.SystematicType": "pyMaCh3._pyMaCh3.parameters.SystematicType",
    "pyMaCh3.samples.SampleHandlerInterface": "pyMaCh3._pyMaCh3.samples.SampleHandlerInterface",
    "M3::Plotting::InputManager": "pyMaCh3._pyMaCh3.plotting.InputManager",
    "M3::Plotting::StyleManager": "pyMaCh3._pyMaCh3.plotting.StyleManager",
    "SplineInterpolation": "pyMaCh3._pyMaCh3.splines.InterpolationType",
}


def normalize_binding_names(text):
    if text is not None:
        for original, target in binding_type_aliases.items():
            text = re.sub(r"(?<![\w.])" + re.escape(original) + r"(?!\w)", target, text)
    return text


def normalize_binding_docstrings(app, what, name, obj, options, lines):
    for index, line in enumerate(lines):
        lines[index] = normalize_binding_names(line)


def normalize_binding_signature(app, what, name, obj, options, signature, return_annotation):
    return normalize_binding_names(signature), normalize_binding_names(return_annotation)


def setup(app):
    app.connect("autodoc-process-docstring", normalize_binding_docstrings)
    app.connect("autodoc-process-signature", normalize_binding_signature)
