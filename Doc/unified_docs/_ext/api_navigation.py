"""
Groups API entries by their source directory, producing the sidebar structure.
Creates links from the API topic pages to their member classes and functions, using Doxygen's group information.
Keeps the navigation up to date as the code changes.
"""

import os
import re
import shutil
from pathlib import Path
from xml.etree import ElementTree

from sphinx.errors import ExtensionError
from sphinx.util import logging


logger = logging.getLogger(__name__)

ENTITY_TITLES = {
    "class": "Classes",
    "struct": "Structs",
    "union": "Unions",
    "enum": "Enums",
    "function": "Functions",
    "variable": "Variables",
    "typedef": "Type aliases",
    "define": "Macros",
}


def avoid_nested_declarations(node, nodes_by_refid, xml_directory, api):
    xml_file = xml_directory / f"{node.refid}.xml"
    try:
        compound = ElementTree.parse(xml_file).getroot().find("compounddef")
    except (OSError, ElementTree.ParseError) as error:
        raise ExtensionError(f"Cannot read API XML {xml_file}: {error}") from error
    if compound is None or compound.get("id") != node.refid:
        raise ExtensionError(f"Invalid API XML: {xml_file}")

    nested = compound.findall("innerclass")
    if not nested:
        return
    for child in nested:
        refid = child.get("refid")
        child_node = nodes_by_refid.get(refid)
        if (
            child_node is None
            or not child_node.file_name
            or not (api / Path(child_node.file_name).name).is_file()
        ):
            raise ExtensionError(f"Nested type {child.text!r} has no Exhale page")

    members = set()
    for member in compound.findall("sectiondef/memberdef"):
        if member.get("prot") not in ("public", "protected", "private"):
            continue
        name = member.findtext("name")
        if not name or "," in name or "\n" in name:
            raise ExtensionError(f"Cannot select member {name!r} in {xml_file}")
        members.add(name)
    if any(f"{node.name}::{name}" == child.text for child in nested for name in members):
        raise ExtensionError(f"Nested type and member share a name in {xml_file}")

    page = api / Path(node.file_name).name
    content = page.read_text(encoding="utf-8")
    # Breathe's visibility flags also render nested types; select members by name instead.
    for option in ("members", "protected-members", "private-members"):
        line = f"   :{option}:\n"
        if content.count(line) != 1:
            raise ExtensionError(f"Expected one {option} option in {page}")
        replacement = ""
        if option == "members" and members:
            replacement = f"   :members: {', '.join(sorted(members))}\n"
        content = content.replace(line, replacement)
    page.write_text(content, encoding="utf-8")


def generate_group_links(root, xml_directory, navigation, source_directory):
    nodes = {node.refid: node for node in root.all_nodes}
    titles = {**ENTITY_TITLES, "file": "Files", "namespace": "Namespaces"}
    for group in root.groups:
        if not re.fullmatch(r"[A-Za-z0-9_]+", group.name):
            raise ExtensionError(f"Unsupported Doxygen group name: {group.name}")
        xml_file = xml_directory / f"{group.refid}.xml"
        try:
            compound = ElementTree.parse(xml_file).getroot().find("compounddef")
        except (OSError, ElementTree.ParseError) as error:
            raise ExtensionError(f"Cannot read Doxygen group XML {xml_file}: {error}") from error
        if compound is None or compound.get("id") != group.refid:
            raise ExtensionError(f"Invalid Doxygen group XML: {xml_file}")

        members = []
        for element in compound:
            if element.tag in ("innerclass", "innerfile", "innernamespace", "innergroup"):
                members.append(element.get("refid"))
            elif element.tag == "sectiondef":
                members.extend(member.get("id") for member in element.findall("memberdef"))

        sections = {}
        seen = set()
        for refid in members:
            if not refid or refid not in nodes:
                raise ExtensionError(f"Group {group.name} has an unknown member: {refid}")
            if refid in seen:
                continue
            seen.add(refid)
            node = nodes[refid]
            if node.kind not in titles or not node.file_name:
                raise ExtensionError(
                    f"Group {group.name} member {node.name} has no supported Exhale page"
                )
            page = Path(root.root_directory) / Path(node.file_name).name
            if not page.is_file():
                raise ExtensionError(f"Group {group.name} member page does not exist: {page}")
            docname = "/" + page.relative_to(source_directory).as_posix().removesuffix(".rst")
            sections.setdefault(node.kind, []).append((node.name, docname))

        content = ""
        for kind, title in titles.items():
            if kind not in sections:
                continue
            content += f"{title}\n{'-' * len(title)}\n\n"
            for name, docname in sorted(sections[kind], key=lambda entry: (entry[0].casefold(), entry[1])):
                name = name.replace("\\", "\\\\").replace("`", "\\`").replace("<", "\\<")
                content += f"* :doc:`{name} <{docname}>`\n"
            content += "\n"
        output = navigation / "groups" / f"{group.name}.rst.include"
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(content, encoding="utf-8")


def toctree(path, pages):
    entries = [
        "   " + Path(os.path.relpath(page, path.parent)).as_posix()
        for page in pages
    ]
    return ".. toctree::\n   :maxdepth: 1\n\n" + "\n".join(entries) + "\n"


def write_index(path, title, pages, heading="=", sections=()):
    path.parent.mkdir(parents=True, exist_ok=True)
    content = f"{title}\n{heading * len(title)}\n\n"
    if pages:
        content += toctree(path, pages)
    for section, entries in sections:
        content += f"\n{section}\n{'-' * len(section)}\n\n"
        content += toctree(path, entries)
    path.write_text(
        content,
        encoding="utf-8",
    )


def directory_tree(folder, title, groups, group_entities=False):
    directories = {()}
    for parts in groups:
        directories.update(parts[:depth] for depth in range(1, len(parts) + 1))
    for parts in sorted(directories, key=lambda parts: (-len(parts), parts)):
        children = sorted(
            (child for child in directories if len(child) == len(parts) + 1 and child[:-1] == parts),
            key=lambda child: child[-1].casefold(),
        )
        pages = [folder.joinpath(*child, "index.rst") for child in children]
        entities = sorted(
            groups.get(parts, []), key=lambda entry: (entry[0].casefold(), str(entry[1])),
        )
        sections = []
        if group_entities:
            kinds = {}
            for name, page, kind in entities:
                if kind not in ENTITY_TITLES:
                    raise ExtensionError(f"Unsupported API entity kind: {kind}")
                kinds.setdefault(kind, []).append(page)
            sections = [
                (label, kinds[kind]) for kind, label in ENTITY_TITLES.items() if kind in kinds
            ]
        else:
            pages.extend(page for name, page in entities)
        write_index(
            folder.joinpath(*parts, "index.rst"),
            parts[-1] if parts else title,
            pages,
            sections=sections,
        )
    return [folder / child[0] / "index.rst" for child in sorted(
        (parts for parts in directories if len(parts) == 1),
        key=lambda parts: parts[0].casefold(),
    )] + [entry[1] for entry in sorted(groups.get((), []))]


def generate_navigation(app):
    root = app.exhale_root
    api = Path(root.root_directory)
    listing = Path(root.unabridged_api_file)
    orphan = Path(root.unabridged_orphan_file)
    filenames = set(re.findall(
        r"^   (\S+\.rst)\s*$",
        listing.read_text(encoding="utf-8") + "\n" + orphan.read_text(encoding="utf-8"),
        flags=re.MULTILINE,
    ))
    nodes = {
        Path(node.file_name).name: node
        for node in root.all_nodes if node.file_name
    }
    missing = filenames - nodes.keys()
    if missing:
        raise ExtensionError(f"API navigation cannot identify Exhale pages: {sorted(missing)}")
    navigation = api / "_navigation"
    if navigation.exists():
        shutil.rmtree(navigation)
    xml_directory = Path(app.confdir) / app.config.breathe_projects[app.config.breathe_default_project]
    generate_group_links(root, xml_directory, navigation, Path(app.srcdir))
    nodes_by_refid = {node.refid: node for node in root.all_nodes}
    symbols = {}
    files = {}
    indexes = {"namespace": [], "page": []}
    for filename in sorted(filenames):
        node = nodes[filename]
        page = api / filename
        if not page.is_file():
            raise ExtensionError(f"API navigation page does not exist: {page}")
        if node.kind in ("class", "struct"):
            avoid_nested_declarations(node, nodes_by_refid, xml_directory, api)
        if node.kind in indexes:
            indexes[node.kind].append((node.name, page))
            continue
        if node.kind == "dir":
            parts = Path(node.name).parts
            files.setdefault(parts, []).append((node.name, page))
            continue
        source = node if node.kind == "file" else node.def_in_file
        if source is None:
            parts = ("Other API entities",)
        else:
            location = Path(source.location)
            if location.is_absolute() or ".." in location.parts:
                raise ExtensionError(f"Expected repository-relative API source path: {location}")
            parts = location.parent.parts
        if node.kind == "file":
            files.setdefault(parts, []).append((node.name, page))
        else:
            symbols.setdefault(parts, []).append((node.name, page, node.kind))

    symbol_folder = navigation / "symbols"
    top_level = directory_tree(
        symbol_folder, "By source directory", symbols, group_entities=True,
    )
    # The root symbol index is included, not linked, to avoid an extra sidebar level.
    (navigation / "symbols/index.rst").unlink()
    for kind, title in (("namespace", "Namespaces"), ("page", "Doxygen pages")):
        if indexes[kind]:
            index = navigation / f"{kind}.rst"
            write_index(index, title, [page for name, page in sorted(indexes[kind])])
            top_level.append(index)
    directory_tree(navigation / "files", "Source files", files)
    top_level.append(navigation / "files/index.rst")
    write_index(listing, "By source directory", top_level, heading="-")
    root_page = Path(root.full_root_file_path)
    content = root_page.read_text(encoding="utf-8")
    listing_include = f".. include:: {listing.name}"
    if content.count(listing_include) != 1:
        raise ExtensionError("Expected one full API listing include in Exhale's root page")
    content = content.replace(listing_include, "").rstrip() + "\n"
    first_include = content.find(".. include:: ")
    if first_include < 0:
        raise ExtensionError("Expected hierarchy includes in Exhale's root page")
    content = (
        content[:first_include] + listing_include + "\n\n" + content[first_include:]
    )
    root_page.write_text(content, encoding="utf-8")
    orphan.write_text(
        ":orphan:\n\nFull API\n========\n\n"
        "See :doc:`library_root` for the directory-grouped API reference.\n",
        encoding="utf-8",
    )
    logger.info("Grouped %d API pages by source directory", len(filenames))


def setup(app):
    # Exhale generates its pages at the default priority (500).
    app.connect("builder-inited", generate_navigation, priority=600)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
