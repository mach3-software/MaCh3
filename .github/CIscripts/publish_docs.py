"""Assemble a persistent Pages tree from one independently built Sphinx version."""

import argparse
import html
import json
import logging
import re
import shutil
from pathlib import Path
from typing import NotRequired, TypedDict
from urllib.parse import urlsplit


LEGACY_BASE = "https://mach3-software.github.io/MaCh3/"
# Regular expression to match semantic version tags of the form vMAJOR.MINOR.PATCH
RELEASE = re.compile(r"v(\d+)\.(\d+)\.(\d+)")


class VersionEntry(TypedDict):
    """An entry in the documentation version selector."""

    version: str
    name: str
    url: str
    legacy: NotRequired[bool]
    preferred: NotRequired[bool]


def release_key(version: str) -> tuple[int, int, int]:
    """Convert a release tag into a numerically sortable version tuple.

    Args:
        version: Release tag in the form ``vMAJOR.MINOR.PATCH``.

    Returns:
        The major, minor and patch numbers as integers.

    Raises:
        ValueError: If the tag does not match the required format.
    """
    match = RELEASE.fullmatch(version)
    if match is None:
        raise ValueError(f"Expected a vMAJOR.MINOR.PATCH tag: {version}")
    major, minor, patch = match.groups()
    return int(major), int(minor), int(patch)


def validate_build(source: Path, destination: Path, is_doxygen: bool = False) -> None:
    """Check that a documentation build exists and does not overlap the site.

    Args:
        source: Directory containing the built documentation and its index.html.
        destination: Root of the persistent site to be updated.
        is_doxygen: Whether the source is Doxygen HTML, for error messages.

    Raises:
        ValueError: If the build is missing or overlaps the destination.
    """

    docs_kind = "Doxygen " if is_doxygen else ""

    if not (source / "index.html").is_file():
        raise ValueError(f"No built {docs_kind}documentation at {source}")

    source_path = source.resolve()
    destination_path = destination.resolve()
    if (source_path == destination_path) or (destination_path in source_path.parents) or (source_path in destination_path.parents):
        raise ValueError(f"The {docs_kind}build source must be outside the persistent site")


def preserve_legacy_site(
    destination: Path,
    legacy_site: Path | None,
    historical_legacy: list[VersionEntry],
    needs_develop_snapshot: bool,
) -> None:
    """Preserve the old upstream Doxygen archives and development site.

    Args:
        destination: Root of the persistent site receiving preserved files.
        legacy_site: Checkout of the old gh-pages site, if one is needed.
        historical_legacy: Version entries identifying the required archives.
        needs_develop_snapshot: Whether to preserve the old development site
            when the destination does not already contain one.

    Raises:
        ValueError: If a required checkout or historical archive is missing.
    """
    archive_path = destination / ".Archive"
    snapshot_path = destination / "legacy" / "develop"
    needs_archive = not archive_path.is_dir()
    needs_snapshot = needs_develop_snapshot and not (snapshot_path / "index.html").is_file()

    if not needs_archive and not needs_snapshot:
        return
    if legacy_site is None or not (legacy_site / "index.html").is_file():
        raise ValueError("The first upstream deployment needs a legacy gh-pages checkout")

    if needs_archive:
        # Verify that all historical legacy entries exist in the legacy site before copying
        for entry in historical_legacy:
            if entry["version"] != "legacy-develop":
                archive = legacy_site / ".Archive" / entry["version"] / "index.html"
                if not archive.is_file():
                    raise ValueError(f"Missing legacy archive: {archive}")
        shutil.copytree(legacy_site / ".Archive", archive_path, dirs_exist_ok=True)

    if needs_snapshot:
        shutil.copytree(
            legacy_site, snapshot_path, dirs_exist_ok=True,
            ignore=shutil.ignore_patterns(".git", ".Archive"),
        )


def replace_version(source: Path, target: Path) -> None:
    """Replace one published version with a copy of a documentation build.

    Args:
        source: Directory containing the built documentation to copy.
        target: Version directory to replace within the persistent site.
    """
    if target.exists():
        shutil.rmtree(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source, target)


def write_version_index(
    destination: Path,
    version: str,
    base_url: str,
    previous: list[VersionEntry],
    legacy: list[VersionEntry],
) -> None:
    """Write the version selector data and preferred-version redirect.

    Args:
        destination: Root of the persistent site receiving the index files.
        version: Sphinx version just published, either ``develop`` or a tag.
        base_url: Root URL of the published site, ending in a slash.
        previous: Entries from the site's existing version selector.
        legacy: Doxygen entries to retain in the version selector.

    Existing entries may be updated in place to reflect the current base URL.
    """
    versions: dict[str, VersionEntry] = {}
    
    # Include previously published non-legacy versions in the version selector
    for entry in previous:
        if not entry.get("legacy", False):
            name = entry["version"]
            if name == "develop" or RELEASE.fullmatch(name):
                versions[name] = entry
            else:
                logging.warning("Ignoring unsupported previously published version: %s", name)
    
    # Include the current version in the version selector
    versions[version] = {"version": version, "name": version, "url": base_url + version + "/"}
    
    # Reset information about versions
    for name, entry in versions.items():
        entry["url"] = base_url + name + "/"
        entry["name"] = name # Removes additional labels like "(stable)" from previous entries
        entry.pop("preferred", None) # Remove any existing preferred flag to recalculate it later
    
    # Set latest release as the preferred (default) version (or "develop" if no releases exist)
    releases = sorted((name for name in versions if name != "develop"), key=release_key, reverse=True)
    preferred = releases[0] if releases else "develop"
    versions[preferred]["preferred"] = True
    
    # Add develop version first, followed by releases
    ordered = [versions["develop"]] if "develop" in versions else []
    ordered += [versions[name] for name in releases]
    
    # Append legacy versions that are not already included
    ordered.extend(entry for entry in legacy if entry["version"] not in versions)
    
    # Write versions.json to destination directory
    (destination / "versions.json").write_text(json.dumps(ordered, indent=2) + "\n")
    
    # Generate index.html redirecting to the preferred version
    url = html.escape(base_url + preferred + "/", quote=True)
    (destination / "index.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<title>MaCh3 documentation</title>'
        f'<meta http-equiv="refresh" content="0; url={url}"></head>'
        f'<body><a href="{url}">Open MaCh3 documentation</a></body></html>\n'
    )
    
    # Create a .nojekyll file to prevent GitHub Pages from ignoring files starting with _, e.g. _static
    (destination / ".nojekyll").touch()


def assemble(
    source: Path,
    destination: Path,
    version: str,
    base_url: str,
    legacy_manifest: Path,
    legacy_site: Path | None = None,
    preserve_legacy: bool = False,
    doxygen_source: Path | None = None,
) -> None:
    """Combine current documentation builds with previously published versions.

    Args:
        source: Directory containing the newly built Sphinx HTML.
        destination: Root of the persistent site to update.
        version: Version being published, either ``develop`` or a release tag.
        base_url: Absolute root URL of the published site.
        legacy_manifest: JSON file listing historical Doxygen versions.
        legacy_site: Checkout of the old upstream gh-pages site, when needed.
        preserve_legacy: Whether to preserve upstream archives and old docs.
        doxygen_source: Directory containing newly built Doxygen HTML, if any.

    Raises:
        ValueError: If the version, URL, builds or required archives are invalid.
    """
    if version != "develop":
        release_key(version)
    parsed_url = urlsplit(base_url)
    if parsed_url.scheme not in ("http", "https") or not parsed_url.netloc:
        raise ValueError("The Pages base URL must be an absolute HTTP(S) URL")
    base_url = base_url.rstrip("/") + "/"
    validate_build(source, destination)
    if doxygen_source is not None:
        validate_build(doxygen_source, destination, is_doxygen=True)

    historical_legacy = json.loads(legacy_manifest.read_text())
    manifest_path = destination / "versions.json"
    previous = json.loads(manifest_path.read_text()) if manifest_path.exists() else []
    legacy_by_version = {
        entry["version"]: entry for entry in previous if entry.get("legacy", False)
    }
    legacy_by_version.update({entry["version"]: entry for entry in historical_legacy})
    if doxygen_source is not None and version != "develop":
        legacy_by_version[f"legacy-{version}"] = {
            "version": f"legacy-{version}",
            "name": f"{version} (Doxygen)",
            "url": f"{base_url}legacy/{version}/index.html",
            "legacy": True,
        }
    legacy = list(legacy_by_version.values())
    destination.mkdir(parents=True, exist_ok=True)

    if preserve_legacy:
        preserve_legacy_site(
            destination, legacy_site, historical_legacy,
            needs_develop_snapshot=version != "develop" or doxygen_source is None,
        )
        for entry in legacy:
            if entry["url"].startswith(LEGACY_BASE):
                path = entry["url"].removeprefix(LEGACY_BASE)
                entry["url"] = base_url + (path or "legacy/develop/index.html")

    if doxygen_source is not None:
        replace_version(doxygen_source, destination / "legacy" / version)
    if (destination / "legacy" / "develop" / "index.html").is_file():
        for entry in legacy:
            if entry["version"] == "legacy-develop":
                entry["url"] = base_url + "legacy/develop/index.html"
    for entry in legacy:
        if entry["version"].startswith("legacy-v"):
            release = entry["version"].removeprefix("legacy-")
            entry["url"] = f"{base_url}legacy/{release}/index.html"

    replace_version(source, destination / version)
    write_version_index(destination, version, base_url, previous, legacy)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--base-url", required=True)
    parser.add_argument("--legacy-manifest", type=Path, required=True)
    parser.add_argument("--legacy-site", type=Path)
    parser.add_argument("--preserve-legacy", action="store_true")
    parser.add_argument("--doxygen-source", type=Path)
    assemble(**vars(parser.parse_args()))
