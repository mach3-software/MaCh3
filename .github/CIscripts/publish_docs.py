"""Assemble a persistent Pages tree from one independently built Sphinx version."""

import argparse
import html
import json
import logging
import re
import shutil
from pathlib import Path
from urllib.parse import urlsplit


LEGACY_BASE = "https://mach3-software.github.io/MaCh3/"
# Regular expression to match semantic version tags of the form vMAJOR.MINOR.PATCH
RELEASE = re.compile(r"v(\d+)\.(\d+)\.(\d+)")


def release_key(version):
    """Sort release versions numerically."""
    match = RELEASE.fullmatch(version)
    if match is None:
        raise ValueError(f"Expected a vMAJOR.MINOR.PATCH tag: {version}")
    major, minor, patch = match.groups()
    return int(major), int(minor), int(patch)


def validate_build(source, destination, *, is_doxygen=False):
    kind = "Doxygen " if is_doxygen else ""
    if not (source / "index.html").is_file():
        raise ValueError(f"No built {kind}documentation at {source}")

    source_path = source.resolve()
    destination_path = destination.resolve()
    if (
        source_path == destination_path
        or destination_path in source_path.parents
        or source_path in destination_path.parents
    ):
        raise ValueError(f"The {kind}build source must be outside the persistent site")


def preserve_legacy_site(destination, legacy_site, historical_legacy, needs_develop_snapshot):
    """Copy the upstream Doxygen archives and old development site when needed."""
    archive_path = destination / ".Archive"
    snapshot_path = destination / "legacy" / "develop"
    needs_archive = not archive_path.is_dir()
    needs_snapshot = needs_develop_snapshot and not (snapshot_path / "index.html").is_file()

    if needs_archive or needs_snapshot:
        if legacy_site is None or not (legacy_site / "index.html").is_file():
            raise ValueError("The first upstream deployment needs a legacy gh-pages checkout")

    if needs_archive:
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


def replace_version(source, target):
    if target.exists():
        shutil.rmtree(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(source, target)


def write_version_index(destination, version, base_url, previous, legacy):
    """Update the version selector and redirect to the preferred Sphinx version."""
    versions = {}
    for entry in previous:
        if not entry.get("legacy", False):
            name = entry["version"]
            if name == "develop" or RELEASE.fullmatch(name):
                versions[name] = entry
            else:
                logging.warning("Ignoring unsupported previously published version: %s", name)
    versions[version] = {"version": version, "name": version, "url": base_url + version + "/"}
    for name, entry in versions.items():
        entry["url"] = base_url + name + "/"
        entry["name"] = name
        entry.pop("preferred", None)
    releases = sorted(
        (name for name in versions if name != "develop"),
        key=release_key, reverse=True,
    )
    preferred = releases[0] if releases else "develop"
    versions[preferred]["preferred"] = True
    if releases:
        versions[preferred]["name"] = f"{preferred} (stable)"
    ordered = ([versions["develop"]] if "develop" in versions else []) + [
        versions[name] for name in releases
    ]
    ordered.extend(entry for entry in legacy if entry["version"] not in versions)
    (destination / "versions.json").write_text(json.dumps(ordered, indent=2) + "\n")
    url = html.escape(base_url + preferred + "/", quote=True)
    (destination / "index.html").write_text(
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<title>MaCh3 documentation</title>'
        f'<meta http-equiv="refresh" content="0; url={url}"></head>'
        f'<body><a href="{url}">Open MaCh3 documentation</a></body></html>\n'
    )
    (destination / ".nojekyll").touch()


def assemble(
    source, destination, version, base_url, legacy_manifest,
    legacy_site=None, preserve_legacy=False, doxygen_source=None,
):
    """Combine the current builds with previously published documentation."""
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
