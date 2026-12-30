"""Checks on packaging: declared dependencies and default paths."""
import ast
import hashlib
import re
import sys
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

# Import names that differ from the distribution name.
DISTRIBUTION = {
    "google": "google-auth",
    "googleapiclient": "google-api-python-client",
    "progressbar": "progressbar2",
}


@pytest.fixture(scope="module")
def project():
    with open(ROOT / "pyproject.toml", "rb") as f:
        return tomllib.load(f)


def _imported_modules():
    names = set()
    for path in (ROOT / "progenitors").rglob("*.py"):
        if "legacy" in path.parts:
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                names.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.level == 0:
                names.add(node.module.split(".")[0])
    return names - set(sys.stdlib_module_names) - {"progenitors"}


def test_every_import_is_a_declared_dependency(project):
    lines = list(project["project"]["dependencies"])
    lines += project["project"]["optional-dependencies"]["stsynphot"]
    declared = {re.match(r"[A-Za-z0-9_.-]+", line).group(0) for line in lines}
    needed = {DISTRIBUTION.get(name, name) for name in _imported_modules()}
    assert needed <= declared


def test_default_metadata_dir(tmp_path, monkeypatch):
    from progenitors.util import default_metadata_dir

    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "home"))
    site_packages = tmp_path / "site-packages"
    site_packages.mkdir()
    assert default_metadata_dir(str(site_packages)) == str(
        tmp_path / "home" / "progenitors" / "metadata")
    (site_packages / "pyproject.toml").touch()  # now a source checkout
    assert default_metadata_dir(str(site_packages)) == str(
        site_packages / "progenitors" / "metadata")


def test_dangling_metadata_link_is_reported(tmp_path):
    from progenitors.env_config import validate_metadata_dir

    validate_metadata_dir(str(tmp_path / "not_created_yet"))
    link = tmp_path / "metadata"
    link.symlink_to(tmp_path / "unmounted")
    with pytest.raises(SystemExit):
        validate_metadata_dir(str(link))


def test_dust_maps_fall_back_to_the_mirror(tmp_path, monkeypatch):
    dustmaps_sfd = pytest.importorskip("dustmaps.sfd")
    from progenitors import sfd_dust

    def refuse():
        raise OSError("429 Too Many Requests")

    class Reply:
        content = b"map"

        def raise_for_status(self):
            pass

    monkeypatch.setattr(dustmaps_sfd, "data_dir", lambda: str(tmp_path))
    monkeypatch.setattr(dustmaps_sfd, "fetch", refuse)
    monkeypatch.setattr(sfd_dust.requests, "get", lambda *a, **k: Reply())
    with pytest.raises(RuntimeError, match="checksum"):
        sfd_dust.import_dustmap()
    assert not list((tmp_path / "sfd").iterdir())

    digest = hashlib.sha256(b"map").hexdigest()
    monkeypatch.setattr(sfd_dust, "SFD_SHA256", {"a.fits": digest})
    sfd_dust.import_dustmap()
    assert (tmp_path / "sfd" / "a.fits").read_bytes() == b"map"
