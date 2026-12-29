import re
import subprocess
import sys
import tomllib
from importlib.metadata import distribution
from pathlib import Path

import pytest

import kffractbias
import locuskit

ROOT = Path(__file__).resolve().parents[1]
PROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
SHIM = tomllib.loads((ROOT / "compat/kffractbias/pyproject.toml").read_text(encoding="utf-8"))[
    "project"
]


def _declared_version(path: Path) -> str:
    match = re.search(
        r"^version\s*[:=]\s*[\"']?([^\"'\s]+)", path.read_text(encoding="utf-8"), re.MULTILINE
    )
    assert match is not None
    return match.group(1)


def test_version_metadata_stays_synchronized() -> None:
    expected = PROJECT["version"]
    assert _declared_version(ROOT / "CITATION.cff") == expected
    assert locuskit.__version__ == kffractbias.__version__ == expected
    lock = tomllib.loads((ROOT / "uv.lock").read_text(encoding="utf-8"))
    (locked_project,) = (
        package
        for package in lock["package"]
        if package["name"] == PROJECT["name"] and package["source"] == {"editable": "."}
    )
    assert locked_project["version"] == expected


def test_locuskit_provides_both_console_scripts() -> None:
    scripts = distribution("locuskit").entry_points.select(group="console_scripts")
    installed = {entry.name: entry.value for entry in scripts}
    for name in ("locuskit", "kffractbias"):
        assert installed[name] == PROJECT["scripts"][name] == f"{name}.cli:main"


def test_compatibility_metadata_tracks_locuskit() -> None:
    assert SHIM["version"] == PROJECT["version"]
    assert SHIM["dependencies"] == [f"locuskit=={PROJECT['version']}"]


def test_compatibility_extras_pin_locuskit_version() -> None:
    extras = SHIM["optional-dependencies"]
    assert extras.keys() <= PROJECT["optional-dependencies"].keys()
    assert extras == {
        extra: [f"locuskit[{extra}]=={PROJECT['version']}"] for extra in ("plot", "compare", "all")
    }


@pytest.mark.parametrize("flags", [("-O",), ()], ids=["-O", "PYTHONOPTIMIZE"])
def test_distribution_check_requires_assertions(flags, monkeypatch) -> None:
    if not flags:
        monkeypatch.setenv("PYTHONOPTIMIZE", "1")
    result = subprocess.run(
        [sys.executable, *flags, ROOT / "scripts/check_distribution.py"],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert "require assertions" in result.stderr
