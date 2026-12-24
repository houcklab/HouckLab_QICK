"""tests/conftest.py refuses a path on the lab share before the call is made."""

import os
import types

import pytest

from tests.conftest import _on_share, _refuse_share


@pytest.mark.parametrize(
    ("path", "share"),
    [
        ("V:/t1Team/Data", True),
        ("v:\\t1Team", True),
        ("V:", True),
        (r"\\server\share\x", True),
        ("//server/share/x", True),
        (r"\\?\C:\long\path", False),
        ("C:/data", False),
        ("relative/V:", False),
        (3, False),
    ],
)
def test_share_paths_are_recognized(path, share):
    assert _on_share(path) is share


def test_the_call_is_never_made():
    calls = []
    owner = types.SimpleNamespace(stat=calls.append)
    _refuse_share(owner, "stat")
    with pytest.raises(AssertionError, match="reached for the lab share"):
        owner.stat("V:/x")
    assert calls == []
    owner.stat("C:/x")
    assert calls == ["C:/x"]


@pytest.mark.parametrize("name", ["stat", "lstat", "listdir", "scandir", "mkdir", "makedirs"])
def test_os_is_covered(name):
    assert hasattr(getattr(os, name), "__wrapped__")


@pytest.mark.parametrize("name", ["exists", "lexists", "isfile", "isdir"])
def test_os_path_is_covered(name):
    assert hasattr(getattr(os.path, name), "__wrapped__")
