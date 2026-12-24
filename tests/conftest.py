import sys
from pathlib import Path

# The code under test imports itself (qicklab.*, tests.*) from the repo root.
REPO = str(Path(__file__).resolve().parents[1])
if REPO not in sys.path:
    sys.path.insert(0, REPO)

import functools  # noqa: E402
import os  # noqa: E402

import pytest  # noqa: E402


def _on_share(path):
    """True for the lab share (drive V:) and any UNC path."""
    try:
        text = os.fspath(path)
    except TypeError:  # an open file descriptor
        return False
    text = os.fsdecode(text).replace("/", "\\")
    return text[:2].upper() == "V:" or (text.startswith("\\\\") and text[2:4] not in ("?\\", ".\\"))


def _refuse_share(owner, name):
    real = getattr(owner, name)

    @functools.wraps(real)
    def guarded(path=".", *args, **kwargs):
        if _on_share(path):
            raise AssertionError(f"a test reached for the lab share: {name}({path!r})")
        return real(path, *args, **kwargs)

    setattr(owner, name, guarded)


# A device file's data_root is on the share. A dry run of an unchanged device file asks there for
# cache files, which no test may do, not even as an existence check: the call is refused before it
# is made. Give the device a temporary data_root (dataclasses.replace(DEVICE, data_root=...)).
for _name in ("stat", "lstat", "listdir", "scandir", "mkdir", "makedirs"):
    _refuse_share(os, _name)
for _name in ("exists", "lexists", "isfile", "isdir"):
    _refuse_share(os.path, _name)


@pytest.fixture(scope="session")
def _twpa_state_sandbox_dir(tmp_path_factory):
    return tmp_path_factory.mktemp("twpa_state_sandbox")


@pytest.fixture(autouse=True)
def _twpa_state_log_sandbox(monkeypatch, _twpa_state_sandbox_dir):
    """No test may append to the real TWPA state log (qicklab.twpa.common.TWPA_STATE_DIR).

    Any test that runs a qicklab.twpa main() (set_bias, flux_sweep, ...) would otherwise write a
    made-up line to the lab's provenance record whenever the data drive is mapped. Tests that read
    the log redirect it again to their own tmp_path."""
    monkeypatch.setattr("qicklab.twpa.common.TWPA_STATE_DIR", str(_twpa_state_sandbox_dir))
