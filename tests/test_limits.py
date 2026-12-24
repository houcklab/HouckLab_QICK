"""qicklab.core.limits: a program the board cannot hold is refused before it is sent."""

import numpy as np
import pytest
from qick import AveragerProgram

from qicklab.core.fakes import FakeSocCfg
from qicklab.core.limits import (
    TPROC_V1_PMEM_WORDS,
    FirmwareLimitError,
    check_program,
    program_words,
)


class _Long(AveragerProgram):
    def initialize(self):
        self.declare_gen(ch=1, nqz=1)
        self.declare_readout(ch=0, length=100, freq=100.0)
        for k in range(self.cfg.get("envelopes", 0)):
            self.add_envelope(1, f"e{k}", idata=np.zeros(4096), qdata=np.zeros(4096))

    def body(self):
        for _ in range(self.cfg["n"]):
            self.synci(1)
        self.trigger(adcs=[0])


def test_program_length_is_counted_and_refused_above_the_memory():
    soccfg = FakeSocCfg()
    empty = program_words(_Long(soccfg, {"reps": 1, "n": 0}))
    room = TPROC_V1_PMEM_WORDS - empty
    assert check_program(_Long(soccfg, {"reps": 1, "n": room})) == TPROC_V1_PMEM_WORDS
    with pytest.raises(FirmwareLimitError, match="8193 instructions.*holds 8192"):
        check_program(_Long(soccfg, {"reps": 1, "n": room + 1}))


def test_a_board_with_less_memory_sets_the_limit():
    soccfg = FakeSocCfg()
    soccfg["tprocs"][0]["pmem_size"] = 1024
    with pytest.raises(FirmwareLimitError, match="holds 1024"):
        check_program(_Long(soccfg, {"reps": 1, "n": 1100}))


def test_envelope_memory():
    soccfg = FakeSocCfg()
    check_program(_Long(soccfg, {"reps": 1, "n": 1, "envelopes": 16}))
    with pytest.raises(FirmwareLimitError, match="generator 1 is given 69632 envelope samples"):
        check_program(_Long(soccfg, {"reps": 1, "n": 1, "envelopes": 17}))
