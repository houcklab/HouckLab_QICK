"""What the present firmware can hold, checked before a program is sent to the board.

tProc v1 keeps its program in a block memory of 8192 words of 64 bits (the ZCU216 firmware file
packaged with qick: axi_bram_ctrl MEM_DEPTH 8192). A longer program fails on the board while it
is copied, with "could not broadcast input array", which reads like a network hiccup and is
retried as one; the synthetic board reports 65536 (the size in bytes) and lets it pass a dry run.
`check_program(prog)` raises with the numbers instead. Call it at the end of a program's
constructor or before `acquire`. docs/dev/READINESS.md lists what would lift each limit.
"""

TPROC_V1_PMEM_WORDS = 8192


class FirmwareLimitError(ValueError):
    """The program asks for more than the board has."""


def program_words(prog):
    """Length of the compiled program in 64-bit words."""
    if not getattr(prog, "binprog", None):
        prog.compile()
    return len(prog.binprog)


def program_word_limit(soccfg):
    return min(TPROC_V1_PMEM_WORDS, int(soccfg["tprocs"][0]["pmem_size"]))


def check_program(prog, hint="shorten the sequence or split it into several programs"):
    """Raise FirmwareLimitError when the program or an envelope does not fit; return the words."""
    words, limit = program_words(prog), program_word_limit(prog.soccfg)
    if words > limit:
        raise FirmwareLimitError(
            f"the program has {words} instructions, the tProc v1 program memory holds {limit}: "
            f"{hint}"
        )
    for ch, held in enumerate(prog.envelopes):
        samples, room = held["next_addr"], prog.soccfg["gens"][ch]["maxlen"]
        if samples > room:
            raise FirmwareLimitError(
                f"generator {ch} is given {samples} envelope samples, its memory holds {room}: "
                "use fewer or shorter envelopes"
            )
    return words
