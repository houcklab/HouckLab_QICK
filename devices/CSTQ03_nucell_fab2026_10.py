"""CSTQ03 in a neutrino cell, October 2026 fab; 2026-10-29 BFC cooldown.

Shares the fridge with devices/CSTQ03_qcage_fab2026_09.py. Naming: docs/adding_a_device.md.
Every qubit value is carried over from the 2026-10-01 cooldown's CSTQ03
(devices/archive/CSTQ03_2026_10_01.py) as a starting point for a different sample: re-measure
before trusting any of them (transmission -> spectroscopy -> Rabi -> T1/T2/T2E).
TODO before the first RFSoC run: confirm this sample's charge-line yoko address and which
RFSoC DAC/ADC lines its readout and drive use (Setup.yoko_addr, board_overrides).
"""

from qicklab.core.device import Device, Qubit, Readout, ReadoutWindow, Setup, TwpaSetup

DEVICE = Device(
    name="CSTQ03_nucell_fab2026_10",
    chip="CSTQ03",
    package="nucell",
    fab="2026-10",
    cooldown="2026-10-29",
    data_root="V:/t1Team/Data/2026-10-29_BFC_cooldown/CSTQ03_nucell_fab2026_10/RFSOC",
    cavity_min=True,  # resonator is a dip (2026-10-01 CSTQ03); check on the first transmission
    readout_window=ReadoutWindow(length_us=15, adc_offset_us=0.3),
    ss_window=ReadoutWindow(length_us=15, adc_offset_us=0.3),
    setup=Setup(
        rfsoc_host="192.168.0.103",
        rfsoc_port=8888,
        rfsoc_name="myqick",
        yoko_addr="GPIB1::9::INSTR",  # 2026-10-01 charge line; confirm for this sample
        board_overrides={},  # BASE_CONFIG: nqz 2 (readout), qubit_nqz 1
        twpa=TwpaSetup(
            yoko_addr="GPIB1::12::INSTR",
            synth_port="COM5",
            pnax_addr="GPIB0::16::INSTR",
            # 2026-11-30 rough optimum on this path (set_pump 02:38): +9.1 dB band mean over
            # 6.8-7.7 GHz (gain_compare 02:31, resolved trace 02:49); was (10.7070, -1, 0)
            pump=(10.6883, -5, 0),
            bias_ua=18,  # YOKO read-back in every 2026-11-30 run; was 13
        ),
    ),
    # 2026-10-29: all values below are the 2026-10-01 CSTQ03 ones, not measured on this sample
    # 2026-11-30: readout freqs = low-power resonator dips of the resolved PNA-X trace
    # TWPA_calibration/20261130_024922_nucell_resolved_s21.npz (-25 dBm, 100 kHz grid), 3.4-7.2 MHz
    # below the earlier values (kept in the comments); re-centre on each qubit's transmission_fit
    qubits={
        # before He: freqs += 0.3 (300 kHz) --> went down by 0.3 after the He
        1: Qubit(
            freq=2993,
            # pi at sigma 0.6: AmplitudeRabi_2026_11_03_01_28_50 (0-29600, sigma 0.6) rises to its
            # first plateau at ~22000-28000 (I fit 27714). 2026-11-29: sigma 0.1 (5747c342) reverted:
            # no Rabi at 0.1 exists, and at 0.1 the pi needs ~6 x 23000, beyond the 32767 DAC limit
            # (23000 plays ~30 deg). Re-run a Rabi before relying on the pi reference.
            gain=23000,
            sigma=0.6,
            readout=Readout(freq=6838.1, gain=3000),  # was 6841.5 (helium-era USS point)
        ),
        2: Qubit(
            freq=3755,
            gain=3800,
            sigma=0.2,
            readout=Readout(freq=7504.6, gain=1500),  # was 7511.3
        ),
        3: Qubit(
            freq=2512,
            gain=5000,
            sigma=0.2,
            # ss_window 150 us (2026-11-05): USS parity d ~0.8 sigma at 15 us, ~sqrt(10) more
            # here; 150.3 us tone = 64.6k of the 65535-cycle limit at 430.08 MHz (200 us fails)
            readout=Readout(
                freq=6962.7,  # was 6967.95
                gain=1500,
                # ss_window=ReadoutWindow(length_us=45, adc_offset_us=0.3),
            ),
        ),
        4: Qubit(
            freq=3826.5,
            gain=4900,
            sigma=0.1,
            readout=Readout(freq=7644.0, gain=1200),  # was 7651.2
        ),
        5: Qubit(
            freq=2382.84,
            gain=4200,
            sigma=0.2,
            readout=Readout(freq=7142.1, gain=1500),  # was 7146.7
        ),
        6: Qubit(
            freq=3162,
            gain=8000,
            sigma=0.04,
            readout=Readout(freq=7328.4, gain=1000),  # was 7334.0
        ),
    },
)
