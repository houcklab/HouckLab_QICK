"""CSTQ03 in a Qcage, September 2026 fab; 2026-10-29 BFC cooldown.

Shares the fridge with devices/CSTQ03_nucell_fab2026_10.py. Naming: docs/adding_a_device.md.
Every qubit value is carried over from the 2026-10-01 cooldown's CSTQ03
(devices/archive/CSTQ03_2026_10_01.py) as a starting point: re-measure before trusting any of
them (transmission -> spectroscopy -> Rabi -> T1/T2/T2E).
TODO before the first RFSoC run: confirm this sample's charge-line yoko address and which
RFSoC DAC/ADC lines its readout and drive use (Setup.yoko_addr, board_overrides). Both files
start with the same Setup, which cannot be right for two samples measured at once.
"""

from qicklab.core.device import Device, ParityParams, Qubit, Readout, ReadoutWindow, Setup, TwpaSetup

DEVICE = Device(
    name="CSTQ03_qcage_fab2026_09",
    chip="CSTQ03",
    package="qcage",
    fab="2026-09",
    cooldown="2026-10-29",
    data_root="V:/t1Team/Data/2026-10-29_BFC_cooldown/CSTQ03_qcage_fab2026_09/RFSOC",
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
            pump=(10.7165, -5.5, 1),  # 2026-10-01 point; recalibrate (docs/experiments/twpa.md)
            bias_ua=0,  # set after this cooldown's flux_sweep
        ),
    ),
    # 2026-11-26: all six qubits measured on this sample (user-approved update). Q2, Q4, Q5 and Q6 lie in
    # Nyquist zone 2 (above fs/2 = 3440.64 MHz): their pi gains were calibrated with qubit_nqz 2, so they
    # carry drive_nqz=2 and every step that pulses them sets the qubit DAC to zone 2. The zone-1 image
    # path (board default qubit_nqz 1) needs the image frequency and gain in `notes` instead.
    qubits={
        1: Qubit(
            # charge-parity doublet midpoint at the gate plateau center (branches 3270.8 / 3268.9, eps01 1.8-2.0
            # MHz, gate period 6.37 mV = the splitting period cd_period_mv, one e; 2e is 12.74 mV);
            # broadband pi at sigma 0.02 drives both branches
            freq=3269.87,
            gain=4000,
            sigma=0.02,
            readout=Readout(freq=6853.8, gain=3000, kappa_mhz=1.28),
            t1_us=163.0,
            parity=ParityParams(df_mhz=1.9, f_upper_mhz=3270.82, cd_max_mhz=1.9, cd_period_mv=6.37, calibrated=True,
                                p_e_state0=0.2, p_e_state1=0.9),
            notes="2026-11-26: USS parity read 6853.8 MHz / 3000 / 15 us (qubit-state read: gain 1000); f12 A 2930.6, "
                  "B 2966 MHz; T2* 1.5, T2E 2.3 us (thermal-photon limited); MR tau 0.26 us at the midpoint",
        ),
        2: Qubit(
            # 2026-11-26: real f01 in zone 2 (ac-Stark direction + direct zone-2 drive); 2387.63 MHz is its image.
            # 2026-11-27: f01 4493.65 +- 0.03 MHz from two Ramseys that agree (zone-2 direct,
            # Coherence_2026_11_27_09_47_08: 4493.66; zone-1 image, ConditionalSequence_2026_11_26_02_31_21:
            # fs - 2387.65 = 4493.63); was 4493.21 (zone-2 spectroscopy). The pi gain (sigma 0.02) was
            # calibrated 0.44 MHz off; negligible at its bandwidth.
            freq=4493.65,
            gain=2274,
            sigma=0.02,
            drive_nqz=2,
            readout=Readout(freq=7524.5, gain=1000, kappa_mhz=1.71),
            t1_us=161.0,
            notes="zone 2 (qubit_nqz 2). With qubit_nqz 1: request 2387.63 MHz (image), pi gain 3771. T2E 7.0-7.5 us; "
                  "2chi -2.44 MHz; alpha -286.5 +- 1 MHz (f12 4207.1 by pi01-probe-pi01, f02/2 about 4348-4351, "
                  "Anharmonicity_2026_11_27_09_28_00)",
        ),
        3: Qubit(
            # charge-parity doublet midpoint (eps01 1.04 MHz, gate period 8.0 mV = splitting period, from the
            # 26 Nov gate-map fit P; drift-limited, by eye ~6.5 mV); selective pulses (the zone-2
            # image of a broadband pulse lies 7 MHz away)
            freq=3437.55,
            gain=2050,
            sigma=0.1,
            readout=Readout(freq=6964.7, gain=3500, kappa_mhz=1.97),
            t1_us=230.0,
            parity=ParityParams(df_mhz=1.04, f_upper_mhz=3438.08, cd_max_mhz=1.04, cd_period_mv=8.0, calibrated=True,
                                mr_sigma_us=0.1, mr_gain=2050, mr_pi2_gain=1025),
            notes="2026-11-26: parity (herald) read 6964.70 MHz / 3500; qubit-state read gain 1000-1500 (weak, d 1.7-2.4); "
                  "MR tau 0.44 us at 90 deg; T2E 3.4 us; 2chi -2.86 MHz",
        ),
        4: Qubit(
            freq=4879.94,
            gain=2219,
            sigma=0.02,
            drive_nqz=2,
            readout=Readout(freq=7668.3, gain=1000, kappa_mhz=3.50),
            t1_us=118.0,
            notes="2026-11-26: zone 2 (qubit_nqz 2; the zone-1 image path only saturates). +1.0 MHz satellite from an "
                  "intermittent slow fluctuator. T2E 7.0 us; 2chi -2.30 MHz",
        ),
        5: Qubit(
            freq=4107.01,
            gain=4549,
            sigma=0.02,
            drive_nqz=2,
            readout=Readout(freq=7162.6, gain=1000, kappa_mhz=1.95),
            t1_us=168.0,
            notes="2026-11-26: zone 2 (qubit_nqz 2). With qubit_nqz 1: request 2774.5 MHz (image), pi gain 6922. "
                  "Readout 2chi drifts (-3.2 to -2.2 MHz over minutes). T2E 6.5 us",
        ),
        6: Qubit(
            # 2026-11-26: real f01 in zone 2 (ac-Stark direction + direct zone-2 drive); 2420.67 MHz is its image.
            # 2026-11-27: f01 4460.61 +- 0.01 MHz from two Ramseys that agree (zone-2 direct at 4460.60,
            # Coherence_2026_11_27_09_42_26, detuning +0.009 MHz; zone-1 image fs - 2420.67); was 4459.71 (zone-2
            # spectroscopy, 0.9 MHz off). The pi gain (sigma 0.02) was calibrated 0.9 MHz off; negligible
            # at its bandwidth.
            freq=4460.61,
            gain=3006,
            sigma=0.02,
            drive_nqz=2,
            readout=Readout(freq=7353.7, gain=1000, kappa_mhz=1.62),
            t1_us=99.0,
            notes="zone 2 (qubit_nqz 2). With qubit_nqz 1: request 2420.67 MHz (image), pi gain 5470. Two-level USS "
                  "signal at 7354.25 MHz / 3500 (parity not validated; not seen 27 Nov at 7353.7). T2E 3.3 us; 2chi -2.90 MHz; "
                  "alpha -284.9 +- 1 MHz (f12 4175.7 by pi01-probe-pi01, f02/2 about 4316-4319, "
                  "Anharmonicity_2026_11_27_09_32_11)",
        ),
    },
)
