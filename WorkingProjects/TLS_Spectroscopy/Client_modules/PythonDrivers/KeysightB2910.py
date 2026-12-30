"""Driver for the Keysight B2910-series precision source/measure unit (single channel).

Written for a B2910CL at USB0::10893::9220::MY65150190::0::INSTR (vendor 10893 = 0x2A8D Keysight,
product 9220 = 0x2404). Uses B2900-series SCPI (:SOURce / :SENSe / :MEASure / :OUTPut).
Verify the commands against the B2910CL programming guide before relying on them.

Safety behaviour (nothing is ever applied implicitly):
  * Opening the connection does NOT reset the instrument or change its output state.
  * set_voltage() only programs the level; it ramps when the output is already on, and refuses
    values beyond the software voltage limit.
  * output_on() requires an explicit current compliance and ramps up from 0 V by default.
  * measure_current()/measure_voltage() refuse to run with the output off, because a spot
    measurement can switch the output on by itself.
  * close() leaves the output exactly as it is; use shutdown() to ramp to 0 V and switch off.

Example (not run here):
    smu = KeysightB2910('USB0::10893::9220::MY65150190::0::INSTR', voltage_limit=2.0)
    smu.configure_voltage_source(current_compliance=1e-3, nplc=1)
    smu.set_voltage(0.0)
    smu.output_on()                # ramps 0 -> programmed level
    smu.set_voltage(0.5)           # ramps while on
    print(smu.get_current())       # amps, new spot measurement (output must be on)
    print(smu.get_current(new_measurement=False))  # amps, last reading, no new measurement
    smu.shutdown()                 # ramp to 0 V, output off
    smu.close()
"""
import time

import numpy as np
import pyvisa as visa

DEFAULT_ADDRESS = 'USB0::10893::9220::MY65150190::0::INSTR'


class KeysightB2910Error(RuntimeError):
    pass


class KeysightB2910:
    ramp_step_V = 0.002        # voltage increment while ramping with the output on
    ramp_interval_s = 0.005    # dwell per increment (same defaults as the YOKOGS200 driver)

    def __init__(self, address=DEFAULT_ADDRESS, voltage_limit=10.0, timeout_ms=10_000,
                 resource_manager=None, verify_idn=True):
        """Open a session. Does not reset the instrument or touch its output.

        voltage_limit: software limit (V) on any programmed level; the instrument itself can go much higher.
        """
        self.address = address
        self.voltage_limit = float(voltage_limit)
        rm = resource_manager or visa.ResourceManager()
        try:
            self.session = rm.open_resource(address)
        except visa.Error as exc:
            raise KeysightB2910Error(f"Could not open '{address}': {exc}") from exc
        self.session.timeout = int(timeout_ms)
        self.session.read_termination = '\n'
        self.session.write_termination = '\n'
        self.idn = None
        if verify_idn:
            self.idn = self.query('*IDN?')
            if 'B29' not in self.idn.upper():
                raise KeysightB2910Error(f'Unexpected instrument at {address}: {self.idn}')

    # ------------------------------------------------------------------ low level
    def write(self, command):
        self.session.write(command)

    def query(self, command):
        return self.session.query(command).strip()

    def get_errors(self):
        """Drain the instrument error queue; returns a list of error strings (empty if none)."""
        errors = []
        for _ in range(50):
            reply = self.query(':SYSTem:ERRor:NEXT?')
            code = int(reply.split(',', 1)[0])
            if code == 0:
                break
            errors.append(reply)
        return errors

    def check_errors(self, context=''):
        errors = self.get_errors()
        if errors:
            raise KeysightB2910Error(f'Instrument error{(" after " + context) if context else ""}: {errors}')

    # ------------------------------------------------------------------ configuration
    def configure_voltage_source(self, current_compliance, nplc=1.0, auto_range=True):
        """Voltage-source / current-measure setup. Does not change the output state.

        current_compliance: current limit (A) the source will not exceed (required, no default).
        nplc: current-measurement integration time in power-line cycles.
        """
        current_compliance = float(current_compliance)
        if not 0 < current_compliance <= 0.1:
            raise ValueError('current_compliance must be in (0, 0.1] A')
        self.write(':SOURce:FUNCtion:MODE VOLTage')
        if auto_range:
            self.write(':SOURce:VOLTage:RANGe:AUTO ON')
        self.write(f':SENSe:CURRent:PROTection {current_compliance:.6g}')
        self.write(':SENSe:FUNCtion "CURRent"')
        if auto_range:
            self.write(':SENSe:CURRent:RANGe:AUTO ON')
        self.write(f':SENSe:CURRent:NPLCycles {float(nplc):.6g}')
        self.check_errors('configure_voltage_source')
        self._compliance = current_compliance

    def get_current_compliance(self):
        return float(self.query(':SENSe:CURRent:PROTection?'))

    def compliance_tripped(self):
        """True if the current limit is (or was) active on the last measurement."""
        return bool(int(float(self.query(':SENSe:CURRent:PROTection:TRIPped?'))))

    # ------------------------------------------------------------------ output
    def is_output_on(self):
        return bool(int(float(self.query(':OUTPut:STATe?'))))

    def output_on(self, ramp_from_zero=True):
        """Switch the output on. With ramp_from_zero, the level is set to 0 V first and then ramped
        to the previously programmed value, so the device never sees a voltage step."""
        if self.query(':SOURce:FUNCtion:MODE?').upper() not in ('VOLT', 'VOLTAGE'):
            raise KeysightB2910Error('Source is not in voltage mode; call configure_voltage_source() first')
        if getattr(self, '_compliance', None) is None:
            raise KeysightB2910Error('No current compliance set by this driver; call configure_voltage_source() first')
        if self.is_output_on():
            return
        target = self.get_voltage()
        self._check_limit(target)
        if ramp_from_zero and target != 0.0:
            self.write(':SOURce:VOLTage 0')
            self.write(':OUTPut:STATe ON')
            self._ramp(0.0, target)
        else:
            self.write(':OUTPut:STATe ON')
        self.check_errors('output_on')

    def output_off(self):
        """Switch the output off at its current level (use shutdown() to ramp down first)."""
        self.write(':OUTPut:STATe OFF')

    def shutdown(self):
        """Ramp to 0 V (if on) and switch the output off."""
        if self.is_output_on():
            self.set_voltage(0.0)
        self.output_off()

    # ------------------------------------------------------------------ voltage
    def _check_limit(self, voltage):
        if not np.isfinite(voltage) or abs(voltage) > self.voltage_limit:
            raise ValueError(f'{voltage} V exceeds the software limit of +/-{self.voltage_limit} V')

    def _ramp(self, start, stop, ramp_step=None, ramp_interval=None, on_step=None):
        """Step from start to stop. on_step(level), if given, is called after each step's dwell
        (e.g. to measure); an exception from it stops the ramp at the current level."""
        step = float(ramp_step or self.ramp_step_V)
        dwell = float(self.ramp_interval_s if ramp_interval is None else ramp_interval)
        n = max(1, int(np.ceil(abs(stop - start) / step - 1e-9)))  # tolerance: 0.010/0.001 is 10.000000000000002
        for level in np.linspace(start, stop, n + 1)[1:]:
            self.write(f':SOURce:VOLTage {level:.9g}')
            time.sleep(dwell)
            if on_step is not None:
                on_step(float(level))

    def get_voltage(self):
        """Programmed source level (V), not a measurement."""
        return float(self.query(':SOURce:VOLTage?'))

    def set_voltage(self, voltage, ramp=True, ramp_step=None, ramp_interval=None, on_step=None):
        """Program the source voltage (V). Ramps when the output is on; never switches the output on.

        on_step(level): optional callback after every ramp step (only used while ramping), e.g. to measure.
        """
        voltage = float(voltage)
        self._check_limit(voltage)
        if ramp and self.is_output_on():
            self._ramp(self.get_voltage(), voltage, ramp_step, ramp_interval, on_step=on_step)
        else:
            self.write(f':SOURce:VOLTage {voltage:.9g}')
        self.check_errors('set_voltage')

    # ------------------------------------------------------------------ measurement
    def _require_output_on(self, what):
        if not self.is_output_on():
            raise KeysightB2910Error(f'Output is off; refusing to {what} (a spot measurement can enable the output). '
                                     'Call output_on() first.')

    def measure_current(self):
        """Spot current measurement (A). Requires the output to be on."""
        self._require_output_on('measure current')
        return float(self.query(':MEASure:CURRent?'))

    def measure_voltage(self):
        """Spot voltage measurement (V) at the output terminals. Requires the output to be on."""
        self._require_output_on('measure voltage')
        return float(self.query(':MEASure:VOLTage?'))

    def measure_iv(self):
        """(voltage V, current A) from back-to-back spot measurements."""
        return self.measure_voltage(), self.measure_current()

    def fetch_current(self):
        """Most recent current reading (A) already held by the instrument (:FETCh). Does not trigger a
        measurement or touch the output, so it is safe while the instrument is used from the front panel.
        Raises if the instrument has no current reading yet."""
        reply = self.query(':FETCh:CURRent?')
        errors = self.get_errors()
        if errors:
            raise KeysightB2910Error(f'No current reading available: {errors}')
        return float(reply)

    def get_current(self, new_measurement=True):
        """Measured current (A).

        new_measurement=True:  take a spot measurement now (output must be on).
        new_measurement=False: return the last reading the instrument made, without triggering one.
        """
        return self.measure_current() if new_measurement else self.fetch_current()

    # ------------------------------------------------------------------ session
    def close(self):
        """Close the VISA session; the output state is left unchanged."""
        self.session.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False

    # ------------------------------------------------------------------ YOKOGS200-style aliases
    def SetVoltage(self, voltage, rampstep=None, rampinterval=None):
        """Like YOKOGS200.SetVoltage, but never switches the output on (call OutputOn explicitly)."""
        self.set_voltage(voltage, ramp_step=rampstep, ramp_interval=rampinterval)

    def GetVoltage(self):
        return self.get_voltage()

    def GetCurrent(self, new_measurement=True):
        """MEASURED current (A). Note: YOKOGS200.GetCurrent returns the programmed source level instead."""
        return self.get_current(new_measurement)

    def OutputOn(self):
        self.output_on()

    def OutputOff(self):
        self.output_off()
