# studies/readout_pulse_shaping -- study workflow (compute). See ../../CONVENTIONS.md.
#
# Requires a driven resonator (readout; former category driven_r). Analytic
# intracavity field for Square / TwoStep / ThreeStep readout pulses with
# optional amp+phase correction.

module ReadoutStudy

    using SCQ
    export run_readout

    """
        run_readout(cfg) -> NamedTuple

    `cfg` from `load_readout_config`. Returns the `shaped_readout_field` result
    `(t, a, n, pulse_timeamp, ti, tf)` for the configured pulse.
    """
    function run_readout(cfg)
        res   = ResonatorPhyParams(;          cfg.resonator.physicsParams...)
        wg    = ResonatorWaveguidePhyParams(; cfg.waveguide.physicsParams...)
        drive = DrivingPhyParams(;            cfg.drive.physicsParams...)
        pulse = PulseShapeParams(;            cfg.pulse...)
        return shaped_readout_field(res, wg, drive, pulse)
    end

end # module ReadoutStudy
