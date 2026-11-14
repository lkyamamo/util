"""Writers for VASP output files."""


def write_oszicar(path, steps, electronic_lines=3):
    """Write an MD OSZICAR: per ionic step, a few electronic (DAV) lines, then the ionic line.

    steps  list of dicts with keys N, T, E, F, E0, EK, SP, SK, written in VASP's own format, e.g.
           "      1 T=   310. E= -.23841543E+04 F= -.23994930E+04 E0= -.23990516E+04  EK= 0.15339E+02 SP= ..."
    """
    with open(path, "w") as f:
        f.write("       N       E                     dE             d eps       ncg     rms          rms(c)\n")
        for s in steps:
            for k in range(1, electronic_lines + 1):
                f.write(f"DAV:   {k}    -0.239952096206E+04   -0.23995E+04   -0.83039E-01  2176   0.101E+00\n")
            f.write(f"{s['N']:7d} T= {s['T']:5.0f}. E= {_vasp(s['E'], 8)} F= {_vasp(s['F'], 8)} "
                    f"E0= {_vasp(s['E0'], 8)}  EK= {s['EK']:.5E} SP= {s['SP']:.2E} SK= {s['SK']:.2E}\n")


def _vasp(value, digits):
    """VASP's Fortran E format with a leading '.', e.g. -.23841543E+04."""
    mantissa, exponent = f"{value:.{digits - 1}E}".split("E")
    m = float(mantissa) / 10
    e = int(exponent) + 1
    sign = "-" if m < 0 else ""
    return f"{sign}.{f'{abs(m):.{digits}f}'[2:]}E{e:+03d}"
