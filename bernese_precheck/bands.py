"""GNSS frequency-band labels derived from RINEX-3 observation codes.

Reports and plots show bands (L1, L2, B1I, B3I, ...), not RINEX signal
or channel codes (L1C, L2X, C2I, ...).  The mapping reuses the RINEX code
table already shipped with the vendor parameter file.
"""

from .vendor.gnssParameter import obsCodes

# BeiDou legacy bands are labelled by their signal name, matching the
# convention used by the precision analysis (B1I / B2I / B3I).
_COMPACT_BAND_NAMES = {
    "C": {"B1": "B1I", "B2": "B2I", "B3": "B3I"},
}

SYSTEM_NAMES = {
    "G": "GPS", "C": "BDS", "E": "Galileo", "S": "SBAS",
    "J": "QZSS", "I": "IRNSS", "R": "GLONASS",
}


def band(system, code):
    """Return the band label for a RINEX observation code.

    Examples: ('G', 'L1C') -> 'L1', ('C', 'L2I') -> 'B1I',
    ('C', 'L2I-L6I') -> 'B1I-B3I'.  Codes starting with C/L/S/P are
    accepted, so carrier, pseudorange and strength codes all map alike.
    """
    if not code:
        return code
    if "-" in code:
        return "-".join(band(system, part) for part in code.split("-"))
    system = str(system).upper()
    suffix = code[1:] if code[0] in "CLSP" and len(code) > 1 else code
    if not suffix:
        return code
    probe = "L" + suffix
    resolved = next((name for name, codes in obsCodes.get(system, {}).items()
                     if probe in codes), None)
    if resolved is None and system == "R" and suffix[0] in "12346":
        # GLONASS FDMA: the RINEX band digit identifies the carrier.
        resolved = "L" + suffix[0]
    if resolved is None:
        return "L" + suffix[0] if suffix[0].isdigit() else code
    return _COMPACT_BAND_NAMES.get(system, {}).get(resolved, resolved)


def band_label(system, code, full_system=False):
    """Return ``"系统 频段"``; full_system uses GPS/BDS instead of G/C."""
    prefix = SYSTEM_NAMES.get(str(system).upper(), system) if full_system else system
    return f"{prefix} {band(system, code)}"
