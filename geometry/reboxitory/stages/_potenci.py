""" Runs POTENCI (reboxitory/vendor/potenci.py, unchanged) for reference_shifts: its random-coil
shifts for one protein sequence under one shift list's conditions.

POTENCI's own getpredshifts does the work, as its command line does. Two things around it:
  - its pKa step caches results in CSV files in the working directory (read_csv_pkaoutput,
    write_csv_pkaoutput); here they are replaced by a dictionary in memory, keyed by the whole
    sequence (POTENCI's file names keep only the first 150 residues), temperature and ionic
    strength;
  - its printing and scipy's fit warnings are silenced.
Residues other than the 20 standard ones go in as "X": POTENCI predicts nothing for them, and as
neighbours they get no neighbour correction, count as "polar" in its residue-class corrections and
never titrate. POTENCI predicts nothing for the first and last residue of a sequence, and needs at
least five.
"""

import contextlib
import io
import warnings

from reboxitory.vendor import potenci

ONE_LETTER = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
              'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S',
              'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}
# POTENCI's atoms -> BMRB's; its HB (the mean of HB2 and HB3) is not used
ATOMS = {'CA': 'CA', 'CB': 'CB', 'C': 'C', 'N': 'N', 'H': 'H', 'HA': 'HA'}
# POTENCI's reference conditions (its Eq. 1: 298 K, pH 7)
REFERENCE_TEMPERATURE_K = 298.0
REFERENCE_PH = 7.0
# Its command line applies the pH correction only away from 7
PH_EXACT = (6.99, 7.01)
MIN_LENGTH = 5

_PKAS = {}


def _read_pkas(seq, temperature, ion, name=None):
    return _PKAS.get((seq, temperature, ion))


def _write_pkas(pkadct, seq, temperature, ion):
    _PKAS[(seq, temperature, ion)] = pkadct


potenci.read_csv_pkaoutput = _read_pkas
potenci.write_csv_pkaoutput = _write_pkas


def sequence_string(comp_ids: list) -> str:
    return ''.join(ONE_LETTER.get(c, 'X') for c in comp_ids)


def predict(seq: str, temperature_k: float, ph: float, ionic_strength_m: float) -> dict:
    """ {(1-based position, BMRB atom): shift} by POTENCI for seq (one-letter codes, X for any other
    residue) at temperature_k, ph (None: no pH correction) and ionic_strength_m (molar). """

    use_ph = ph is not None and not PH_EXACT[0] <= ph <= PH_EXACT[1]
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter('ignore')
        shifts = potenci.getpredshifts(seq, temperature_k, ph if ph is not None else REFERENCE_PH,
                                       ionic_strength_m, usephcor=use_ph)
    return {(position, ATOMS[atom]): float(value)
            for (position, _), atoms in shifts.items() for atom, value in atoms.items()
            if atom in ATOMS and value is not None}


def run_job(job: tuple) -> tuple:
    """ One sequence at one temperature and ionic strength, at each of several pHs (the pKa step,
    the slow part, is shared): job = (seq, temperature_k, ionic_strength_m, [ph or None, ...]).
    Returns (job, status, {ph: predictions}, reference predictions at 298 K and pH 7). """

    seq, temperature_k, ionic_strength_m, phs = job
    if len(seq) < MIN_LENGTH:
        return job, 'too short', {}, {}
    try:
        reference = predict(seq, REFERENCE_TEMPERATURE_K, None, ionic_strength_m)
        return job, 'ok', {ph: predict(seq, temperature_k, ph, ionic_strength_m) for ph in phs}, reference
    except Exception as error:  # noqa: BLE001 - one sequence must not stop the release
        return job, 'failed: %s' % str(error)[:200], {}, {}
    finally:
        _PKAS.clear()


def tables() -> dict:
    """ POTENCI's own tables, as it parsed them: central shifts {comp: {atom: value}} at 298 K and
    pH 7, neighbour corrections {comp: {atom: {offset: value}}}, temperature coefficients {comp:
    {atom: ppb/K}}; BMRB residue and atom names. """

    three = {v: k for k, v in ONE_LETTER.items()}
    offsets = (2, 1, -1, -2)  # the order of POTENCI's NEICORRS lists (predPentShift's allneipos)
    central = {three[aa]: {ATOMS[a]: v for a, v in atoms.items() if a in ATOMS and v is not None}
               for aa, atoms in potenci.CENTSHIFTS.items()}
    neighbours = {three[aa]: {ATOMS[a]: dict(zip(offsets, v)) for a, v in atoms.items() if a in ATOMS}
                  for aa, atoms in potenci.NEICORRS.items() if aa in three}
    temperature = {}
    for atom, by_residue in potenci.TEMPCORRS.items():
        for aa, value in by_residue.items():
            temperature.setdefault(three[aa], {})[ATOMS[atom]] = value
    return {'central': central, 'neighbours': neighbours, 'temperature': temperature}
