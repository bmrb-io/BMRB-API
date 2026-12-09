""" Published constants for turning the geometric factors into shifts: ring-current intensities and
scale (for ring_protons and proton_terms), and electric-field coefficients. TODO.md: E.

Each row carries its citation, and every value must be checked against the publication (or
against source code that cites it); never filled in from memory. An empty table is better than a
wrong one.

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, S
from reboxitory.stages import ReleaseStep

ENABLED = False

TABLES = {
    'ring_current_calibrations': {
        'description': 'Published ring-current calibrations: the shift is b * sum over ring types of '
                       'intensity(type) * g_<type>, in each calibration\'s own sign convention (stated in "sign").',
        'order': 'calibration, ring_name',
        'columns': [
            ('calibration', S, 'Short name, such as "case1995".'),
            ('citation', S, 'The publication.'),
            ('model', S, 'The geometric model the constants are for: haigh_mallion, johnson_bovey, ...'),
            ('ring_name', S, 'PHE, TYR, TRP5, TRP6, HIS.'),
            ('intensity', F, 'Relative ring-current intensity.'),
            ('b', F, 'Scale factor B, in the units the publication gives.'),
            ('sign', S, 'How to apply it to this database\'s g (positive over the ring face).'),
        ],
    },
}


def run(context) -> None:
    """ context: stages.ReleaseContext. """
    raise NotImplementedError


STEP = ReleaseStep(name='calibrations', tables=TABLES, run=run, enabled=ENABLED)
