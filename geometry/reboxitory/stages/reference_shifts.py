""" What a shift would be without the structure's particulars, so that a query can ask how far a
shift is from expected: random-coil shifts with neighbour corrections from a published table, the
archive's own statistics by residue, atom and secondary structure, and pairs of related atoms
(geminal protons, methyl groups, the two sides of aromatic rings) side by side with their
ambiguity codes. TODO.md: F.

Runs after bmrb_shifts (stages.RELEASE_STEP_MODULES order), from its tables.

The random-coil table is Kjaergaard & Poulsen's for intrinsically disordered proteins:
  [1] Kjaergaard M, Poulsen FM (2011) Sequence correction of random coil chemical shifts:
      correlation between neighbor correction factors and changes in the Ramachandran
      distribution. J Biomol NMR 50:157-165. doi:10.1007/s10858-011-9508-2
      (random-coil shifts of Ac-QQXQQ-NH2 at 5 °C, pH 6.5, and the general neighbour corrections)
  [2] Kjaergaard M, Brander S, Poulsen FM (2011) Random coil chemical shift for intrinsically
      disordered proteins: effects of temperature and pH. J Biomol NMR 49:139-149.
      doi:10.1007/s10858-011-9472-x
      (temperature coefficients, the glycine-specific (GGXGG) neighbour corrections, and the
      protonated and deprotonated Asp, Glu and His shifts with their acid constants)
The numbers below were copied (by script, not by hand) on 2026-12-09 from the authors' JavaScript
calculator, https://www1.bio.ku.dk/english/research/bms/sbinlab/randomchemicalshifts1/ (University
of Copenhagen; "coded by Alex Maltsev of the NIH"), and checked identical to the copy at
https://spin.niddk.nih.gov/bax/nmrserver/Poulsen_rc_CS/ (NIDDK; that copy's perdeuteration
corrections differ, and are not used here). The publications themselves were not available to
check against. The calculator page notes a typo in [2]'s Table 3 (His Ka is 1.5e-7); the
calculator itself uses 1.67e-7, and so do we: these are the calculator's numbers, as it computes
them. Licence: numerical scientific data from the publications, with citation; the NIDDK site's
terms restrict redistributing its software, not the published values (an open question for BMRB
to confirm, TODO.md F).

In the calculator's arrays, residues are in the order of RC_ORDER; the neighbour corrections are
named by position: a = i+2, b = i+1, c = i-1, d = i-2 (so ca_b[P] is what a proline after residue i
does to its CA), with a 21st entry, 0, for "no residue" (chain ends). Gln's general corrections are
0 by definition (the reference peptides are QQXQQ), as are Gly's in the glycine-specific set
(GGXGG). A 0 for Gly CB and for Pro N and H means "none". Temperature coefficients are ppb/K, from
5 °C: shift(T) = shift(5 °C) + (T - 278.15 K) * coefficient / 1000.

A second source (user, 2026-12-21), "Schwarzinger et al. 2001", from two papers read and checked
on 2026-12-21:
  [3] Schwarzinger S, Kroon GJA, Foss TR, Wright PE, Dyson HJ (2000) Random coil chemical shifts
      in acidic 8 M urea: implementation of random coil shift data in NMRView. J Biomol NMR
      18:43-48. doi:10.1023/A:1008386816521. Table 1 (p. 46): Ac-GGXGG-NH2 in 8 M urea, pH 2.3,
      293 K (DSS). Text extracted from the PDF and compared with the rendered page.
  [4] Schwarzinger S, Kroon GJA, Foss TR, Chung J, Wright PE, Dyson HJ (2001) Sequence-dependent
      correction of random coil NMR chemical shifts. J Am Chem Soc 123:2970-2978.
      doi:10.1021/ja003760i. Tables 1-5 (HA, CA, HN, N, C'; images in the PDF, transcribed by eye):
      the shifts of the glycines of Ac-GGXGG-NH2 and the corrections A-D they give against
      Ac-GGGGG-NH2 (eqs 1-4). Eq. 5: delta(R) = delta_rc(R) + A + B + C + D, with B from the residue
      after R (X = R+1 acts on G2, before it), C from the residue before (X = R-1 acts on G4), A
      from R+2 and D from R-2. A test recomputes every correction from the transcribed glycine
      shifts (correction = G - G of the Gly row), which catches a misread digit in either.
      The one exception is printed in Table 2: Pro's B for CA is -2.0, not the -0.77 the GGPGG
      shifts give (footnote e: taken from Wishart et al.'s GGXPGG data); the table's -2.0 is used.
No temperature coefficients and no pH states: shift_random_coil leaves this source uncorrected for
temperature and pH (temperature_corrected, ph_corrected false). Hβ values of [3] are not loaded
(not stereo-specific: "Hβ1, Hβ2"). Cys: the reduced value is the reference; the oxidized (disulfide)
one is state "oxidized". Pro: trans is the reference, cis is state "cis" (C' not determined). The
NMRView implementation of [4] corrects HA only for aromatic neighbours; eq. 5 is applied here to
every corrected atom alike.

A third source (user, 2026-12-21), "Nielsen & Mulder 2018 (POTENCI)": POTENCI's own program
(reboxitory/vendor/potenci.py, MIT, unchanged; run by _potenci.py), not a table copied by hand:
  [5] Nielsen JT, Mulder FAA (2018) POTENCI: prediction of temperature, neighbor and pH-corrected
      chemical shifts for intrinsically disordered proteins. J Biomol NMR 70:141-165.
      doi:10.1007/s10858-018-0166-5
Its prediction is not a lookup: besides the central shifts (298 K, pH 7), the four neighbour
corrections and linear temperature coefficients, it adds corrections for pairs of residue classes
(Gly, Pro, aromatic, aliphatic, positive, negative, polar) at the neighbour positions, corrections
next to the chain ends, and pH corrections from pKa values it predicts for the whole sequence at
the list's temperature and ionic strength (pepKalc's model). So it runs once per shift list and
protein (potenci_lists, potenci_random_coil), and shift_random_coil takes its values from there.
Its central shifts, neighbour corrections and temperature coefficients are also loaded into
random_coil_shifts and random_coil_corrections, for reference only. The program's tables are the
same in all three releases (2019's potenci1_2.py and potenci1_3.py, 2026's potenci.py3), but its
central shifts differ from the paper's Table 2 by up to 0.18 ppm (Asp N; C' 0.15, CA 0.10, CB 0.03,
HA 0.02, HN 0.01): the program's are used, as every POTENCI user gets them. Its temperature
coefficients are Kjaergaard et al.'s, as the paper says, rounded to 0.1 ppb/K, except His C', HN
and HA (3.1, -7.8 and 0.4 against -8.3, -8.3 and -0.93 here).
"""

import logging
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import pyarrow as pa

from reboxitory.columns import B, D, I, LS, S
from reboxitory.stages import ReleaseStep
from reboxitory.stages import _potenci
from reboxitory.vendor import POTENCI_CITATION, POTENCI_COMMIT

logger = logging.getLogger(__name__)

ENABLED = True

SOURCE = 'Kjaergaard & Poulsen 2011'
CITATION = ('Kjaergaard M, Poulsen FM (2011) J Biomol NMR 50:157-165, doi:10.1007/s10858-011-9508-2; temperature, '
            'pH and glycine corrections from Kjaergaard M, Brander S, Poulsen FM (2011) J Biomol NMR 49:139-149, '
            'doi:10.1007/s10858-011-9472-x; as tabulated in the authors\' calculator '
            '(www1.bio.ku.dk/english/research/bms/sbinlab/randomchemicalshifts1/), copied 2026-12-09')
REFERENCE_TEMPERATURE_K = 278.15  # 5 °C
REFERENCE_PH = 6.5

RC_ORDER = ('ALA', 'CYS', 'ASP', 'GLU', 'PHE', 'GLY', 'HIS', 'ILE', 'LYS', 'LEU', 'MET', 'ASN', 'PRO', 'GLN', 'ARG',
            'SER', 'THR', 'VAL', 'TRP', 'TYR')
# The calculator's atom prefixes, as BMRB atom names
RC_ATOMS = {'ca': 'CA', 'cb': 'CB', 'co': 'C', 'n': 'N', 'hn': 'H', 'ha': 'HA'}
OFFSETS = {'a': 2, 'b': 1, 'c': -1, 'd': -2}
# The order of the atoms in the *_ph_0 arrays
PH_ATOMS = ('ca', 'cb', 'co', 'n', 'hn', 'ha')
# Acid constants (Ka) in the calculator: asp_deprot_frac = 7.78e-5 / (7.78e-5 + 10^-pH), ...
KA = {'ASP': 7.78e-5, 'GLU': 3.43e-5, 'HIS': 1.67e-7}

# Verbatim from the calculator (see above). *_ph_0: (protonated, deprotonated), atoms in PH_ATOMS order
RC_ARRAYS = {
    'ca_av': (52.747, 58.639, 54.586, 56.805, 57.804, 45.317, 55.933, 61.279, 56.542, 55.359, 55.565, 53.422,
              63.236, 56.041, 56.287, 58.604, 62.151, 62.574, 57.464, 57.968),
    'cb_av': (19.048, 29.693, 40.942, 30.181, 39.482, 0, 29.974, 38.640, 33.024, 42.262, 32.677, 38.643, 32.155,
              29.322, 30.786, 63.706, 69.877, 32.784, 29.262, 38.654),
    'co_av': (177.967, 174.736, 176.527, 176.707, 175.721, 174.363, 175.044, 176.451, 176.738, 177.580, 176.423,
              175.436, 177.023, 176.118, 176.442, 174.798, 174.647, 176.330, 176.276, 175.773),
    'n_av': (125.922, 121.101, 121.778, 122.87, 121.691, 110.613, 120.581, 123.509, 123.571, 124.07, 122.428,
             119.966, 0, 122.304, 123.182, 117.629, 116.375, 122.879, 122.099, 121.787),
    'hn_av': (8.575, 8.627, 8.572, 8.692, 8.438, 8.662, 8.653, 8.441, 8.592, 8.485, 8.63, 8.672, 0, 8.67, 8.61,
              8.585, 8.413, 8.44, 8.267, 8.396),
    'ha_av': (4.293, 4.498, 4.588, 4.266, 4.644, 3.977, 4.669, 4.134, 4.287, 4.338, 4.478, 4.696, 4.435, 4.321,
              4.319, 4.437, 4.343, 4.076, 4.672, 4.588),
    'ca_t': (-2.2, -0.9, 2.78, 0.94, -4.74, 3.28, 7.76, -1.98, -0.76, 1.73, 4.09, 2.78, 1.12, 2.26, -1.37, -1.7,
             -0.03, -2.79, -2.69, -4.99),
    'cb_t': (4.73, 1.27, 6.53, 4.6, 2.42, 0, 15.54, 4.6, 2.41, 4.92, 9.37, 5.08, -0.19, 3.62, 3.54, 4.4, 2.15,
             2.49, 3.07, 2.92),
    'co_t': (-7.09, -2.55, -4.81, -4.9, -6.9, -3.21, -8.3, -8.73, -7.12, -8.18, -8.17, -6.11, -4.01, -5.7, -6.9,
             -4.67, -5.24, -8.09, -7.88, -7.73),
    'n_t': (-5.25, -8.2, -3.91, -3.7, -11.15, -6.15, 3.3, -12.73, -7.6, -2.85, -6.2, -3.25, 0, -6.45, -5.3, -3.8,
            -6.7, -14.16, -10.1, -12),
    'hn_t': (-8.95, -7, -6.2, -6.46, -7.5, -9.1, -8.3, -7.78, -7.5, -7.45, -7.05, -6.95, 0, -7.2, -7.05, -7.6,
             -7.25, -7.64, -7.8, -7.73),
    'ha_t': (0.69, 0, -0.06, 0.31, 0.4, -0.02, -0.93, 0.37, 0.38, 0.05, -0.48, -2.92, -0.02, 0.26, 0.4, 0.05,
             -0.04, 0.47, 0.38, 0.53),
    'ca_a': (-0.007, -0.043, -0.019, -0.025, 0.168, -0.059, -0.036, -0.076, -0.003, 0.084, 0.004, 0.01, -0.206, 0,
             0, 0.003, -0.007, -0.095, -0.003, 0.14, 0),
    'ca_b': (-0.156, -0.011, 0.055, -0.013, -0.018, 0.132, -0.041, -0.27, -0.148, -0.205, -0.096, 0.047, -2.249,
             0, -0.128, -0.024, -0.087, -0.242, 0.24, -0.004, 0),
    'ca_c': (-0.076, 0.095, 0.086, -0.036, -0.301, 0.007, -0.066, -0.217, -0.082, -0.139, -0.039, 0.157, -0.072,
             0, -0.062, 0.025, -0.053, -0.212, -0.226, -0.344, 0),
    'ca_d': (0.007, 0.044, 0.131, 0.007, 0.105, 0.061, 0.09, -0.003, 0.048, -0.031, 0.003, 0.1, -0.024, 0, 0.074,
             0.073, 0.05, -0.01, 0.112, 0.123, 0),
    'cb_a': (0.017, 0.07, -0.011, -0.002, -0.086, -0.011, -0.012, 0.097, 0.033, 0.058, 0.036, -0.006, 0.149, 0,
             0.11, -0.243, 0.039, 0.066, -0.159, -0.102, 0),
    'cb_b': (-0.049, -0.117, -0.03, -0.096, -0.151, -0.128, -0.08, -0.087, -0.077, -0.231, -0.153, -0.138, -0.701,
             0, -0.098, -0.043, -0.044, -0.039, -0.343, -0.147, 0),
    'cb_c': (0.078, -0.025, -0.104, 0.054, 0.113, 0.031, 0.052, 0, 0.021, -0.08, -0.031, -0.069, 0.102, 0, -0.005,
             -0.028, 0.259, 0.034, 0.102, 0.14, 0),
    'cb_d': (0.058, 0.049, -0.111, -0.004, -0.022, -0.067, -0.011, 0.099, 0.083, 0.119, 0.08, -0.074, 0.107, 0,
             0.031, 0.006, 0.027, 0.078, -0.145, -0.055, 0),
    'co_a': (-0.043, -0.046, 0.043, -0.086, -0.144, -0.008, -0.07, -0.249, -0.055, -0.163, -0.138, 0.021, -0.228,
             0, -0.066, 0.033, -0.025, -0.21, 0.05, -0.135, 0),
    'co_b': (-0.181, -0.075, -0.251, 0.065, -0.357, 0.546, -0.195, -0.113, -0.042, -0.083, 0.02, -0.23, -2.01, 0,
             -0.047, 0.148, 0.193, -0.06, -0.183, -0.338, 0),
    'co_c': (0.062, -0.082, 0.143, 0, -0.546, 0.212, -0.194, -0.201, -0.068, -0.109, -0.123, 0.022, 0.096, 0,
             -0.046, -0.017, -0.112, -0.146, -0.665, -0.569, 0),
    'co_d': (0.005, -0.044, 0.177, 0.068, -0.007, 0.069, 0.01, -0.037, -0.04, -0.018, -0.015, 0.075, -0.069, 0,
             -0.051, 0.024, 0.01, -0.017, -0.002, 0.012, 0),
    'n_a': (0.003, -0.05, 0.041, 0.018, 0.212, -0.024, -0.066, -0.069, -0.036, 0.039, 0.06, -0.035, -0.091, 0,
            -0.042, 0.009, -0.02, -0.079, -0.073, 0.203, 0),
    'n_b': (0.141, 0.147, -0.033, -0.035, -0.445, -0.043, -0.316, 0.249, 0.068, -0.158, -0.044, -0.256, 1.433, 0,
            0.17, 0.167, 0.229, 0.318, -0.231, -0.401, 0),
    'n_c': (-2.25, 1.102, -1.407, -0.432, 0.187, -2.086, -0.033, 3.166, 0.152, -0.642, -0.053, -1.25, -1.027, 0,
            0.157, 0.212, 0.881, 2.83, 0.051, 0.395, 0),
    'n_d': (-0.209, -0.072, -1.003, -0.139, -0.089, -0.445, -0.049, 0.649, 0.17, -0.12, 0.015, -0.757, -0.082, 0,
            0.183, -0.62, 0.014, 0.634, -0.764, -0.127, 0),
    'hn_a': (-0.002, -0.007, 0.001, 0, -0.011, 0.007, -0.009, -0.031, -0.005, -0.004, -0.009, 0.004, -0.024, 0,
             -0.004, 0.006, -0.001, -0.029, -0.044, -0.013, 0),
    'hn_b': (-0.036, 0.032, 0.01, -0.012, -0.034, 0.032, -0.005, -0.027, -0.024, -0.004, -0.156, 0.031, -0.007, 0,
             -0.013, -0.046, 0.031, -0.028, -0.023, -0.02, 0),
    'hn_c': (-0.101, 0.052, -0.148, -0.021, -0.265, -0.206, -0.115, 0.028, -0.078, -0.093, -0.041, 0.002, 0.079,
             0, 0.017, -0.023, -0.016, 0.042, -0.53, -0.305, 0),
    'hn_d': (-0.072, -0.05, -0.104, -0.034, -0.121, 0.001, 0.017, 0.008, -0.003, -0.069, -0.021, -0.095, -0.03, 0,
             0.009, -0.132, -0.035, 0.021, -0.358, -0.151, 0),
    'ha_a': (-0.002, 0.006, 0.015, 0.01, -0.068, 0.014, -0.025, -0.007, -0.012, -0.019, -0.015, 0.001, 0.014, 0,
             -0.013, 0.006, 0.006, -0.003, -0.075, -0.063, 0),
    'ha_b': (-0.002, 0.042, 0.005, 0.009, -0.055, 0.032, -0.029, 0.035, 0.002, 0.016, 0.008, 0.016, 0.305, 0,
             0.008, 0.069, 0.106, 0.047, -0.067, -0.05, 0),
    'ha_c': (-0.013, 0.022, -0.007, 0, -0.027, 0.014, 0.006, 0.025, 0.002, 0.012, 0.013, 0.003, -0.027, 0, 0.008,
             0.043, 0.036, 0.02, -0.149, -0.037, 0),
    'ha_d': (-0.002, 0.006, -0.022, -0.005, -0.057, 0.005, -0.012, -0.011, -0.008, 0.001, -0.002, -0.008, 0.005,
             0, -0.007, -0.007, -0.012, -0.012, -0.166, -0.063, 0),
    'gly_ca_a': (-0.011, -0.001, -0.085, -0.001, -0.048, 0, -0.05, -0.054, 0.016, -0.057, 0.019, -0.05, -0.221, 0,
                 0, -0.006, -0.003, -0.042, -0.082, -0.034, 0),
    'gly_ca_b': (-0.149, -0.046, -0.045, -0.14, -0.244, 0, -0.09, -0.19, -0.01, -0.188, -0.03, -0.015, -0.8,
                 -0.002, -0.07, -0.051, -0.041, -0.174, -0.193, -0.245, 0),
    'gly_ca_c': (0.076, 0.117, 0.329, 0.141, 0.072, 0, 0.02, 0.029, -0.061, 0.052, 0.114, 0.238, 0.033, 0.028,
                 -0.01, 0.129, 0.134, 0.024, 0.11, 0.068, 0),
    'gly_ca_d': (0.017, 0.007, 0.066, 0.053, 0.006, 0, 0.01, 0.024, 0.013, -0.053, 0.011, 0.018, 0.048, 0.017,
                 0.02, -0.003, 0.001, 0.016, -0.08, -0.004, 0),
    'gly_co_a': (-0.113, -0.076, -0.112, -0.113, -0.297, 0, -0.137, -0.226, -0.075, -0.153, -0.092, -0.085,
                 -0.558, -0.039, -0.038, -0.073, -0.084, -0.232, -0.296, -0.303, 0),
    'gly_co_b': (-0.754, -0.46, -0.753, -0.44, -0.832, 0, -0.706, -0.558, -0.494, -0.491, -0.424, -0.714, -2.799,
                 -0.477, -0.444, -0.4, -0.203, -0.526, -0.565, -0.863, 0),
    'gly_co_c': (-0.042, -0.24, 0.165, -0.024, -0.23, 0, -0.174, -0.152, -0.187, -0.104, -0.165, -0.079, -0.058,
                 -0.148, -0.186, -0.13, -0.127, -0.154, -0.31, -0.23, 0),
    'gly_co_d': (-0.018, -0.056, 0.049, 0.013, -0.097, 0, -0.039, -0.029, -0.034, -0.006, -0.024, -0.025, -0.024,
                 -0.027, -0.021, -0.054, -0.047, -0.024, -0.185, -0.156, 0),
    'gly_n_a': (-0.044, -0.081, -0.104, 0.094, -0.142, 0, -0.087, -0.176, -0.056, -0.094, -0.084, -0.104, -0.115,
                -0.074, -0.039, -0.045, -0.055, -0.15, -0.234, -0.163, 0),
    'gly_n_b': (-0.03, -0.078, 0.045, -0.023, -0.415, 0, -0.427, -0.111, -0.143, -0.145, -0.161, -0.149, -0.134,
                -0.097, -0.117, 0.032, 0, -0.054, -0.317, -0.381, 0),
    'gly_n_c': (-0.535, 2.6, 0.764, 1.235, 2.41, 0, 0.913, 4.157, 1.248, 0.809, 1.288, 0.692, 0.756, 1.304, 1.296,
                2.114, 2.444, 3.754, 2.703, 2.709, 0),
    'gly_n_d': (-0.158, -0.003, -0.027, -0.094, -0.408, 0, 0.729, -0.03, -0.061, -0.143, -0.03, -0.16, -0.157,
                -0.056, -0.031, -0.154, -0.024, -0.057, -0.821, -0.495, 0),
    'asp_ph_0': ((53.05, 37.81, 175.25, 120.10, 8.68, 4.70), (54.59, 40.95, 176.53, 121.78, 8.57, 4.58)),
    'glu_ph_0': ((55.90, 28.65, 176.19, 122.04, 8.58, 4.36), (56.81, 30.19, 176.71, 122.86, 8.69, 4.26)),
    'his_ph_0': ((55.30, 28.89, 174.37, 120.00, 8.78, 4.69), (56.69, 31.27, 175.85, 121.46, 8.44, 4.63)),
}

SCHWARZINGER_SOURCE = 'Schwarzinger et al. 2001'
SCHWARZINGER_CITATION = ('Schwarzinger S, Kroon GJA, Foss TR, Wright PE, Dyson HJ (2000) J Biomol NMR 18:43-48, '
                         'doi:10.1023/A:1008386816521, Table 1 (random-coil shifts in 8 M urea, pH 2.3, 293 K); '
                         'neighbour corrections from Schwarzinger S, Kroon GJA, Foss TR, Chung J, Wright PE, Dyson HJ '
                         '(2001) J Am Chem Soc 123:2970-2978, doi:10.1021/ja003760i, Tables 1-5 and eq. 5')
SCHWARZINGER_TEMPERATURE_K = 293.15
SCHWARZINGER_PH = 2.3
POTENCI_SOURCE = 'Nielsen & Mulder 2018 (POTENCI)'
# The sources shift_random_coil computes from the tables; POTENCI's values come from its program
TABLE_SOURCES = (SOURCE, SCHWARZINGER_SOURCE)
SOURCES = TABLE_SOURCES + (POTENCI_SOURCE,)
DEFAULT_SOURCE = SOURCE
# Ionic strength for POTENCI when a list has none usable, M (its pKa model's default, Ion=0.1)
POTENCI_DEFAULT_IONIC_STRENGTH = 0.1
POTENCI_IONIC_UNITS = {'M': 1.0, 'mM': 1e-3}
POTENCI_MAX_IONIC_STRENGTH = 5.0  # M; above it the deposited unit is taken to be wrong

# [3] Table 1, verbatim: HN, HA, HB1, HB2, N, CA, CB, C' ("-": none, "n.d.": not determined)
SCHWARZINGER_2000_TABLE_1 = """
Ala       8.35 4.35 1.42 -    125.0 52.8 19.3 178.5
Cys-ox    8.54 4.76 3.29 3.02 118.7 55.6 41.2 175.5
Cys-red   8.44 4.59 2.98 2.98 118.8 58.6 28.3 175.3
Asp       8.56 4.82 2.98 2.91 119.1 53.0 38.3 175.9
Glu       8.40 4.42 2.18 2.01 120.2 56.1 29.9 176.8
Phe       8.31 4.65 3.19 3.04 120.7 58.1 39.8 176.6
Gly       8.41 4.02 -    -    107.5 45.4 -    174.9
His       8.56 4.79 3.35 3.19 118.1 55.4 29.1 175.1
Ile       8.17 4.21 1.89 -    120.4 61.6 38.9 177.1
Lys       8.36 4.36 1.89 1.77 121.6 56.7 33.2 177.4
Leu       8.28 4.38 1.67 1.62 122.4 55.5 42.5 178.2
Met       8.42 4.52 2.15 2.03 120.3 55.8 32.9 177.1
Asn       8.51 4.79 2.88 2.81 119.0 53.3 39.1 176.1
Pro-trans -    4.45 2.29 1.99 -    63.7 32.2 177.8
Pro-cis   -    4.60 2.39 2.18 -    63.0 34.8 n.d.
Gln       8.44 4.38 2.17 2.01 120.5 56.2 29.5 176.8
Arg       8.39 4.38 1.91 1.79 121.2 56.5 30.9 177.1
Ser       8.43 4.51 3.95 3.90 115.5 58.7 64.1 175.4
Thr       8.25 4.43 4.33 -    112.0 62.0 70.0 175.6
Val       8.16 4.16 2.11 -    119.3 62.6 31.8 177.0
Trp       8.22 4.70 3.34 3.25 122.1 57.6 29.8 177.1
Tyr       8.26 4.58 3.09 2.97 120.9 58.3 38.9 176.7
"""
_TABLE_1_ATOMS = ('H', 'HA', None, None, 'N', 'CA', 'CB', 'C')  # HB1/HB2 not loaded

# [4] Tables 1-5, verbatim: the glycines G1, G2, G4, G5 of Ac-GGXGG-NH2, then A, B, C, D ("0": the
#  Gly row's "(0)")
SCHWARZINGER_2001_TABLES = {
    'HA': """
Ala 3.97 4.00 3.99 3.95 -0.02 -0.03 -0.03 0.00
Arg 3.97 4.01 4.00 3.95 -0.02 -0.02 -0.02 0.00
Asn 3.98 4.02 4.00 3.94 -0.01 -0.01 -0.02 -0.01
Asp 3.97 4.02 4.00 3.94 -0.02 -0.01 -0.02 -0.01
Cys 3.98 4.05 4.02 3.95 -0.01 0.02 0.00 0.00
Gln 3.98 4.01 4.01 3.95 -0.01 -0.02 -0.01 0.00
Glu 3.97 4.01 4.00 3.95 -0.02 -0.02 -0.02 0.00
Gly 3.99 4.03 4.02 3.95 0 0 0 0
His 3.96 3.97 4.03 3.96 -0.03 -0.06 0.01 0.01
Ile 3.96 4.01 4.00 3.94 -0.03 -0.02 -0.02 -0.01
Leu 3.95 4.00 3.97 3.94 -0.04 -0.03 -0.05 -0.01
Lys 3.97 4.01 4.01 3.95 -0.02 -0.02 -0.01 0.00
Met 3.97 4.02 4.01 3.95 -0.02 -0.01 -0.01 0.00
Phe 3.93 3.94 3.94 3.91 -0.06 -0.09 -0.08 -0.04
Pro 3.98 4.14 3.99 3.94 -0.01 0.11 -0.03 -0.01
Ser 3.98 4.05 4.02 3.94 -0.01 0.02 0.00 -0.01
Thr 3.98 4.08 4.02 3.94 -0.01 0.05 0.00 -0.01
Trp 3.91 3.93 3.87 3.79 -0.08 -0.10 -0.15 -0.16
Tyr 3.94 3.93 3.94 3.91 -0.05 -0.10 -0.08 -0.04
Val 3.97 4.02 4.00 3.94 -0.02 -0.01 -0.02 -0.01
""",
    'CA': """
Ala 45.53 45.22 45.48 44.99 -0.02 -0.17 0.06 0.01
Arg 45.55 45.32 45.41 45.00 0.00 -0.07 -0.01 0.02
Asn 45.49 45.36 45.65 44.99 -0.06 -0.03 0.23 0.01
Asp 45.52 45.39 45.67 44.97 -0.03 0.00 0.25 -0.01
Cys 45.52 45.32 45.52 44.97 -0.03 -0.07 0.10 -0.01
Gln 45.53 45.33 45.46 44.99 -0.02 -0.06 0.04 0.01
Glu 45.54 45.31 45.47 44.99 -0.01 -0.08 0.05 0.01
Gly 45.55 45.39 45.42 44.98 0 0 0 0
His 45.50 45.30 45.44 44.99 -0.05 -0.09 0.02 0.01
Ile 45.48 45.19 45.41 45.00 -0.07 -0.20 -0.01 0.02
Leu 45.54 45.29 45.45 45.00 -0.01 -0.10 0.03 0.02
Lys 45.54 45.28 45.40 45.00 -0.01 -0.11 -0.02 0.02
Met 45.55 45.49 45.36 44.99 0.00 0.10 -0.06 0.01
Phe 45.48 45.16 45.48 44.99 -0.07 -0.23 0.06 0.01
Pro 45.33 44.62 45.44 45.02 -0.22 -2.0 0.02 0.04
Ser 45.55 45.31 45.55 44.98 0.00 -0.08 0.13 0.00
Thr 45.54 45.35 45.54 44.98 -0.01 -0.04 0.12 0.00
Trp 45.53 45.22 45.45 44.90 -0.02 -0.17 0.03 -0.08
Tyr 45.48 45.17 45.48 44.97 -0.07 -0.22 0.06 -0.01
Val 45.48 45.18 45.40 44.99 -0.07 -0.21 -0.02 0.01
""",
    'H': """
Ala 8.28 8.40 8.48 8.26 -0.01 -0.05 0.07 -0.10
Arg 8.29 8.43 8.56 8.30 0.00 -0.02 0.15 -0.06
Asn 8.28 8.42 8.54 8.29 -0.01 -0.03 0.13 -0.07
Asp 8.27 8.42 8.55 8.25 -0.02 -0.03 0.14 -0.11
Cys 8.29 8.43 8.61 8.29 0.00 -0.02 0.20 -0.07
Gln 8.28 8.43 8.56 8.30 -0.01 -0.02 0.15 -0.06
Glu 8.28 8.42 8.56 8.29 -0.01 -0.03 0.15 -0.07
Gly 8.29 8.45 8.41 8.36 0 0 0 0
His 8.28 8.41 8.61 8.36 -0.01 -0.04 0.20 0.00
Ile 8.28 8.39 8.58 8.27 -0.01 -0.06 0.17 -0.09
Leu 8.29 8.42 8.55 8.28 0.00 -0.03 0.14 -0.08
Lys 8.29 8.42 8.55 8.30 0.00 -0.03 0.14 -0.06
Met 8.29 8.43 8.56 8.30 0.00 -0.02 0.15 -0.06
Phe 8.26 8.33 8.51 7.99 -0.03 -0.12 0.10 -0.37
Pro 8.25 8.27 8.60 8.24 -0.04 -0.18 0.19 -0.12
Ser 8.29 8.42 8.57 8.28 0.00 -0.03 0.16 -0.08
Thr 8.30 8.45 8.55 8.30 0.01 0.00 0.14 -0.06
Trp 8.21 8.32 8.45 7.74 -0.08 -0.13 0.04 -0.62
Tyr 8.25 8.34 8.50 7.94 -0.04 -0.11 0.09 -0.42
Val 8.28 8.40 8.58 8.28 -0.01 -0.05 0.17 -0.08
""",
    'N': """
Ala 113.46 107.14 106.81 108.16 -0.12 -0.33 -0.57 -0.15
Arg 113.52 107.33 109.00 108.25 -0.06 -0.14 1.62 -0.06
Asn 113.40 107.21 108.25 108.14 -0.18 -0.26 0.87 -0.17
Asp 113.46 107.27 108.24 108.02 -0.12 -0.20 0.86 -0.29
Cys 113.52 107.21 110.45 108.31 -0.06 -0.26 3.07 0.00
Gln 113.52 107.33 109.00 108.25 -0.06 -0.14 1.62 -0.06
Glu 113.52 107.27 108.89 108.19 -0.06 -0.20 1.51 -0.12
Gly 113.58 107.47 107.38 108.31 0 0 0 0
His 113.46 106.92 109.06 108.48 -0.12 -0.55 1.68 0.17
Ile 113.40 107.33 112.25 108.31 -0.18 -0.14 4.87 0.00
Leu 113.52 107.33 108.43 108.25 -0.06 -0.14 1.05 -0.06
Lys 113.52 107.27 108.95 108.25 -0.06 -0.20 1.57 -0.06
Met 113.52 107.27 108.95 108.25 -0.06 -0.20 1.57 -0.06
Phe 113.40 106.98 110.16 107.85 -0.18 -0.49 2.78 -0.46
Pro 113.40 107.15 108.25 108.14 -0.18 -0.32 0.87 -0.17
Ser 113.52 107.44 109.93 108.14 -0.06 -0.03 2.55 -0.17
Thr 113.52 107.44 110.16 108.19 -0.06 -0.03 2.78 -0.12
Trp 113.58 107.21 110.57 107.67 0.00 -0.26 3.19 -0.64
Tyr 113.34 107.04 110.39 107.79 -0.24 -0.43 3.01 -0.52
Val 113.34 107.33 111.72 108.25 -0.24 -0.14 4.34 -0.06
""",
    'C': """
Ala 175.14 174.20 174.67 176.88 -0.11 -0.77 -0.07 -0.02
Arg 175.19 174.48 174.55 176.87 -0.06 -0.49 -0.19 -0.03
Asn 175.16 174.31 174.64 176.87 -0.09 -0.66 -0.10 -0.03
Asp 175.17 174.39 174.61 176.86 -0.08 -0.58 -0.13 -0.04
Cys 175.17 174.46 174.46 176.83 -0.08 -0.51 -0.28 -0.07
Gln 175.20 174.49 174.56 176.87 -0.05 -0.48 -0.18 -0.03
Glu 175.16 174.49 174.54 176.87 -0.09 -0.48 -0.20 -0.03
Gly 175.25 174.97 174.74 176.90 0 0 0 0
His 175.15 174.32 174.52 176.83 -0.10 -0.65 -0.22 -0.07
Ile 175.05 174.39 174.56 176.88 -0.20 -0.58 -0.18 -0.02
Leu 175.12 174.47 174.61 176.89 -0.13 -0.50 -0.13 -0.01
Lys 175.17 174.47 174.56 176.87 -0.08 -0.50 -0.18 -0.03
Met 175.17 174.56 174.56 176.88 -0.08 -0.41 -0.18 -0.02
Phe 174.98 174.14 174.49 176.80 -0.27 -0.83 -0.25 -0.10
Pro 174.78 172.13 174.65 176.88 -0.47 -2.84 -0.09 -0.02
Ser 175.17 174.57 174.59 176.84 -0.08 -0.40 -0.15 -0.06
Thr 175.17 174.78 174.61 176.85 -0.08 -0.19 -0.13 -0.05
Trp 174.99 174.12 174.44 176.73 -0.26 -0.85 -0.30 -0.17
Tyr 174.97 174.12 174.50 176.77 -0.28 -0.85 -0.24 -0.13
Val 175.05 174.40 174.56 176.87 -0.20 -0.57 -0.18 -0.03
""",
}
# The correction letters of [4] by the neighbour's position relative to the corrected residue
SCHWARZINGER_OFFSETS = {'A': 2, 'B': 1, 'C': -1, 'D': -2}


def _number(text: str):
    return None if text in ('-', 'n.d.') else float(text)


def schwarzinger_tables() -> tuple[dict, dict]:
    """ ({(comp_id, state): {atom: value}} from [3] Table 1, {atom: {comp_id: (glycine shifts, (A, B, C,
    D))}} from [4]). """

    base = {}
    for line in SCHWARZINGER_2000_TABLE_1.strip().splitlines():
        name, *values = line.split()
        comp, _, variant = name.partition('-')
        state = {'ox': 'oxidized', 'cis': 'cis'}.get(variant, 'reference')
        base[(comp.upper(), state)] = {atom: _number(v) for atom, v in zip(_TABLE_1_ATOMS, values)
                                       if atom is not None and _number(v) is not None}
    corrections = {}
    for atom, text in SCHWARZINGER_2001_TABLES.items():
        for line in text.strip().splitlines():
            comp, *values = line.split()
            numbers = [float(v) for v in values]
            corrections.setdefault(atom, {})[comp.upper()] = (tuple(numbers[:4]), tuple(numbers[4:]))
    return base, corrections


# Pairs of atoms of one residue whose shifts are compared: by IUPAC/BMRB nomenclature, not from the
#  literature. Methyl groups are represented by their carbon and by the first proton of each.
GEMINAL_CH2 = {
    'GLY': [('HA2', 'HA3')],
    **{comp: [('HB2', 'HB3')] for comp in ('SER', 'CYS', 'ASP', 'ASN', 'HIS', 'PHE', 'TYR', 'TRP', 'LEU')},
    **{comp: [('HB2', 'HB3'), ('HG2', 'HG3')] for comp in ('GLU', 'GLN', 'MET')},
    'LYS': [('HB2', 'HB3'), ('HG2', 'HG3'), ('HD2', 'HD3'), ('HE2', 'HE3')],
    'ARG': [('HB2', 'HB3'), ('HG2', 'HG3'), ('HD2', 'HD3')],
    'PRO': [('HB2', 'HB3'), ('HG2', 'HG3'), ('HD2', 'HD3')],
    'ILE': [('HG12', 'HG13')],
}
PAIR_ATOMS = (
    [(comp, 'CH2', a, b) for comp, pairs in GEMINAL_CH2.items() for a, b in pairs]
    + [('ASN', 'NH2', 'HD21', 'HD22'), ('GLN', 'NH2', 'HE21', 'HE22'), ('ARG', 'NH2', 'HH11', 'HH12'),
       ('ARG', 'NH2', 'HH21', 'HH22')]
    + [('VAL', 'geminal groups', 'CG1', 'CG2'), ('VAL', 'geminal groups', 'HG11', 'HG21'),
       ('LEU', 'geminal groups', 'CD1', 'CD2'), ('LEU', 'geminal groups', 'HD11', 'HD21'),
       ('ARG', 'geminal groups', 'NH1', 'NH2')]
    + [(comp, 'ring sides', a, b) for comp in ('PHE', 'TYR')
       for a, b in (('HD1', 'HD2'), ('HE1', 'HE2'), ('CD1', 'CD2'), ('CE1', 'CE2'))]
)

DUPLICATES = ('Each atom counts once per shift list and assembly copy: duplicate rows with the same value are merged, '
              'and atoms with conflicting values in one list are left out')

TABLES = {
    'random_coil_shifts': {
        'description': 'Random-coil chemical shifts by residue and backbone atom (CA, CB, C, N, H, HA), from the '
                       'published tables named in source, at their reference conditions. "%s" (the default; '
                       'Ac-QQXQQ-NH2, 5 °C, pH 6.5, for disordered proteins): with temperature coefficients, and '
                       'for Asp, Glu and His the protonated and deprotonated values (state) and the acid constant '
                       'to mix them by pH; %s. "%s" (Ac-GGXGG-NH2 in 8 M urea, pH 2.3, 20 °C): no temperature or '
                       'pH dependence; Cys reduced as the reference and "oxidized" (disulfide), Pro trans as the '
                       'reference and "cis"; %s. "%s" (298 K, pH 7): POTENCI\'s central shifts and temperature '
                       'coefficients, for reference: its predictions also need terms these tables can\'t hold, so '
                       'shift_random_coil takes them from potenci_random_coil; %s. For Gly, HA is one value for both '
                       'HA2 and HA3. Neighbour corrections: random_coil_corrections; applied to every BMRB backbone '
                       'shift: shift_random_coil.' % (SOURCE, CITATION, SCHWARZINGER_SOURCE, SCHWARZINGER_CITATION,
                                                      POTENCI_SOURCE, POTENCI_CITATION),
        'order': 'source, comp_id, atom_id, state',
        'columns': [
            ('source', S, 'The table, as a short citation ("%s", "%s" or "%s"); the full citations are in this '
                          'description.' % SOURCES),
            ('comp_id', S, 'Residue, such as "ALA".'),
            ('atom_id', S, 'Atom (BMRB name): CA, CB, C (carbonyl), N, H (amide), HA.'),
            ('state', S, '"reference": the value at reference_temperature_k and reference_ph (the one '
                         'shift_random_coil uses). For ASP, GLU and HIS also "protonated" and "deprotonated": at pH '
                         'p the shift is f * deprotonated + (1 - f) * protonated, f = ka / (ka + 10^-p). '
                         '"oxidized" (CYS) and "cis" (PRO): alternatives some sources give, not applied.'),
            ('value', D, 'Shift, ppm.'),
            ('temperature_coefficient', D, 'ppb/K: add (T - reference_temperature_k) * coefficient / 1000 ppm '
                                           '(every state); null where the source gives none.'),
            ('ka', D, 'Acid dissociation constant for the protonated/deprotonated mix (ASP, GLU, HIS).'),
            ('reference_temperature_k', D, 'Temperature of the reference values, K.'),
            ('reference_ph', D, 'pH of the reference values (null for the protonation states).'),
        ],
    },
    'random_coil_corrections': {
        'description': 'Neighbour (sequence) corrections to random_coil_shifts: what a residue neighbor_comp_id at '
                       'position i + neighbor_offset adds to the shift of atom_id of residue i, ppm. The random-coil '
                       'shift of a residue is its random_coil_shifts value plus the four corrections (offsets -2, '
                       '-1, +1, +2; none past a chain end). applies_to "GLY" rows (Kjaergaard & Poulsen only) are '
                       'used instead of "ALL" rows for Gly CA, C and N (glycine-specific corrections); "ALL" rows '
                       'for everything else. Schwarzinger\'s A, B, C, D are the offsets +2, +1, -1, -2, for HA, CA, '
                       'H, N and C (none for CB). "%s": POTENCI\'s four neighbour corrections, for reference only; '
                       'its residue-class pair, chain-end and pH corrections are applied by its program '
                       '(potenci_random_coil). Sources: see random_coil_shifts.' % POTENCI_SOURCE,
        'order': 'source, applies_to, atom_id, neighbor_offset, neighbor_comp_id',
        'columns': [
            ('source', S, 'The table, as a short citation.'),
            ('applies_to', S, '"ALL" (every residue type), or "GLY" (glycine only, for CA, C and N).'),
            ('atom_id', S, 'The corrected atom of residue i: CA, CB, C, N, H, HA.'),
            ('neighbor_offset', I, 'Position of the neighbour: -2, -1, 1 or 2.'),
            ('neighbor_comp_id', S, 'The neighbour\'s residue type.'),
            ('correction', D, 'ppm, added.'),
        ],
    },
    'shift_random_coil': {
        'description': 'One row per backbone shift (CA, CB, C, N, H, HA, and Gly HA2/HA3) of the 20 standard '
                       'residues in bmrb_shifts and random-coil source (filter on is_default or source: every '
                       'shift has a row per source that has a value for its atom), with its random-coil value from '
                       'random_coil_shifts and '
                       'random_coil_corrections, the neighbours taken from bmrb_sequences, at the shift list\'s '
                       'temperature and pH (bmrb_shift_lists) where known. delta = value - rc_value is the '
                       'secondary shift; small |delta| over most of an entity suggests disorder. "%s" rows come '
                       'from potenci_random_coil (POTENCI run on the list\'s sequence and conditions; none for the '
                       'first and last residue of a sequence, or for sequences under five residues: '
                       'potenci_lists says why). ' % POTENCI_SOURCE + DUPLICATES + '.',
        'order': 'entry_id, assigned_chem_shift_list_id, entity_assembly_id, comp_index_id, atom_id, source',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('assigned_chem_shift_list_id', I, 'Assigned_chem_shift_list_ID.'),
            ('entity_assembly_id', I, 'Entity_assembly_ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('comp_index_id', I, 'BMRB residue number.'),
            ('comp_id', S, 'Residue.'),
            ('atom_id', S, 'Atom (as in bmrb_shifts).'),
            ('value', D, 'The shift, ppm.'),
            ('source', S, 'The random-coil table (random_coil_shifts.source).'),
            ('is_default', B, 'The default source ("%s").' % DEFAULT_SOURCE),
            ('rc_sequence', D, 'Random-coil shift with the neighbour corrections, at the table\'s reference '
                               'temperature and pH, ppm (POTENCI: its prediction at 298 K, pH 7, with every '
                               'sequence correction).'),
            ('rc_value', D, 'rc_sequence corrected to the shift list\'s temperature (when known and not flagged, '
                            'and the source has coefficients) and, for Asp, Glu and His, its pH (when known and '
                            'the source has protonation states), ppm.'),
            ('delta', D, 'value - rc_value, ppm.'),
            ('temperature_corrected', B, 'rc_value includes the temperature correction.'),
            ('ph_corrected', B, 'rc_value is mixed from the protonated and deprotonated values at the list\'s pH '
                                '(Asp, Glu, His); for POTENCI, the list\'s pH is known and POTENCI applied its pH '
                                'correction (to the titratable residues and their neighbours; nothing at pH 7).'),
            ('neighbors_standard', B, 'Every residue within two positions is one of the 20 standard ones (or a '
                                      'chain end); when false, the non-standard neighbours\' corrections are left '
                                      'out.'),
        ],
    },
    'potenci_lists': {
        'description': 'One row per BMRB shift list and protein entity with backbone shifts: whether POTENCI (%s; '
                       'its program, commit %s) ran on the entity\'s sequence (bmrb_sequences) under the list\'s '
                       'conditions, and the conditions it was given. Residues other than the 20 standard ones go in '
                       'as "X": no prediction for them, and as neighbours no correction.'
                       % (POTENCI_CITATION, POTENCI_COMMIT),
        'order': 'entry_id, assigned_chem_shift_list_id, entity_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('assigned_chem_shift_list_id', I, 'Assigned_chem_shift_list_ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('status', S, '"ok", "too short" (under five residues), "no sequence" or "failed: ..." (the error).'),
            ('n_residues', I, 'Length of the sequence given to POTENCI.'),
            ('n_predicted', I, 'Residues POTENCI gave shifts for (not the first and last, nor "X").'),
            ('temperature_k', D, 'Temperature given to POTENCI, K: the list\'s, or 298 when unknown or flagged.'),
            ('temperature_corrected', B, 'The list\'s temperature was used.'),
            ('ph', D, 'pH given to POTENCI (bmrb_shift_lists.ph, the H2O equivalent); null when unknown (no pH '
                      'correction: pH 7 values).'),
            ('ph_corrected', B, 'The list\'s pH was used.'),
            ('ionic_strength_m', D, 'Ionic strength given to POTENCI, M.'),
            ('ionic_strength_assumed', B, 'The list has none usable (none, a unit other than M or mM, or above %g M '
                                          'once converted): %g M, POTENCI\'s default.'
                                          % (POTENCI_MAX_IONIC_STRENGTH, POTENCI_DEFAULT_IONIC_STRENGTH)),
            ('nonstandard', LS, 'Residue codes given to POTENCI as "X".'),
        ],
    },
    'potenci_random_coil': {
        'description': 'POTENCI\'s random-coil shifts per residue and backbone atom (CA, CB, C, N, H, HA; Gly HA is '
                       'the mean of HA2 and HA3) for each list and entity of potenci_lists with status "ok". '
                       'shift_random_coil joins them to the shifts as source "%s".' % POTENCI_SOURCE,
        'order': 'entry_id, assigned_chem_shift_list_id, entity_id, comp_index_id, atom_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('assigned_chem_shift_list_id', I, 'Assigned_chem_shift_list_ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('comp_index_id', I, 'BMRB residue number.'),
            ('comp_id', S, 'Residue.'),
            ('atom_id', S, 'Atom: CA, CB, C, N, H, HA.'),
            ('rc_sequence', D, 'POTENCI at 298 K and pH 7, ppm.'),
            ('rc_value', D, 'POTENCI at the conditions of potenci_lists, ppm.'),
            ('neighbors_standard', B, 'Every residue within two positions is one of the 20 standard ones (or a '
                                      'chain end).'),
        ],
    },
    'shift_statistics': {
        'description': 'Shift statistics from this release\'s bmrb_shifts by residue and atom: over every shift '
                       '(subset "all"), and over the shifts of residues mapped to a PDB residue, in total and by '
                       'DSSP code of that residue (subset "mapped"). For "mapped", each BMRB entity is mapped to '
                       'one PDB entity over exact links only: the bmrb_entity_map pair with best, then most '
                       'identical residues, then highest identity, then the lowest pdb_id and pdb_entity_id; and '
                       'to its chain with the first label_asym_id; residues must be identical '
                       '(bmrb_residue_map.identical) and modeled (residues, model 1). ' + DUPLICATES + '; every '
                       'shift list counts. For a z-score: (value - mean) / sd; median and mad resist outliers '
                       '(misreferenced or mistyped values do occur).',
        'order': 'subset, comp_id, atom_id, dssp',
        'columns': [
            ('subset', S, '"all" or "mapped" (see above).'),
            ('comp_id', S, 'Residue.'),
            ('atom_id', S, 'Atom.'),
            ('dssp', S, 'DSSP code of the mapped PDB residue (H, G, I, P, E, B, T, S, "-"); null for the totals '
                        'of the subset.'),
            ('n', I, 'Atoms counted.'),
            ('n_entries', I, 'BMRB entries they come from.'),
            ('mean', D, 'Mean, ppm.'),
            ('sd', D, 'Sample standard deviation, ppm (null for n = 1).'),
            ('median', D, 'Median, ppm.'),
            ('mad', D, 'Median absolute deviation from the median, ppm (unscaled).'),
        ],
    },
    'shift_pair_atoms': {
        'description': 'The pairs of atoms compared in shift_pairs (by IUPAC nomenclature): geminal CH2 protons, '
                       'NH2 protons, the two methyl groups of Val and Leu (carbons, and the first proton of each) '
                       'and the two NH2 groups of Arg, and the two sides of Phe and Tyr rings.',
        'order': 'comp_id, kind, atom1',
        'columns': [
            ('comp_id', S, 'Residue.'),
            ('kind', S, '"CH2", "NH2", "geminal groups" or "ring sides".'),
            ('atom1', S, 'First atom.'),
            ('atom2', S, 'Second atom.'),
        ],
    },
    'shift_pairs': {
        'description': 'One row per residue, shift list and pair of shift_pair_atoms with at least one of the two '
                       'atoms in bmrb_shifts: both shifts side by side with both ambiguity codes, so whether '
                       'stereo-specific assignment matters is visible (ambiguity code 2 or 3: not '
                       'stereo-specifically assigned, the names may be swapped; 1: assigned). Identical values on '
                       'the two sides of a ring usually mean one averaged signal reported for both (fast flipping), '
                       'not two that coincide. ' + DUPLICATES + ' (value null, conflicting true).',
        'order': 'entry_id, assigned_chem_shift_list_id, entity_assembly_id, comp_index_id, atom1',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('assigned_chem_shift_list_id', I, 'Assigned_chem_shift_list_ID.'),
            ('entity_assembly_id', I, 'Entity_assembly_ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('comp_index_id', I, 'BMRB residue number.'),
            ('comp_id', S, 'Residue.'),
            ('kind', S, 'shift_pair_atoms.kind.'),
            ('atom1', S, 'First atom.'),
            ('atom2', S, 'Second atom.'),
            ('value1', D, 'Shift of atom1, ppm (null: not assigned, or conflicting).'),
            ('value2', D, 'Shift of atom2, ppm.'),
            ('ambiguity_code1', I, 'Ambiguity code of atom1.'),
            ('ambiguity_code2', I, 'Ambiguity code of atom2.'),
            ('difference', D, 'value1 - value2, ppm (signed: the sign is meaningful only when both are '
                              'stereo-specifically assigned).'),
            ('n_reported', I, 'How many of the two have a value: 1 or 2.'),
            ('conflicting', B, 'One of the two atoms has conflicting values in the list.'),
        ],
    },
}

PARAMETERS = {'random_coil': list(SOURCES), 'default_random_coil': DEFAULT_SOURCE, 'potenci': POTENCI_COMMIT}


def random_coil_rows() -> tuple[list, list]:
    """ The random_coil_shifts and random_coil_corrections rows, from RC_ARRAYS. """

    shifts = []
    for prefix, atom in RC_ATOMS.items():
        for index, comp in enumerate(RC_ORDER):
            value = RC_ARRAYS['%s_av' % prefix][index]
            if value == 0:  # Gly CB, Pro N and H
                continue
            base = {'source': SOURCE, 'comp_id': comp, 'atom_id': atom,
                    'temperature_coefficient': RC_ARRAYS['%s_t' % prefix][index],
                    'reference_temperature_k': REFERENCE_TEMPERATURE_K}
            shifts.append(dict(base, state='reference', value=value, ka=None, reference_ph=REFERENCE_PH))
            if comp in KA:
                for state, values in zip(('protonated', 'deprotonated'), RC_ARRAYS['%s_ph_0' % comp[:3].lower()]):
                    shifts.append(dict(base, state=state, value=values[PH_ATOMS.index(prefix)], ka=KA[comp],
                                       reference_ph=None))
    corrections = []
    for applies_to, prefixes in (('ALL', RC_ATOMS), ('GLY', ('ca', 'co', 'n'))):
        for prefix in prefixes:
            for letter, offset in OFFSETS.items():
                values = RC_ARRAYS['%s%s_%s' % ('gly_' if applies_to == 'GLY' else '', prefix, letter)]
                # The 21st value is the chain end's 0
                for comp, correction in zip(RC_ORDER, values[:20]):
                    corrections.append({'source': SOURCE, 'applies_to': applies_to, 'atom_id': RC_ATOMS[prefix],
                                        'neighbor_offset': offset, 'neighbor_comp_id': comp,
                                        'correction': correction})
    base, tables = schwarzinger_tables()
    for (comp, state), values in base.items():
        for atom, value in values.items():
            shifts.append({'source': SCHWARZINGER_SOURCE, 'comp_id': comp, 'atom_id': atom, 'state': state,
                           'value': value, 'temperature_coefficient': None, 'ka': None,
                           'reference_temperature_k': SCHWARZINGER_TEMPERATURE_K, 'reference_ph': SCHWARZINGER_PH})
    for atom, rows in tables.items():
        for comp, (_, factors) in rows.items():
            for letter, correction in zip('ABCD', factors):
                corrections.append({'source': SCHWARZINGER_SOURCE, 'applies_to': 'ALL', 'atom_id': atom,
                                    'neighbor_offset': SCHWARZINGER_OFFSETS[letter], 'neighbor_comp_id': comp,
                                    'correction': correction})
    potenci = _potenci.tables()
    for comp, values in potenci['central'].items():
        for atom, value in values.items():
            shifts.append({'source': POTENCI_SOURCE, 'comp_id': comp, 'atom_id': atom, 'state': 'reference',
                           'value': value, 'temperature_coefficient': potenci['temperature'][comp].get(atom),
                           'ka': None, 'reference_temperature_k': _potenci.REFERENCE_TEMPERATURE_K,
                           'reference_ph': _potenci.REFERENCE_PH})
    for comp, atoms in potenci['neighbours'].items():
        for atom, by_offset in atoms.items():
            for offset, correction in by_offset.items():
                corrections.append({'source': POTENCI_SOURCE, 'applies_to': 'ALL', 'atom_id': atom,
                                    'neighbor_offset': offset, 'neighbor_comp_id': comp, 'correction': correction})
    return shifts, corrections


def potenci_conditions(temperature_k, temperature_flag, ph, ionic_strength, units) -> dict:
    """ What POTENCI is given for one shift list, from its bmrb_shift_lists row. """

    use_temperature = temperature_k is not None and temperature_flag is None
    factor = POTENCI_IONIC_UNITS.get((units or '').strip())
    molar = ionic_strength * factor if factor is not None and ionic_strength is not None else None
    usable = molar is not None and 0 <= molar <= POTENCI_MAX_IONIC_STRENGTH
    return dict(temperature_k=float(temperature_k) if use_temperature else _potenci.REFERENCE_TEMPERATURE_K,
                temperature_corrected=use_temperature, ph=float(ph) if ph is not None else None,
                ph_corrected=ph is not None,
                ionic_strength_m=float(molar) if usable else POTENCI_DEFAULT_IONIC_STRENGTH,
                ionic_strength_assumed=not usable)


def potenci_rows(con, workers: int) -> tuple[list, list]:
    """ The potenci_lists and potenci_random_coil rows: POTENCI on every (list, protein entity) with
    backbone shifts, one run per distinct sequence, temperature and ionic strength (its pKa step, the
    slow part, is shared by every pH), in `workers` processes. """

    standard = ', '.join("'%s'" % c for c in RC_ORDER)
    pairs = con.execute("""
SELECT DISTINCT s.entry_id, s.assigned_chem_shift_list_id, s.entity_id, l.temperature_k, l.temperature_flag, l.ph,
       l.ionic_strength, l.ionic_strength_units
FROM bmrb_shifts AS s
LEFT JOIN bmrb_shift_lists AS l USING (entry_id, assigned_chem_shift_list_id)
WHERE s.atom_id IN ('CA', 'CB', 'C', 'N', 'H', 'HA', 'HA2', 'HA3') AND s.comp_id IN (%s)
ORDER BY ALL""" % standard).fetchall()
    sequences = {}
    for entry_id, entity_id, index, comp in con.execute(
            'SELECT entry_id, entity_id, comp_index_id, comp_id FROM bmrb_sequences '
            'ORDER BY entry_id, entity_id, comp_index_id').fetchall():
        sequences.setdefault((entry_id, entity_id), []).append((index, comp))

    lists, jobs = [], {}
    for entry_id, list_id, entity_id, temperature_k, flag, ph, ionic, units in pairs:
        sequence = sequences.get((entry_id, entity_id), [])
        conditions = potenci_conditions(temperature_k, flag, ph, ionic, units)
        seq = _potenci.sequence_string([comp for _, comp in sequence])
        row = dict(entry_id=entry_id, assigned_chem_shift_list_id=list_id, entity_id=entity_id,
                   status='no sequence' if not sequence else None, n_residues=len(sequence), n_predicted=0,
                   nonstandard=sorted({c for _, c in sequence if c not in _potenci.ONE_LETTER}), **conditions)
        lists.append((row, sequence, seq))
        if sequence:
            key = (seq, conditions['temperature_k'], conditions['ionic_strength_m'])
            jobs.setdefault(key, set()).add(conditions['ph'])
    job_list = [(seq, t, ion, sorted(phs, key=lambda p: (p is None, p))) for (seq, t, ion), phs in jobs.items()]
    results = {}
    if workers > 1 and len(job_list) > 1:
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn')) as pool:
            for job, status, by_ph, reference in pool.map(_potenci.run_job, job_list, chunksize=4):
                results[job[:3]] = (status, by_ph, reference)
    else:
        for job in job_list:
            job, status, by_ph, reference = _potenci.run_job(job)
            results[job[:3]] = (status, by_ph, reference)

    shifts = []
    for row, sequence, seq in lists:
        if row['status'] is not None:
            continue
        status, by_ph, reference = results[(seq, row['temperature_k'], row['ionic_strength_m'])]
        row['status'] = status
        if status != 'ok':
            continue
        predicted = by_ph[row['ph']]
        standard_at = [comp in _potenci.ONE_LETTER for _, comp in sequence]
        done = set()
        for (position, atom), value in sorted(predicted.items()):
            index, comp = sequence[position - 1]
            window = standard_at[max(0, position - 3):position + 2]
            shifts.append(dict(entry_id=row['entry_id'], assigned_chem_shift_list_id=row['assigned_chem_shift_list_id'],
                               entity_id=row['entity_id'], comp_index_id=index, comp_id=comp, atom_id=atom,
                               rc_sequence=reference.get((position, atom)), rc_value=value,
                               neighbors_standard=all(window)))
            done.add(position)
        row['n_predicted'] = len(done)
    return [row for row, _, _ in lists], shifts


# One value per atom, shift list and assembly copy; conflicting duplicates are marked
ATOMS_SQL = """
SELECT entry_id, assigned_chem_shift_list_id, entity_assembly_id, entity_id, comp_index_id, comp_id, atom_id,
       CASE WHEN count(DISTINCT value) = 1 THEN min(value) END AS value, count(DISTINCT value) > 1 AS conflicting,
       min(ambiguity_code) AS ambiguity_code
FROM bmrb_shifts {where}
GROUP BY ALL"""

SHIFT_RANDOM_COIL_SQL = """
CREATE TABLE shift_random_coil AS
WITH atoms AS ({atoms}),
shifts AS (
  SELECT a.*, src.source,
         CASE WHEN a.comp_id = 'GLY' AND a.atom_id IN ('HA2', 'HA3') THEN 'HA' ELSE a.atom_id END AS rc_atom
  FROM atoms AS a CROSS JOIN (SELECT DISTINCT source FROM random_coil_shifts WHERE source IN ({sources})) AS src
  WHERE NOT a.conflicting
),
neighbors AS (
  SELECT s.source, s.entry_id, s.assigned_chem_shift_list_id, s.entity_assembly_id, s.entity_id, s.comp_index_id,
         s.atom_id, sum(coalesce(c.correction, 0)) AS correction,
         bool_and(n.comp_id IS NULL OR n.comp_id IN ({standard})) AS neighbors_standard
  FROM shifts AS s
  CROSS JOIN (VALUES (-2), (-1), (1), (2)) AS o(k)
  LEFT JOIN bmrb_sequences AS n
         ON n.entry_id = s.entry_id AND n.entity_id = s.entity_id AND n.comp_index_id = s.comp_index_id + o.k
  LEFT JOIN random_coil_corrections AS c
         ON c.source = s.source AND c.atom_id = s.rc_atom AND c.neighbor_offset = o.k AND c.neighbor_comp_id = n.comp_id
        AND c.applies_to = CASE WHEN s.comp_id = 'GLY' AND s.rc_atom IN ('CA', 'C', 'N')
                                 AND EXISTS (SELECT 1 FROM random_coil_corrections AS g
                                             WHERE g.source = s.source AND g.applies_to = 'GLY')
                                THEN 'GLY' ELSE 'ALL' END
  GROUP BY ALL
),
valued AS (
  SELECT s.*, r.value + nb.correction AS rc_sequence, r.temperature_coefficient, nb.neighbors_standard,
         l.temperature_k IS NOT NULL AND l.temperature_flag IS NULL
             AND r.temperature_coefficient IS NOT NULL AS temperature_known,
         p.ka IS NOT NULL AND l.ph IS NOT NULL AS ph_known,
         (p.ka / (p.ka + pow(10, -l.ph))) * d.value + (1 - p.ka / (p.ka + pow(10, -l.ph))) * p.value
             + nb.correction AS rc_ph,
         (l.temperature_k - r.reference_temperature_k) * r.temperature_coefficient / 1000 AS temperature_correction
  FROM shifts AS s
  JOIN random_coil_shifts AS r ON r.source = s.source AND r.comp_id = s.comp_id AND r.atom_id = s.rc_atom
   AND r.state = 'reference'
  JOIN neighbors AS nb ON nb.source = s.source AND nb.entry_id = s.entry_id AND nb.assigned_chem_shift_list_id = s.assigned_chem_shift_list_id
   AND nb.entity_assembly_id IS NOT DISTINCT FROM s.entity_assembly_id AND nb.entity_id = s.entity_id
   AND nb.comp_index_id = s.comp_index_id AND nb.atom_id = s.atom_id
  LEFT JOIN random_coil_shifts AS p ON p.source = r.source AND p.comp_id = s.comp_id AND p.atom_id = s.rc_atom
   AND p.state = 'protonated'
  LEFT JOIN random_coil_shifts AS d ON d.source = r.source AND d.comp_id = s.comp_id AND d.atom_id = s.rc_atom
   AND d.state = 'deprotonated'
  LEFT JOIN bmrb_shift_lists AS l
         ON l.entry_id = s.entry_id AND l.assigned_chem_shift_list_id = s.assigned_chem_shift_list_id
),
from_tables AS (
  SELECT entry_id, assigned_chem_shift_list_id, entity_assembly_id, entity_id, comp_index_id, comp_id, atom_id, value,
         source, source = ? AS is_default, rc_sequence,
         CASE WHEN ph_known THEN rc_ph ELSE rc_sequence END
             + CASE WHEN temperature_known THEN temperature_correction ELSE 0 END AS rc_value,
         value - rc_value AS delta, temperature_known AS temperature_corrected, ph_known AS ph_corrected,
         neighbors_standard
  FROM valued
),
from_potenci AS (
  SELECT a.entry_id, a.assigned_chem_shift_list_id, a.entity_assembly_id, a.entity_id, a.comp_index_id, a.comp_id,
         a.atom_id, a.value, ? AS source, source = ? AS is_default, p.rc_sequence, p.rc_value,
         a.value - p.rc_value AS delta, pl.temperature_corrected, pl.ph_corrected, p.neighbors_standard
  FROM atoms AS a
  JOIN potenci_random_coil AS p
    ON p.entry_id = a.entry_id AND p.assigned_chem_shift_list_id = a.assigned_chem_shift_list_id
   AND p.entity_id = a.entity_id AND p.comp_index_id = a.comp_index_id AND p.comp_id = a.comp_id
   AND p.atom_id = CASE WHEN a.comp_id = 'GLY' AND a.atom_id IN ('HA2', 'HA3') THEN 'HA' ELSE a.atom_id END
  JOIN potenci_lists AS pl
    ON pl.entry_id = a.entry_id AND pl.assigned_chem_shift_list_id = a.assigned_chem_shift_list_id
   AND pl.entity_id = a.entity_id
  WHERE NOT a.conflicting
)
SELECT * FROM from_tables
UNION ALL
SELECT * FROM from_potenci
ORDER BY entry_id, assigned_chem_shift_list_id, entity_assembly_id, comp_index_id, atom_id, source"""

SHIFT_STATISTICS_SQL = """
CREATE TABLE shift_statistics AS
WITH atoms AS ({atoms}),
good AS (SELECT * FROM atoms WHERE NOT conflicting),
chosen AS (
  SELECT entry_id, entity_id, pdb_id, pdb_entity_id FROM (
    SELECT m.*, row_number() OVER (PARTITION BY m.entry_id, m.entity_id
                                   ORDER BY m.best DESC, m.n_identical DESC, m.identity DESC, m.pdb_id,
                                            m.pdb_entity_id) AS k
    FROM bmrb_entity_map AS m WHERE list_contains(m.match_types, 'exact')
  ) WHERE k = 1
),
first_chain AS (SELECT pdb_id, entity_id, min(label_asym_id) AS label_asym_id FROM chains GROUP BY ALL),
mapped AS (
  SELECT g.*, res.dssp
  FROM good AS g
  JOIN chosen AS c ON c.entry_id = g.entry_id AND c.entity_id = g.entity_id
  JOIN bmrb_residue_map AS r ON r.entry_id = c.entry_id AND r.entity_id = c.entity_id AND r.pdb_id = c.pdb_id
   AND r.pdb_entity_id = c.pdb_entity_id AND r.comp_index_id = g.comp_index_id AND r.identical
  JOIN first_chain AS fc ON fc.pdb_id = c.pdb_id AND fc.entity_id = c.pdb_entity_id
  JOIN residues AS res ON res.pdb_id = fc.pdb_id AND res.label_asym_id = fc.label_asym_id
   AND res.label_seq_id = r.label_seq_id
),
stats AS (
  SELECT 'all' AS subset, comp_id, atom_id, NULL::VARCHAR AS dssp, {measures} FROM good GROUP BY ALL
  UNION ALL
  SELECT 'mapped', comp_id, atom_id, NULL, {measures} FROM mapped GROUP BY ALL
  UNION ALL
  SELECT 'mapped', comp_id, atom_id, dssp, {measures} FROM mapped WHERE dssp IS NOT NULL GROUP BY ALL
)
SELECT * FROM stats ORDER BY subset, comp_id, atom_id, dssp NULLS FIRST""".format(
    atoms=ATOMS_SQL.format(where=''),
    measures='count(*)::INTEGER AS n, count(DISTINCT entry_id)::INTEGER AS n_entries, avg(value) AS mean, '
             'stddev_samp(value) AS sd, median(value) AS median, mad(value) AS mad')

SHIFT_PAIRS_SQL = """
CREATE TABLE shift_pairs AS
WITH atoms AS ({atoms})
SELECT a.entry_id, a.assigned_chem_shift_list_id, a.entity_assembly_id, a.entity_id, a.comp_index_id, a.comp_id,
       p.kind, p.atom1, p.atom2,
       max(a.value) FILTER (WHERE a.atom_id = p.atom1) AS value1,
       max(a.value) FILTER (WHERE a.atom_id = p.atom2) AS value2,
       min(a.ambiguity_code) FILTER (WHERE a.atom_id = p.atom1) AS ambiguity_code1,
       min(a.ambiguity_code) FILTER (WHERE a.atom_id = p.atom2) AS ambiguity_code2,
       value1 - value2 AS difference,
       ((value1 IS NOT NULL)::INTEGER + (value2 IS NOT NULL)::INTEGER) AS n_reported,
       bool_or(a.conflicting) AS conflicting
FROM atoms AS a
JOIN shift_pair_atoms AS p ON p.comp_id = a.comp_id AND a.atom_id IN (p.atom1, p.atom2)
GROUP BY a.entry_id, a.assigned_chem_shift_list_id, a.entity_assembly_id, a.entity_id, a.comp_index_id, a.comp_id,
         p.kind, p.atom1, p.atom2
ORDER BY a.entry_id, a.assigned_chem_shift_list_id, a.entity_assembly_id, a.comp_index_id, p.atom1""".format(
    atoms=ATOMS_SQL.format(where="WHERE atom_id IN (SELECT atom1 FROM shift_pair_atoms UNION "
                                 "SELECT atom2 FROM shift_pair_atoms)"))


def _create(con, name: str, rows: list) -> None:
    schema = pa.schema([pa.field(c, k) for c, k, _ in TABLES[name]['columns']])
    con.register('rows_arrow', pa.Table.from_pylist(rows, schema=schema))
    con.execute('CREATE TABLE %s AS SELECT * FROM rows_arrow ORDER BY %s' % (name, TABLES[name]['order']))
    con.unregister('rows_arrow')


def run(context) -> None:
    """ context: stages.ReleaseContext. Needs bmrb_shifts, bmrb_shift_lists and bmrb_sequences
    (stages/bmrb_shifts.py), and the core's BMRB maps, chains and residues. """

    con = context.con
    shifts, corrections = random_coil_rows()
    _create(con, 'random_coil_shifts', shifts)
    _create(con, 'random_coil_corrections', corrections)
    _create(con, 'shift_pair_atoms', [dict(zip(('comp_id', 'kind', 'atom1', 'atom2'), p)) for p in PAIR_ATOMS])
    rc_atoms = "WHERE atom_id IN ('CA', 'CB', 'C', 'N', 'H', 'HA', 'HA2', 'HA3') AND comp_id IN (%s)" \
               % ', '.join("'%s'" % c for c in RC_ORDER)
    standard = ', '.join("'%s'" % c for c in RC_ORDER)
    workers = getattr(context.settings, 'workers', 1) or 1
    potenci_lists, potenci_shifts = potenci_rows(con, workers)
    _create(con, 'potenci_lists', potenci_lists)
    _create(con, 'potenci_random_coil', potenci_shifts)
    statuses = {}
    for row in potenci_lists:
        statuses[row['status'].split(':')[0]] = statuses.get(row['status'].split(':')[0], 0) + 1
    logger.info('POTENCI: %d lists and entities, %s', len(potenci_lists), statuses)
    sources = ', '.join("'%s'" % source for source in TABLE_SOURCES)
    con.execute(SHIFT_RANDOM_COIL_SQL.format(atoms=ATOMS_SQL.format(where=rc_atoms), standard=standard,
                                             sources=sources),
                [DEFAULT_SOURCE, POTENCI_SOURCE, DEFAULT_SOURCE])
    con.execute(SHIFT_STATISTICS_SQL)
    con.execute(SHIFT_PAIRS_SQL)
    context.info['reference_shifts'] = {'random_coil': {SOURCE: CITATION, SCHWARZINGER_SOURCE: SCHWARZINGER_CITATION,
                                                        POTENCI_SOURCE: POTENCI_CITATION},
                                        'default_random_coil': DEFAULT_SOURCE,
                                        'potenci': {'commit': POTENCI_COMMIT, 'statuses': statuses}}


STEP = ReleaseStep(name='reference_shifts', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
