""" Third-party code kept as published, each with its licence beside it.

potenci.py   POTENCI, random-coil chemical shifts predicted from a protein sequence, at a temperature,
             pH and ionic strength. Nielsen JT, Mulder FAA (2018) POTENCI: prediction of temperature,
             neighbor and pH-corrected chemical shifts for intrinsically disordered proteins. J Biomol
             NMR 70:141-165. doi:10.1007/s10858-018-0166-5. From github.com/protein-nmr/POTENCI,
             file potenci.py3 at commit 6c90a07bb0 (2026-02-01, "this is POTENCI for python3"; its
             tables are identical to the 2019 releases potenci1_2.py and potenci1_3.py). MIT licence,
             potenci.LICENSE. Two changes, both checked by tests/test_reference_shifts.py against the
             upstream SHA-256 (POTENCI_SHA256): line endings CRLF -> LF, and the closing main() call
             guarded by `if __name__ == '__main__':` so that importing it runs nothing. Used through
             reboxitory/stages/_potenci.py, never changed here.
"""

POTENCI_SHA256 = '15ad2e59de17ca120a199c45b401a3d0ee55c9e95c5bdc312646896e7f5e1772'
POTENCI_COMMIT = '6c90a07bb0'
POTENCI_CITATION = ('Nielsen JT, Mulder FAA (2018) POTENCI: prediction of temperature, neighbor and pH-corrected '
                    'chemical shifts for intrinsically disordered proteins. J Biomol NMR 70:141-165. '
                    'doi:10.1007/s10858-018-0166-5')
