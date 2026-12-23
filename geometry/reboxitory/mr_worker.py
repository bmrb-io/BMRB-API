""" Converts one original restraint file (.mr) to NMR-STAR with wwpdb.utils.nmr, the parser behind
bmrb-extract. Run by reboxitory.mr_convert as a script, in the Python that has that package
(Settings.mr_python), one process per entry: the package keeps files in its working directory and
state in its modules, and can take long enough to need killing.

  python -I mr_worker.py --version
  python -I mr_worker.py DIRECTORY COMPONENTS NAME

DIRECTORY holds NAME.mr and NAME.cif, uncompressed (NAME: the PDB ID), and gets out.str (NMR-STAR, if anything was
converted), log.json (the package's report) and worker.json. COMPONENTS is a directory tree of
chemical components (<first letter>/<ID>/<ID>.cif) for the residues the package doesn't come with.

Nothing here but the standard library and wwpdb.utils.nmr may be imported. MR_CONVERSION.md has the
notes on the package: versions, known problems, how to upgrade.
"""

import importlib.metadata
import json
import os
import sys
import time
import traceback

PACKAGE = 'wwpdb.utils.nmr'
# As for a legacy deposition being remediated, without a chemical shift file
PARAMETERS = {'nonblk_anomalous_cs': True, 'nonblk_bad_nterm': True, 'resolve_conflict': True,
              'check_mandatory_tag': False, 'remediation': True, 'permit_missing_cs_file': True,
              'merge_any_pk_as_is': True}


def convert(directory: str, components: str, name: str) -> dict:
    os.chdir(directory)
    path = lambda file_name: os.path.join(directory, file_name)
    started, result = time.time(), {'ok': False, 'error': None}
    try:
        from wwpdb.utils.nmr import ChemCompUtil
        # Where the package looks for components; it is read when a ChemCompUtil is made
        ChemCompUtil.CC_CVS_PATH = components
        from wwpdb.utils.nmr.NmrDpUtility import NmrDpUtility

        utility = NmrDpUtility()
        # nm-res-mr: a public PDB .mr file as it is, of any and several formats, which the package splits
        utility.addInput(name='atypical_restraint_file_path_list', type='file_dict_list', value=[
            {'file_name': path(name + '.mr'), 'file_type': 'nm-res-mr', 'original_file_name': name + '.mr'}])
        utility.addInput(name='coordinate_file_path', value=path(name + '.cif'), type='file')
        for parameter, value in PARAMETERS.items():
            utility.addInput(name=parameter, value=value, type='param')
        utility.setLog(path('log.json'))
        utility.setDestination(path('out.str'))
        utility.setVerbose(False)
        utility.addOutput(name='entry_id', value=name, type='param')
        result['ok'] = bool(utility.op('nmr-cs-mr-merge'))
    except Exception as error:  # Reported to mr_convert, which records it
        traceback.print_exc()
        result['error'] = '%s: %s' % (type(error).__name__, error)
    result['seconds'] = round(time.time() - started, 1)
    return result


def main() -> int:
    if sys.argv[1:] == ['--version']:
        print(importlib.metadata.version(PACKAGE))
        return 0
    directory, components = (os.path.abspath(path) for path in sys.argv[1:3])
    result = convert(directory, components, sys.argv[3])
    with open(os.path.join(directory, 'worker.json'), 'w', encoding='utf-8') as handle:
        json.dump(result, handle)
    return 0


if __name__ == '__main__':
    sys.exit(main())
