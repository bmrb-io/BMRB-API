""" The command line: reboxitory ingest | convert-mr | serve | status. """

import argparse
import collections
import json
import logging
import sys
from pathlib import Path

from reboxitory.bmrb import SET_NAME as BMRB_SET, links_from_document, parse_bmrb_links
from reboxitory.config import Settings
from reboxitory.sets import DEFAULT_PISCES_PATTERN, parse_id_list, parse_pisces, read_source, resolve_pisces


def _ingest(args, settings: Settings) -> int:
    from reboxitory.ingest import build_release, process_entries

    if args.workers:
        settings.workers = args.workers
    if args.keep_releases is not None:
        settings.keep_releases = args.keep_releases

    set_chains, set_texts, bmrb = [], {}, None
    pisces = args.pisces
    # The statistics count chains of the PISCES set by default, so --all keeps it
    if not pisces and not args.ids and not args.bmrb:
        pisces = 'latest'
    if pisces:
        path = resolve_pisces(pisces, settings.pisces_dir, args.pisces_pattern)
        logging.info('PISCES list: %s', path)
        text = path.read_text()
        set_chains += parse_pisces(text, source=path.name)
        set_texts[path.name] = text
    bmrb_source = args.bmrb or settings.bmrb_links
    for spec in args.ids or []:
        if '=' not in spec:
            print('--ids takes NAME=FILE_OR_URL, such as nmr=nmr_pdb_ids.txt', file=sys.stderr)
            return 2
        set_name, source = spec.split('=', 1)
        if not set_name or '/' in set_name or set_name.startswith('.'):
            print('--ids: "%s" is not a usable set name (it is also used as a file name).' % set_name,
                  file=sys.stderr)
            return 2
        if set_name == BMRB_SET and bmrb_source:
            print('The "%s" set is made from the BMRB links; give the --ids set another name.' % BMRB_SET,
                  file=sys.stderr)
            return 2
        text, name = read_source(source)
        set_chains += parse_id_list(text, source=name, set_name=set_name)
        set_texts['%s-%s' % (set_name, name)] = text

    if bmrb_source == 'postgres':
        from reboxitory.bmrb_db import describe_source, read_links_document

        # Saved with the release in the form --bmrb FILE reads, so the release can be rebuilt offline
        document = read_links_document(settings)
        bmrb = links_from_document(document, describe_source(settings))
        set_texts['bmrb-links.json'] = json.dumps(document)
        logging.info('BMRB links: %d links to %d PDB entries', len(bmrb.links), len(bmrb.pdb_ids()))
    elif bmrb_source:
        text, name = read_source(bmrb_source)
        bmrb = parse_bmrb_links(text, source=name)
        set_texts['bmrb-links.json'] = text
        logging.info('BMRB links: %d links to %d PDB entries', len(bmrb.links), len(bmrb.pdb_ids()))

    everything = []
    if args.all:
        from reboxitory.archive import Archive

        everything = Archive(settings).all_entry_ids()
        logging.info('The whole archive: %d entries', len(everything))
    pdb_ids = list(dict.fromkeys([chain.pdb_id for chain in set_chains] + (bmrb.pdb_ids() if bmrb else [])
                                 + everything))
    if args.limit:
        pdb_ids = pdb_ids[:args.limit]
        keep = set(pdb_ids)
        set_chains = [chain for chain in set_chains if chain.pdb_id in keep]
        if bmrb:
            bmrb.links = [link for link in bmrb.links if link['pdb_id'] in keep]
    logging.info('%d entries to process (%d chains listed in sets)', len(pdb_ids), len(set_chains))

    results = process_entries(settings, pdb_ids, force=args.force, use_dssp=not args.no_dssp,
                              use_reduce=not args.no_reduce)
    release = build_release(settings, results, set_chains, set_texts, use_dssp=not args.no_dssp, bmrb=bmrb,
                            use_reduce=not args.no_reduce)
    print(release)
    return 0


def _convert_mr(args, settings: Settings) -> int:
    from reboxitory import mr_convert

    if args.workers:
        settings.workers = args.workers
    if args.output:
        settings.mr_converted = Path(args.output).absolute()
    if args.ids and not args.output:
        # Entries named by hand may have a better file already; the ingest's directory isn't the place to try
        print('--ids needs --output, a directory for the results.', file=sys.stderr)
        return 2
    pdb_ids = None
    if args.ids:
        text = Path(args.ids).read_text()
        pdb_ids = list(json.loads(text)['entries']) if text.lstrip().startswith('{') else text.split()
    records = mr_convert.convert_all(settings, pdb_ids, args.force, args.limit,
                                     Path(args.keep_work).absolute() if args.keep_work else None)
    for status, count in collections.Counter(record['status'] for record in records).most_common():
        logging.info('  %6d %s', count, status)
    summary = mr_convert.summarize(records)
    if args.summary:
        Path(args.summary).write_text(json.dumps(summary, indent=1) + '\n')
    if args.compare:
        lines = mr_convert.compare(json.loads(Path(args.compare).read_text()), summary)
        print('\n'.join(lines) if lines else 'No differences from %s' % args.compare)
    return 0


def _serve(args, settings: Settings) -> int:
    import uvicorn

    uvicorn.run('reboxitory.api.app:app', host=args.host, port=args.port, workers=args.workers,
                log_level='info', proxy_headers=True)
    return 0


def _status(args, settings: Settings) -> int:
    path = settings.current_release / 'release.json'
    if not path.exists():
        print('No current release under %s' % settings.releases_dir, file=sys.stderr)
        return 1
    print(json.dumps(json.loads(path.read_text()), indent=2))
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog='reboxitory', description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)

    ingest = sub.add_parser('ingest', help='Process entries and build a new release.')
    ingest.add_argument('--pisces', help='A PISCES chain list: a file, a URL, or "latest" for the newest list '
                                         'matching --pisces-pattern (the default when neither --ids nor --bmrb is '
                                         'given). '
                                         'Lists are downloaded into REBOXITORY_PISCES_DIR, and one already there '
                                         'is reused.')
    ingest.add_argument('--pisces-pattern', default=DEFAULT_PISCES_PATTERN,
                        help='Which precompiled PISCES list "latest" means (default: %(default)s).')
    ingest.add_argument('--ids', action='append', metavar='NAME=FILE',
                        help='An extra set: a file or URL of PDB IDs, one per line, optionally with an author '
                             'chain ("1ABC" or "1ABC A"). Repeatable.')
    ingest.add_argument('--bmrb', metavar='FILE_OR_URL',
                        help='BMRB-PDB links with BMRB entity sequences: "postgres" to read them from BMRB\'s '
                             'database (BMRB_API_CONFIG), or a JSON file of the same (such as the '
                             'sets/bmrb-links.json an earlier release saved). Every linked PDB entry is processed, BMRB residues are mapped '
                             'onto PDB residues, and the "bmrb" set is made. Default: REBOXITORY_BMRB_LINKS, if set. '
                             'Given here, it replaces the default PISCES list unless --pisces is given too.')
    ingest.add_argument('--all', action='store_true',
                        help='Process every entry in the archive (its divided mmCIF directory), as well as the '
                             'sets\' (which are still made: PISCES by default, the BMRB links if given). Entries '
                             'without protein or nucleic acid are recorded as skipped.')
    ingest.add_argument('--limit', type=int, help='Only the first N entries (for trying things out).')
    ingest.add_argument('--workers', type=int, help='Parallel processes (default: REBOXITORY_WORKERS or all CPUs).')
    ingest.add_argument('--force', action='store_true', help='Process every entry again, ignoring the work cache.')
    ingest.add_argument('--no-dssp', action='store_true', help='Skip secondary structure.')
    ingest.add_argument('--no-reduce', action='store_true',
                        help='Place N-H and aromatic C-H hydrogens on the heavy atoms instead of running Reduce '
                             '(nothing is flipped). For trying things out where Reduce is not installed.')
    ingest.add_argument('--keep-releases', type=int, help='Old releases to keep (default: 3).')

    convert = sub.add_parser('convert-mr', help='Convert the original restraint files (.mr) of the NMR entries that '
                                                'have no other restraints, for the next ingest (needs wwpdb.utils.nmr).')
    convert.add_argument('--ids', metavar='FILE', help='Only these PDB IDs (a list, or the entries of a --summary '
                                                       'file), whatever other files they have; needs --output.')
    convert.add_argument('--output', metavar='DIRECTORY',
                         help='Where the converted files go (default: REBOXITORY_MR_CONVERTED, which the ingest reads).')
    convert.add_argument('--limit', type=int, help='Only the first N files (for trying things out).')
    convert.add_argument('--workers', type=int, help='Files at a time, about 1 GB of memory each (default: '
                                                     'REBOXITORY_WORKERS or all CPUs).')
    convert.add_argument('--force', action='store_true', help='Convert again what is already converted.')
    convert.add_argument('--keep-work', metavar='DIRECTORY',
                         help='Keep the parser\'s working files, with its full report (log.json), here.')
    convert.add_argument('--summary', metavar='FILE', help='Write the counts per entry to this file.')
    convert.add_argument('--compare', metavar='FILE', help='Print what changed since this --summary file.')

    serve = sub.add_parser('serve', help='Run the HTTP API.')
    serve.add_argument('--host', default='0.0.0.0')
    serve.add_argument('--port', type=int, default=8100)
    serve.add_argument('--workers', type=int, default=2)

    sub.add_parser('status', help='Show the current release.')

    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
    settings = Settings()
    return {'ingest': _ingest, 'convert-mr': _convert_mr, 'serve': _serve, 'status': _status}[args.command](args, settings)


if __name__ == '__main__':
    sys.exit(main())
