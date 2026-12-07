""" The command line: reboxitory ingest | serve | status. """

import argparse
import json
import logging
import sys

from reboxitory.config import Settings
from reboxitory.sets import DEFAULT_PISCES_PATTERN, parse_id_list, parse_pisces, read_source, resolve_pisces


def _ingest(args, settings: Settings) -> int:
    from reboxitory.ingest import build_release, process_entries

    if args.workers:
        settings.workers = args.workers
    if args.keep_releases is not None:
        settings.keep_releases = args.keep_releases

    set_chains, set_texts = [], {}
    pisces = args.pisces
    if not pisces and not args.ids:
        pisces = 'latest'
    if pisces:
        path = resolve_pisces(pisces, settings.pisces_dir, args.pisces_pattern)
        logging.info('PISCES list: %s', path)
        text = path.read_text()
        set_chains += parse_pisces(text, source=path.name)
        set_texts[path.name] = text
    for spec in args.ids or []:
        if '=' not in spec:
            print('--ids takes NAME=FILE_OR_URL, such as bmrb=bmrb_pdb_ids.txt', file=sys.stderr)
            return 2
        set_name, source = spec.split('=', 1)
        text, name = read_source(source)
        set_chains += parse_id_list(text, source=name, set_name=set_name)
        set_texts['%s-%s' % (set_name, name)] = text

    pdb_ids = list(dict.fromkeys(chain.pdb_id for chain in set_chains))
    if args.limit:
        pdb_ids = pdb_ids[:args.limit]
        keep = set(pdb_ids)
        set_chains = [chain for chain in set_chains if chain.pdb_id in keep]
    logging.info('%d chains in %d entries', len(set_chains), len(pdb_ids))

    results = process_entries(settings, pdb_ids, force=args.force, use_dssp=not args.no_dssp)
    release = build_release(settings, results, set_chains, set_texts, use_dssp=not args.no_dssp)
    print(release)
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
                                         'matching --pisces-pattern (the default when no --ids are given). '
                                         'Lists are downloaded into REBOXITORY_PISCES_DIR, and one already there '
                                         'is reused.')
    ingest.add_argument('--pisces-pattern', default=DEFAULT_PISCES_PATTERN,
                        help='Which precompiled PISCES list "latest" means (default: %(default)s).')
    ingest.add_argument('--ids', action='append', metavar='NAME=FILE',
                        help='An extra set: a file or URL of PDB IDs, one per line, optionally with an author '
                             'chain ("1ABC" or "1ABC A"). Repeatable.')
    ingest.add_argument('--limit', type=int, help='Only the first N entries (for trying things out).')
    ingest.add_argument('--workers', type=int, help='Parallel processes (default: REBOXITORY_WORKERS or all CPUs).')
    ingest.add_argument('--force', action='store_true', help='Process every entry again, ignoring the work cache.')
    ingest.add_argument('--no-dssp', action='store_true', help='Skip secondary structure.')
    ingest.add_argument('--keep-releases', type=int, help='Old releases to keep (default: 3).')

    serve = sub.add_parser('serve', help='Run the HTTP API.')
    serve.add_argument('--host', default='0.0.0.0')
    serve.add_argument('--port', type=int, default=8100)
    serve.add_argument('--workers', type=int, default=2)

    sub.add_parser('status', help='Show the current release.')

    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
    settings = Settings()
    return {'ingest': _ingest, 'serve': _serve, 'status': _status}[args.command](args, settings)


if __name__ == '__main__':
    sys.exit(main())
