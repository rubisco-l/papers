#!/usr/bin/env python3
"""Compare extracted members and remove previously migrated session archives.

Inputs: HC14_DATA_ROOT and the migration verification/extraction logs.
Output: an append-only cleanup log under result/migration; Rat09 is excluded.
"""
import json
import os
from pathlib import Path, PurePosixPath
import tarfile


def main():
    """Resume the cleanup, stopping on any missing or differing member."""
    project = Path(__file__).resolve().parents[2]
    root = Path(os.environ['HC14_DATA_ROOT'])
    assert root.is_dir(), 'Data root is not mounted'
    result = project / 'result' / 'migration'
    records = {x['path']: x for x in map(json.loads,
               (result / 'hc14_verified_20261205.jsonl').read_text().splitlines())}
    completed = {line[9:] for line in
                 (result / 'hc14_extract_20261205.log').read_text().splitlines()
                 if line.startswith('COMPLETE ')}
    expected = sorted(p for p in completed if p in records
                      and p != 'AllRats-Variables.tar.gz'
                      and PurePosixPath(p).parts[0] != 'Rat09')
    assert len(expected) == 19, 'Unexpected archive inventory'
    log = result / 'hc14_archive_cleanup_20261208.jsonl'
    previous = list(map(json.loads, log.read_text().splitlines())) if log.exists() else []
    removed = {x['path'] for x in previous if x['status'] == 'removed'}
    with log.open('a', buffering=1) as output:
        for rel in expected:
            archive = root / rel
            if rel in removed:
                if archive.exists():
                    raise RuntimeError('Removed archive unexpectedly exists: ' + rel)
                continue
            if not archive.is_file():
                raise RuntimeError('Archive missing without removal record: ' + rel)
            record = records[rel]
            stat = archive.stat()
            signature = [stat.st_size, stat.st_mtime_ns]
            if signature != record['destination']:
                raise RuntimeError('Archive changed since migration: ' + rel)
            strip = archive.name[:-7] if archive.name.endswith(
                ('_clu.tar.gz', '_spk.tar.gz')) else None
            print('CHECK', rel, flush=True)
            count = 0
            checked_bytes = 0
            with tarfile.open(archive, 'r|gz') as compressed:
                for member in compressed:
                    parts = tuple(x for x in PurePosixPath(member.name).parts
                                  if x not in ('.', ''))
                    if member.name.startswith('/') or '..' in parts:
                        raise RuntimeError('Unsafe member: ' + member.name)
                    if strip:
                        if not parts or parts[0] != strip:
                            raise RuntimeError('Unexpected archive root: ' + member.name)
                        parts = parts[1:]
                    if not parts or member.isdir():
                        continue
                    if not member.isfile():
                        raise RuntimeError('Unsupported member: ' + member.name)
                    target = archive.parent.joinpath(*parts)
                    if not target.is_file() or target.stat().st_size != member.size:
                        raise RuntimeError('Missing or size mismatch: ' + str(target))
                    with compressed.extractfile(member) as source, target.open('rb') as dest:
                        while True:
                            a = source.read(4 * 1024 * 1024)
                            b = dest.read(4 * 1024 * 1024)
                            if a != b:
                                raise RuntimeError('Content mismatch: ' + str(target))
                            if not a:
                                break
                    count += 1
                    checked_bytes += member.size
            stat = archive.stat()
            if [stat.st_size, stat.st_mtime_ns] != signature:
                raise RuntimeError('Archive changed during comparison: ' + rel)
            output.write(json.dumps({'status': 'verified', 'path': rel,
                         'archive_sha256_prior': record['sha256'], 'members': count,
                         'unpacked_bytes': checked_bytes, 'archive_bytes': signature[0]},
                         ensure_ascii=False) + '\n')
            archive.unlink()
            output.write(json.dumps({'status': 'removed', 'path': rel,
                                     'bytes': signature[0]}, ensure_ascii=False) + '\n')
            print('REMOVED', rel, 'members', count, flush=True)
    print('ALL COMPLETE', len(expected), flush=True)


if __name__ == '__main__':
    main()
