"""Connect separately obtained, checksum-matched inputs; never download or publish them."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest():
    return json.loads((ROOT / 'provenance/local_inputs_sha256.json').read_text())


def check_local_inputs():
    missing = [name for name, expected in manifest().items()
               if not (ROOT / name).is_file() or digest(ROOT / name) != expected]
    if missing:
        raise ValueError('Matching private inputs required. Run python -m src.local_inputs '
                         '--source <input-folder>. Missing/different: ' + ', '.join(missing))


def connect(source):
    source = Path(source).resolve()
    entries = manifest()
    # Validate the complete source and existing destinations before any copying.
    for name, expected in entries.items():
        candidate = source / name
        if not candidate.is_file() or digest(candidate) != expected:
            raise ValueError('Missing/different input: ' + str(candidate))
        target = ROOT / name
        if target.exists() and digest(target) != expected:
            raise ValueError('Refusing to overwrite a different local input: ' + name)
    copied = 0
    for name in entries:
        target = ROOT / name
        if not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source / name, target)
            copied += 1
    check_local_inputs()
    print(f'Validated {len(entries)} private inputs; copied {copied}. All remain Git-ignored.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True,
                        help='Folder containing data/reference, data/fixtures, data/snapshots and data/derived')
    args = parser.parse_args()
    connect(args.source)


if __name__ == '__main__':
    main()
