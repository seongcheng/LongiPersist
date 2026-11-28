"""Download and verify the published MultiNicheNet prior resources."""
import argparse
import errno
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import longipersist_runtime as runtime

INPUTS = Path('resources/nichenet')


def matches(path, record):
    if not path.is_file() or path.stat().st_size != record['bytes']:
        return False
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest() == record['sha256']


def download(url, path):
    if not url.startswith('https://zenodo.org/'):
        raise ValueError('Expected an official HTTPS Zenodo resource.')
    curl = shutil.which('curl')
    if curl:
        subprocess.run([curl, '--fail', '--location', '--silent', '--show-error',
                        '--proto', '=https', '--proto-redir', '=https',
                        '--connect-timeout', '30', '--max-time', '1800',
                        '--retry', '3', '--output', str(path), url], check=True)
    else:
        # Keep redirects on HTTPS when curl is unavailable.
        class HTTPSRedirect(urllib.request.HTTPRedirectHandler):
            def redirect_request(self, req, fp, code, msg, headers, newurl):
                if not newurl.startswith('https://'):
                    raise ValueError('Refusing a non-HTTPS redirect.')
                return super().redirect_request(req, fp, code, msg, headers, newurl)
        opener = urllib.request.build_opener(HTTPSRedirect())
        with opener.open(url, timeout=60) as source, path.open('wb') as destination:
            shutil.copyfileobj(source, destination, 1024 * 1024)


def fetch(record, directory, check=False):
    name = record['filename']
    if Path(name).name != name:
        raise ValueError('Resource filename must be a basename.')
    target = directory / name
    if target.is_symlink():
        raise ValueError('Expected a regular resource file: ' + name)
    if target.exists():
        if not matches(target, record):
            raise ValueError('Existing file failed size/SHA-256 verification; preserved: ' + name)
        return {'filename': name, 'status': 'verified', 'bytes': record['bytes'], 'sha256': record['sha256']}
    if check:
        raise FileNotFoundError('Missing resource: ' + name + '; run tools/fetch_resources.py to download it.')
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(prefix='.' + name + '.', suffix='.part', dir=directory, delete=False) as stream:
        temporary = Path(stream.name)
    try:
        download(record['url'], temporary)
        if not matches(temporary, record):
            raise ValueError('Downloaded file failed size/SHA-256 verification: ' + name)
        # Install without overwriting a file created by another process.
        temporary.chmod(0o644)
        try:
            target.hardlink_to(temporary)
        except OSError as error:
            # Some removable filesystems do not support hard links.
            if error.errno not in {errno.EPERM, errno.ENOTSUP, errno.EOPNOTSUPP, errno.EXDEV}:
                raise
            with target.open('xb') as installed:
                try:
                    with temporary.open('rb') as verified:
                        shutil.copyfileobj(verified, installed, 1024 * 1024)
                except BaseException:
                    target.unlink(missing_ok=True)
                    raise
    finally:
        temporary.unlink(missing_ok=True)
    return {'filename': name, 'status': 'downloaded_and_verified', 'bytes': record['bytes'], 'sha256': record['sha256']}


def main():
    records = json.loads((ROOT / 'config/MNN_external_resources.json').read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Verify local files without downloading.')
    parser.add_argument('--filename', choices=[record['filename'] for record in records], help='Process one resource instead of both.')
    parser.add_argument('--output', type=Path, default=runtime.PROJECT_ROOT / INPUTS, help='Resource directory; defaults to the analysis input location.')
    args = parser.parse_args()
    try:
        report = [fetch(record, args.output.expanduser(), args.check) for record in records
                  if args.filename is None or record['filename'] == args.filename]
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, str(error) + '\n')
    print(json.dumps({'resources': report}, indent=2))


if __name__ == '__main__':
    main()
