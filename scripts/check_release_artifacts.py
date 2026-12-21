"""Check local release archives against committed source and declared package data."""

import argparse
import re
import subprocess
import tarfile
from io import BytesIO
from pathlib import Path
from stat import S_ISLNK
from zipfile import ZipFile

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10 release jobs
    import tomli as tomllib


ROOT = Path(__file__).resolve().parents[1]
SDIST_SOURCE = {'LICENSE', 'MANIFEST.in', 'README.md', 'build_inchi.py', 'pyproject.toml', 'setup.py'}
SDIST_METADATA = {'PKG-INFO', 'setup.cfg'} | {
    f'chython.egg-info/{name}' for name in
    ('PKG-INFO', 'SOURCES.txt', 'dependency_links.txt', 'requires.txt', 'top_level.txt')
}
NATIVE = re.compile(r'chython/core/(?:_core(?:\.[\w-]+)?\.(?:so|pyd)|libinchi\.(?:dll|dylib|so))')
TEXT_SUFFIXES = {'.in', '.js', '.md', '.pxi', '.py', '.pyx', '.toml', '.tsv'}


def committed_sources(config, revision, wheel):
    """Read release inputs from one Git commit."""
    raw = subprocess.check_output(['git', 'ls-tree', '-rz', '--name-only', revision, '--', 'chython',
                                   *sorted(SDIST_SOURCE)], cwd=ROOT)
    tracked = set(raw.decode().split('\0'))
    modules = {
        name for name in tracked
        if name.startswith('chython/') and '/test/' not in name and name.endswith('.py')
    }
    resources = {
        f"{package.replace('.', '/')}/{name}"
        for package, names in config['tool']['setuptools']['package-data'].items()
        for name in names
    }
    source = modules | resources
    if not wheel:
        source |= SDIST_SOURCE | {
            name for name in tracked if name.startswith('chython/core/') and name.endswith(('.pyx', '.pxi'))
        }
    paths = source | {'LICENSE', 'README.md'}
    if missing := paths - tracked:
        raise ValueError('uncommitted release inputs: ' + ', '.join(sorted(missing)))
    raw = subprocess.check_output(['git', 'archive', '--format=tar', revision, '--', *sorted(paths)], cwd=ROOT)
    files = {}
    with tarfile.open(fileobj=BytesIO(raw), mode='r:') as archive:
        for member in archive:
            if member.isdir():
                continue
            if not member.isfile():
                raise ValueError(f'non-file release input: {member.name}')
            with archive.extractfile(member) as stream:
                files[member.name] = stream.read()
    if missing := paths - files.keys():
        raise ValueError('missing committed release inputs: ' + ', '.join(sorted(missing)))
    return source, files


def archive_members(path, version):
    """Yield each regular file as an archive-relative name and bytes."""
    if path.suffix == '.whl':
        with ZipFile(path) as archive:
            for member in archive.infolist():
                if S_ISLNK(member.external_attr >> 16):
                    raise ValueError(f'symlink in wheel: {member.filename}')
                if not member.is_dir():
                    yield member.filename, archive.read(member)
        return

    prefix = f'chython-{version}/'
    with tarfile.open(path, 'r:gz') as archive:
        for member in archive:
            if member.isdir():
                continue
            if not member.isfile() or not member.name.startswith(prefix):
                raise ValueError(f'invalid source archive member: {member.name}')
            with archive.extractfile(member) as stream:
                yield member.name[len(prefix):], stream.read()


def check(path, config, revision):
    wheel = path.suffix == '.whl'
    version = config['project']['version']
    source, files = committed_sources(config, revision, wheel)
    metadata = SDIST_METADATA
    wheel_license = f'chython-{version}.dist-info/licenses/LICENSE'
    descriptions = {'PKG-INFO', 'chython.egg-info/PKG-INFO'}
    if wheel:
        descriptions = {f'chython-{version}.dist-info/METADATA'}
        metadata = {
            f'chython-{version}.dist-info/{name}'
            for name in ('METADATA', 'WHEEL', 'top_level.txt', 'RECORD')
        } | {wheel_license}
    seen = set()
    native = set()
    for name, contents in archive_members(path, version):
        if name in seen:
            raise ValueError(f'duplicate member: {name}')
        seen.add(name)
        if name in source or wheel and name == wheel_license:
            original = Path('LICENSE' if wheel and name == wheel_license else name)
            expected = files[original.as_posix()]
            if original.suffix in TEXT_SUFFIXES or original.name.startswith('LICENSE'):
                contents = contents.replace(b'\r\n', b'\n')
                expected = expected.replace(b'\r\n', b'\n')
            if contents != expected:
                raise ValueError(f'archive member differs from committed release input: {name}')
        elif name in descriptions:
            _, separator, description = contents.replace(b'\r\n', b'\n').partition(b'\n\n')
            readme = files['README.md'].replace(b'\r\n', b'\n')
            if not separator or description.rstrip(b'\n') != readme.rstrip(b'\n'):
                raise ValueError(f'archive description differs from committed README.md: {name}')
        elif wheel and NATIVE.fullmatch(name):
            native.add(name)
        elif name not in metadata:
            raise ValueError(f'unexpected release member: {name}')
    if missing := (source | metadata) - seen:
        raise ValueError('missing release members: ' + ', '.join(sorted(missing)))
    if wheel and (len(native) != 2 or sum('/libinchi.' in name for name in native) != 1):
        raise ValueError('a release wheel must contain one core extension and one InChI library')
    print(f'{path.name}: {len(seen)} release members verified')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives', nargs='+', type=Path)
    args = parser.parse_args()
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    project = subprocess.check_output(['git', 'show', f'{revision}:pyproject.toml'], cwd=ROOT)
    config = tomllib.loads(project.decode('utf-8'))
    for path in args.archives:
        try:
            check(path, config, revision)
        except ValueError as exc:
            parser.error(f'{path.name}: {exc}')


if __name__ == '__main__':
    main()
