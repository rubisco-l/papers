"""Read author MAT variables from an extracted directory or original archive."""
import hashlib
import io
import tarfile
from pathlib import Path

from scipy.io import loadmat


def load_variables(source, names):
    """Load named MAT files from source; return a filename-to-variables dict."""
    source = Path(source)
    if source.is_dir():
        return {name: loadmat(source / name, simplify_cells=True) for name in names}
    with tarfile.open(source, 'r:gz') as archive:
        return {name: loadmat(io.BytesIO(archive.extractfile(
            'AllRats-Variables/' + name).read()), simplify_cells=True) for name in names}


def input_hashes(source, names):
    """Return SHA-256 hashes of the archive or the requested extracted files."""
    source = Path(source)
    paths = [source / name for name in names] if source.is_dir() else [source]
    result = {}
    for path in paths:
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                digest.update(block)
        result[str(path.resolve())] = digest.hexdigest()
    return result
