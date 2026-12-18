"""Fetch public processed GEO files, verifying both new and cached copies."""
import hashlib
from pathlib import Path
from shutil import copyfileobj
from urllib.request import urlopen

DATA = Path(__file__).parent / "data"
MATRIX = DATA / "ad130588.gz"
PLATFORM = DATA / "GPL570.gz"
ROOT = "https://ftp.ncbi.nlm.nih.gov/geo/"
FILES = {
    MATRIX: ("series/GSE130nnn/GSE130588/matrix/GSE130588_series_matrix.txt.gz",
             "a701025aa98264ce264fa1e909f1d6a47969ef9b94df65a38ac3973cba24b2d9"),
    PLATFORM: ("platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
               "d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394"),
}


def verify(path, digest):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"Unexpected SHA-256 for {path.name}. Check the GEO release.")


def fetch():
    DATA.mkdir(exist_ok=True)
    for path, (source, digest) in FILES.items():
        if not path.exists():
            temp = path.with_suffix(".part")
            with urlopen(ROOT + source, timeout=120) as response, temp.open("wb") as out:
                copyfileobj(response, out)
            verify(temp, digest)
            temp.replace(path)
        else:
            verify(path, digest)
        print(f"Verified {path.name}")


if __name__ == "__main__":
    fetch()
