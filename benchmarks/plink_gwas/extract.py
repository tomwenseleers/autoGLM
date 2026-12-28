"""Read the seven required files from the original public PLINK tutorial archive."""

import gzip
import hashlib
import json
import shutil
import sys
import tarfile
from pathlib import Path

here = Path(__file__).resolve().parent
if any((d / ".git").exists() for d in [here, *here.parents]):
    raise SystemExit("Extract the inputs in a private folder outside any Git repository.")
archive = Path(sys.argv[1])
wanted = json.loads((here / "inputs.json").read_text())
assert len(wanted) == 7 and all(Path(name).name == name for name in wanted)
if shutil.disk_usage(here).free < 36 * 2**30:
    raise OSError("Please run the tutorial workflow on a drive with at least 36 GiB free")
with (
    gzip.open(archive, mode="rb") as inp,
    tarfile.open(fileobj=inp, mode="r|", bufsize=2**20) as tar,
):
    for m in tar:
        filename = Path(m.name).name
        if not m.isfile() or not m.size:
            continue
        if filename not in wanted:
            with tar.extractfile(m) as d:
                while d.read(2**20):
                    pass
            continue
        dest = here / filename
        tmp = dest.with_suffix(dest.suffix + ".tmp")
        assert m.size < 10 * 2**30 and not dest.is_symlink() and not tmp.exists()
        stamp = hashlib.sha256()
        with tar.extractfile(m) as data, tmp.open("xb") as target:
            for block in iter(lambda: data.read(2**20), b""):
                target.write(block)
                stamp.update(block)
        if stamp.hexdigest() != wanted[filename]:
            raise ValueError(f"{filename} has changed since the benchmark. Check the release.")
        if dest.exists():
            with dest.open("rb") as previous:
                assert hashlib.file_digest(previous, "sha256").hexdigest() == stamp.hexdigest()
        tmp.replace(dest)
        print("Verified", filename, flush=True)
        del wanted[filename]
        if not wanted:
            break
if wanted:
    raise ValueError("Missing inputs: " + ", ".join(wanted))
