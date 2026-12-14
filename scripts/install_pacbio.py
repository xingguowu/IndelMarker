"""Extract the two pinned, self-contained Linux executables without network access."""
from pathlib import Path
from hashlib import sha256
import os, subprocess, tarfile
for name, version, expected in [
    ('pbmm2','1.17.0','66f42214c9a77b109a68df18ccc5b3edb19a9a355f5549cc0d584b440e59e782'),
    ('pbsv','2.6.0','48ad70c655966cbf7d83b43d35150e4a85c68ac7487f1d75d669f5c010988797')]:
    path = Path('offline/linux-64') / (name + '.tar.bz2')
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit(f"Checksum mismatch: {path}")
    with tarfile.open(path) as archive:
        data = archive.extractfile('bin/' + name).read()
    dest = Path('.runtime/bin') / name
    if dest.exists() and dest.read_bytes() != data:
        raise SystemExit(f"Refusing to replace an unrelated executable: {dest}")
    if not dest.exists():
        with dest.open('xb') as f:
            f.write(data)
        dest.chmod(0o755)
    text = subprocess.check_output([str(dest),'--version'],text=True).splitlines()[0]
    if version not in text:
        raise SystemExit(text)
    print(text)
