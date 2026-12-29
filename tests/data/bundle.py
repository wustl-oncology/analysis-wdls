#!/usr/bin/env python3
"""Pack test_inputs/ into one archive for CI, or download the archive that CI uses.

    python3 tests/data/bundle.py pack [ARCHIVE]   # default ARCHIVE: tmp/test_inputs.tar.gz
    python3 tests/data/bundle.py fetch            # fills test_inputs/

tests/data/bundle.json is in git and names the archive: its URL and its sha256. `pack` updates the
sha256 there. After uploading a new archive, set `url` by hand and commit the file. The same
test_inputs/ always packs to the same bytes, so the sha256 changes only when the data does.
"""
import gzip, hashlib, json, os, sys, tarfile, tempfile, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", ".."))
PIN = os.path.join(HERE, "bundle.json")
MTIME = 1700000000  # any fixed time in the past


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def data_files(root):
    """The files under root that belong in manifest.json: all but itself, logs and dotfiles."""
    found = []
    for folder, subfolders, names in os.walk(root):
        subfolders[:] = [s for s in subfolders if s[0] != "."]
        found += [os.path.relpath(os.path.join(folder, name), root) for name in names
                  if name[0] != "." and not name.endswith(".log")]
    return sorted(set(found) - {"manifest.json"})


def pack(archive):
    root = os.path.join(REPO, "test_inputs")
    names = ["manifest.json"] + sorted(json.load(open(os.path.join(root, "manifest.json"))))
    os.makedirs(os.path.dirname(os.path.abspath(archive)), exist_ok=True)
    with open(archive, "wb") as raw, gzip.GzipFile("", "wb", 1, raw, mtime=MTIME) as gz, \
            tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for name in names:
            info = tar.gettarinfo(os.path.join(root, name), f"test_inputs/{name}")
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            info.mode, info.mtime = 0o644, MTIME
            with open(os.path.join(root, name), "rb") as fh:
                tar.addfile(info, fh)
    pin = json.load(open(PIN))
    pin["sha256"] = sha256(archive)
    with open(PIN, "w") as fh:
        fh.write(json.dumps(pin, indent=2) + "\n")
    print(f"{archive}: {len(names)} files, {os.path.getsize(archive) / 1e6:.0f} MB, sha256 {pin['sha256']}")


def fetch():
    pin = json.load(open(PIN))
    if not pin["url"]:
        sys.exit(f"no url in {PIN}")
    if not pin["url"].startswith("https://"):
        sys.exit(f"the url in {PIN} must start with https://")
    if os.path.exists(os.path.join(REPO, "test_inputs")):
        sys.exit("test_inputs/ already exists; move it away first")
    with tempfile.TemporaryDirectory(dir=REPO) as tmp:
        archive = os.path.join(tmp, "bundle.tar.gz")
        urllib.request.urlretrieve(pin["url"], archive)
        if sha256(archive) != pin["sha256"]:
            sys.exit(f"{pin['url']} does not match the sha256 in {PIN}")
        with tarfile.open(archive) as tar:
            # Older Pythons, such as the one that comes with macOS, have no extraction filters.
            tar.extractall(tmp, **({"filter": "data"} if hasattr(tarfile, "data_filter") else {}))
        os.rename(os.path.join(tmp, "test_inputs"), os.path.join(REPO, "test_inputs"))


if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["pack"] and len(args) <= 2:
        pack(args[1] if len(args) == 2 else os.path.join(REPO, "tmp", "test_inputs.tar.gz"))
    elif args == ["fetch"]:
        fetch()
    else:
        sys.exit(__doc__)
