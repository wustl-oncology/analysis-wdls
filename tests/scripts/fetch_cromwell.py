#!/usr/bin/env python3
"""Download the Cromwell jar that the tests use to tmp/cromwell/, and check its sha256.

    python3 tests/scripts/fetch_cromwell.py

CI uses this too. To change the version, edit VERSION and SHA256 below. Does nothing if the right
jar is already there.
"""
import hashlib, os, sys, tempfile, urllib.request

VERSION = "91"
SHA256 = "a1378c7b2df9ba8e86a82adff0e2216d44d4b39a338106e4d39a5034cece4731"
URL = f"https://github.com/broadinstitute/cromwell/releases/download/{VERSION}/cromwell-{VERSION}.jar"

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
JAR = os.path.join(REPO, "tmp", "cromwell", f"cromwell-{VERSION}.jar")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    if os.path.exists(JAR):
        if sha256(JAR) != SHA256:
            sys.exit(f"{JAR} does not match the sha256 in this script; move it away first")
        print(f"{JAR} is already there")
        return
    os.makedirs(os.path.dirname(JAR), exist_ok=True)
    # The jar gets its final name only once it's complete and checked.
    with tempfile.TemporaryDirectory(dir=os.path.dirname(JAR)) as tmp:
        part = os.path.join(tmp, "download")
        urllib.request.urlretrieve(URL, part)
        if sha256(part) != SHA256:
            sys.exit(f"{URL} does not match the sha256 in this script")
        os.rename(part, JAR)
    print(JAR)


if __name__ == "__main__":
    if sys.argv[1:]:
        sys.exit(__doc__)
    main()
