"""Fetching a file and checking its hash."""
from __future__ import annotations

import shutil
import urllib.request
from pathlib import Path

from ._build import sha256_file


def fetch(url: str, sha256: str, folder, *, cache=None, log=print) -> Path:
    """The file named by the url, in `folder`, with the hash checked. A copy in `cache` with the right hash
    is used instead of a download."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    name = url.rsplit("/", 1)[-1]
    dest = folder / name
    if dest.exists() and sha256_file(dest) == sha256:
        return dest
    for c in ([Path(cache)] if cache else []):
        for cand in (c / name, *c.glob(f"*/{name}")):
            if cand.exists() and sha256_file(cand) == sha256:
                shutil.copyfile(cand, dest)
                return dest
    log(f"  fetching {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "gridbound-rebuild"})
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
        shutil.copyfileobj(r, f)
    got = sha256_file(dest)
    if got != sha256:
        dest.unlink()
        raise RuntimeError(f"{name}: hash {got[:16]}... is not the expected {sha256[:16]}...")
    return dest
