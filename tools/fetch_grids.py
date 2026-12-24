"""Fetch the files the tests compare with: every grid of the release from PROJ's server, and Natural Earth's shapes.

    python tools/fetch_grids.py ../data        # into ../data/proj and ../data/naturalearth, where the tests look

Every file is checked by its hash. The hashes are those of src/gridbound/specs.json. Two more grids have their own
below: the national German one, which no table ships for and one test builds a table from, and the Swiss one from
CH1903 to CH1903+, which a test of check needs. A file that is there with the right hash is not fetched again. One
that is damaged is fetched again. Where the server's file has another hash than expected the tool stops: the
comparison would be with another edition of the grid.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FOR_TESTS = {"https://cdn.proj.org/de_adv_BETA2007.tif": "46e681fcc7d022dde1db1f9d0a3426a9bfb1d4a151af69a81b3c30104c9388e2",
             "https://cdn.proj.org/ch_swisstopo_CHENyx06a.tif": "986d81da9445bdd4cbc3b5e36d8ccdad757d7e09246da68040dd21e53bdfbe40"}


def wanted() -> list[tuple[str, str, str]]:
    """Folder, address and hash of every file."""
    specs = json.loads((ROOT / "src" / "gridbound" / "specs.json").read_text(encoding="utf-8"))
    grids = {r["grid"]["url"]: r["grid"]["sha256"] for r in specs["regions"]}
    grids.update(FOR_TESTS)
    return [("proj", url, sha) for url, sha in sorted(grids.items())] + [("naturalearth", v["url"], v["sha256"]) for v in specs["natural_earth"].values()]


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1 or argv[0].startswith("-"):
        print(__doc__)
        return 2
    from gridbound._fetch import fetch
    files = [fetch(url, sha, Path(argv[0]) / folder) for folder, url, sha in wanted()]
    print(f"{len(files)} files, {sum(f.stat().st_size for f in files) / 1e6:.0f} MB, every hash as expected")
    return 0


if __name__ == "__main__":
    sys.exit(main())
