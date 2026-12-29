"""Fetch the files the tests compare with: every grid of the release from PROJ's server, and Natural Earth's shapes.

    python tools/fetch_grids.py ../data        # into ../data/proj and ../data/naturalearth, where the tests look

Every file is checked by its hash. The hashes are those of src/gridbound/specs.json. Seven more files have their own
below: the national German grid, which no table ships for and one test builds a table from, the Swiss one from
CH1903 to CH1903+, which a test of check needs, for the tests of check on heights the geoid files of Belgium, the
Netherlands, Germany and Sweden, and for those on the date the file of how the ground moves in the Nordic countries. A file that is there with the right hash is not fetched again. One that is damaged
is fetched again. Where the server's file has another hash than expected the tool stops: the comparison would be with
another edition of the grid.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FOR_TESTS = {"https://cdn.proj.org/de_adv_BETA2007.tif": "46e681fcc7d022dde1db1f9d0a3426a9bfb1d4a151af69a81b3c30104c9388e2",
             "https://cdn.proj.org/ch_swisstopo_CHENyx06a.tif": "986d81da9445bdd4cbc3b5e36d8ccdad757d7e09246da68040dd21e53bdfbe40",
             "https://cdn.proj.org/be_ign_hBG18.tif": "882340af95eaf5dbd46f7988092fbb84cde8dcbb712ce9764c667e64ead6aa4c",
             "https://cdn.proj.org/nl_nsgi_nlgeo2018.tif": "f8e32c56bf8940fc3fefbc0e413eb4546633ed598b669c63856cddf8328992c0",
             "https://cdn.proj.org/de_bkg_gcg2016.tif": "598f18324dea7f8e72421d18add7ac6228259adf91eeb335cc9c27d98484f7ac",
             "https://cdn.proj.org/se_lantmateriet_SWEN17_RH2000.tif": "c5160019c9d2f64e0379e7725be795952b5005759e6f51e5322f6607af92a5a3",
             "https://cdn.proj.org/eur_nkg_nkgrf17vel.tif": "515f68aeb59f659a3f3c340626cd060f58de6f93b4546df67732b906949e0d66"}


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
