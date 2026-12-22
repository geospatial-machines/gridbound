"""NOTICE and docs/LICENSING.md: written by their generator, and holding what each licence asks for."""
import importlib.util
from pathlib import Path

import gridbound
from gridbound import _table as T

ROOT = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("make_notice", ROOT / "tools" / "make_notice.py")
mn = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mn)


def entries():
    """The entry of each grid in NOTICE: its lines by their first word."""
    out, name = {}, None
    part = (ROOT / "NOTICE").read_text(encoding="utf-8").split("1. The grids")[1].split("2. The 2-Clause BSD License")[0]
    for line in part.splitlines():
        if line.startswith("      "):
            key, _, value = line.strip().partition(":")
            out[name][key] = value.strip()
        elif line.strip():
            name = line.strip()
            out[name] = {}
    return out


def test_both_files_are_what_the_generator_writes():
    shipped, pending, left = mn.read_specs()
    assert (ROOT / "NOTICE").read_text(encoding="utf-8") == mn.notice_text(shipped)
    assert (ROOT / "docs" / "LICENSING.md").read_text(encoding="utf-8") == mn.licensing_text(shipped, pending, left)


def test_every_grid_has_what_its_licence_asks_for():
    got = entries()
    heads = {}
    for f in (Path(gridbound.__file__).parent / "tables").glob("*.gbt"):
        h = T.read_header(f)
        heads[h["reference"]["grid"]["name"]] = h
    assert set(got) == set(heads) and len(got) == 24                      # every grid a shipped table is derived from, and no other
    for name, e in got.items():
        licence = mn.licence_of(heads[name]["licence"])                   # the licence the table's own header names
        title, address = mn.LICENCES[licence]
        assert e["Licence"].startswith(title) and (address is None or e["Licence"].endswith(address)), name
        assert e["Credit"] == heads[name]["attribution"].split(" Source: ")[0] and e["Credit"], name
        assert f"https://cdn.proj.org/{name}" in e["Source"] and "not the grid" in e["Changed"], name
        if licence in ("lo", "dl-de", "ogl-ca", "cc-by", "bsd-2"):
            assert "last updated on " in e["Source"], name                # the French licence asks for it; the others have it
        if licence == "ogl-ca":
            assert e["Statement"] == "Contains information licensed under the Open Government Licence \u2013 Canada."
    assert got["de_lgl_bw_BWTA2017.tif"]["Statement"] == "Datenquelle: LGL, www.lgl-bw.de, dl-de/by-2-0"
    assert got["de_geosn_NTv2_SN.tif"]["Statement"] == "Quelle: GeoSN, dl-de/by-2-0"
    assert "Obra derivada de" in got["es_ign_SPED2ETV2.tif"]["Statement"] and "CC-BY 4.0 ign.es" in got["es_ign_SPED2ETV2.tif"]["Statement"]


def test_the_licence_texts_that_have_to_come_along_are_there_in_full():
    text = " ".join((ROOT / "NOTICE").read_text(encoding="utf-8").split())
    bsd = text.split("2. The 2-Clause BSD License")[1].split("3. PROJ")[0]
    assert "Copyright and database rights Ordnance Survey Limited 2016. All rights reserved." in bsd
    for part in ("1. Redistributions of source code must retain", "2. Redistributions in binary form must reproduce", "EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE."):
        assert part in bsd
    proj = text.split("3. PROJ")[1].split("4. Other data")[0]
    assert "The above copyright notice and this permission notice shall be included" in proj and "Frank Warmerdam" in proj and "OTHER DEALINGS IN THE SOFTWARE." in proj
    assert "The EPSG Dataset is owned by IOGP" in text


def test_the_dates_are_those_the_grid_files_give(grid_dir):
    assert mn.check(grid_dir) == []
