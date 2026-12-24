"""Write NOTICE and docs/LICENSING.md from src/gridbound/specs.json and the facts below, so that the credits
follow the list of grids.

    python tools/make_notice.py                        # writes both files
    python tools/make_notice.py --check /path/to/grids # compares SOURCE_FILES with what each grid file says of itself

specs.json gives the grids, and for each the licence and the credit that the headers of its tables carry. What a
licence asks for beyond that (the address of its text, the source file with its date, a note of change, a
prescribed statement) is here, and goes into NOTICE, which is installed with the package.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

COPYRIGHT = "Copyright 2026 Viktor Vindevogel (Geospatial Machines)"
READ_ON = "22 December 2026"          # when the licence texts below were read
DGT_PAGE = ("https://web.archive.org/web/20191208070144/http://www.dgterritorio.pt/cartografia_e_geodesia/geodesia/"
            "transformacao_de_coordenadas/grelhas_em_ntv2/")
SOURCE = {"be": "NGI/IGN Belgium", "nl": "NSGI, the Netherlands", "uk": "Ordnance Survey, Great Britain", "fr": "IGN France",
          "ch": "swisstopo, Switzerland", "es": "IGN Spain", "nz": "Land Information New Zealand", "at": "BEV, Austria",
          "pt": "DGT, Portugal", "us": "NOAA, National Geodetic Survey, USA", "au": "ICSM, Australia",
          "de": "the surveying authority of the German state", "ca": "Natural Resources Canada", "br": "IBGE, Brazil"}

# licence: its name in full, and the address of its text
LICENCES = {
    "cc-by": ("Creative Commons Attribution 4.0 International", "https://creativecommons.org/licenses/by/4.0/"),
    "cc0": ("Creative Commons CC0 1.0 Universal", "https://creativecommons.org/publicdomain/zero/1.0/"),
    "ogl-ca": ("Open Government Licence - Canada, version 2.0", "https://open.canada.ca/en/open-government-licence-canada"),
    "dl-de": ("Data licence Germany - attribution - version 2.0 (dl-de/by-2-0)", "https://www.govdata.de/dl-de/by-2-0"),
    "lo": ("Licence Ouverte / Open Licence (Etalab) 2.0", "https://www.etalab.gouv.fr/wp-content/uploads/2017/04/ETALAB-Licence-Ouverte-v2.0.pdf"),
    "bsd-2": ("The 2-Clause BSD License", "https://opensource.org/license/bsd-2-clause"),
    "public": ("Public domain, a work of the United States Government", None),
}

# grid file: the file the agency published, its version, and the date of its last update, as the grid file itself
# gives them in its description (the conversion by the PROJ project copied them from the original)
SOURCE_FILES = {
    "at_bev_AT_GIS_GRID_2021_09_28.tif": ("AT_GIS_GRID_2021_09_28.gsb", None, "2021-09-30"),
    "au_icsm_A66_National_13_09_01.tif": ("A66_National_13_09_01.gsb", "A66_0901", "2001-08-24"),
    "au_icsm_GDA94_GDA2020_conformal_and_distortion.tif": ("GDA94_GDA2020_conformal_and_distortion.gsb", "NAT_DC6", "2017-11-20"),
    "au_icsm_National_84_02_07_01.tif": ("National_84_02_07_01.gsb", "N84_0301", "2001-03-20"),
    "be_ign_bd72lb72_etrs89lb08.tif": ("bd72lb72_etrs89lb08.gsb", None, "2014-08-23"),
    "ca_nrc_ABCSRSV4.tif": ("ABCSRSV4.GSB", "VERSION1", "2005-06-21"),
    "ca_nrc_NA27SCRS.tif": ("NA27SCRS.GSB", "01-06-00", "2000-06-01"),
    "ca_nrc_SK27-98.tif": ("SK27-98.GSB", "STv3.1", "2000-02-04"),
    "ca_nrc_SK83-98.tif": ("SK83-98.GSB", None, "1998-12-18"),
    "ca_nrc_ntv2_0.tif": ("ntv2_0.gsb", None, "1995-07-05"),
    "ch_swisstopo_CHENyx06_ETRS.tif": ("CHENyx06_ETRS.gsb", None, "2012-02-14"),
    "de_geosn_NTv2_SN.tif": ("NTv2_SN.gsb", None, "2013-01-03"),
    "de_lgl_bw_BWTA2017.tif": ("BWTA2017.gsb", None, "2017-11-20"),
    "es_ign_SPED2ETV2.tif": ("SPED2ETV2.gsb", "08012009", "2009-01-08"),
    "fr_ign_ntf_r93.tif": ("ntf_r93.gsb", "IGN07_01", "2007-10-31"),
    "nl_nsgi_rdtrans2018.tif": ("rdtrans2018.gsb", None, "2018-11-22"),
    "nz_linz_nzgd2kgrid0005.tif": ("nzgd2kgrid0005.gsb", "NZV1.0", "1999-11-20"),
    "pt_dgt_D73_ETRS89_geo.tif": ("D73_ETRS89_geo.gsb", "IGP2011", "2011-12-23"),
    "pt_dgt_DLx_ETRS89_geo.tif": ("DLx_ETRS89_geo.gsb", "IGP2011", "2011-12-23"),
    "uk_os_OSTN15_NTv2_OSGBtoETRS.tif": ("OSTN15_NTv2_OSGBtoETRS.gsb", "OSTN15", "2016-10-03"),
    "us_noaa_alaska.tif": ("alaska", None, None),
    "us_noaa_conus.tif": ("conus", None, None),
    "us_noaa_hawaii.tif": ("hawaii", None, None),
    "us_noaa_prvi.tif": ("prvi", None, None),
}

OGL_STATEMENT = "Contains information licensed under the Open Government Licence \u2013 Canada."
OS_COPYRIGHT = "\u00a9 Copyright and database rights Ordnance Survey Limited 2016. All rights reserved."
# grid file (or its first letters): the words the licence or the provider prescribes
STATEMENTS = {
    "ca_nrc_": OGL_STATEMENT,
    "de_geosn_": "Quelle: GeoSN, dl-de/by-2-0",
    "de_lgl_bw_": "Datenquelle: LGL, www.lgl-bw.de, dl-de/by-2-0",
    "es_ign_": "Copyright 2009, IGN Spain. Obra derivada de SPED2ETV2 2009 CC-BY 4.0 ign.es",
    "uk_os_": OS_COPYRIGHT + " (licence text below)",
}

BSD_2 = """Redistribution and use in source and binary forms, with or without modification, are permitted
provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions
   and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions
   and the following disclaimer in the documentation and/or other materials provided with the
   distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR
IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE."""

# the copyright lines in the files of PROJ 9.8.1 that are quoted or whose formulas were followed
PROJ_FILES = [("src/grids.cpp", "Copyright (c) 2000, Frank Warmerdam; Copyright (c) 2019, Even Rouault"),
              ("src/trans.cpp", "Copyright (c) 2016, 2017 Thomas Knudsen/SDFE"),
              ("src/latitudes.cpp", "Copyright (c) 2025 Javier Jimenez Shaw"),
              ("src/gauss.cpp, src/projections/sterea.cpp", "Copyright (c) 2003 Gerald I. Evenden"),
              ("src/projections/nzmg.cpp", "Copyright (c) 1995, Gerald Evenden"),
              ("src/conversions/cart.cpp, src/transformations/helmert.cpp", "Copyright (c) 2016, Thomas Knudsen / SDFE"),
              ("src/tsfn.cpp, src/msfn.cpp, src/zpoly1.cpp, src/projections/lcc.cpp, src/projections/tmerc.cpp, src/projections/somerc.cpp",
               "no line of their own; PROJ's file COPYING covers them")]
PROJ_LICENCE = """Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
associated documentation files (the "Software"), to deal in the Software without restriction,
including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense,
and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so,
subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial
portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT
LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE."""


def licence_of(text: str) -> str:
    """Which of LICENCES the licence line of a table's header names."""
    for key, words in (("cc0", "CC0"), ("cc-by", "Creative Commons Attribution 4.0"), ("cc-by", "CC-BY 4.0"), ("ogl-ca", "Open Government Licence - Canada"),
                       ("dl-de", "dl-de/by-2-0"), ("lo", "Licence Ouverte"), ("bsd-2", "2-Clause BSD"), ("public", "Public Domain")):
        if words in text:
            return key
    raise ValueError(f"no entry in LICENCES for the licence {text!r}")


def statement_of(name: str):
    return next((words for start, words in STATEMENTS.items() if name.startswith(start)), None)


def dated(name: str) -> str:
    """The agency's file, its version and its last update."""
    file, version, updated = SOURCE_FILES[name]
    return file + (f", version {version}" if version else "") + (f", last updated on {updated}" if updated else ", no date in the file")


def changed(name: str) -> str:
    first = {"es": "converted to GeoTIFF by the PROJ project, the Balearic grid put first", "us": "converted from CTable2 to GeoTIFF by the PROJ project"}
    return first.get(name[:2], "converted from NTv2 to GeoTIFF by the PROJ project") + "; the tables hold rates computed from it, not the grid"


def read_specs():
    specs = json.loads((ROOT / "src" / "gridbound" / "specs.json").read_text(encoding="utf-8"))
    grids = {}
    for r in specs["regions"]:
        g = grids.setdefault(r["grid"]["name"], dict(licence=r["licence"], attribution=r["attribution"], regions=[], url=r["grid"]["url"], pending=r.get("pending"),
                                                     leave_out=r.get("leave_out"), sha256=r["grid"]["sha256"], ship=r.get("ship")))
        g["regions"].append(r["key"])
    shipped = {k: v for k, v in sorted(grids.items()) if not v["pending"] and not v["leave_out"]}
    pending = {k: v for k, v in sorted(grids.items()) if v["pending"]}
    left = {k: v for k, v in sorted(grids.items()) if v["leave_out"]}
    return shipped, pending, left


def notice_text(shipped) -> str:
    n = ["gridbound", COPYRIGHT, "",
         "The software is licensed under the Apache License, Version 2.0 (see LICENSE).", "",
         "The tables in src/gridbound/tables are data, not software. Each is derived from a national",
         "transformation grid as distributed on PROJ's server (cdn.proj.org) and keeps the licence and",
         "the credit of that grid. The header of a table records both in short; this file adds what the",
         "licence asks for beyond that. Whoever passes on a table by itself passes on its entry here with it.",
         "No grid file is part of this work, and no agency named here has reviewed or endorsed it.", "",
         "1. The grids", ""]
    for name, g in shipped.items():
        title, address = LICENCES[licence_of(g["licence"])]
        n += [f"  {name}",
              f"      Credit:     {g['attribution'].split(' Source: ')[0]}",
              f"      Licence:    {title}" + (f", {address}" if address else ""),
              f"      Source:     {dated(name)}; as GeoTIFF at {g['url']}",
              f"      Changed:    {changed(name)}"]
        if statement_of(name):
            n.append(f"      Statement:  {statement_of(name)}")
    n += ["", "2. The 2-Clause BSD License, for OSTN15 (uk_os_OSTN15_NTv2_OSGBtoETRS.tif)", "", OS_COPYRIGHT, "", BSD_2, "",
          "3. PROJ", "",
          "A few lines of PROJ's source are quoted in docs/METHOD.md. The formulas in src/gridbound/_proof.py",
          "and docs/PROOF.md, and the ranking of grids in src/gridbound/_query.py, were written from it",
          "(PROJ 9.8.1, https://github.com/OSGeo/PROJ). The files and their copyright lines:", ""]
    n += [f"  {files}\n      {line}" for files, line in PROJ_FILES]
    n += ["", PROJ_LICENCE, "",
          "4. Other data", "",
          "EPSG. Names, codes, scopes, areas and stated accuracies of operations and systems are from the EPSG",
          "Geodetic Parameter Dataset, as PROJ holds it. The EPSG Dataset is owned by IOGP, the International",
          "Association of Oil and Gas Producers. Its terms of use: https://epsg.org/terms-of-use.html", "",
          "Esri. The codes and names of three systems (ESRI:102114, ESRI:102115, ESRI:103991) are from Esri's",
          "list, as PROJ holds it. Copyright Esri, Apache License 2.0,",
          "https://github.com/Esri/projection-engine-db-doc", "",
          "Natural Earth. The validated area of each table uses the 1:10m map units and states and provinces",
          "(public domain, naturalearthdata.com).", ""]
    return "\n".join(n)


# licence: (grids it covers, where the text says it, what it asks for, where that stands, what is unclear)
def asks(shipped):
    count = {}
    for name, g in shipped.items():
        count.setdefault(licence_of(g["licence"]), []).append(name)
    of = lambda k: f"{len(count[k])} " + ("grid" if len(count[k]) == 1 else "grids")
    assert set(count) == set(LICENCES), "a licence without a row, or a row without a grid"
    return [
        (f"**CC BY 4.0** ({of('cc-by')}: Austria, Australia, Belgium, the Netherlands, New Zealand, Portugal, Spain)",
         "Legal code, section 3(a)(1): \"If You Share the Licensed Material (including in modified form), You must\" keep what the licensor supplied "
         "(the creator, a copyright notice, the notices that refer to the licence and to the disclaimer of warranties, an address), \"indicate if You "
         "modified the Licensed Material and retain an indication of any previous modifications\", and \"indicate the Licensed Material is licensed under "
         "this Public License, and include the text of, or the URI or hyperlink to, this Public License\". By 3(a)(2), in any reasonable manner",
         "`NOTICE`, per grid: credit, licence with its address, source with its address, both changes. Header: the credit and the name of the licence, "
         "**without** the address and the note of change",
         "Whether a table is adapted material, or a substantial part of the grid's contents (section 4), at all: the note is given as if it were"),
        ("**CC BY 4.0, with IGN Spain's own terms** (the Spanish grid)",
         "*Condiciones de la licencia de uso*, points 4 and 5: a derived work is marked \"Obra derivada de\", then the product, its date, \"CC-BY 4.0\" and the "
         "producer; a new dataset carries the same words in its metadata. The licence sheet inside IGN's package for this grid asks to name IGN as the author, "
         "in the metadata or another visible place",
         "`NOTICE`, in that form. Header: IGN and the licence, **not** in that form",
         "Which product name IGN wants: its list of products is an interactive form, and this grid was not found in what could be read of it"),
        (f"**Open Government Licence - Canada 2.0** ({of('ogl-ca')})",
         "Under \"You must, where you do any of the above\": the attribution statement the provider specifies, with a link to the licence where possible; where "
         f"the provider specifies none, the statement \"{OGL_STATEMENT}\" The pages of Natural Resources Canada on these grids specify none",
         "`NOTICE`, per grid: that statement, and the link. Header: the name of the licence and the credit, **without** the statement",
         "The licence speaks for the federal Crown. Four of the five files are provincial (Quebec, Saskatchewan, Alberta). PROJ records the federal licence for "
         "all five; whether a province holds rights of its own is said in nothing that was read"),
        (f"**Licence Ouverte 2.0** ({of('lo')}, France)",
         "First section, the condition of re-use: name the source, at least the grantor, and the date of the last update of the information; a link to the source may do",
         "`NOTICE`: IGN France, `ntf_r93.gsb`, version IGN07_01, last updated on 2007-10-31, with the address. Header: IGN France, **without** the date",
         "PROJ's README links version 2.0; the copyright tag inside the grid file links version 1.0 (October 2011). Both ask for the same two things. The date is the one "
         "the file carries"),
        (f"**Data licence Germany, attribution, 2.0** ({of('dl-de')}, Saxony and Baden-Württemberg)",
         "Clauses 2 and 3: a source note with the provider, named as the provider asks; the name of the licence or `dl-de/by-2-0`, referring to its text; a "
         "reference to the dataset; and a mark where the data were changed. LGL asks for \"Datenquelle: LGL, www.lgl-bw.de, dl-de/by-2-0\", GeoSN for "
         "\"Quelle: GeoSN, dl-de/by-2-0\"",
         "Header and `NOTICE`: all of it. In the two authorities' own words: `NOTICE` only",
         "The header gives Saxony's authority the name it had before (Staatsbetrieb Geobasisinformation und Vermessung Sachsen). It is now the Landesamt für "
         "Geobasisinformation Sachsen; the short name GeoSN is the same"),
        (f"**2-Clause BSD** ({of('bsd-2')}, OSTN15)",
         "Conditions 1 and 2: a redistribution, modified or not, keeps the copyright notice, the list of conditions and the disclaimer. Ordnance Survey's *OSTN15 NTv2 "
         f"data format and user guide* (October 2016, page 3) gives the notice: \"{OS_COPYRIGHT}\"",
         "`NOTICE`: the notice and the whole licence text. Header: the name of the licence and the credit, **without** the notice",
         "A software licence applied to data. Whether a table is a redistribution in its sense: the notice is given as if it were"),
        (f"**CC0 1.0** ({of('cc0')}, Switzerland)", "Section 2: the holder waives the rights in the work. Nothing has to be stated",
         "The credit of PROJ's README is kept all the same, in header and `NOTICE`", "Nothing"),
        (f"**Public domain** ({of('public')}, NOAA)",
         "There is no licence text. United States Code, title 17, section 105(a): copyright protection \"is not available for any work of the United States Government\". "
         "PROJ's README says \"Public Domain\"; the pages of the National Geodetic Survey that were read state no terms for these grids",
         "The source is named all the same, in header and `NOTICE`", "Rights outside the USA: said in nothing that was read"),
        ("**EPSG Dataset, terms of use** (names, codes, scopes, areas, accuracies)",
         "IOGP's ownership of the dataset has to be acknowledged wherever it, or a part of it, is published or passed on, and the reader told of the terms",
         "`NOTICE`", "Nothing"),
        ("**PROJ, MIT-style licence** (lines quoted, formulas and a ranking written from its source)",
         "The copyright notice and the permission notice go with every copy, or substantial portion, of the software",
         "`NOTICE`: the copyright lines of the files (without the authors' mail addresses) and the whole text",
         "Whether what is here is a substantial portion: the notice is given as if it were"),
        ("**Natural Earth** (the shapes behind the validated area)", "Terms of use: no permission is needed and no credit required", "`NOTICE` names it all the same", "Nothing"),
        ("**Esri's list of systems, Apache License 2.0** (three codes and names)", "Section 4: the notices go with a copy of the work or a derivative of it",
         "`NOTICE`", "Nothing"),
    ]


def licensing_text(shipped, pending, left) -> str:
    L = ["# Licensing", "",
         "Generated by `python tools/make_notice.py` from the list of grids. Do not edit. This is a record of what the sources say. "
         "**It is not legal advice.** Where something is unclear, it says so.", "",
         "## What is under which licence", "",
         "- **The code is licensed under Apache-2.0** (`LICENSE`): the Python package, the tools, the tests, the documents.",
         "- **A table is data, under the licence of the grid it is derived from** (`src/gridbound/tables/*.gbt`): one byte per grid cell, computed from a grid file and a "
         "coarse operation. Its header names that licence and the credit in short, `NOTICE` in full.",
         "- **No grid file is part of the package.** The rebuild fetches the grids from PROJ's server and checks their hashes.",
         "- **Brazil has no table in the package.** Its grids are under a share-alike licence (CC BY-SA 4.0). A table would fall under it too, and nothing else in the package does. "
         "The rebuild builds and validates the 30 tables and keeps them apart.",
         "- **The national German grid (BeTA2007) has no table.** Its licence welcomes redistribution of the file and does not say whether data derived from it may be passed on. "
         "`docs/LOCAL-BUILD.md` shows how to build the table from your own copy.",
         "- **Baden-Württemberg has block tables only, and that is for their size,** not for the licence, which allows derived data. Its full tables are 16 MB in each direction, "
         "together more than the other 335 tables (20 MB). A block table is 641 kB, and 1.7 times looser in the median (`docs/TABLES.md`).", "",
         "## What each licence asks for, and where it stands", "",
         f"The licence texts themselves were read on {READ_ON}, not only PROJ's README files. The question to each was: what must someone state who passes on data derived "
         "from this source? The sources are listed under the table.", "",
         "| Licence | What it asks for, and where it says so | Where that stands here | Unclear |", "|---|---|---|---|"]
    L += ["| " + " | ".join(row) + " |" for row in asks(shipped)]
    L += ["",
          "**The header and `NOTICE` together.** The header of a table holds the name of the licence and the credit. For the two German grids it also holds everything else the licence asks "
          "for; for the other grids the rest is in `NOTICE`. `NOTICE` is part of the package and is installed with it (`gridbound-<version>.dist-info/licenses/NOTICE`). "
          "**A table that is passed on by itself needs its entry from `NOTICE` with it.**", "",
          "**What was read:**", "",
          "- CC BY 4.0 and CC0 1.0: `legalcode.txt` at creativecommons.org.",
          "- Open Government Licence - Canada: https://open.canada.ca/en/open-government-licence-canada (version 2.0); the page of the dataset *National Transformation Version 2* on "
          "open.canada.ca, and the page on coordinate transformations of the Canadian Geodetic Survey.",
          "- Licence Ouverte 2.0: the French text by Etalab, its English edition, and the English edition of version 1.0.",
          "- dl-de/by-2-0: https://www.govdata.de/dl-de/by-2-0; LGL's page *Open Data* and GeoSN's page *Allgemeine Nutzungsbedingungen* for the wording each asks for.",
          "- 2-Clause BSD: https://opensource.org/license/bsd-2-clause; the user guide inside Ordnance Survey's package `OSTN15-NTv2.zip`.",
          "- IGN Spain: *Condiciones_licenciaUso_IGN.pdf*, Orden FOM/2807/2015, and the notes inside its packages `GDS-TOOLS-PENR2009.zip` and `GDS-TOOLS-BALR2009.zip`.",
          "- ICSM: `licence.txt` in its repository `transformation_grids`. LINZ: the licence note of `proj-datumgrid-nz` and its page *Attributing LINZ data*, whose wording is for data from the "
          "LINZ Data Service; this grid comes from another of its pages, so it is credited to LINZ and not to that service.",
          "- EPSG: https://epsg.org/terms-of-use.html (revised 8 April 2016). PROJ: `COPYING` and the source files of version 9.8.1. Natural Earth: its terms of use. Esri: the repository "
          "`projection-engine-db-doc`.",
          "- PROJ's README for every grid (`https://cdn.proj.org/<country>_<agency>_README.txt`) and the copyright tag inside every grid file. The two agree on the licence of all "
          f"{len(shipped)} grids, but for the version of the French one.",
          "", "**Whether CC BY 4.0 is the agencies' own word, and not only PROJ's:**", "",
          "- *Australia, New Zealand, Spain:* yes, in the places just named.",
          "- *Austria:* yes. BEV's catalogue record of the *GIS-Grid 2021* gives CC BY 4.0 (https://doi.org/10.48677/b0d6c12c-bb04-402d-ad5c-10109949d891).",
          "- *Belgium:* yes, by the author of the grid, Nicolas Simon of the Service Public de Wallonie, in his message to PROJ's mailing list of 11 September 2018.",
          "- *The Netherlands:* yes. NSGI's document *RDNAPTRANS2018* (27 June 2022) puts the grid files under CC BY 4.0 in its appendix 2. The document itself is under CC BY-ND 4.0, "
          "which does not reach the files. NSGI strongly discourages changing the grid values; a table is not a grid with other values. RDNAPTRANS is NSGI's registered trademark: "
          "here it stands only where EPSG's description of the reference operation is quoted.",
          "- *Portugal:* yes. DGT's own page on these grids names both files and puts them under CC BY 4.0. The page no longer exists; its copy of 8 December 2019 is in the "
          f"[Internet Archive]({DGT_PAGE}).", "",
          "## The Spanish grid", "",
          "PROJ's README says that `es_ign_SPED2ETV2.tif` was made from a file \"actually retrieved from\" a third party's repository, `oscarfonts/geocalc` on GitHub.", "",
          "**Known:**", "",
          "- **The numbers are IGN's.** IGN Spain publishes two grids today, `PENR2009.gsb` for the mainland and `BALR2009.gsb` for the Balearic Islands. "
          f"On {READ_ON} both were compared with the two grids in PROJ's file, node by node: 41,699 and 6,324 nodes, and none differs.",
          "- **So is the name.** The readme in IGN's packages says that both were first packed in one file `SPED2ETV2.gsb`, and were split because some programs could not read it.",
          "- **The licence is IGN's own.** Each of the two packages holds a sheet that puts the data under CC BY 4.0 and asks to name IGN. The tag in PROJ's file says the same.",
          "- The third party's repository has held the file since 16 March 2013. Its own licence (3-Clause BSD, Oscar Fonts) is for its software; it says nothing about the grid.", "",
          "**Not known:** from where that repository took the file. PROJ's README also names an address at the Spanish ministry (`gridshift1.zip`); it no longer answers. "
          "As the numbers are those IGN publishes, nothing here depends on it.", "",
          "## Grids that tables ship for", "",
          "Source file and date are those the grid file records. The credit is that of the table's header; `NOTICE` has the full entry.", "",
          "| Grid file | Source | Source file, version, last update | Licence | Credit | Regions |", "|---|---|---|---|---|---|"]
    for name, g in shipped.items():
        keys = g["regions"]
        only = (" (only the " + " and ".join(g["ship"]["variants"]) + " table, " + " and ".join(g["ship"]["directions"]) + " direction, ships)") if g.get("ship") else ""
        L.append(f"| `{name}` | {SOURCE.get(name[:2], '')} | {dated(name)} | {LICENCES[licence_of(g['licence'])][0]} | {g['attribution'].split(' Source: ')[0]} | {keys[0]}"
                 + (f" to {keys[-1]} ({len(keys)})" if len(keys) > 1 else "") + only + " |")
    L += ["", "## Grids that no table ships for", "",
          "| Grid file | Licence | Why no table ships |", "|---|---|---|"]
    for name, g in pending.items():
        L.append(f"| `{name}` | {g['licence']} | {g['pending']}. The rebuild builds and validates these tables and keeps them apart, in `tables-pending/` |")
    for name, g in left.items():
        L.append(f"| `{name}` | {g['licence']} | {g['leave_out']} |")
    L += ["| `de_adv_BETA2007.tif` (Germany, national) | \"Free redistribution is allowed and welcome\" | derived data is not mentioned by the licence. "
          "`docs/LOCAL-BUILD.md` shows how to build the table from your own copy |", "",
          "## Dependencies", "",
          "numpy (BSD), pyproj (MIT); for building, tifffile and imagecodecs (BSD), pyshp (MIT), pillow (MIT-CMU), "
          "mpmath (BSD); for the MCP server, mcp (MIT). None is included in this repository.", ""]
    return "\n".join(L)


def check(folder) -> list:
    """Where SOURCE_FILES and the description inside a grid file say something else. Needs tifffile."""
    import tifffile
    wrong = []
    for name, (file, version, updated) in SOURCE_FILES.items():
        path = Path(folder) / name
        if not path.exists():
            wrong.append(f"{name}: not in {folder}")
            continue
        with tifffile.TiffFile(path) as t:
            text = str(t.pages[0].tags["ImageDescription"].value)
        m = re.search(r"Converted from (\S+?)(?: \((?:version (\S+?))?(?:, )?(?:last updated on (\d{4}-\d\d-\d\d))?\)\.?)?$", text.strip())
        if not m or m.groups() != (file, version, updated):
            wrong.append(f"{name}: the file says {m.groups() if m else text!r}")
    return wrong


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["--check"]:
        wrong = check(argv[1])
        print("\n".join(wrong) if wrong else f"{len(SOURCE_FILES)} grid files say what SOURCE_FILES says")
        return 1 if wrong else 0
    shipped, pending, left = read_specs()
    (ROOT / "NOTICE").write_text(notice_text(shipped), encoding="utf-8")
    (ROOT / "docs" / "LICENSING.md").write_text(licensing_text(shipped, pending, left), encoding="utf-8")
    print(f"{len(shipped)} grids with shipped tables, {len(pending)} pending, {len(left)} left out")
    return 0


if __name__ == "__main__":
    sys.exit(main())
