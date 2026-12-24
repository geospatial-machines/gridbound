"""Write src/gridbound/specs.json: every region the rebuild builds, with the hash of its grid.

    python tools/make_specs.py --grids /path/to/grids --natural-earth /path/to/naturalearth

A region is one pair of projected systems on one grid file. Run this only when the list changes; the
rebuild reads specs.json and checks every hash.
"""
import argparse
import hashlib
import json
from pathlib import Path

from pyproj.database import query_crs_info
from pyproj.enums import PJType

CC = "Creative Commons Attribution 4.0"
# the licence lists what its source note must hold: the provider, the licence with the address of its text, a
# reference to the dataset, and a note where the data were changed. The two attributions below hold all of it.
DL = "Data licence Germany - attribution - version 2.0 (dl-de/by-2-0, https://www.govdata.de/dl-de/by-2-0)"
CHANGED = "The data were changed: a table holds rates computed from the grid, not the grid."
OGL = "Open Government Licence - Canada"
LEAVE_OUT = {   # grid file: why its regions are listed and not built
    "ca_nrc_NA83SCRS.tif": "PROJ and this library's reading of ca_nrc_NA83SCRS.tif disagree on which grid applies in the area of the sub-grid CENTRE1M, by up to 0.8 m",
}
SOURCES = {   # grid file: (licence, attribution)
    "be_ign_bd72lb72_etrs89lb08.tif": (CC, "NGI/IGN Belgium. (c)2014-2016 Grid created by Nicolas SIMON."),
    "nl_nsgi_rdtrans2018.tif": (CC, "NSGI, Nederlandse Samenwerking Geodetische Infrastructuur."),
    "uk_os_OSTN15_NTv2_OSGBtoETRS.tif": ("The 2-Clause BSD License", "Ordnance Survey. OSTN15."),
    "fr_ign_ntf_r93.tif": ("Licence Ouverte / Open Licence (Etalab) 2.0", "IGN France."),
    "ch_swisstopo_CHENyx06_ETRS.tif": ("Creative Commons CC0 1.0 Universal", "(c) 2007 swisstopo."),
    "es_ign_SPED2ETV2.tif": ("CC-BY 4.0 (derived from original IGN data, www.ign.es)", "Instituto Geografico Nacional, Spain."),
    "nz_linz_nzgd2kgrid0005.tif": ("Creative Commons Attribution 4.0 International", "Land Information New Zealand (LINZ)."),
    "at_bev_AT_GIS_GRID_2021_09_28.tif": (CC, "BEV, Bundesamt fuer Eich- und Vermessungswesen, Austria."),
    "pt_dgt_D73_ETRS89_geo.tif": (CC, "(c)2019 Directorate-General for the Territorial Development, Portugal."),
    "pt_dgt_DLx_ETRS89_geo.tif": (CC, "(c)2019 Directorate-General for the Territorial Development, Portugal."),
    "us_noaa_hawaii.tif": ("Public Domain", "NOAA, National Geodetic Survey."),
    "us_noaa_prvi.tif": ("Public Domain", "NOAA, National Geodetic Survey."),
    "us_noaa_conus.tif": ("Public Domain", "NOAA, National Geodetic Survey."),
    "us_noaa_alaska.tif": ("Public Domain", "NOAA, National Geodetic Survey."),
    "au_icsm_GDA94_GDA2020_conformal_and_distortion.tif": (CC, "ICSM, Intergovernmental Committee on Surveying and Mapping, Australia."),
    "au_icsm_A66_National_13_09_01.tif": (CC, "ICSM, Intergovernmental Committee on Surveying and Mapping, Australia."),
    "au_icsm_National_84_02_07_01.tif": (CC, "ICSM, Intergovernmental Committee on Surveying and Mapping, Australia."),
    "de_geosn_NTv2_SN.tif": (DL, "Derived from work by GeoSN, Staatsbetrieb Geobasisinformation und Vermessung Sachsen. Source: NTv2_SN, as "
                                 "de_geosn_NTv2_SN.tif at https://cdn.proj.org/de_geosn_NTv2_SN.tif. " + CHANGED),
    "de_lgl_bw_BWTA2017.tif": (DL, "Derived from work by www.lgl-bw.de, Landesamt fuer Geoinformation und Landentwicklung Baden-Wuerttemberg (LGL). "
                                   "Source: BWTA2017, as de_lgl_bw_BWTA2017.tif at https://cdn.proj.org/de_lgl_bw_BWTA2017.tif. " + CHANGED),
    "ca_nrc_ntv2_0.tif": (OGL, "Natural Resources Canada."),
    "ca_nrc_NA27SCRS.tif": (OGL, "Natural Resources Canada; Quebec."),
    "ca_nrc_NA83SCRS.tif": (OGL, "Natural Resources Canada; Quebec."),
    "ca_nrc_SK27-98.tif": (OGL, "Natural Resources Canada; Saskatchewan."),
    "ca_nrc_SK83-98.tif": (OGL, "Natural Resources Canada; Saskatchewan."),
    "ca_nrc_ABCSRSV4.tif": (OGL, "Natural Resources Canada; Alberta."),
    "br_ibge_SAD69_003.tif": ("Creative Commons Attribution Share-Alike 4.0", "IBGE, Brazil."),
    "br_ibge_SAD96_003.tif": ("Creative Commons Attribution Share-Alike 4.0", "IBGE, Brazil."),
}
SHIP = {   # grid file: which of its tables ship; the others are built and validated by the rebuild and kept out of the package
    "de_lgl_bw_BWTA2017.tif": dict(variants=["block"], directions=["forward", "opposite"],
                                   why="a full table of this grid is 16 MB in each direction; "
                                       "the block tables of both directions ship, with blocks of 0.25 km, and the full tables come from the local build"),
}
BLOCK_KM = {"de_lgl_bw_BWTA2017.tif": 0.25}   # grid file: the size of a block of its block table, where it is not the 10 km of the others
PENDING = {"br_ibge_SAD69_003.tif": "share-alike licence (CC BY-SA 4.0), under which a table would fall too: kept out of the package",
           "br_ibge_SAD96_003.tif": "share-alike licence (CC BY-SA 4.0), under which a table would fall too: kept out of the package"}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def utm_codes(prefix):
    """EPSG codes of the projected systems named '<prefix> / UTM zone <n><N|S>' (or '... / MGA zone', 'AMG zone')."""
    out = {}
    for c in query_crs_info(auth_name="EPSG", pj_types=PJType.PROJECTED_CRS):
        if c.deprecated or not c.name.startswith(prefix + " / "):
            continue
        rest = c.name[len(prefix) + 3:]
        for word in ("UTM zone ", "MGA zone ", "AMG zone "):
            if rest.startswith(word):
                out[rest[len(word):]] = int(c.code)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--grids", required=True)
    ap.add_argument("--natural-earth", required=True)
    args = ap.parse_args()
    G, NE = Path(args.grids), Path(args.natural_earth)
    regions = []
    A0 = lambda *v: dict(source="admin0", field="ADM0_A3", values=list(v))
    A1 = lambda *v: dict(source="admin1", field="iso_3166_2", values=list(v))

    def add(key, name, s, t, grid, mask, stage):
        lic, att = SOURCES[grid]
        r = dict(key=key, name=name, source_crs=s, target_crs=t, grid=dict(name=grid, sha256=sha(G / grid), url=f"https://cdn.proj.org/{grid}"),
                 mask=mask, licence=lic, attribution=att, since=stage)
        if grid in PENDING:
            r["pending"] = PENDING[grid]
        if grid in LEAVE_OUT:
            r["leave_out"] = LEAVE_OUT[grid]
        if grid in SHIP:
            r["ship"] = SHIP[grid]
        if grid in BLOCK_KM:
            r["block_km"] = BLOCK_KM[grid]
        regions.append(r)

    # release 0.1
    add("BE", "Belgium", "EPSG:31370", "EPSG:3812", "be_ign_bd72lb72_etrs89lb08.tif", A0("BEL"), "0.1")
    add("NL", "Netherlands", "EPSG:28992", "EPSG:25831", "nl_nsgi_rdtrans2018.tif", A0("NLD"), "0.1")
    add("GB", "Great Britain", "EPSG:27700", "EPSG:32630", "uk_os_OSTN15_NTv2_OSGBtoETRS.tif",
        dict(source="admin0", field="GEOUNIT", values=["England", "Scotland", "Wales"]), "0.1")
    add("FR", "France", "EPSG:27572", "EPSG:25831", "fr_ign_ntf_r93.tif", A0("FRA"), "0.1")
    add("CH", "Switzerland", "EPSG:21781", "EPSG:25832", "ch_swisstopo_CHENyx06_ETRS.tif", A0("CHE", "LIE"), "0.1")
    add("ES", "Spain, UTM zone 30", "EPSG:23030", "EPSG:25830", "es_ign_SPED2ETV2.tif", A0("ESP"), "0.1")
    add("NZ", "New Zealand", "EPSG:27200", "EPSG:2193", "nz_linz_nzgd2kgrid0005.tif", A0("NZL"), "0.1")
    add("AT", "Austria", "EPSG:31287", "EPSG:3416", "at_bev_AT_GIS_GRID_2021_09_28.tif", A0("AUT"), "0.1")
    add("PT73", "Portugal, Datum 73", "EPSG:27493", "EPSG:3763", "pt_dgt_D73_ETRS89_geo.tif", A0("PRT"), "0.1")
    add("PTL", "Portugal, Lisbon datum", "EPSG:20791", "EPSG:3763", "pt_dgt_DLx_ETRS89_geo.tif", A0("PRT"), "0.1")
    add("HI4", "Hawaii, UTM zone 4", "ESRI:102114", "EPSG:32604", "us_noaa_hawaii.tif", A0("USA"), "0.1")
    add("HI5", "Hawaii, UTM zone 5", "ESRI:102115", "EPSG:32605", "us_noaa_hawaii.tif", A0("USA"), "0.1")
    add("PR19", "Puerto Rico, to UTM zone 19", "ESRI:103991", "EPSG:32619", "us_noaa_prvi.tif", A0("PRI"), "0.1")
    add("PR20", "Puerto Rico, to UTM zone 20", "ESRI:103991", "EPSG:32620", "us_noaa_prvi.tif", A0("PRI"), "0.1")
    nad27, nad83, wgs = utm_codes("NAD27"), utm_codes("NAD83"), utm_codes("WGS 84")
    for z in range(10, 20):
        add(f"US{z}", f"USA, NAD27 conterminous, UTM zone {z}", f"EPSG:{nad27[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "us_noaa_conus.tif", A0("USA"), "0.1")
    gda94, gda2020 = utm_codes("GDA94"), utm_codes("GDA2020")
    for z in range(49, 57):
        add(f"AU{z}", f"Australia, GDA94 to GDA2020 with distortion, MGA zone {z}", f"EPSG:{gda94[str(z)]}", f"EPSG:{gda2020[str(z)]}",
            "au_icsm_GDA94_GDA2020_conformal_and_distortion.tif", A0("AUS"), "0.1")

    # release 0.2: files that hold several grids, side by side or nested
    add("SN4", "Germany, Saxony, Gauss-Kruger zone 4", "EPSG:3398", "EPSG:25833", "de_geosn_NTv2_SN.tif", A1("DE-SN"), "0.2")
    add("SN5", "Germany, Saxony, Gauss-Kruger zone 5", "EPSG:3399", "EPSG:25833", "de_geosn_NTv2_SN.tif", A1("DE-SN"), "0.2")
    for z in range(7, 23):
        add(f"CA{z}", f"Canada, NAD27 national grid, UTM zone {z}", f"EPSG:{nad27[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "ca_nrc_ntv2_0.tif", A0("CAN"), "0.2")
    agd66, agd84 = utm_codes("AGD66"), utm_codes("AGD84")
    for z in sorted(int(k) for k in agd66 if k.isdigit()):
        add(f"A66z{z}", f"Australia, AGD66, AMG zone {z}", f"EPSG:{agd66[str(z)]}", f"EPSG:{gda94[str(z)]}", "au_icsm_A66_National_13_09_01.tif", A0("AUS"), "0.2")
    for z in sorted(int(k) for k in agd84 if k.isdigit()):
        add(f"A84z{z}", f"Australia, AGD84, AMG zone {z}", f"EPSG:{agd84[str(z)]}", f"EPSG:{gda94[str(z)]}", "au_icsm_National_84_02_07_01.tif", A0("AUS"), "0.2")
    for z in range(17, 22):
        add(f"QC27z{z}", f"Canada, Quebec, NAD27, UTM zone {z}", f"EPSG:{nad27[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "ca_nrc_NA27SCRS.tif", A1("CA-QC"), "0.2")
        add(f"QC83z{z}", f"Canada, Quebec, NAD83, UTM zone {z}", f"EPSG:{nad83[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "ca_nrc_NA83SCRS.tif", A1("CA-QC"), "0.2")
    for z in range(12, 15):
        add(f"SK27z{z}", f"Canada, Saskatchewan, NAD27, UTM zone {z}", f"EPSG:{nad27[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "ca_nrc_SK27-98.tif", A1("CA-SK"), "0.2")
        add(f"SK83z{z}", f"Canada, Saskatchewan, NAD83, UTM zone {z}", f"EPSG:{nad83[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "ca_nrc_SK83-98.tif", A1("CA-SK"), "0.2")
    for z in range(11, 13):
        add(f"AB83z{z}", f"Canada, Alberta, NAD83, UTM zone {z}", f"EPSG:{nad83[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "ca_nrc_ABCSRSV4.tif", A1("CA-AB"), "0.2")

    # release 0.2: Brazil, Alaska and Baden-Wuerttemberg
    sad69, sad96, sirgas = utm_codes("SAD69"), utm_codes("SAD69(96)"), utm_codes("SIRGAS 2000")
    for zone in sorted(sad69, key=lambda k: (k[-1], int(k[:-1]))):
        if zone in sirgas:
            add(f"BR69z{zone}", f"Brazil, SAD69, UTM zone {zone}", f"EPSG:{sad69[zone]}", f"EPSG:{sirgas[zone]}", "br_ibge_SAD69_003.tif", A0("BRA"), "0.2")
    for zone in sorted(sad96, key=lambda k: (k[-1], int(k[:-1]))):
        if zone in sirgas:
            add(f"BR96z{zone}", f"Brazil, SAD69(96), UTM zone {zone}", f"EPSG:{sad96[zone]}", f"EPSG:{sirgas[zone]}", "br_ibge_SAD96_003.tif", A0("BRA"), "0.2")
    for z in list(range(1, 10)) + [59, 60]:
        if f"{z}N" in nad27 and f"{z}N" in wgs:
            add(f"AK{z}", f"USA, Alaska, NAD27, UTM zone {z}", f"EPSG:{nad27[f'{z}N']}", f"EPSG:{wgs[f'{z}N']}", "us_noaa_alaska.tif", A0("USA"), "0.2")
    add("BW", "Germany, Baden-Wuerttemberg", "EPSG:31467", "EPSG:25832", "de_lgl_bw_BWTA2017.tif", A1("DE-BW"), "0.2")

    ne = dict(admin0=dict(name="ne_10m_admin_0_map_units.zip", url="https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_0_map_units.zip"),
              admin1=dict(name="ne_10m_admin_1_states_provinces.zip", url="https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_1_states_provinces.zip"))
    for v in ne.values():
        v["sha256"] = sha(NE / v["name"])
        v["licence"] = "Public domain (Natural Earth)"
    out = Path(__file__).resolve().parent.parent / "src" / "gridbound" / "specs.json"
    out.write_text(json.dumps(dict(format=3, natural_earth=ne, regions=regions), indent=1), encoding="utf-8", newline="\n")
    print(len(regions), "regions,", len({r["grid"]["name"] for r in regions}), "grid files")
    for stage in ("0.1", "0.2"):
        print(" ", stage, [r["key"] for r in regions if r["since"] == stage])


if __name__ == "__main__":
    main()
