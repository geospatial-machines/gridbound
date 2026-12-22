"""Worked example 3, more than one grid. A bound is relative to one grid file. Where a coarse operation has
tables against several, a question that names none is answered against the default grid at its points, or
not at all: no other grid answers in its place. The result says which grid, and why; the caller can name one."""
from gridbound import distance_bound, grid_order


def show(question, grids):
    for grid in grids:
        r = distance_bound(**question, grid=grid)
        print(f"\ngrid asked for: {grid or '(none: the default)'}")
        if r.bound_m is None:
            print(f"    no bound: {r.reason}")
            continue
        print(f"    bound {1000 * r.bound_m:.1f} mm on {r.length_m:.0f} m, relative to {r.relative_to.name} ({r.kind})")
        print(f"    why this grid: {r.grid_choice}")


# Saskatchewan: NAD27 to WGS 84 (13) has a table against the provincial grid and one against the national grid
regina = dict(source_crs=26713, target_crs=32613, operation=1182,                # NAD27 / UTM zone 13N to WGS 84 / UTM zone 13N
              point_a=(528000.0, 5588000.0), point_b=(528200.0, 5588000.0))      # 200 m near Regina
print("Regina. Grids with a table, in PROJ's ranking:", ", ".join(g.name for g in grid_order(26713, 32613, 1182)))
show(regina, (None, "ca_nrc_ntv2_0.tif", "us_noaa_conus.tif"))                   # the last has no table for this operation

# Washington state: NAD27 to WGS 84 (6) has a table against the Canadian grid and one against the grid of the USA. The
# Canadian transformation's area of use reaches down to 40 N and it ranks first there among the grids with a table, but its table is
# validated in Canada only. So there is no bound by default, and the reason names the grid to ask for.
tacoma = dict(source_crs=26710, target_crs=32610, operation=1175,               # NAD27 / UTM zone 10N to WGS 84 / UTM zone 10N
               point_a=(538000.0, 5205000.0), point_b=(538200.0, 5205000.0))     # 200 m south of Tacoma
print("\nSouth of Tacoma. Grids with a table, in PROJ's ranking:", ", ".join(g.name for g in grid_order(26710, 32610, 1175)))
show(tacoma, (None, "us_noaa_conus.tif"))
