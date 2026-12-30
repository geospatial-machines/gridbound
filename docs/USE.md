# Using gridbound in detail

This is the detail behind the [`README.md`](https://github.com/geospatial-machines/gridbound/blob/main/README.md). Where another document already says something, this one links to it.

## Which operation do I get: `check`

*New in 0.3.0.*

"I transform these points from A to B with pyproj. Which operation do I get here, is there a grid that is missing or not used, and what should I do?"

```python
from gridbound import check

r = check(31370, 3812, (152287, 176569))  # Brussels, Lambert 72 to Lambert 2008
r.status                                  # "grid_missing"
r.groups[0].operation.name                # "BD72 to ETRS89 (2)", stated at 0.2 m
r.groups[0].alternative.name              # "BD72 to ETRS89 (3)", stated at 0.01 m
print(r)                                  # all of it in words, with the file, its address and the command
```

On the command line that is `gridbound check 31370 3812 152287 176569`, with `--json` for the result as data. The exit status is 0 when there is a diagnosis and 1 when the answer is undetermined. Where PROJ can reach the grid, `check` also says [how many metres](#how-many-metres) lie between the two operations.

**What it describes.** What `pyproj.Transformer.from_crs(source, target, always_xy=True)` does with its default settings, in this environment, at these points. QGIS, GDAL, or a Transformer built with other options may choose otherwise. It describes a choice; it does not judge the accuracy on the ground. It works for any two systems pyproj knows, [with heights](#heights) or without, but not for geocentric ones. It reads no table of this package, downloads nothing itself, and changes no setting.

**One call, several answers.** Points can get different operations, so the result has `groups`: the points of a group have the same operation and the same diagnosis. Of more than 1,000 points a sample is asked, spread over the area, and `note` says so.

The first status that fits counts. *Better* means a smaller stated accuracy; an unknown one counts as worse than any known one.

| Status | When | Advice |
|---|---|---|
| `no_datum_change` | the operation has no datum transformation in it | `none` |
| `better_installed` | a better operation with a grid is installed for this place, and is not the one in use | `name_the_operation`: a way to get it |
| `grid_missing` | a better operation with a grid exists for this place, and a file it needs is not installed | `install_grid`: the file, its address, the command |
| `grid_used` | the operation in use has a grid | `none` |
| `grid_alternative` | an operation with a grid exists between the two systems, not better than the one in use | `choose_by_scope`: both scopes and stated accuracies, no recommendation |
| `grid_to_related_system` | no operation with a grid is registered between the two systems here, but one is to a closely related system | `use_related_system` |
| `no_grid_known` | none of these | `none` |
| `undetermined` | pyproj does not settle it; the message gives the reason | `check_points` where the points are the reason, `none` where the systems or PROJ are |

Where the result depends on the date the coordinates hold for, and none was given, the status is `undetermined` and the advice `ask_with_epoch`: see [the date of the measurement](#the-date-of-the-measurement).

Three flags stand beside the status. `ballpark`: PROJ treats the two datums as one, which can be 200 m off; the advice is then `avoid_ballpark`, before any other. `outside_area`: the area of use of the operation does not hold the points; where nothing else fits them either, the advice is `check_points`. `no_grid_value`: the grid file of the operation in use has no value at the points, or no whole one; the advice is then `check_points`.

**A way that is suggested has been run.** `way` is Python that gives another operation than the default. `check` ran it at your points, in your installation: at each of them it gave the operation the message names, not a ballpark one, with an area of use that holds the point. `allow_ballpark=False` by itself is never suggested, since it can lead to an operation made for another region.

**WGS 84 and ETRS89 are two systems.** Many national grids lead to ETRS89, and PROJ applies the operation that EPSG registers for the pair it is asked for. So from Belgian Lambert 72 to EPSG:4326 it uses BD72 to WGS 84 (3), and to EPSG:4258 the national grid. The list of related systems has this one entry: EPSG:4326, and every projected system based on it, such as Web Mercator and the UTM zones on WGS 84, are related to EPSG:4258, on the ground of EPSG's own operation 1149, which states that the two coincide to within 1 m.

**Swapped coordinates.** Longitude and latitude in the other order, or metres given for degrees, mostly put a point outside an area of use. Outside that of the operation the advice is `check_points`. New in 0.4.0: where PROJ uses a ballpark operation and there is no other way, or gives no coordinates at all, the message says when the point lies outside the area of use of the source system itself. Without coordinates the advice is then `check_points` too. It is the same where a coordinate is not finite, and where the longitude and latitude of a point cannot be worked out, as with UTM in millimetres: `check(32631, 4326, (500000000, 5600000000))`. A swap that stays inside the area is not noticed: (195000, 105000) in Lambert 72 is still in Belgium.

**An area of use is a box.** That is how PROJ knows it, so near a border it holds places of the neighbour too. The message names the area ("for Germany - Hessen"): look whether it is yours. A file can also have a gap inside its box. Where the file is installed, `check` notices, so run it again once a file is there.

**A grid file can be a box with nothing in it outside the country.** The Austrian one says zero in every node well outside Austria, and PROJ takes that for a shift of zero. At Rosenheim, Bolzano or Maribor it uses the grid and gives the coordinates back as they were, 60 to 84 m from where the operation without a grid puts them. `check` asks the step that reads the grid by itself and sees it. Where that operation is in use, `no_grid_value` is set, the message says so, and `alternative` is an operation that does without the grid. Where it would have been the alternative, it is none at that place. Along the edge of the values PROJ mixes them with zero, in a band one cell wide (150 m in the Austrian file); there `check` finds 99.9% of the places. As long as the file is not at hand it cannot see any of this, and the message names the area the grid is for. In NOAA's files for NADCON 5 a zero is a value, and `check` takes it for one: from NAD83(HARN) to NAD83(FBN) nothing moved in two thirds of the conterminous USA.

**Installed** means that the file is on this machine. After `pyproj sync --file NAME`, start Python again: PROJ remembers in a running session that the file was not there. If you have switched on PROJ's network, PROJ reads the parts of a grid it needs by itself, while `check` runs as in any transformation; such a file has `installed` False and `read_by_proj` True.

**With PROJ's network on,** four things are good to know:

- As long as PROJ takes the same operation, the results are those of the local file, bit for bit.
- PROJ then has every grid at hand, and may take another operation than with the files on this machine. At Anchorage, from NAD27 to NAD83, it takes the grid of NADCON 5.
- What PROJ has fetched serves without a connection for one day. For work offline, fetch the file beforehand with `pyproj sync`.
- The server sees which parts of which grid are asked for, and so roughly where the points lie.

**With GeoPandas,** check first, then `to_crs`. It builds its Transformer with the default settings and takes no `area_of_interest`, so where the default is a ballpark operation, go in two calls, through the system in between:

```python
import geopandas as gpd
from gridbound import check

# Melbourne, AGD66 / AMG zone 55, to GDA2020 / MGA zone 55
old = gpd.GeoDataFrame(geometry=gpd.points_from_xy([320422.17], [5813290.67]), crs=20255)
r = check(old.crs, 7855, old.get_coordinates())
r.groups[0].advice               # "avoid_ballpark"
r.groups[0].way_gives.name       # "AGD66 to GDA94 (4) + GDA94 to GDA2020 (1)"

new = old.to_crs(4283).to_crs(7855)  # through GDA94, EPSG:4283
```

Here `old.to_crs(7855)` in one call ends 204.86 m away from that. Each of the two steps can be checked in the same way.

**Points with a z** go through `to_crs` as well. GeoPandas hands the z to pyproj and gives back what comes out, without a warning: from EPSG:4979 to EPSG:31370+5710 a z of 100 stays 100 without the Belgian geoid file and becomes 57.152 with it; from EPSG:4326 it stays 100 in both cases. So check first, with the z: `check(old.crs, "EPSG:31370+5710", old.get_coordinates(include_z=True))`, and see [Heights](#heights).

**Coordinates in an ITRF** need the date they hold for, and `to_crs` takes none: see [the date of the measurement](#the-date-of-the-measurement).

**Not covered:** geocentric systems, and height systems without a place; a date for each point; software other than pyproj. At sea PROJ can use an operation that is stated coarser than one it lists for an offshore area, and `check` does not say so: an area of use is a box, and a box does not tell land from sea.

### How many metres

Where PROJ can reach the grid, `check` runs both operations at your points, the one you get and the one with the grid, and gives the difference:

```python
# two points in Belgium, 1 km apart, with the Belgian grid installed
points = [(152287, 176569), (153287, 176569)]
r = check(31370, 4326, points, tolerance=0.02)
r.position_difference_m      # (0.142506, 0.154559): one for each point
r.distance_difference_m      # (-0.014999,): one from each point to the next
r.position_verdict           # "not shown"
r.distance_verdict           # "within"
r.groups[0].relative_to      # the grid operation, the file and its SHA-256
```

On the command line the tolerance is `--tolerance 0.02`. PROJ computes both routes. No table of this package is read, and nothing is estimated: without the grid there is no number relative to it.

**Which two routes.** The operation in use, and:

| Where | The other route |
|---|---|
| `better_installed` | the better operation |
| `grid_alternative`, with its file at hand | the alternative; neither of the two is called better |
| `grid_to_related_system`, with its file at hand | the grid operation to the related system, with the two systems taken as equal |
| a ballpark operation, with no grid at hand | the way `check` found: the only number without a grid, and `kind` says so |
| `grid_used` | none: the operation in use already uses the grid, and a 0 would read as a statement about the ground |
| everywhere else | none |

A grid is at hand when its file is installed, or when you have switched PROJ's network on and PROJ reads it there. `relative_to` then has the hash of the file, or, for a grid read over the network, its address and no hash. A number that is not there is `None`, and `position_reason` or `distance_reason` says why: for a grid that is not at hand, the file to install, and the network as the second way.

**How it is measured.** For a position, both results are turned into longitude and latitude, and the geodesic distance between them is taken on the ellipsoid. Map coordinates are never subtracted: in Web Mercator at 50.9° north a metre is 1.58 units, and some systems count in feet. For a distance, the geodesic distance from a point to the next by the operation in use, minus the same by the other route. **This is not the quantity of `distance_bound`,** which bounds the plane distance in the target system.

**`allowance_m`** is what rounding and PROJ's inverse can add to a number: 0.05 mm. It was measured on the projected systems of EPSG, 5,340 of them with PROJ 9.8.1 and 5,268 with 9.5.1. The largest was 0.005 mm, but for the urban systems of Colombia (0.05 mm) and the Laborde projection of Madagascar (0.05 mm, and 0.12 mm with PROJ 9.5.1). At a point where PROJ's inverse does not keep to the allowance there is no number. A second program, written apart, ran both routes from its own text of every operation, in 14 cases of 10,000 points each, with both versions of PROJ: no number differed by more than 0.001 mm.

**The verdicts.** `tolerance`, in metres, asks for one on the positions and one on the distances. "within": every difference, with the allowance added, is at most the tolerance. "beyond": at least one, with the allowance taken off, is larger. "not shown": everything else, and wherever a number is missing. A verdict covers the points asked. It says how far two routes lie apart, and not whether coordinates are right on the ground.

**A route without a grid is itself only as good as it is stated.** *New in 0.6.0:* where the other route has a step without a grid, the accuracy it is stated at is added to the allowance before the verdict on the position. In Brasília, from EPSG:9990 to EPSG:4674, two routes lie 0 mm apart, and the one compared with is stated at 3.01 m: for a tolerance of 0.2 m that was "within", and is "not shown" now. The message gives the reason. `allowance_m` stays as it was.

**What "not shown" means.** That `check` cannot tell from two routes; it is no sign that something is amiss. With the grid installed and in use there is nothing left to compare it with, so the verdicts are "not shown" there as well. *New in 0.4.1:* where a group has no number in metres, its message sets the stated accuracy against the tolerance instead. In Brussels, for a tolerance of 0.05 m, first without the Belgian grid and then with it:

> For the tolerance of 0.05 m: the operation in use is stated at 0.2 m, which is more. The one with the missing grid is stated at 0.01 m, which is within it. A stated accuracy is an estimate, not a bound.

> For the tolerance of 0.05 m: the operation in use is stated at 0.01 m, which is within it. A stated accuracy is an estimate, not a bound.

The first of these that applies is said:

| Where | What the message says |
|---|---|
| no datum transformation | a change of projection alone is exact by definition, apart from rounding |
| the operation has no stated accuracy, and a ballpark one never has | that there is none to set against the tolerance |
| the points lie outside its area of use, or its grid file has no value there | that the stated accuracy does not hold at these points |
| everywhere else | whether the stated accuracy is within the tolerance, and where a grid is missing, that of the operation with it; equal counts as within |

The verdicts themselves are as they were, and so are the fields of the result. An `undetermined` group says "not shown", as before.

**The way around a ballpark operation** gets a sentence of its own, also where there is a number. The verdicts are about the operation PROJ takes by default. So near Melbourne, from AGD66 to GDA2020, the position is "beyond" a tolerance of 2 m, while the way `check` names is stated at 1.01 m, which is within it.

On the command line the last line about the tolerance says the same in short. Where the groups do not all say the same, it points to them.

**Between WGS 84 and ETRS89** the number compares the route to WGS 84 with the operation PROJ uses, and the route to ETRS89 with the grid. The two systems are taken as equal, as EPSG:1149 does at a stated accuracy of 1 m, so this is not the distance to a true WGS 84 position. The verdicts allow for how much the two systems can differ: up to 1.3 m in a position, and 0.1 mm per kilometre in a distance. That is added to the allowance. So a position is never "within" for a tolerance below 1.3 m, while a distance can be at a few millimetres.

Both figures come from EPSG's own operations. It registers some from every realisation of WGS 84 to an ITRF, and from every ITRF to the realisations of ETRS89. All 34 chains of them were run, for every year from 1989 to 2030 and for pairs of points all over Europe, 10 m to 1,000 km apart. The largest differences were 1.225 m in a position, in 2030, and 0.078 mm per kilometre in a distance. The motion of the plate turns one system against the other as a whole, which moves positions and leaves distances alone. The figures are about the two systems, not about ground that moves within Europe.

**Many points.** `check` asks at most 1,000. Of more, those asked have a number and the others `None`, and there are no distances, since the points asked are then not neighbours. There is no distance either between two neighbours in different groups, where the operations compared are not the same.

### Heights

*New in 0.5.0.*

"Does pyproj convert my height here? If not: which file is missing, or with which systems should I have asked?"

A GPS gives a height above an ellipsoid. A national height counts from sea level, and a geoid file turns one into the other. In Belgium the two differ by 42 to 46 m. Without that file PROJ hands the height on as it came, and pyproj gives no warning.

```python
# Brussels, a height of 100 m from a GPS, to Lambert 72 with Ostend height
r = check(4979, "EPSG:31370+5710", (4.35, 50.85, 100))
r.groups[0].height   # "not_converted"
r.groups[0].advice   # "install_grid": the message names the two files
r.height_change_m    # (None,), and with the two files (-42.848334,)
```

On the command line that is `gridbound check 4979 EPSG:31370+5710 4.35 50.85 100 --heights`. In the MCP server a point is `[x, y]` or `[x, y, height]`.

**The systems.** A system has heights if it is a compound one, such as EPSG:6190 or EPSG:7415, or has three axes, such as EPSG:4979. A horizontal and a height system are written together as in EPSG:31370+5710. The height is in the unit of the source system; without a third number it is 0.

**What `height` says**, for each group:

| `height` | When | What the rest of the answer is about |
|---|---|---|
| `no_heights` | at least one of the two systems has none; PROJ hands a height on | the position only. The advice is `ask_with_heights`, and the message says with which systems |
| `same_heights` | both have the same height system; the unit or the direction may differ | the position only |
| `ellipsoid_heights` | both count from an ellipsoid; `check` looks no further at them | the position only |
| `converted` | two different kinds of height, and the operation in use converts | position and height together; `height_change_m` has what comes out minus what went in, in metres, up positive |
| `not_converted` | two different kinds of height, and the operation in use does not convert | position and height together |

It is `None` where heights play no part, and where the status is `undetermined`. `height_change_m` is `None` wherever the height is not converted, and not 0: a zero would read as a statement about the ground.

**Where the height is not converted,** better is every operation PROJ lists for the place that does convert it, whatever its stated accuracy. A file that is missing gives `grid_missing` and `install_grid`, as for a position. Where nothing is listed, or the file has no value at the point, the advice is `leave_the_height`: do not use this height. A geoid file has edges, so converted and unconverted heights can stand side by side in one call. PROJ can also give no coordinates at all because of the height, while the position alone is fine. The advice is then `leave_the_height` too, and the message names the pair without heights that gives the position.

**With which systems to ask.** EPSG:4326 has no heights. From there to each of the 460 compound systems of EPSG a height came back as it was given, with every geoid file installed as well. Ask from EPSG:4979 instead: the same system with heights above the ellipsoid. For a projected system the message names the compound systems that EPSG registers with it for the place.

**The stated accuracy** of an operation between two systems without heights is about the position only, and so it is where one of the two has none. Between two different kinds of height it is one figure for position and height together. A `tolerance` is about the position and the distance, never about the height.

**The position can differ too.** To a height PROJ can take another operation for x and y than without one. With the German geoid file, from EPSG:4979 to EPSG:9932 (German rail) it takes a ballpark operation for the position, 154 m off. `check` then compares with the pair without heights, says so with `avoid_ballpark`, and tells you to take x and y from EPSG:4326 to EPSG:5682 and only the height from this pair. It says so before you fetch the file. Where both operations have a stated accuracy and their results lie farther apart than the two figures together, the advice is `check_points`: `check` cannot tell which of the two holds. That was seen in the west of Alaska.

**What pyproj offers against it.** Where both systems have heights, `allow_ballpark=False` makes pyproj refuse instead of handing the height on. From EPSG:4326 it does not: there is no height to convert. `only_best=True` is no such guard. PROJ 9.8.1 hands a height on from EPSG:4979 to 452 compound systems of EPSG, asked at one place each; with `only_best=True` it still did so to 109 of them, and PROJ 9.5.1 to all.

**The operation for the position can change a height** that is not to be converted. PROJ 9.5.1 does so between ETRS89 and ED50, both with Ostend height: 100 m comes back as 52.265 m. The message says it, with that number.

**One list it does not ask PROJ for.** For a system based on NTF (Paris), such as EPSG:27572, with EGM2008 height on one side and another height system on the other, PROJ can end the whole process while it sorts its operations, in pyproj's own `TransformerGroup` as well. That was seen on a Mac, with 9.8.1 and with 9.5.1. `check` says so, with the status `undetermined`. Ask with EPSG:4275 (NTF) in place of that system.

**What it takes.** On one Mac a question took 0.03 to 1 second. Many points over a large area take longer, because PROJ lists its operations place by place: 1,000 points in Belgium took 0.1 seconds, over the whole USA more than a minute.

### The date of the measurement

*New in 0.6.0.*

"Does my result depend on the day the point was measured? And does pyproj know that day?"

The ground moves with its plate: by some 2.4 cm a year in Brussels, and by 6 to 7 cm in Perth and Sydney. Coordinates in an ITRF, as PPP and Galileo HAS give them, move with it. Those in a national system mostly do not. Between the two PROJ applies yearly rates, and only when it gets the date the coordinates hold for, as a rule that of the measurement. Without one pyproj takes the reference date of the operation, or another operation altogether, and gives no warning.

```python
# Brussels, coordinates in ITRF2020, to Lambert 2008
r = check(9990, 3812, (4.35, 50.85))
r.groups[0].advice               # "ask_with_epoch": the result depends on the date

r = check(9990, 3812, (4.35, 50.85), epoch=2026.99)
r.status                         # "no_grid_known": no grid is missing here
r.groups[0].operation.accuracy_m  # 0.1
r.epoch                          # 2026.99
```

`epoch` is one date for all points of a call, a year with decimals: 2026.99 is the end of December 2026. On the command line that is `gridbound check 9990 3812 4.35 50.85 --epoch 2026.99`, in the MCP server `epoch`.

**Give pyproj the same date.** `check` only describes. pyproj takes the date as `tt`, and hands it back as the last number:

```python
from pyproj import Transformer

transformer = Transformer.from_crs(9990, 3812, always_xy=True)
x, y, t = transformer.transform(4.35, 50.85, tt=2026.99)   # 0.284 m from the result without tt
```

For a list of points it wants a list of dates, `tt=[2026.99] * len(x)`, and with a height it is `x, y, z, t = transformer.transform(x, y, z, tt=2026.99)`. In two steps the same date goes into the second one too. To Lambert 72, by the way `check` names:

```python
first = Transformer.from_crs(9990, 9067, always_xy=True)
second = Transformer.from_crs(9067, 31370, always_xy=True)
x, y, t = first.transform(4.35, 50.85, tt=2026.99)
x, y, t = second.transform(x, y, tt=t)
```

**With GeoPandas,** `to_crs` takes no date. `GeoSeries.transform` with a function that calls the Transformer does it (tried with GeoPandas 1.2.1):

```python
import geopandas as gpd
import numpy as np
from pyproj import Transformer

points = gpd.GeoSeries.from_xy([4.35, 4.4], [50.85, 50.9], crs=9990)
transformer = Transformer.from_crs(points.crs, 3812, always_xy=True)

def in_2026(xy):
    x, y, t = transformer.transform(xy[:, 0], xy[:, 1], tt=np.full(len(xy), 2026.99))
    return np.column_stack([x, y])

new = points.transform(in_2026).set_crs(3812, allow_override=True)
```

**Which system.** The one your service names. ITRF2020 is EPSG:9990, and EPSG:9989 with heights above the ellipsoid; ITRF2014 is EPSG:9000, and EPSG:7912 with heights. EPSG:4326 stands for all realisations of WGS 84 together. PROJ applies no yearly rates to it, so with it the date plays no part, and the movement is not in the result.

**What `check` does with the date:**

| The date | Without `epoch` | With `epoch` |
|---|---|---|
| counts for the operation in use | `undetermined`, `ask_with_epoch`, and as an example how many metres 2025 makes | the answer, how to give pyproj the same date, and how many metres that makes |
| counts only for the way around a ballpark operation, or for the alternative | the answer without a number for that route, and a sentence to ask again with the date | the answer, with every route run for that date |
| plays no part | the answer | the answer, and a sentence that says so |

It counts where the results with the date and without it differ by more than 1 mm. Where the point lies outside the area of use of the operation, the advice is `check_points` first.

**Which systems move** is read from PROJ's database, by the name of the datum. The text of a system does not always say it: a `.prj`, WKT1 and WKT2:2015 leave it out, and PROJ applies the yearly rates all the same.

**Between two systems that do not move** the date can count too. PROJ goes from one to the other through an ITRF for some of them, and without a date it takes each step at its own reference date. From NAD83(CSRS)v8 to GR96(2021), in Greenland, that makes 0.29 m for a date of 2027 (EPSG:10414 and 10959, with PROJ 9.8.1). `check` asks for the date there as well. As a rule that is the one that comes with the coordinates, 2010.0 for NAD83(2011) and NAD83(PA11), whenever they were measured: from NAD83(PA11) to NAD83(2011) in Hawaii (EPSG:6322 and 6318) pyproj gives for 2010 what it gives without a date, and for 2027 a place 1.372 m away. Most pairs have no yearly rates between them, and there the date plays no part.

**New Zealand and the Nordic countries** have files for how the ground moves within the country. That of New Zealand refers to 32 others. `pyproj sync --file` with its whole name fetches that one alone, and PROJ cannot use it then; `pyproj sync --file nz_linz_nzgd2000` fetches them all, 5 MB. It holds from 1900 to 2050. For a later date PROJ takes a ballpark operation, and `check` says that the date plays no part in it.

## The rounding of areas

The area bound concerns exact areas. It bounds the difference between two areas as numbers. A plain shoelace sum on projected coordinates has a rounding error of its own, and for a small polygon that is more than the bound. Measured: the area of a square in Iowa was off by 2.4e-4 m², and in [`tests/test_figures.py`](https://github.com/geospatial-machines/gridbound/blob/main/tests/test_figures.py) the rounding of a plain sum alone exceeds the bound for 95 of 200 squares of one square metre.

**Subtract a local origin first**, the first vertex for instance, from every coordinate. `area_m2` is computed that way. [`docs/METHOD.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/METHOD.md#direction-and-area), under "Direction and area", says how large the rounding error is before and after that.

## The two kinds of result

Each result says in `r.kind` which of the two kinds it is.

- **What each kind means, and what it does not mean:** [`docs/METHOD.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/METHOD.md#the-two-kinds-of-result), under "The two kinds of result".
- **The eight assumptions behind `"interval-checked"`:** [`docs/PROOF.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/PROOF.md#6-assumptions), section 6.
- **Who has read the argument:** AI models. [`docs/PROOF.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/PROOF.md) says at its start what each reading covered and what it did not, and [`docs/proof/REVIEW.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/proof/REVIEW.md) lists the 22 findings of the second one, with what was done about each.

## How the default grid is chosen

Most operations have a table against one grid file; `r.grid_choice` is then "the only grid with a table for this operation". Some have tables against two or three: NAD27 in Canada has the national grid, a provincial grid in Saskatchewan and in Quebec, and south of the border the grid of the USA.

**The default is the first grid, in PROJ's ranking, among the grids this package has a table for.** PROJ itself may take another operation, depending on the grids installed. **There is no fall-back** to another grid. [`docs/TABLES.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/TABLES.md#how-a-table-is-tied-to-its-setting), under "How a table is tied to its setting", gives the ranking, how to name a grid, what the default is not, and what it costs that there is no fall-back.

**The northern USA needs `grid=`.** The area of use of the Canadian transformation is a box that reaches down to 40°N, and there it ranks before the grid of the USA (stated 2 m against 5 m). Its table is validated in Canada only. So for the coarse operations that have a table against both grids, a question between 40°N and the border gets no bound by default, and the reason says to ask with `grid="us_noaa_conus.tif"`. That is 45% of the validated area of those US tables. South-east Alaska, east of 141°W, is in the same position (49% of the validated area of the Alaska tables concerned).

## The reasons for no bound

`bound_m` is `None` (nan in the array forms), and `reason` is one of:

| Reason | When |
|---|---|
| no table for this pair of systems | the two systems, in this direction, have no table |
| no table for this operation between these systems | the systems are known, the operation is not |
| only the block table of this operation is installed | Baden-Württemberg: ask with `table="block"`, or build the full table locally |
| no table of this variant for this operation | `table="block"` where there is no block table |
| no table for this operation against the grid named | when `grid=` is given |
| the default grid here, X, has no bound (the reason); Y has one: ask with grid="Y" | several grids have a table and the default one has no bound at these points; no other grid answers in its place |
| the points have different default grids | the points of one question lie in the areas of use of different grids |
| the table was built for another edition of the grid than the one named | when `grid_sha256=` is given |
| PROJ here defines the coarse operation differently from the one the table was built with | the check at run time |
| PROJ here does not list the coarse operation the table was built with | the check at run time |
| PROJ here does not know one of the two coordinate systems of the table | the check at run time; with PROJ 9.5.1 this is so for Puerto Rico's ESRI:103991 |
| the coarse operation could not be compared with PROJ's own here | the check at run time |
| a point lies outside the validated area | the point is in the table but not in a cell where the table was validated: at sea, across a border |
| a point lies outside the table | the table has no cell at that point |
| the points lie in different tables of this operation | for example in two UTM zones |
| the segment leaves the table / the segment crosses a cell without a rate | a cell above the ceiling of 2,677 ppm has no rate |
| the two points coincide / a polygon needs at least three vertices | a direction needs two different points, an area at least three vertices |
| a coordinate is not finite | a coordinate is nan or infinite |

The validated area is the set of grid cells whose centre lies onshore in the country, state or province. All points must lie in it. A segment between them may cross other cells, as it did in the validation.

The check at run time compares the definition of the coarse operation in the table with that of the installed PROJ: [`docs/TABLES.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/TABLES.md#how-a-table-is-tied-to-its-setting), under "How a table is tied to its setting".

## The regions

`gridbound.available()` lists the operations, `gridbound list` does so on the command line, and [`docs/OPERATIONS.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/OPERATIONS.md) describes each.

| Region | From | To | Coarse operations | Opposite direction |
|---|---|---|---|---|
| Belgium | EPSG:31370 | EPSG:3812 | BD72 to ETRS89 (2) | yes |
| Netherlands | EPSG:28992 | EPSG:25831 | Amersfoort to ETRS89 (8) | no |
| Great Britain | EPSG:27700 | EPSG:32630 | OSGB36 to WGS 84 (6) | yes |
| France | EPSG:27572 | EPSG:25831 | NTF (Paris) to NTF (1) + NTF to ETRS89 (1) | yes |
| Switzerland | EPSG:21781 | EPSG:25832 | CH1903 to ETRS89 (1) | yes |
| Spain, UTM zone 30 | EPSG:23030 | EPSG:25830 | ED50 to ETRS89 (7), (8) | no |
| Austria | EPSG:31287 | EPSG:3416 | MGI to ETRS89 (1), (4) | no |
| Portugal | EPSG:27493, EPSG:20791 | EPSG:3763 | Datum 73 to ETRS89 (5); Lisbon (Lisbon) to Lisbon (1) + Lisbon to ETRS89 (3) | yes |
| Germany, Saxony | EPSG:3398, EPSG:3399 | EPSG:25833 | RD/83 to ETRS89 (1) | no |
| Germany, Baden-Württemberg (block table only, blocks of 0.25 km) | EPSG:31467 | EPSG:25832 | DHDN to ETRS89 (3) | yes |
| New Zealand | EPSG:27200 | EPSG:2193 | NZGD49 to NZGD2000 (2) | yes |
| Australia, GDA94 | EPSG:28349 to 28356 | EPSG:7849 to 7856 | GDA94 to GDA2020 (1), against the grid with distortion | no |
| Australia, AGD66 | EPSG:20249 to 20256 | EPSG:28349 to 28356 | AGD66 to GDA94 (4), (8), (9), (12), (19) | no |
| Australia, AGD84 | EPSG:20349 to 20356 | EPSG:28349 to 28356 | AGD84 to GDA94 (2) | no |
| USA, NAD27 conterminous | EPSG:26710 to 26719 | EPSG:32610 to 32619 | NAD27 to WGS 84 (4), (6), (12), (13), (80), (81), (82), (88) | yes |
| USA, Alaska | EPSG:26701 to 26709, 3370, 3371 | EPSG:32601 to 32609, 32659, 32660 | NAD27 to WGS 84 (7), (13), (14), (21), (22) | yes |
| Hawaii | ESRI:102114, ESRI:102115 | EPSG:32604, EPSG:32605 | Old Hawaiian to WGS 84 (3), (5), (7) | yes |
| Puerto Rico | ESRI:103991 | EPSG:32619, EPSG:32620 | Puerto Rico to WGS 84 (3) | yes |
| Canada, NAD27, national grid | EPSG:26707 to 26722 | EPSG:32607 to 32622 | NAD27 to WGS 84 (4), (6), (7), (10), (12), (13), (14) | no |
| Canada, Quebec, NAD27 | EPSG:26717 to 26721 | EPSG:32617 to 32621 | NAD27 to WGS 84 (12), (13) | yes |
| Canada, Saskatchewan, NAD27 and NAD83 | EPSG:26712 to 26714, 26912 to 26914 | EPSG:32612 to 32614 | NAD27 to WGS 84 (6), (13); NAD83 to WGS 84 (1) | no |
| Canada, Alberta, NAD83 | EPSG:26911, 26912 | EPSG:32611, 32612 | NAD83 to WGS 84 (1) | no |

**Baden-Württemberg ships as block tables only,** one in each direction. [`docs/TABLES.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/TABLES.md#tables-that-are-validated-but-not-shipped-baden-w%C3%BCrttemberg), under "Tables that are validated but not shipped", says why, how much looser they are than the full tables, and how to have those.

**Not in this release, with the reason:**

- **Germany's national grid (BeTA2007).** Its licence does not say whether derived data may be passed on. [`docs/LOCAL-BUILD.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/LOCAL-BUILD.md) shows how to build the table from your own copy of the grid.
- **Brazil.** The grid's licence is share-alike (CC BY-SA 4.0), and a table would carry the same licence, which nothing in the package has ([`docs/LICENSING.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/LICENSING.md)). The rebuild still builds and validates the tables, and keeps them apart.
- **Quebec, NAD83.** PROJ and this library's reading of the grid file disagree on which grid applies in one area, by up to 0.8 m; the five regions are left out.
- **Regions where PROJ lists no operation that uses the grid alone:** two Australian AGD66 zones, eight Brazilian zones.
- **Grids applied in geocentric coordinates or by a method other than a plain grid shift** (NADCON5, Puerto Rico's HARN), **heights, geodesic distances, other software than PROJ, correcting coordinates,** and the opposite direction for files with several grids.
- **Any statement of how often a bound holds.** There is the validation, and for some tables the interval check of [`docs/PROOF.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/PROOF.md).

[`docs/OPERATIONS.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/OPERATIONS.md#regions-left-out-by-the-rebuild) lists every region left out.

## Three worked examples

The scripts are in [`examples`](https://github.com/geospatial-machines/gridbound/tree/main/examples), with their expected output; the test suite runs them. Where a line of output is long, it is broken here; the scripts print it on one line.

**1. An area** ([`examples/06_area.py`](https://github.com/geospatial-machines/gridbound/blob/main/examples/06_area.py)). A parcel of one hectare near Bern, surveyed in CH1903 / LV03, was converted to ETRS89 / UTM zone 32N with the 3-parameter operation, not with the grid CHENyx06.

```text
area in the source system     10,000 m2
bound on the area difference  0.58 m2  (58 parts per million of the area)
largest local rate on the way 23.9 ppm
kind                          interval-checked
relative to                   ch_swisstopo_CHENyx06_ETRS.tif
within 1 m2?                  True
within 0.1 m2?                False   (False: not shown to be within;
                              it does not say the difference is larger)
```

**2. A direction and a length** ([`examples/07_direction.py`](https://github.com/geospatial-machines/gridbound/blob/main/examples/07_direction.py)). A boundary line of 250 m in London, in British National Grid, converted to WGS 84 / UTM zone 30N with the 7-parameter operation, not with OSTN15.

```text
length of the line            250 m
bound on the direction        5.9 seconds of arc (2.84e-05 rad)
  that is, across the line    7.1 mm at its far end
bound on the length           7.1 mm
kind                          interval-checked
relative to                   uk_os_OSTN15_NTv2_OSGBtoETRS.tif
direction within 10 seconds?  True
length within 5 mm?           False
```

**3. More than one grid** ([`examples/08_which_grid.py`](https://github.com/geospatial-machines/gridbound/blob/main/examples/08_which_grid.py)). First 200 m near Regina, NAD27 / UTM zone 13N to WGS 84 / UTM zone 13N with NAD27 to WGS 84 (13): the operation has a table against the grid of Saskatchewan and one against the Canadian national grid. Then 200 m south of Tacoma, zone 10N, with NAD27 to WGS 84 (6): the Canadian grid is the default there and its table has no bound, so there is none until the grid of the USA is named.

```text
Regina. Grids with a table, in PROJ's ranking: ca_nrc_SK27-98.tif,
    ca_nrc_ntv2_0.tif

grid asked for: (none: the default)
    bound 5.7 mm on 200 m, relative to ca_nrc_SK27-98.tif
        (interval-checked)
    why this grid: the default: the first grid, in PROJ's ranking,
        among the 2 that have a table and whose area of use holds the
        point (smallest stated accuracy first, here 1.5 m; of equal
        ones, the smaller area). PROJ itself may take another
        operation. Other grid: ca_nrc_ntv2_0.tif (2 m)

grid asked for: ca_nrc_ntv2_0.tif
    bound 4.5 mm on 200 m, relative to ca_nrc_ntv2_0.tif
        (interval-checked)
    why this grid: the grid named in the question

grid asked for: us_noaa_conus.tif
    no bound: no table for this operation against the grid named

South of Tacoma. Grids with a table, in PROJ's ranking:
    ca_nrc_ntv2_0.tif, us_noaa_conus.tif

grid asked for: (none: the default)
    no bound: the default grid here, ca_nrc_ntv2_0.tif, has no bound
        (a point lies outside the table); us_noaa_conus.tif has one:
        ask with grid="us_noaa_conus.tif"

grid asked for: us_noaa_conus.tif
    bound 6.4 mm on 200 m, relative to us_noaa_conus.tif
        (interval-checked)
    why this grid: the grid named in the question
```

Two grids, two bounds: a bound is relative to a grid, and the grids differ from each other.

## Position differences are information, not a verdict

For every operation `available()` also reports the stated accuracy, the largest position difference between the coarse operation and the grid, and the scope EPSG gives for both operations. This is information, not a bound.

A stated accuracy belongs to an operation within its scope. Where the two operations differ by more than that figure, positions *differ from the grid by more than the stated accuracy*. That does not make the stated accuracy wrong.

Australia shows why. EPSG limits GDA94 to GDA2020 (1), code 8048, stated at 0.01 m, to "GDA94 coordinates that have been derived through GNSS CORS", and names code 8447, the grid with distortion, for "GDA94 coordinates when localised distortion needs to be taken into account, e.g. if GDA94 coordinates were derived from survey control monuments". The two differ by up to 2.1 m in position. That is the size of the distortion model, a difference between two transformations with different scopes. The Australian tables answer: if code 8048 is applied to coordinates that belong to code 8447, how far can a distance, a direction or an area be off?

## The block table, your own tables, the maps

- **The block table:** `table="block"` uses the largest rate per block of about 10 km (0.25 km for Baden-Württemberg) instead of one rate per grid cell. It is much smaller and looser, and near a cell without a rate it more often has no bound. It was validated on the same pairs as the full table. Where a grid cell is itself about 10 km there is no block table.
- **Your own tables:** `gridbound.use_tables(folder)`, or the environment variable `GRIDBOUND_TABLES`. [`docs/LOCAL-BUILD.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/LOCAL-BUILD.md) builds a table from a grid you hold.
- **Maps:** [`docs/maps`](https://github.com/geospatial-machines/gridbound/tree/main/docs/maps) has 50 maps of the local rate, one for each forward operation and grid file (all its zones together), as PNG and as a compact data file a web page can draw.

## The tools of the MCP server

*New in 0.4.0: the list in this form, `instead`, and numbers in every tool. `grid_order` is no longer among the tools.*

| Tool | What it returns |
|---|---|
| `check_transformation` | which operation pyproj uses between any two systems at given points, whether a grid is missing or not used, whether a [height](#heights) is converted, whether the result depends on [the date of the measurement](#the-date-of-the-measurement), what to do, and the difference in metres where PROJ can reach the grid ([`check`](https://github.com/geospatial-machines/gridbound/blob/main/docs/USE.md#which-operation-do-i-get-check)); new in 0.3.0 |
| `list_operations` | the coarse operations that have a table, in three steps, below |
| `distance_bound` | the bound for the distance between two points, in metres |
| `direction_bound` | the bound for the direction from the first point to the second, in radians |
| `area_bound` | the bound for the area of a polygon, in square metres |

**The list comes in three steps,** so that an answer stays short for a language model:

1. **Without a system:** the pairs of systems, as `{source: {target: number of operations}}`.
2. **With `source_crs`, `target_crs` or both:** `{source: {target: [operations]}}`. Each operation has what a question for a bound needs: its name and code, its stated accuracy, the grid with its rank, the validated area as a box in degrees, and the median rate. `variants` stands there only where there is no full table. `same_operation_in_proj` stands there only where it is false, and `no_bound_here` says what that means.
3. **With `detail=true` as well:** every field, as `available()` has them in Python.

Where nothing fits, the answer has the reason, the targets that source does have, and the advice to ask `check_transformation`. On the command line, `gridbound list 31370 3812` or `gridbound list 31370` makes the same choice, and `--json` gives every field.

**The order of the grids** is `grid_rank`: the default at a point is the first, in PROJ's ranking among the grids with a table, whose area of use holds it. PROJ itself may take another operation. In Python, `grid_order` gives the same order.

**A system or an operation** can be a number or text: 31370, "31370" and "EPSG:31370" are the same.

**An answer without a bound** has a `reason`. Where the operation asked for has no table, `instead` has the names and codes of those the pair does have. Where the pair has none, `instead` has the targets of that source, and points to `check_transformation`.

## Install from source, test, rebuild

From a folder that holds the source:

```bash
# the package, or ".[mcp]" with the MCP server
pip install .

# what the tests need
pip install ".[test,mcp]"

# the grids they compare with, into ../data, where they look: 170 MB
python tools/fetch_grids.py ../data

# without the grids, the tests that compare with PROJ are skipped
pytest

# rebuilds every table from the grids and reruns the validation
python -m gridbound.rebuild
```

**Python 3.10 and 3.11 get PROJ 9.5.1.** pip installs pyproj 3.7 for them, which carries PROJ 9.5.1; Python 3.12 to 3.15 get pyproj 3.8 with PROJ 9.8.1, the version the tables were built with. On PROJ 9.5.1 the tests pass and 199 of the 203 operations answer as on 9.8.1. The four of Puerto Rico give no bound there, because that PROJ does not know the system ESRI:103991; the reason says so.

**The rebuild** starts from an empty folder. It fetches the 27 grids from PROJ's server and two files of shapes from Natural Earth, checks their hashes, builds all 369 tables, validates each one, and compares them with the hashes in the manifest, byte for byte but for the version of gridbound that each header names. (The manifest has the hashes of 339 tables: the 337 that ship and the two full tables of Baden-Württemberg. The 30 of Brazil are not part of the package and have none.) It took about two and a half hours on a laptop with four worker processes, and needs about 4 GB of memory. It stops at once if anything is above a bound.

**A table can differ with another PROJ version, and with another kind of processor;** the rebuild says which, and whether the rates or only the header. The tables were built on Apple silicon. [`docs/TABLES.md`](https://github.com/geospatial-machines/gridbound/blob/main/docs/TABLES.md#header), under "The kind of processor", says what differed on Intel code, and why.
