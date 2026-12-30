"""check: which operation pyproj uses between two systems at given points, whether a grid is missing or not used,
what to do about it, and how many metres lie between that operation and the one with the grid. For systems with
heights also: whether pyproj converts the height there.

It reads what pyproj itself says: the operation a Transformer used at each point, and the operations a
TransformerGroup lists for the place. The metres are PROJ's own: both operations are run at the points, and the two
results are compared. No table of this package is read. Nothing is guessed: where pyproj does not settle the answer,
the status is "undetermined", with the reason, and where a grid is not at hand there is no number relative to it.
"""
from __future__ import annotations

import functools
import math
import os
import re
import warnings
from dataclasses import asdict, dataclass, field, replace
from numbers import Real

import numpy as np

from ._query import _in_box

STATUSES = ("no_datum_change", "better_installed", "grid_missing", "grid_used", "grid_alternative", "grid_to_related_system", "no_grid_known")
ADVICE = ("none", "install_grid", "name_the_operation", "choose_by_scope", "use_related_system", "avoid_ballpark", "check_points", "ask_with_heights", "leave_the_height", "ask_with_epoch")
NO_HEIGHTS, SAME_HEIGHTS, ELLIPSOID_HEIGHTS, CONVERTED, NOT_CONVERTED = HEIGHTS = ("no_heights", "same_heights", "ellipsoid_heights", "converted", "not_converted")
TWO_KINDS = "two kinds of height"                           # then the operation at each point tells whether it is converted
INSTEAD, APART = "instead", "apart"                         # what the pair without heights is to such a pair: its x and y can be taken instead, or lie too far from here
# How PROJ names a step that takes two datums as one, for the position and for the height. pyproj's own flag does not tell which of the two it is
BALLPARK_POSITION, BALLPARK_HEIGHT = ("Ballpark geographic offset", "Ballpark geocentric translation"), "ballpark vertical transformation"
UNDETERMINED, MIXED = "undetermined", "mixed"
WITH_GRID, WITHOUT_GRID = "computed with the grid", "computed without a grid"
WITHIN, BEYOND, NOT_SHOWN = "within", "beyond", "not shown"

MOST_POINTS = 1000        # above this number a sample is asked, spread over the area
NEAR = 0.001              # degrees, about 100 m: how far the small box reaches beyond the points
LONGEST = 100             # characters of the name of an area of use in a message; of a scope, three times as many
ALLOWANCE_M = 0.00005     # what rounding and PROJ's inverse can add to a difference: measured, see "How many metres" in docs/USE.md
FAR_M = 10000.0           # a result that turns back to a place farther than this from the point is not used
YEARS = (1900.0, 2100.0)  # between these an epoch has to lie
TRY, EARLIER = 2025.0, 10.0      # the date to find out with whether one counts, where none was given; and how many years before a date a second one lies, which can be the reference date itself
SAME_M = 0.001            # two results closer than this are in the same place, and two heights the same: PROJ's rounding is far below it
# Some grid files are a box with nothing in it outside the country: nodes that say zero, which PROJ takes for a shift of zero.
NO_SHIFT = 1e-12          # degrees: where the shift is less than this in longitude and latitude, the file has no value; a real shift passes through zero too, and is then larger
STEEPEST = 0.015          # where the shift changes by more than this part of the distance, its values run out: in 87 files no cell of values is steeper than 0.0095
SIDE = 1e-5               # degrees, about a metre: how far to either side of the point that is looked at

# Systems that are closely related, reviewed by hand. An entry holds for the geographic system `asked` and for every
# projected system based on it. The ground of an entry is an operation that EPSG itself registers between the two, and
# the figure EPSG states for how closely they coincide. The verdicts allow for more than that: `position_m`, by how much a
# position can differ between the two systems, and `distance_rate`, by which part of it a distance can. Both come from the
# operations EPSG registers between their realisations, by way of the ITRFs: every chain of them, for every year from 1989
# to 2030 and pairs of points all over Europe, 1.225 m (in 2030) and 0.078 mm per km at most.
RELATED = (
    dict(asked="EPSG:4326", asked_name="WGS 84", related="EPSG:4258", related_name="ETRS89",
         ground="EPSG:1149", ground_name="ETRS89 to WGS 84 (1)", coincide_m=1.0, position_m=1.3, distance_rate=1.0e-7),
)

# Every sentence check can say. A test reads them all.
TEXTS = {
    "uses": "PROJ uses {op}, {stated}.",
    "uses_registered": "PROJ uses {op}, an operation {authority} registers from {a} to {b}, {stated}.",
    "uses_grid": "PROJ uses {op}, {stated}, with {files}.",
    "uses_ballpark": "PROJ uses a ballpark operation here, {op}: it treats the two datums as one and has no stated accuracy.",
    "outside_too": "Its area of use ({area}) does not hold {points}.",
    "outside_too_named": "The area of use of {op} ({area}) does not hold {points}.",
    # no advice
    "no_datum_change": "PROJ applies no datum transformation between these two systems, only what changes the projection, the units or the "
                       "order of the axes; so no grid plays a part.",
    "none_better": "For this place it lists no operation with a grid that is stated better.",
    "none_known": "For this place it lists no operation with a grid between these two systems.",
    "gap": "{alt}, {alt_stated}, is registered for this place and {files} is at hand, but {lack}.",
    "gap_related_to": "A grid operation, {alt}, {alt_stated}, leads to {related_name} ({related}), and {files} is at hand, but {lack}.",
    "gap_related_from": "A grid operation, {alt}, {alt_stated}, starts from {related_name} ({related}), and {files} is at hand, but {lack}.",
    "lacks_all": "the file has no value here",
    "lacks_part": "the values of the file end here",
    "lacks_date": "there is no value here for this date",
    "reads_itself": "PROJ's network is on, and PROJ reads the parts of the file it needs by itself.",
    # install_grid
    "better_needs": "For this place it also lists {alt}, {alt_stated}{for_area}; that one needs {files}, not installed here.",
    # PROJ remembers in a running session that a file was not there, so a new one is seen from the next start of Python on
    "fetch": "To fetch it from {urls}, run {commands} and start Python again; or switch on PROJ's network (PROJ_NETWORK=ON), and PROJ reads "
             "the parts it needs by itself.",
    "fetch_network_on": "To fetch it from {urls}, run {commands} and start Python again; PROJ's network is on, and gave PROJ no values of it here.",
    "fetches_more": "That file refers to others, and this command fetches them as well.",
    "once_there": "Run check again once it is there: a file can be without a value in part of its area.",       # behind every sentence that says to fetch a file
    "no_address": "PROJ gives no address for {files}: it has to come from the authority that issues it.",
    "other_address": "It is at {urls}, outside the collection `pyproj sync` fetches from.",
    "not_by_default": "Installing it does not by itself change the operation PROJ takes by default{so}.",
    "so_run_again": ": run check again afterwards",          # where the message has not said it yet
    # name_the_operation, avoid_ballpark
    "better_is_here": "For this place it also lists {alt}, {alt_stated}{for_area}, and {files} is at hand.",
    "way": "{way} gives it at {points}.",
    "way_gives": "{way} gives {gives}, {gives_stated}, at {points}{with_grid}.",
    "two_steps_give": "Two steps give {gives}, {gives_stated}, at {points}{with_grid}: {way}, then {way2}.",
    "with_grid": ", with {files}",
    "no_way": "check found no other way in this version of PROJ.",
    "grid_is_the_way": "PROJ lists {alt}, {alt_stated}{for_area}, among the operations it takes by default; that one needs {files}, not installed here{fetch}.",
    "without_it": "Without that file check found no other way in this version of PROJ.",
    "missing_as_well": "A grid is missing as well: {files}, for {alt}, {alt_stated}; {how}.",
    "how_to_fetch": "{commands} fetches it (start Python again after that)",
    "how_without_address": "PROJ gives no address for it",
    "how_elsewhere": "it is at {urls}, outside the collection `pyproj sync` fetches from",
    "and_not_by_default": ", and installing it does not change the operation PROJ takes by default",
    # choose_by_scope
    "scopes": "PROJ uses {op}, {stated}, for this scope: \"{scope}\" {alt}, {alt_stated}, uses a grid, for this scope: \"{alt_scope}\" "
              "Which of the two applies depends on where the coordinates come from.",
    "one_scope": "PROJ uses {op}, {stated}. {alt}, {alt_stated}, uses a grid. Both have the same scope: \"{scope}\" Neither "
                 "the scope nor the stated accuracy tells which of the two fits your coordinates.",
    "no_scope": "not stated.",
    "its_file": "The file of {alt}, {files}, is not installed here; {how}.",
    # use_related_system
    "related_none_to": "For this place EPSG registers no operation with a grid to {asked}{based}.",
    "related_none_from": "For this place EPSG registers no operation with a grid from {asked}{based}.",
    "based_on": ", on which {system} is based",
    "a_projected_system": "the projected system asked for",
    "related_to": "A grid operation, {alt}, leads to {related_name} ({related}), {alt_stated}.",
    "related_from": "A grid operation, {alt}, starts from {related_name} ({related}), {alt_stated}.",
    "related_ground": "{asked} and {related_name} are two systems; EPSG states that they coincide to within {coincide:g} m.",
    "related_use_to": "To use the grid, transform to {related}.",
    "related_use_from": "To use the grid, transform from {related}.",
    "related_use_to_projected": "To use the grid, transform to {related}, or to a projected system based on it.",
    "related_use_from_projected": "To use the grid, transform from {related}, or from a projected system based on it.",
    # check_points
    "outside": "Its area of use ({area}) does not hold {points}: {first}.",
    "outside_no_change": "The area of use PROJ gives for {op} ({area}) does not hold {points}: {first}.",
    "outside_look": "The coordinates or the system may not be what you think: look at the order of x and y, the units, and the code of the system.",
    # added where a ballpark operation has no other way, or PROJ gives no coordinates, and the source system itself is not made for the place
    "outside_source": "{which} outside the area of use of {system}{area}: {first}.",
    # check_points, because the grid in use has no value there
    "no_value": "The file{file} has no value at {points}: PROJ takes that for a shift of zero, and left longitude and latitude as they were.",
    "part_value": "The values of the file{file} end at {points}: PROJ mixes them with a shift of zero, and part of the shift is missing.",
    "elsewhere_one": "This point probably lies outside the country the grid is for{of_area}.",
    "elsewhere_many": "These points probably lie outside the country the grid is for{of_area}.",
    "without_this_grid": "For this place PROJ also lists {alt}, {alt_stated}, which does without this grid.",
    "nothing_without_it": "PROJ lists no operation for this place that does without this grid.",
    # undetermined, and the sample
    "no_points": "no points were given",
    "not_finite": "a coordinate is not finite",
    "unknown_system": "pyproj does not know the system {system}",
    "height_alone": "{system} is a height system alone, and check needs the place as well: give it together with a horizontal system, as in EPSG:31370+5710",
    "geocentric": "{system} is a geocentric system, with three coordinates to a point, and check takes x and y, with a height or without",
    "no_transformer": "pyproj makes no Transformer between these two systems{why}",
    "not_asked": "check does not ask PROJ for its list of operations here: for a system based on NTF (Paris), with EGM2008 height on one side and another height system "
                 "on the other, PROJ was seen on a Mac to end the whole process over that list. Ask with EPSG:4275 (NTF) in place of that system: the same datum, counted from Greenwich",
    "no_coordinates": "PROJ gives no coordinates at {points}{why}",
    "why_network": ": its network is on, and it got no answer from the server that holds the grids",
    "why_only_best": ": with the settings here (only_best) it takes only the best operation it knows, and that one needs {files}, not installed here",
    "why_no_height": ": the operation it takes reads a height from a grid file that has no value there. From {a} to {b}, without heights, it gives the position",
    "why_no_operation": ": it finds no operation for these heights there. From {a} to {b}, without heights, it gives the position",
    "no_place": "the longitude and latitude of {points} cannot be worked out",
    "no_way_back": "PROJ has no way back from the coordinates of {system} to longitude and latitude",
    "not_described": "pyproj does not describe the operation it used at {points}",
    "sample": "{asked:,} of the {given:,} points were asked, spread over the area; the result says nothing about the others, and has no number for them.",
    # the date the coordinates hold for: it counts, and none was given
    "needs_date": "The result depends on the date the coordinates{of} hold for, as a rule {rule}, and none was given.",
    "rule_moving": "the date of the measurement",
    "rule_still": "the one that comes with them, such as 2010.0 for NAD83(2011)",
    "without_reference": "Without {one} pyproj takes the reference date of the operation, {dates}, and gives no warning{makes}.",
    "without_references": "Without {one} pyproj takes the reference dates of its steps, {dates}, and gives no warning{makes}.",
    "without_another": "Without {one} pyproj takes another operation, {op}, and gives no warning{makes}.",
    "without_nothing": "Without {one} pyproj gives no coordinates here.",
    "as_an_example": "; for {year}, as an example, that makes {number} at {points}",
    "ask_with_epoch": "Ask again {with_the_date}.",
    "with_the_date": "with that date as a year with decimals, as in epoch=2026.99",
    "route_needs_date": "{route} depends on the date the coordinates{of} hold for, as a rule {rule}, and none was given: ask again {with_the_date}.",
    "rates_between": "PROJ lists neither system as one in which coordinates move with the ground, but it applies yearly rates between them.",
    "the_way_above": "The way above",
    "the_pair_without_heights": "The pair without heights",
    "the_missing_one": "The operation with the missing {grids}",
    "none_needs_date": "No number without the date the coordinates hold for: one of the two routes depends on it. Ask again with epoch.",
    # it counts, and was given
    "holds_for": "The result holds for {epoch}: give pyproj the same date, as in {example}.",
    "route_holds_for": "{route} holds for {epoch}: give pyproj the same date there{both}, as in {example}.",
    "both_steps": ", in both steps",
    "that_makes": "; that makes {number} at {points}",
    "route_too": "{route} needs the same date{both}; without it its result lies {number} away at {points}.",
    "route_too_unmeasured": "{route} needs the same date{both}.",
    "and_in_the_height": ", and {number} in the height",
    "low_to_high": "{low} to {high}",
    # it plays no part
    "date_no_part": "The date, {epoch}, plays no part here.",
    "date_no_part_but": "The date, {epoch}, plays no part in what pyproj gives here, but it does in {alt}.",
    "movement_left_out": "Coordinates in {moving} move with the ground and those in {still} do not, so that movement is not in the result.",
    "all_of_wgs_84": "EPSG:4326 stands for all realisations of WGS 84 together; coordinates in an ITRF are asked with that system, for example EPSG:9990 for ITRF2020.",
    # heights: what stands before the answer for the position, where only the two horizontal parts are looked at
    "no_heights": "{which} no heights, so PROJ hands a height on as it came.",
    "no_heights_changed": "{which} no heights, so a height is not converted; the operation for the position changes it on the way: 100 comes back as {got}.",
    "one_has": "{system} has",
    "both_have": "{system} and {other} have",
    "ask_again": "To have it converted, ask again from {a} to {b}. Any height system can be written after a horizontal one, as in EPSG:2056+5728.",
    "position_only": "What follows, the stated accuracy too, is about the position only.",
    "above_an_ellipsoid": "{system} (heights above the ellipsoid)",
    "with_a_height_system": "{system} with a height system",
    "same_heights": "Both systems have the same heights ({zero}){becomes}.",
    "ellipsoid_heights": "Both systems count heights from an ellipsoid, and check looks no further at them.",
    # what becomes of a height of 100
    "nothing_to_convert": ", so there is nothing to convert",
    "in_another_unit": ", in another {what}: {given} comes back as {got}",
    "same_but_changed": ", and still the operation for the position changes them on the way: {given} comes back as {got}",
    "as_it_came": ": it hands it on as it came",
    "only_the_unit": ", apart from {the_what}: {given} comes back as {got}",
    "not_even_the_unit": ", and not even {the_what}: {given} comes back as {got}",
    "changed_on_the_way": ", and the operation for the position changes it on the way: {given} comes back as {got}",
    # two different kinds of height
    "converted": "PROJ converts the height, from {a} to {b}: it changes by {change}.",
    "not_converted": "PROJ does not convert the height from {a} to {b} here{becomes}.",
    "the_ellipsoid": "the ellipsoid of {system}",
    "a_height_above": "a height above {ellipsoid}",
    "the_source": "the source system",
    "the_target": "the target system",
    "converts_needs": "For this place it also lists {alt}, {alt_stated}{for_area}, which converts it; that one needs {files}, not installed here.",
    "converts_is_here": "For this place it also lists {alt}, {alt_stated}{for_area}, which converts it, {with_files_here}.",
    "with_files_here": "with {files} at hand",
    "without_a_file": "without a file",
    "none_converts": "For this place it lists no operation that converts it.",
    "gap_converts": "{alt}, {alt_stated}, would convert it, with {files} at hand, but {lack}.",
    "do_not_use": "Do not use this height as {height}.",
    "nothing_converts": "PROJ lists no operation for this place that converts the height.",
    "nothing_converts_without_it": "PROJ lists no operation for this place that converts the height without this grid.",
    "none_better_to_fetch": "For this place it lists no better operation whose files PROJ gives an address for.",
    # the position of such a pair, against the same pair without heights
    "position_ballpark": "For the position this is a ballpark operation: it treats two datums as one.",
    "take_x_and_y": "Take x and y from {a} to {b}{height_too}.",
    "height_too": ", and only the height from this pair",
    "then_ballpark": "The operation that converts it has a ballpark step for the position: it treats two datums as one.",
    "then_take_x_and_y": "Once it is in use, take x and y from {a} to {b}, and only the height from this pair.",
    "beside_ballpark": "From {a} to {b}, without heights, PROJ has a ballpark operation here as well.",
    "beside_outside": "From {a} to {b}, without heights, PROJ uses {beside}, and its area of use ({beside_area}) does not hold {points}: {first}.",
    "beside_nothing": "From {a} to {b}, without heights, PROJ gives no coordinates here.",
    "two_places": "From {a} to {b}, without heights, PROJ uses {beside}, {beside_stated}. The two positions lie farther apart than both figures together, and check cannot "
                  "tell which of them holds here.",
    # the metres: how far apart
    "apart": "The results of the operation in use and of {other}{with_files} lie {apart}.",
    "apart_way": "The results of the operation in use and of the way above lie {apart}.",
    "apart_positions": "The positions by the operation in use and by {other}{with_files} lie {apart}.",
    "apart_beside": "The positions by this pair and by the pair without heights lie {apart}.",
    "apart_related_to": "Two routes are compared, with the two systems taken as equal, as {ground} does at a stated accuracy of {coincide:g} m: to {asked} with "
                        "{op}, and to {related_name} with {other}{and_files}. Their results lie {apart}. That is not the distance to a true {asked} position.",
    "apart_related_from": "Two routes are compared, with the two systems taken as equal, as {ground} does at a stated accuracy of {coincide:g} m: from {asked} with "
                          "{op}, and from {related_name} with {other}{and_files}. Their results lie {apart}. That is not the distance to a true {asked} position.",
    "at_all": "{number} apart at {points}",
    "at_two": "{number} apart at the first point and {second} at the second",
    "at_many": "{low} to {high} apart at {points}, in the median {median}",
    "with_files": ", with {files},",
    "and_files": " and {files}",
    "some_points": "{k:,} of these {n:,} points",
    "one_distance": "The distance between the two points is {number} {longer} by the operation in use.",
    "same_distance": "The distance between the two points is the same by both, to {allowance}.",
    "many_distances": "From one point to the next the distances differ by up to {number}.",
    "longer": "longer",
    "shorter": "shorter",
    # the verdicts
    "verdicts": "For the tolerance of {tolerance}: position {position}; distance {distance}.",
    "within": "within{all_of}",
    "beyond": "beyond{some_of}",
    "not shown": "not shown, because {why}",
    "all_points": ", at every point asked",
    "all_pairs": ", for every pair of neighbours",
    "some_points_beyond": ", at {k:,} of the {n:,} points asked",
    "some_pairs_beyond": ", for {k:,} of the {n:,} pairs of neighbours",
    "why_one_point": "it takes two neighbouring points of one group",
    "why_too_many": "there are no distances for more than {most:,} points",
    "why_missing": "a number is missing",
    "why_close": "a difference is closer to it than the allowance",
    "why_close_related": "a difference is closer to it than the two systems can differ",
    "why_close_way": "a difference is closer to it than {accuracy:g} m, at which {route} is itself stated",
    "why_way_not_stated": "{route} has no stated accuracy itself",
    "way_above": "the way above",
    "other_route": "the other route",
    "related_allows": "The verdicts allow for how much the two systems can differ: up to {position:g} m in a position, and {rate:g} mm per km in a distance.",
    "ground": "This says how far two routes lie apart, and not whether coordinates are right on the ground.",
    "no_verdict": "position and distance not shown, because there is no number in metres here",
    # the tolerance in a group without a number in metres: what is stated is set against it. In the message; and in short, for the last line in words
    "for_tolerance": "For the tolerance of {tolerance}: {said}.",
    "exact": "a change of projection alone is exact by definition, apart from rounding",
    "exact_short": "a change of projection alone, exact apart from rounding",
    "not_stated": "the operation in use has no stated accuracy to set against it",
    "not_stated_short": "the operation in use has no stated accuracy",
    "stated_elsewhere": "the stated accuracy does not hold at {points}",
    "stated_elsewhere_short": "the stated accuracy does not hold there",
    "stated": "the operation in use is stated at {accuracy:g} m, which is {size}",
    "stated_short": "the operation in use is stated at {accuracy:g} m, {size}",
    "stated_with_grid": "the one with the missing {grids} is stated at {accuracy:g} m, which is {size}",
    "stated_with_grid_short": "the one with the missing {grids} at {accuracy:g} m, {size}",
    "estimate": "a stated accuracy is an estimate, not a bound",
    "estimate_short": "an estimate, not a bound",
    "way_stated": "the way above is stated at {accuracy:g} m, which is {size}; that is an estimate, not a bound",
    "way_stated_short": "the way above is stated at {accuracy:g} m, {size}; an estimate, not a bound",
    "way_not_stated": "the way above has no stated accuracy to set against the tolerance",
    "way_not_stated_short": "the way above has no stated accuracy",
    "see_groups": "see what each group says of it",
    # why there is no number
    "none_no_datum_change": "PROJ applies no datum transformation between these two systems, so there is no other route to compare with.",
    "none_grid_used": "The operation in use already uses the grid, so there is nothing to compare it with.",
    "none_not_at_hand": "No number without {files}: {how}.",
    "none_known": "For this place PROJ lists no operation with a grid to compare with.",
    "none_beside_ballpark": "The pair without heights has a ballpark operation here as well, so there is no other position to compare with.",
    "none_beside_outside": "The pair without heights has an operation whose area of use does not hold this point, so there is no other position to compare with.",
    "none_beside_nothing": "The pair without heights gives no coordinates here, so there is no other position to compare with.",
    "none_no_value": "{files} gives no value here.",
    "none_part_value": "{files} gives no whole value here, because its values end at this place.",
    "none_inverse": "PROJ's way from the coordinates of the target system to longitude and latitude and back does not keep to {allowance} here.",
    "none_no_inverse": "PROJ has no way back from the coordinates of the target system to longitude and latitude.",
    "none_not_asked": "This point was not asked: check asks at most {most:,} points.",
    "how_fetch_or_network": "fetch it with {commands}, or switch on PROJ's network (PROJ_NETWORK=ON)",
    "how_fetch_network_on": "PROJ's network is on, and gave PROJ no values of it here; {commands} fetches it",
    "none_too_many": "No distances for more than {most:,} points: the points asked are then not neighbours. Ask at most {most:,}.",
    "none_other_group": "The two points are in different groups: the operations compared are not the same at both.",
    "none_at_one": "There is no number at one of the two points, or at both.",
}
# The same words where a sentence is about more than one file. A test reads them all.
FOR_MORE_FILES = (("etch it ", "etch them "), ("fetches it", "fetch them"), ("values of it ", "values of them "), ("once it is there", "once they are there"), ("nstalling it ", "nstalling them "),
                  ("A grid is missing", "Grids are missing"), ("It is at ", "They are at "), ("it is at ", "they are at "), ("{files} is at hand", "{files} are at hand"),
                  ("The file of {alt}, {files}, is not", "The files of {alt}, {files}, are not"), ("the parts of the file ", "the parts of the files "), ("Without that file ", "Without those files "),
                  ("the file has no value", "one of the files has no value"), ("the values of the file end", "the values of one of the files end"), ("{files} gives no", "one of {files} gives no"),
                  ("PROJ gives no address for it", "PROJ does not give an address for each of them"), ("it has to come from the authority that issues it", "they have to come from the authority that issues them"))


# ----------------------------------------------------------------------------------------------- the result
@dataclass(frozen=True)
class GridFile:
    """A grid file an operation needs. `installed` says whether the file is on this machine, where PROJ looks for
    it. `url` is the address PROJ gives for it, None if it gives none. `read_by_proj` is True where the file is not
    on this machine and PROJ, with its network switched on, reads the parts it needs from that address itself."""
    name: str
    installed: bool
    url: str | None
    read_by_proj: bool = False


@dataclass(frozen=True)
class CheckOperation:
    """An operation between two systems, as pyproj describes it. `codes` are the authority codes of its transformation
    steps: a step without a code, such as a ballpark one, has none. `accuracy_m` is the stated accuracy, None if
    unknown; for several steps their sum, or EPSG's own figure for a chain that EPSG registers. `source_crs` and
    `target_crs` are None, except where the operation is between another pair than the one asked for: then the other
    system is named."""
    name: str
    codes: tuple
    accuracy_m: float | None
    scope: str | None
    area: str | None
    uses_grid: bool
    grids: tuple
    source_crs: str | None = None
    target_crs: str | None = None


@dataclass(frozen=True)
class GridRead:
    """A grid file behind a number in metres. `sha256` is the hash of the file on this machine. Where PROJ read the grid
    over its network, the whole file is not on this machine: `sha256` is None, and `url` is the address it was read from."""
    name: str
    sha256: str | None
    url: str | None = None


@dataclass(frozen=True)
class RelativeTo:
    """The route the operation in use was compared with: the operation, its stated accuracy (None if unknown), and the
    grid files it read, none of them where it uses no grid."""
    operation: str
    accuracy_m: float | None
    grids: tuple


@dataclass(frozen=True)
class CheckGroup:
    """The points that get the same operation and the same diagnosis.

    `points` are their indices. `status` is one of STATUSES, or "undetermined". `ballpark`, `outside_area` and
    `no_grid_value` are flags beside it: the operation is a ballpark one; its area of use does not hold the points
    (False where PROJ gives no area); its grid file has no value at the points, or no whole one, although they lie in
    the box PROJ has for it. `operation` is the one in use, `alternative` the one the status points at, None if there
    is none; with `no_grid_value` it is one that does without that grid. `advice` is a code, `message` says it in
    words. Where the status is "undetermined", the advice is "check_points" if the points themselves are the reason,
    "ask_with_epoch" if the result depends on the date the coordinates hold for and none was given, and "none" if the systems or PROJ are. Where the advice is a way to another operation, `way` is that way as Python, one
    Transformer or two to apply in turn, and `way_gives` the operation it gave when check ran it at these points.

    Behind the numbers in metres of these points: `kind`, "computed with the grid" or "computed without a grid", None
    where there are none; `relative_to`, the route the operation in use was compared with; `allowance_m`, what rounding
    and PROJ's inverse can add to a number. With a tolerance: `position_verdict` for these points, `distance_verdict`
    for the pairs of neighbours among them.

    `height` says what becomes of the height, one of HEIGHTS: "no_heights", a system has none and PROJ hands a height on;
    "same_heights", both have the same height system; "ellipsoid_heights", both count from an ellipsoid; and for two different
    kinds of height "converted" or "not_converted". For the last two the operations are those of the pair itself, stated for
    position and height together; for the others they are about the position only. None where neither system has heights and
    the points have two numbers, and where the status is "undetermined"."""
    points: tuple
    status: str
    ballpark: bool
    outside_area: bool
    no_grid_value: bool
    operation: CheckOperation | None
    alternative: CheckOperation | None
    advice: str
    message: str
    way: tuple | None = None
    way_gives: CheckOperation | None = None
    kind: str | None = None
    relative_to: RelativeTo | None = None
    allowance_m: float | None = None
    position_verdict: str | None = None
    distance_verdict: str | None = None
    height: str | None = None


@dataclass(frozen=True)
class CheckResult:
    """The answer of check: a list of groups, and what it was asked with. `status` is the status all groups have,
    or "mixed". `reason` says why, where it is "undetermined". `note` says so where only a sample was asked.

    The metres have one entry per point given. `position_difference_m`: how far apart the operation in use and the other
    route put the point. `distance_difference_m`, one entry less: the distance from the point to the next one by the
    operation in use, minus the same by the other route; negative means shorter by the operation in use. Both are
    geodesic, on the ellipsoid of the target system. None where there is no number; `position_reason` and
    `distance_reason` then say why, at the same place. What a number is relative to stands on the group of its point.

    With a tolerance in metres there are two verdicts for the points asked. "within": every difference, with the allowance
    added, is at most the tolerance. "beyond": at least one, with the allowance taken off, is larger. "not shown":
    everything else, and wherever a number is missing. Where a related system stands in, both verdicts allow for how
    much the two systems can differ as well; where the other route has a step without a grid, the verdict on the position allows for
    the accuracy it is stated at. A verdict says how far two routes lie apart, and not whether coordinates are
    right on the ground. Where a group has no number at all, its message sets the stated accuracy of the operation against the
    tolerance instead: an estimate, so the verdict stays "not shown".

    `height_change_m` has one entry per point where heights are in play: where PROJ converts the height, what comes out minus
    what went in, in metres, up positive; None at every other point. It is None as a whole where neither system has heights and the points
    have two numbers. The tolerance is about the position and the distance, and not about the height.

    `epoch` is the date check was asked with, a year with decimals; None if there was none."""
    status: str
    groups: tuple
    source_crs: str
    target_crs: str
    proj_version: str
    pyproj_version: str
    epsg_version: str
    network_on: bool
    points_given: int
    points_asked: int
    reason: str | None = None
    note: str | None = None
    position_difference_m: tuple = ()
    position_reason: tuple = ()
    distance_difference_m: tuple = ()
    distance_reason: tuple = ()
    tolerance_m: float | None = None
    position_verdict: str | None = None
    distance_verdict: str | None = None
    height_change_m: tuple | None = None
    epoch: float | None = None

    def as_dict(self, most_points=None, longest=None) -> dict:
        """The result as plain data. With `most_points`, a longer list of indices, of metres or of reasons is cut to its
        first ones; `points_given` and `points_in_group` still give the numbers. With `longest`, a longer scope or name of
        an area is cut to about that many characters, and ends in " ..."."""
        lists = {k: getattr(self, k)[:most_points] for k in ("position_difference_m", "position_reason", "distance_difference_m", "distance_reason", "height_change_m")
                 if getattr(self, k) is not None}
        d = {**asdict(replace(self, **dict.fromkeys(lists, ()))), **{k: list(v) for k, v in lists.items()}}
        for g, group in zip(d["groups"], self.groups):
            g["points_in_group"] = len(group.points)
            g["points"] = list(g["points"][:most_points])
            for op in (g["operation"], g["alternative"], g["way_gives"]):
                if op and longest is not None:
                    op.update({k: op[k] and _short(op[k], longest) for k in ("scope", "area")})
        return d

    def __str__(self):
        """The result in words, as the command line prints it."""
        lines = []
        for g in self.groups:
            flags = [w for w, on in (("a ballpark operation", g.ballpark), ("outside its area of use", g.outside_area), ("no value in its grid", g.no_grid_value)) if on]
            some = ", ".join(map(str, g.points[:10])) + (f", ... ({len(g.points)} points)" if len(g.points) > 10 else "")
            lines += [("" if self.points_given == 1 else f"point{'s' if len(g.points) > 1 else ''} {some}: ") + g.status
                      + (f" ({', '.join(flags)})" if flags else "") + ("" if g.advice == "none" else f"; advice: {g.advice}")]
            if g.height:
                lines += [f"  {'height':<12} {g.height}" + (f", {_change([self.height_change_m[i] for i in g.points])}" if g.height == CONVERTED else "")]
            lines += [f"  {what:<12} {_line(op)}" for what, op in (("in use", g.operation), ("alternative", g.alternative)) if op]
            if g.kind:
                numbers = np.array([v for v in (self.position_difference_m[i] for i in g.points) if v is not None])
                lines += [f"  {'difference':<12} {_span(numbers)}; {g.kind}; allowance {_m(g.allowance_m)}", f"  {'relative to':<12} {_against(g.relative_to)}"]
            elif g.operation:
                lines += [f"  {'difference':<12} none: {self.position_reason[g.points[0]]}"]
            lines += [f"  {g.message}", ""]
        if not self.groups:
            lines += [f"{self.status}: {self.reason}", ""]
        lines += self._from_point_to_point()
        if self.tolerance_m is not None and self.groups:
            lines += [f"tolerance {self.tolerance_m:g} m, for the {'point' if self.points_asked == 1 else f'{self.points_asked:,} points'} asked: {self._for_the_tolerance()}", ""]
        return "\n".join(lines + ([self.note] if self.note else []) + [
            f"{self.source_crs} to {self.target_crs}; PROJ {self.proj_version}, pyproj {self.pyproj_version}, EPSG {self.epsg_version}, PROJ's network {'on' if self.network_on else 'off'}"])

    def _for_the_tolerance(self) -> str:
        """The verdicts; for a group without a number in metres, what its message says instead; and where that is not the same for every
        group, that each says its own."""
        verdicts = lambda r: f"position {r.position_verdict}, distance {r.distance_verdict}"
        said = {"; ".join([verdicts(g)] if g.status == UNDETERMINED else ([verdicts(g)] if g.kind else _stated_against(g, self.tolerance_m, "_short"))
                          + _way_against(g, self.tolerance_m, "_short")) for g in self.groups}
        if len(said) == 1 and all(verdicts(g) == verdicts(self) for g in self.groups):
            return said.pop()
        shown = {self.position_verdict, self.distance_verdict} != {NOT_SHOWN}
        return "; ".join([verdicts(self)] * shown + [TEXTS["see_groups"]])

    def _from_point_to_point(self) -> list:
        """The differences of the distances: each of them for a few points, for many what they span."""
        d = self.distance_difference_m
        if not any(v is not None for v in d):
            return [f"distances from point to point: none. {self.distance_reason[0]}", ""] if d and any(g.kind for g in self.groups) else []
        signed = lambda v: ("+" if v > 0 else "-" if v < 0 else "") + _m(v)
        if len(d) <= 6:
            return ["distances, the operation in use minus the other route:"] + [
                f"  point {i} to {i + 1}: " + (signed(v) if v is not None else f"none. {why}") for i, (v, why) in enumerate(zip(d, self.distance_reason))] + [""]
        shown = [v for v in d if v is not None]
        return [f"distances, the operation in use minus the other route, from each point to the next: {signed(min(shown))} to {signed(max(shown))}"
                + ("" if len(shown) == len(d) else f"; {len(d) - len(shown):,} of {len(d):,} have no number"), ""]


def _against(r: RelativeTo) -> str:
    """The other route on one line."""
    files = "".join(f"; {g.name}, " + (f"SHA-256 {g.sha256}" if g.sha256 else f"read from {g.url}") for g in r.grids)
    return f"{r.operation}, " + ("no stated accuracy" if r.accuracy_m is None else f"stated {r.accuracy_m:g} m") + files


def _line(op: CheckOperation) -> str:
    """An operation on one line."""
    other = "".join(f", {side} {crs}" for side, crs in (("from", op.source_crs), ("to", op.target_crs)) if crs)
    files = "".join(f"; {g.name}, {'installed' if g.installed else 'read over the network' if g.read_by_proj else 'not installed'}" for g in op.grids)
    return (f"{op.name}{'  [' + ', '.join(op.codes) + ']' if op.codes else ''}{other}, "
            + ("no stated accuracy" if op.accuracy_m is None else f"stated {op.accuracy_m:g} m") + files)


# ------------------------------------------------------------------------------- reading an operation from pyproj
class _Op:
    """An operation as pyproj describes it: a Transformer, or a CoordinateOperation of a TransformerGroup."""

    def __init__(self, o):
        from pyproj.crs import CoordinateOperation
        steps = tuple(o.operations or ())
        if not steps:
            steps = (o if isinstance(o, CoordinateOperation) else CoordinateOperation.from_json(o.to_json()),)
        real = [s for s in steps if _changes_datum(s)]
        named = real or [s for s in steps if s.method_code not in ("9843", "9844")] or list(steps)      # not the axis-order steps
        self.names = tuple(s.name for s in named)
        ids = [_identifier(s) for s in real]
        self.codes = tuple(f"{a}:{c}" for a, c, _ in ids if a)
        self.authority = ids[0][0] if len(ids) == 1 else None
        self.inverse = ids[0][2] if len(ids) == 1 else False
        self.key = tuple((f"{a}:{c}" if a else s.name, inv) for s, (a, c, inv) in zip(real, ids))
        # of the whole operation: PROJ adds up the steps, or takes EPSG's own figure for a chain that EPSG registers
        self.accuracy = round(float(o.accuracy), 6) if o.accuracy is not None and o.accuracy >= 0 else None
        # pyproj's flag is set for a height that is handed on as well, so the name decides: `ballpark` is about the position, `hands_on` about the height
        self.ballpark = any(any(b in s.name for b in BALLPARK_POSITION) or (s.has_ballpark_transformation and BALLPARK_HEIGHT not in s.name) for s in steps)
        self.hands_on = any(BALLPARK_HEIGHT in s.name for s in steps)
        scopes = [(s.name, (s.scope or "").strip()) for s in real]
        self.scope = scopes[0][1] or None if len(scopes) == 1 else " ".join(f"{n}: {t}" for n, t in scopes if t) or None
        area = o.area_of_use
        self.area = area.name if area else None
        self.box = tuple(area.bounds) if area else None
        files, self.elsewhere, self.paths = {}, False, {}
        grids = [g for s in steps for g in s.grids]
        if not grids and re.search(r"\b(grids|file)=", getattr(o, "definition", None) or ""):   # "... using ...", for two heights: no steps, and the files in its definition only
            grids = CoordinateOperation.from_string(o.definition).grids
        for g in grids:
            if g.short_name.lstrip("@") != "null":
                self.elsewhere |= not g.open_license               # an address, but outside the collection pyproj sync fetches from
                # the path of the file; empty where it is not on this machine, and before PROJ 9.5 an address where PROJ reads it from there
                here = g.full_name not in ("", "undefined") and "://" not in g.full_name
                files[g.short_name] = GridFile(g.short_name, here, g.url if g.url not in ("", "undefined") else None, bool(g.available) and not here)
                if here:
                    self.paths[g.short_name] = g.full_name
        self.grids = tuple(files.values())
        # every step that takes longitude and latitude through grid files: the steps before it, the step, and the files, in PROJ's own words.
        # A step with omit_fwd is one for the way back only: PROJ writes some where it reads a geoid file at a shifted place
        text = re.split(r"\s+step\s+", (getattr(o, "definition", None) or "").strip())[1:]
        steps = [(tuple(text[:k]), step, re.search(r"\bgrids=(\S+)", step)) for k, step in enumerate(text)
                 if re.search(r"\bproj=h?gridshift\b", step) and not re.search(r"\bomit_fwd\b", step)]
        named = [(before, step, [n for n in (n.lstrip("@") for n in names[1].split(",")) if n != "null"]) for before, step, names in steps if names]
        self.grid_steps = tuple((before, step, " and ".join(names)) for before, step, names in named if names)
        self._as_proj = (lambda: o.definition) if getattr(o, "definition", None) else getattr(o, "to_proj4", str)        # one whose files are missing has no definition

    @functools.cached_property
    def dates(self) -> tuple:
        """The dates its yearly rates count from, as years. Without a date PROJ takes the operation at these."""
        return tuple(sorted({float(v) for v in re.findall(r"\bt_epoch=([\d.]+)", self._as_proj() or "")}))

    changes_datum = property(lambda self: bool(self.key))
    usable = property(lambda self: all(g.installed or g.read_by_proj for g in self.grids))
    missing = property(lambda self: tuple(g for g in self.grids if not (g.installed or g.read_by_proj)))
    without_address = property(lambda self: any(g.url is None for g in self.missing))

    def holds(self, lon, lat):
        return np.ones(np.shape(lon), dtype=bool) if self.box is None else _in_box(self.box, lon, lat)

    def public(self, source_crs=None, target_crs=None) -> CheckOperation:
        return CheckOperation(" + ".join(self.names), self.codes, self.accuracy, self.scope, self.area, bool(self.grids), self.grids, source_crs, target_crs)

    def without_network(self) -> "_Op":
        """The same operation where PROJ's network is on and gave no answer: its files are then not at hand."""
        other = object.__new__(_Op)
        other.__dict__.update(self.__dict__, grids=tuple(GridFile(g.name, g.installed, g.url) for g in self.grids))
        return other

    # in words
    def named(self) -> str:
        name = " + ".join(self.names).replace(", without ellipsoid height to vertical height correction", "")
        if re.search(r"\b(height|depth)\b", name):           # "DKMSL depth " is a name in EPSG, with that space at its end
            name = " ".join(name.split())
        return _named(name) if len(self.names) == 1 else name

    def stated(self) -> str:
        if self.accuracy is None:
            return "without a stated accuracy"
        return f"stated at {self.accuracy:g} m" + (" in total" if len(self.names) > 1 else "")


def _named(name) -> str:
    """The name of one operation in a sentence."""
    return "the inverse of " + name[len("Inverse of "):] if name.startswith("Inverse of ") and " + " not in name else name


def _changes_datum(step) -> bool:
    """Whether a step is a datum transformation. PROJ writes a step of that type between two systems on one datum
    as well, a null offset: no code, stated at 0 m, every parameter zero. That one is not."""
    if step.type_name == "Conversion":
        return False
    null = _identifier(step)[0] is None and not step.has_ballpark_transformation and step.accuracy == 0 and all(p.value == 0 for p in step.params)
    return not (null and step.type_name == "Transformation")


def _identifier(step):
    """Authority, code, and whether the step runs backwards. PROJ writes INVERSE(EPSG) for the last, and
    DERIVED_FROM(EPSG) where it applies the operation with a file of its own."""
    j = step.to_json_dict()
    i = j.get("id") or (j.get("ids") or [None])[0]
    if not i:
        return None, None, step.name.startswith("Inverse of ")
    authority = str(i["authority"])
    return re.sub(r"(INVERSE|DERIVED_FROM)\(|\)", "", authority), i["code"], "INVERSE(" in authority


def _better(a: _Op, b: _Op) -> bool:
    """A smaller stated accuracy; an unknown one is worse than any known one."""
    return a.accuracy is not None and (b.accuracy is None or a.accuracy < b.accuracy)


# ------------------------------------------------------------------------------------------- systems and points
def _system(value):
    from pyproj import CRS
    if isinstance(value, np.integer):
        value = int(value)
    if isinstance(value, str):
        value = int(value) if value.strip().isdigit() else value.strip()
    return CRS.from_user_input(value)


def _base(crs) -> tuple:
    """The geographic system a system is built on, itself if it is one; what its unit is in degrees; and where its prime
    meridian lies, in degrees from Greenwich."""
    geo = crs.geodetic_crs
    while geo is not None and geo.is_derived and geo.source_crs is not None:              # a rotated pole, for one
        geo = geo.source_crs
    if geo is None:
        return None, None, None
    pm = geo.prime_meridian
    return geo, math.degrees(geo.axis_info[0].unit_conversion_factor), math.degrees(pm.longitude * pm.unit_conversion_factor)


@functools.lru_cache(maxsize=256)
def _is_dynamic(name) -> bool:
    from pyproj.crs import Datum
    from pyproj.exceptions import CRSError
    try:
        return "DYNAMIC[" in Datum.from_name(name).to_wkt()
    except CRSError:                                         # a name PROJ does not know
        return False


def _moves(crs) -> bool:
    """Whether the coordinates of a system move with the ground: its datum, looked up by its name in PROJ's database, is a dynamic one. The text of the
    system itself does not always say so: a .prj, WKT1 and WKT2:2015 lose that word, and PROJ applies the yearly rates all the same."""
    datum = crs.geodetic_crs and crs.geodetic_crs.datum
    return datum is not None and _is_dynamic(datum.name)


def _datum_called(crs) -> str:
    """The system of the ground in a sentence: "ITRF2020", also for a projected system on it."""
    geo = crs.geodetic_crs
    return geo.name if geo.name not in ("unknown", "unnamed", "") or geo.datum is None else geo.datum.name


def _epoch(value) -> float | None:
    """The date the coordinates hold for: one, for all points."""
    if value is None:
        return None
    if isinstance(value, (Real, np.number)) and not isinstance(value, (bool, np.bool_)) and YEARS[0] <= value <= YEARS[1]:
        return float(value)
    raise ValueError(f"epoch must be one date for all points, as a year with decimals from {YEARS[0]:g} to {YEARS[1]:g}: 2026.99 for the end of December 2026")


def _label(value) -> str:
    """A system in words: its code where it was given by one, else its name."""
    s = str(getattr(value, "srs", value)).strip()
    if CODE.fullmatch(s) or s.isdigit():
        return f"EPSG:{s}" if s.isdigit() else s
    return str(getattr(value, "name", s))[:60]


CODE = re.compile(r"\w+:[\w.]+(\+(\w+:)?[\w.]+)?")             # EPSG:31370, and EPSG:31370+5710 for a horizontal and a height system


def _points(points) -> np.ndarray:
    """The points as rows of two numbers, or of three with a height."""
    none = ValueError("points must be one pair of coordinates, or a list of pairs: x first (easting or longitude), then y; with heights x, y and height, for every point")
    try:
        a = np.asarray(points, dtype=float)
    except ValueError as e:
        if "sequence" in str(e):                             # two numbers for one point and three for another: numpy speaks of "an array element with a sequence"
            raise none from None
        raise
    if a.size == 0:
        return np.empty((0, 2))
    if a.ndim == 1 and len(a) in (2, 3):
        a = a[None]
    if a.ndim != 2 or a.shape[1] not in (2, 3):
        raise none
    return a


# ---------------------------------------------------------------------------------------------------- heights
def _height_system(crs):
    """The part of a system that its heights belong to: the height system of a compound one, the system itself where it is a
    geographic or projected one with a third axis, None where it has no heights."""
    if crs.is_compound:
        return next((part for part in crs.sub_crs_list if part.is_vertical), None)
    return crs if len(crs.axis_info) == 3 and (crs.is_geographic or crs.is_projected) else None


def _horizontal(crs):
    """The horizontal part of a system, by its code if it has one, so that it can be named by it."""
    from pyproj import CRS
    flat = crs.to_2d()
    code = flat.to_authority(min_confidence=100)
    return CRS(":".join(code)) if code else flat


def _zero(part) -> str:
    """What the heights of a height system count from, by the name of its datum in the system's own description: pyproj's `datum` is None where that
    is an ensemble, and where the system is bound to a geoid file. The name then holds the name of the file."""
    j = part.to_json_dict()
    while "datum" not in j and "datum_ensemble" not in j:
        j = j.get("source_crs") or j.get("base_crs") or j["components"][-1]
    return (j.get("datum") or j["datum_ensemble"])["name"]


def _kind_of_heights(systems, given) -> str | None:
    """One of the three kinds that need no look at the operation for the height, or TWO_KINDS; None where heights play no part: neither system
    has them, and the points were given without."""
    parts = [_height_system(crs) for crs in systems]
    if None in parts:
        return NO_HEIGHTS if given or parts != [None, None] else None
    if not any(part.is_vertical for part in parts):
        return ELLIPSOID_HEIGHTS
    return SAME_HEIGHTS if all(part.is_vertical for part in parts) and _zero(parts[0]) == _zero(parts[1]) else TWO_KINDS


def _ends_the_process(systems, parts) -> bool:
    """Whether PROJ must not be asked for its list of operations. It puts "NTF (Paris) to NTF (1)" before "(2)", against the order by name it goes by
    otherwise. So its order can go round in a circle, and in a long list the sort then reads beyond the end. Seen on a Mac, with 9.5.1 and 9.8.1, and only
    between EGM2008 height and a national one, whose lists are long."""
    heights = [_height_system(crs) for crs in systems]
    return (all(part.is_vertical for part in heights) and "EGM2008 geoid" in map(_zero, heights)
            and any(_is(part, "EPSG:4807") or _is_based_on(part, "EPSG:4807") for part in parts))


def _up(crs) -> float:
    """One unit of the heights of a system in metres, up positive: a depth counts down."""
    axis = crs.axis_info[2]
    return axis.unit_conversion_factor * (-1.0 if axis.direction == "down" else 1.0)


def _heights_named(crs, inside=False) -> str:
    """The heights of a system in a sentence: "Ostend height", or "the ellipsoid of WGS 84"; with `inside` "a height above" that ellipsoid."""
    part, nameless = _height_system(crs), ("unknown", "unnamed", "")
    if part.is_vertical:
        return _zero(part) if part.name in nameless else part.name.strip()
    ellipsoid = TEXTS["the_ellipsoid"].format(system=crs.ellipsoid.name if crs.geodetic_crs.name in nameless else crs.geodetic_crs.name)
    return TEXTS["a_height_above"].format(ellipsoid=ellipsoid) if inside else ellipsoid


def _becomes(systems, back) -> tuple:
    """What becomes of a height of 100 that comes back as `back`, between two systems with heights: whether it is the same height, whether it is the
    same number, what the two systems count otherwise ("" where nothing), and both heights in words."""
    a, b = (crs.axis_info[2] for crs in systems)
    unit = lambda axis, v: f"{_plain(v)} " + {"metre": "m", "foot": "feet", "US survey foot": "US survey feet"}.get(axis.unit_name, axis.unit_name)
    what = " and ".join(w for w, on in (("unit", a.unit_conversion_factor != b.unit_conversion_factor), ("direction", a.direction != b.direction)) if on)
    say = dict(what=what, the_what="the " + what.replace("and ", "and the "), given=unit(a, 100.0), got=unit(b, back))
    return abs(back * _up(systems[1]) - 100 * _up(systems[0])) < SAME_M, abs(back - 100) < SAME_M, what, say


def _plain(v) -> str:
    """A number with three decimals at most, and no zeros at its end."""
    return f"{round(v, 3) + 0.0:.3f}".rstrip("0").rstrip(".")


def _run(transformer, columns, epoch=None):
    """What a Transformer makes of these columns of coordinates, lists or numbers, for the date `epoch` if there is one. pyproj hands the date back
    as the last of its results. It is taken off here, or a second step would take it for a height."""
    if epoch is None:
        return transformer.transform(*columns, errcheck=False)
    return transformer.transform(*columns, tt=[epoch] * len(columns[0]) if isinstance(columns[0], list) else epoch, errcheck=False)[:-1]


def _itself(systems, parts, xy, epoch) -> tuple:
    """Whether pyproj puts the points in the same place with the pair itself, at height 0, as with its two horizontal parts; and what becomes of
    a height of 100 at each of them. The two are not always the same operation: PROJ can take another one where heights are in play."""
    from pyproj import Transformer
    from pyproj.exceptions import ProjError
    try:
        itself, flat = (Transformer.from_crs(*pair, always_xy=True) for pair in (systems, parts))
    except ProjError:
        return False, None
    run = lambda t, *z: np.array(_run(t, [xy[:, 0].tolist(), xy[:, 1].tolist(), *([v] * len(xy) for v in z)], epoch), dtype=float)
    here, there = run(itself, 0.0)[:2], run(flat)
    with np.errstate(invalid="ignore"):
        same = (np.abs(here - there) * _metres_per_unit(parts[1]) <= SAME_M) | ~(np.isfinite(here) | np.isfinite(there))
    return bool(same.all()), run(itself, 100.0)[2]


def _metres_per_unit(crs) -> float:
    """One unit of a horizontal system in metres; of a geographic one along the equator of its ellipsoid."""
    return crs.axis_info[0].unit_conversion_factor * (crs.get_geod().a if crs.is_geographic else 1.0)


def _spread(xy, most) -> np.ndarray:
    """At most `most` of the points, spread over their area: one from every cell of a square lattice that holds
    any, the four outermost ones, and then points at even steps through the list."""
    n = len(xy)
    if n <= most:
        return np.arange(n)
    side = int(math.sqrt(most - 4))
    low, size = xy.min(0), np.maximum(np.ptp(xy, axis=0), 1e-300)
    cell = np.minimum(((xy - low) / size * side).astype(int), side - 1)
    _, first = np.unique(cell[:, 0] * side + cell[:, 1], return_index=True)
    chosen = set(first.tolist()) | {int(f(xy[:, k])) for f in (np.argmin, np.argmax) for k in (0, 1)}
    for i in np.linspace(0, n - 1, most).astype(int).tolist():
        if len(chosen) >= most:
            break
        chosen.add(i)
    return np.array(sorted(chosen))


def _box(lon, lat) -> tuple:
    """A small box around the points: west, south, east, north, in degrees with three decimals. A latitude beyond 90 degrees, as
    where longitude and latitude are swapped, counts as the pole: with a box whose north lies below its south, PROJ's list of
    systems (proj_get_crs_info_list_from_database, up to 9.8.1 at least) can end the process."""
    down, up = lambda v: math.floor(v * 1000 + 1e-6) / 1000, lambda v: math.ceil(v * 1000 - 1e-6) / 1000
    lat = np.clip(lat, -90.0, 90.0)
    return (max(-180.0, down(np.min(lon) - NEAR)), max(-90.0, down(np.min(lat) - NEAR)), min(180.0, up(np.max(lon) + NEAR)), min(90.0, up(np.max(lat) + NEAR)))


def _inside(box, area) -> bool:
    """Whether an area of use holds the whole of a box. An area across the 180th meridian has its west above its east."""
    w, s, e, n = area
    lon = w <= box[0] and box[2] <= e if w <= e else (w <= box[0] or box[2] <= e)
    return lon and s <= box[1] and box[3] <= n


# ------------------------------------------------------------------------------------------------ asking pyproj
@dataclass(frozen=True)
class _Candidate:
    """An operation a TransformerGroup lists. `run` is its Transformer, None where pyproj has none. `side` is None,
    or "target" or "source" where a related system stands in for that one."""
    op: _Op
    run: object
    order: int
    side: str | None = None


ASKED = object()                                             # stands for the date check was asked with


class _Unsettled(Exception):
    """Something pyproj does not settle; the text is the reason."""


class _Asker:
    """One question: the two systems, the points, and what pyproj said so far. `parts` are the two horizontal parts, the systems themselves
    where they have no heights; with `heights` the systems have two different kinds of height, and a point has three numbers. `epoch` is the date the
    coordinates hold for, None if none was given; `when` is a date in any case. `moving` are the systems whose coordinates move with the ground. The date can count
    where there is none as well: PROJ can go from one still system to the other through an ITRF, and without a date it takes each step at its own reference date."""

    def __init__(self, source, target, xy, parts=None, heights=False, names=("source_crs", "target_crs"), epoch=None):
        self.source, self.target, self.xy, self.parts, self.heights, self.names = source, target, xy, parts or (source, target), heights, names
        self._read, self._lists, self._alone, self._steps, self._beside, self._flat = {}, {}, {}, {}, {}, None
        self.in_use, self.other, self.ruler = {}, {}, None   # point: its coordinates by the operation in use, and by the alternative
        self.related = None if heights else self._related()  # PROJ finds its way through ETRS89 by itself where heights are converted
        self.lon, self.lat = self._degrees()
        self.many, self.three = len(xy) > 1, xy.shape[1] == 3          # how the points were given, for an example in Python
        self.moving = tuple(crs for crs in self.parts if _moves(crs))
        self.epoch, self.when = epoch, TRY if epoch is None else epoch

    def _related(self):
        """The entry of RELATED for this pair, with the side it stands in for; None if there is none."""
        from pyproj import CRS
        for entry in RELATED:
            is_asked = [_is(crs, entry["asked"]) or _is_based_on(crs, entry["asked"]) for crs in self.parts]
            if is_asked[0] != is_asked[1]:
                return entry, "source" if is_asked[0] else "target", CRS(entry["related"])
        return None

    def _degrees(self):
        """Longitude and latitude of the points in degrees from Greenwich, on the datum of the source system: what
        PROJ compares with an area of use."""
        from pyproj import Transformer
        from pyproj.exceptions import ProjError
        geo, unit, greenwich = _base(self.parts[0])
        if geo is None:
            raise _Unsettled(TEXTS["no_place"].format(points="these points"))
        try:
            back = Transformer.from_crs(self.parts[0], geo, always_xy=True)
        except ProjError as e:                               # PROJ has only the way there for some projections. To another system it then makes no Transformer; to itself it does
            raise _Unsettled(TEXTS["no_way_back"].format(system=_label(self.source))) from e
        lon, lat = back.transform(self.xy[:, 0].tolist(), self.xy[:, 1].tolist(), errcheck=False)
        lon = self.lon_as_given = np.asarray(lon, dtype=float) * unit + greenwich
        with np.errstate(invalid="ignore"):
            return (lon + 180.0) % 360.0 - 180.0, np.asarray(lat, dtype=float) * unit

    def start(self, idx, side) -> tuple:
        """The coordinates an operation starts from at these points: those given, a height included. Where a related system stands in for the
        source, it is a geographic one, also where the source is projected: then longitude and latitude, with the two systems taken as equal."""
        return tuple(c[idx].tolist() for c in ((self.lon, self.lat) if side == "source" else self.xy.T))         # lists: some versions of pyproj take an array of one for a number

    def lacking(self, op, x, y) -> list:
        """For each of these points, given in the coordinates the operation starts from: None where every grid file it goes through
        has a value; else the name of the first that has not, and whether PROJ mixes a value with zero there.

        Some files hold a box around a country, with zero in every node well outside it. PROJ takes that for a shift of zero. So a
        file has no value where the shift of its step, asked by itself, is zero. In the cells between, which mix empty nodes
        with filled ones, the shift runs from its full size to zero within a cell: far steeper than between two values. It has to
        be steep on both sides of the point, since there can be a jump at the edge between two grids of one file."""
        out = [None] * len(x)
        for before, step, name in op.grid_steps:
            # proj=gridshift is how PROJ reads the files of NADCON 5, from NAD27 to NAD83 and between the realisations of NAD83. There a zero is a value: from HARN to FBN
            # nothing moved in two thirds of the conterminous USA, state by state
            if re.search(r"\bproj=gridshift\b", step):
                continue
            to_degrees = "proj=unitconvert xy_in=rad xy_out=deg"
            at = np.array(_run(self._pipeline(*before, to_degrees), [list(x), list(y)], self.when), dtype=float)
            with np.errstate(invalid="ignore"):
                if not (np.isfinite(at).all(axis=0) & (np.abs(at[0]) <= 720) & (np.abs(at[1]) <= 90)).any():
                    continue                                 # a grid that is not one of longitude and latitude
            alone = self._pipeline("proj=unitconvert xy_in=deg xy_out=rad", step, to_degrees)
            order = np.lexsort((at[0], np.round(at[1], 1)))  # by place: PROJ keeps few tiles of a large file in memory

            def shift(east=0.0, north=0.0):
                p, q = at + np.array([[east], [north]]), np.full(at.shape, math.nan)
                q[:, order] = np.array(_run(alone, [p[0, order].tolist(), p[1, order].tolist()], self.when), dtype=float) - p[:, order]
                return q

            east = np.maximum(np.cos(np.radians(at[1])), 0.01)           # a degree of longitude, as part of one of latitude; not zero at a pole
            here, scale, steep = shift(), np.array([east, np.ones(at.shape[1])]), np.zeros(at.shape[1])
            with np.errstate(invalid="ignore"):
                for k, side in enumerate(((SIDE, 0.0), (0.0, SIDE))):
                    either = [np.hypot(*((shift(sign * side[0], sign * side[1]) - here) * scale)) / (SIDE * scale[k]) for sign in (-1, 1)]
                    steep = np.fmax(steep, np.minimum(*either))
                none = (np.abs(here) < NO_SHIFT).all(axis=0)
            for i in np.nonzero(none | (steep > STEEPEST))[0]:
                out[i] = out[i] or (name, not none[i])
        return out

    def _pipeline(self, *steps):
        """A Transformer of these steps, made once."""
        from pyproj import Transformer
        text = " step ".join(("proj=pipeline", *steps))
        if text not in self._steps:
            self._steps[text] = Transformer.from_pipeline(text)
        return self._steps[text]

    def read(self, o) -> _Op:
        from pyproj.exceptions import CRSError, ProjError
        key = (o.name, getattr(o, "description", None), getattr(o, "definition", None), o.accuracy, tuple(g.short_name for g in getattr(o, "grids", ())))
        if key not in self._read:
            try:
                self._read[key] = _Op(o)
            except (ProjError, CRSError, TypeError, ValueError) as e:
                raise _Unsettled(TEXTS["not_described"].format(points="these points")) from e
        return self._read[key]

    def used(self, transformer, pair, *point, epoch=ASKED):
        """The operation a Transformer uses at one point, None if it gives no coordinates there, and the coordinates.
        `pair` are the two systems it is between, `epoch` is another date than the one asked with, or None for no date."""
        from pyproj.exceptions import ProjError
        out = _run(transformer, tuple(map(float, point)), self.epoch if epoch is ASKED else epoch)
        if not (math.isfinite(out[0]) and math.isfinite(out[1])):
            return None, out
        try:
            return self.read(transformer.get_last_used_operation()), out
        except ProjError:
            # The operation does nothing to the coordinates, so pyproj did not call PROJ. Then the Transformer itself is the
            # operation, at every point; or, where it had several and one was usable, the one in the group with its description.
            if id(transformer) not in self._alone:
                u = transformer
                if not u.to_json():
                    u = next((c.run for c in self._group(*pair, None) if c.run is not None and c.run.description == u.description), u)
                self._alone[id(transformer)] = self.read(u), transformer         # kept with it, so that no other gets its id
        return self._alone[id(transformer)][0], out

    def change(self, i) -> float:
        """What comes out for the height of a point minus what went in, in metres, up positive."""
        return self.in_use[int(i)][2] * _up(self.target) - self.xy[i, 2] * _up(self.source)

    def beside(self, i):
        """The same for the pair without heights, at the point with this number."""
        from pyproj import Transformer
        from pyproj.exceptions import ProjError
        if i not in self._beside:
            try:
                self._flat = self._flat or Transformer.from_crs(*self.parts, always_xy=True)
                self._beside[i] = self.used(self._flat, self.parts, *self.xy[i, :2])
            except ProjError:
                self._beside[i] = None, None
        return self._beside[i]

    def why_not(self, transformer, *point) -> str:
        """What PROJ says where a Transformer gives no coordinates."""
        from pyproj.exceptions import ProjError
        try:
            transformer.transform(*map(float, point), errcheck=True, **({} if self.epoch is None else dict(tt=self.epoch)))
        except ProjError as e:
            return str(e)
        return ""

    def results(self, transformer, at) -> np.ndarray:
        """What an operation gives at these points, as rows of x, y and a height if there is one. One that gives nothing without a date is asked with one."""
        out = np.array(_run(transformer, at, self.epoch), dtype=float)
        late = ~np.isfinite(out).all(axis=0)
        if self.when != self.epoch and late.any():
            out[:, late] = np.array(_run(transformer, at, self.when), dtype=float)[:, late]
        return out

    def by_date(self, runs, idx, side=None, flat=False) -> "_ByDate":
        """What the date does to a route, at these points: `runs` are its Transformers, one after the other. `flat` leaves out the height.

        It counts where the results with the date and without it differ by more than SAME_M, or those with it and with a date some years earlier:
        the date asked with can be the very one the operation counts from. Where none was asked with, a date is tried."""
        no_part = _ByDate(np.zeros(len(idx), dtype=bool), np.zeros(len(idx)), np.zeros(len(idx)))
        if not len(idx):
            return no_part

        def route(epoch):
            at = self.start(idx, side)[:2 if flat else 3]
            for t, _ in runs:
                at = _run(t, list(at), epoch)
            return np.array(at, dtype=float).T
        without, dated, earlier = (route(epoch) for epoch in (None, self.when, self.when - EARLIER))
        if all(np.array_equal(without, other, equal_nan=True) for other in (dated, earlier)):        # no yearly rates in it: the same to the last bit
            return no_part
        self.ruler = self.ruler or _Ruler(self)
        far, metres, up = self.ruler.moved(without, dated, side)
        return _ByDate(far | self.ruler.moved(dated, earlier, side)[0], metres, up)

    def without_date(self, runs, i, side=None, flat=False) -> tuple:
        """What pyproj takes at this point where it gets no date: the name of the operation if that is another one, () if it gives no coordinates,
        None if it is the same; and the dates the yearly rates of that one count from."""
        plain = dated = tuple(c[0] for c in self.start(np.array([i]), side)[:2 if flat else 3])
        names, others, dates = [], False, set()
        for t, pair in runs:
            (one, plain), (two, dated) = self.used(t, pair, *plain, epoch=None), self.used(t, pair, *dated, epoch=self.when)
            if one is None or two is None:
                return (), ()
            names.append(one.named())
            others |= one.key != two.key
            dates |= set(two.dates)
        return " + ".join(names) if others else None, tuple(sorted(dates))

    def listed(self, box) -> tuple:
        """Every operation between the two systems that a TransformerGroup lists for the box (None: without one),
        whether its grids are here or not; and those between the related pair."""
        if box not in self._lists:
            out = self._group(self.source, self.target, box)
            if self.related and box is not None:
                _, side, other = self.related
                out += self._group(other if side == "source" else self.source, other if side == "target" else self.target, box, side)
            self._lists[box] = tuple(out)
        return self._lists[box]

    def _group(self, source, target, box, side=None):
        from pyproj.exceptions import ProjError
        from pyproj.transformer import AreaOfInterest, TransformerGroup
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                  # "best transformation is not available": that is what check reports
            try:
                group = TransformerGroup(source, target, always_xy=True, area_of_interest=None if box is None else AreaOfInterest(*box))
            except (ProjError, IndexError):                  # an IndexError where PROJ lists nothing for the box
                return []
        return [_Candidate(self.read(t), t if hasattr(t, "transform") else None, k, side)
                for k, t in enumerate(list(group.transformers) + list(group.unavailable_operations))]

    def by_place(self, idx):
        """The points, split until every area of use that a list names holds all of a part's box or the part is one
        place. PROJ looks for a system in between only where no operation between the two systems touches the box,
        so a box over a whole country does not show what a small one does. A part is split along the edge of an
        area of use, the one that divides its points most evenly; where no edge runs between them, in the middle."""
        todo, out = [np.asarray(idx)], []
        while todo:
            part = todo.pop()
            lon, lat = self.lon[part], self.lat[part]
            box = _box(lon, lat)
            found = self.listed(box)
            wide, high = np.ptp(lon), np.ptp(lat)
            if (wide == 0 and high == 0) or all(c.op.box is None or _inside(box, c.op.box) for c in found):
                out.append((part, found))
                continue
            v = lon if wide >= high else lat
            low = v <= (v.min() + v.max()) / 2
            nearest = len(part)                              # how far from an even division, times two
            for w, s, e, n in {c.op.box for c in found if c.op.box is not None}:
                for v, edge in ((lon, w), (lon, e), (lat, s), (lat, n)):
                    side = v <= edge
                    uneven = abs(2 * int(side.sum()) - len(part))
                    if uneven < nearest:                     # equal to it where the edge leaves all points on one side
                        nearest, low = uneven, side
            todo += [part[~low], part[low]]
        return out


@dataclass(frozen=True)
class _ByDate:
    """What the date does to the results of a route, point by point: whether it counts, and how many metres lie between the result with it and the one
    without it, in the position (nan where they cannot be told) and in the height."""
    counts: np.ndarray
    metres: np.ndarray
    up: np.ndarray

    def of(self, which) -> "_ByDate":
        return _ByDate(self.counts[which], self.metres[which], self.up[which])


# ------------------------------------------------------------------------------------------------- the diagnosis
def _rank(c: _Candidate, used: _Op | None = None):
    """Smallest stated accuracy first. Of equal ones: first those whose files PROJ gives an address for, then (for a
    choice by scope) those with another scope than the operation in use, then the smaller area, as PROJ does, then
    PROJ's own order."""
    w, s, e, n = c.op.box or (-180.0, -90.0, 180.0, 90.0)
    area = ((e - w) % 360.0 or 360.0) * (math.sin(math.radians(n)) - math.sin(math.radians(s)))
    return (math.inf if c.op.accuracy is None else c.op.accuracy, any(g.url is None for g in c.op.grids if not g.installed),
            used is not None and c.op.scope == used.scope, area, c.order)


def _rank_for_a_height(c: _Candidate):
    """Among operations that would convert a height: first those without a ballpark step for the position, then those whose missing files
    `pyproj sync` can fetch, then as above."""
    return (c.op.ballpark, c.op.without_address or bool(c.op.missing) and c.op.elsewhere, *_rank(c))


@dataclass(frozen=True)
class _Verdict:
    status: str
    alternative: _Candidate | None = None
    missing: _Candidate | None = None         # a better operation whose file is missing, beside an alternative that is at hand
    gap: _Candidate | None = None             # an operation whose file is here and has no value at the point
    gap_ends: bool = False                    # the values of that file end there: PROJ mixes them with zero
    lacks: tuple | None = None                # the file of the operation in use that has no value there, and whether its values end there
    set_aside: bool = False                   # for a height: a better operation is listed, and PROJ gives no address for its file


def _settle(asker, used: _Op, idx, found) -> list:
    """The verdict at each point of one place.

    Where a height is handed on, better is every operation that converts it, whatever its stated accuracy. Where it is converted, only
    operations that convert it count, and none whose file PROJ gives no address for: or an operation stated a few millimetres better,
    whose file cannot be had, would stand there for ever."""
    if not used.changes_datum:
        return [_Verdict("no_datum_change")] * len(idx)
    found = [c for c in found if np.all(c.op.holds(asker.lon[idx], asker.lat[idx])) and not (asker.heights and c.op.hands_on)]
    lost = asker.heights and used.hands_on
    grids = [c for c in found if (c.op.grids or lost) and c.op.key != used.key and (lost or not (asker.heights and c.op.without_address))]
    rank = _rank_for_a_height if lost else _rank
    set_aside = asker.heights and not lost and any(c.op.without_address and _better(c.op, used) for c in found)
    own = {g.name for g in used.grids}
    without = [c for c in found if not c.op.grids and c.side is None and c.op.changes_datum and not c.op.ballpark] if own else []
    used_lacks = asker.lacking(used, *asker.start(idx, None)[:2]) if own else [None] * len(idx)
    value, result, lacks = {}, {}, {}                        # an operation whose files are at hand is run: a file can have a gap inside its area of use
    for k, c in enumerate(grids):
        if c.op.usable and c.run is not None:
            at = asker.start(idx, c.side)
            result[k] = asker.results(c.run, at)
            value[k] = np.isfinite(result[k]).all(axis=0)
            if not value[k].all() and any(g.read_by_proj for g in c.op.grids):
                p = int(np.argmin(value[k]))
                if "network" in asker.why_not(c.run, *(v[p] for v in at)).lower():       # no answer from the network, which is not a gap in the file
                    del value[k]
                    grids[k] = replace(c, op=c.op.without_network(), run=None)
                    continue
            lacks[k] = asker.lacking(c.op, *at[:2])
            value[k] &= [lack is None for lack in lacks[k]]
    order = sorted(range(len(grids)), key=lambda k: rank(grids[k]))
    direct = [k for k in order if grids[k].side is None]
    better = [k for k in direct if lost or _better(grids[k].op, used)]
    missing = next((grids[k] for k in better if grids[k].op.missing), None)
    before = (lambda a, b: rank(a) < rank(b)) if lost else (lambda a, b: _better(a.op, b.op))
    out = []
    for p in range(len(idx)):
        has = lambda k: k in value and value[k][p]
        here = next((k for k in better if has(k)), None)
        gaps = [k for k in direct + [k for k in order if grids[k].side is not None] if k in value and not value[k][p]]
        gap = dict(gap=grids[gaps[0]], gap_ends=bool(lacks[gaps[0]][p] and lacks[gaps[0]][p][1])) if gaps else {}
        other = related = None
        if used_lacks[p] is not None:                        # then the operation in use is no measure for the others: the best of those that do without its grid
            rest = without + [grids[k] for k in direct if has(k) and not own & {g.name for g in grids[k].op.grids}]
            v = _Verdict("grid_used", min(rest, key=rank, default=None), missing if lost else None, lacks=used_lacks[p])
            here = None
        elif here is not None:
            v = _Verdict("better_installed", grids[here], missing if missing is not None and before(missing, grids[here]) else None)
        elif missing is not None:
            v = _Verdict("grid_missing", missing)
        elif used.grids and not lost:
            v = _Verdict("grid_used", **gap) if gap and gap["gap"].side is None and _better(gap["gap"].op, used) else _Verdict("grid_used", set_aside=set_aside)
        else:
            by_scope = sorted((k for k in direct if k not in better), key=lambda k: _rank(grids[k], used))
            other = next((k for k in by_scope if grids[k].op.missing or has(k)), None)
            related = next((k for k in order if grids[k].side is not None and (grids[k].op.missing or has(k))), None)
            if other is not None:
                v = _Verdict("grid_alternative", grids[other])
            elif not direct and related is not None:
                v = _Verdict("grid_to_related_system", grids[related])
            else:
                v = _Verdict("no_grid_known", **gap, set_aside=set_aside and not gap)
        chosen = next((k for k in (here, other, related) if k is not None and grids[k] is v.alternative), None)
        if chosen is not None and has(chosen):
            asker.other[int(idx[p])] = tuple(result[chosen][:, p].tolist())
        out.append(v)
    return out


# --------------------------------------------------------------------------------- a way to another operation
@dataclass(frozen=True)
class _Way:
    code: tuple
    gives: _Op | tuple                        # one operation, or the two of two steps
    to: dict                                  # point: the coordinates the way gave there
    runs: tuple = ()                          # its Transformers, each with the two systems it is between


def _find_way(asker, idx, wanted: _Op | None, epoch=ASKED) -> list:
    """A way to another operation than the default, for these points: [(points, way or None)].

    Every way is run here, at the points, before it is named: at each of them the operation it gives must not be a
    ballpark one, must convert the height if there is one to convert, must have an area of use that holds the point, and must be the one `wanted`, if one is. In this
    order: a small area of interest; the same without ballpark operations; two steps through a system in between, which has no
    heights, and so is none for them. Where a way gives different operations at different points, each part gets a search of its own.
    `epoch` is a date to search with, instead of the one check was asked with."""
    from pyproj import Transformer
    from pyproj.exceptions import ProjError
    from pyproj.transformer import AreaOfInterest
    box = _box(asker.lon[idx], asker.lat[idx])
    a, b = map(_argument, (asker.source, asker.target), asker.names)
    for options, text in (({}, ""), (dict(allow_ballpark=False), ", allow_ballpark=False")):
        try:
            t = Transformer.from_crs(asker.source, asker.target, always_xy=True, area_of_interest=AreaOfInterest(*box), **options)
        except ProjError:
            continue
        ops = _passes(asker, t, (asker.source, asker.target), idx, asker.xy[idx], epoch)
        if ops is None or (wanted is not None and any(o.key != wanted.key for o, _ in ops)):
            continue
        kinds = {}
        for i, (o, _) in zip(idx, ops):
            kinds.setdefault(o.key, []).append(i)
        if len(kinds) > 1:
            return [w for part in kinds.values() for w in _find_way(asker, np.array(part), wanted, epoch)]
        code = f"Transformer.from_crs({a}, {b}, always_xy=True, area_of_interest=AreaOfInterest({', '.join(f'{v:g}' for v in box)}){text})"
        return [(idx, _Way((code,), ops[0][0], {int(i): to for i, (_, to) in zip(idx, ops)}, ((t, (asker.source, asker.target)),)))]
    return [(idx, None)] if asker.heights else _two_steps(asker, idx, box, wanted, epoch)


def _passes(asker, transformer, pair, idx, xy, epoch=ASKED):
    """What a Transformer between the two systems of `pair` gives at each point, if every one of them passes the rule; else None."""
    out = []
    for i, point in zip(idx, xy):
        op, to = asker.used(transformer, pair, *point, epoch=epoch)
        if op is None or op.ballpark or (asker.heights and op.hands_on) or not bool(op.holds(asker.lon[i], asker.lat[i])):
            return None
        out.append((op, to))
    for key in {op.key for op, _ in out if op.grids}:        # and every file it goes through has a value there
        at = [k for k, (op, _) in enumerate(out) if op.key == key]
        if any(asker.lacking(out[at[0]][0], *np.asarray(xy)[at, :2].T)):
            return None
    return out


def _two_steps(asker, idx, box, wanted, epoch) -> list:
    """Two steps through a geographic system whose area holds the points: the smallest sum of the stated accuracies.
    The systems are tried at up to eight of the points; the one chosen must pass at all of them."""
    from pyproj import CRS, Transformer
    from pyproj.database import query_crs_info
    from pyproj.enums import PJType
    from pyproj.exceptions import ProjError
    from pyproj.transformer import AreaOfInterest
    few = np.unique(np.linspace(0, len(idx) - 1, 8).astype(int))
    ends = [crs.geodetic_crs for crs in (asker.source, asker.target)]
    between = []
    for info in query_crs_info(auth_name="EPSG", pj_types=[PJType.GEOGRAPHIC_2D_CRS], area_of_interest=AreaOfInterest(*box), contains=True):
        middle = CRS(f"EPSG:{info.code}")
        if any(end is not None and middle.equals(end, ignore_axis_order=True) for end in ends):
            continue
        try:
            first = Transformer.from_crs(asker.source, middle, always_xy=True)
            one = _passes(asker, first, (asker.source, middle), idx[few], asker.xy[idx[few]], epoch)
            if one is None or any(o.accuracy is None for o, _ in one):
                continue
            second = Transformer.from_crs(middle, asker.target, always_xy=True)
            two = _passes(asker, second, (middle, asker.target), idx[few], np.array([to for _, to in one]), epoch)
        except (ProjError, _Unsettled):
            continue
        if two is None or any(o.accuracy is None for o, _ in two):
            continue
        between.append((max(o.accuracy + q.accuracy for (o, _), (q, _) in zip(one, two)), int(info.code), middle, first, second))
    a, b = map(_argument, (asker.source, asker.target), asker.names)
    for _, code, middle, first, second in sorted(between, key=lambda r: r[:2]):
        one = _passes(asker, first, (asker.source, middle), idx, asker.xy[idx], epoch)
        two = None if one is None else _passes(asker, second, (middle, asker.target), idx, np.array([to for _, to in one]), epoch)
        if two is None or (wanted is not None and any(o.key + q.key != wanted.key for (o, _), (q, _) in zip(one, two))):
            continue
        kinds = {}
        for i, (o, _), (q, to) in zip(idx, one, two):
            kinds.setdefault((o.key, q.key), []).append((i, o, q, to))
        text = tuple(f"Transformer.from_crs({x}, {y}, always_xy=True)" for x, y in ((a, f'"EPSG:{code}"'), (f'"EPSG:{code}"', b)))
        runs = (first, (asker.source, middle)), (second, (middle, asker.target))
        return [(np.array([i for i, *_ in part]), _Way(text, part[0][1:3], {int(i): to for i, _, _, to in part}, runs)) for part in kinds.values()]
    return [(idx, None)]


def _argument(crs, name) -> str:
    """How a system stands in the Python of a way: its code if it has one, else by the name of the argument."""
    return f'"{crs.srs}"' if CODE.fullmatch(crs.srs) else name


# --------------------------------------------------------------------------------------------- saying it in words
def _files(grids) -> str:
    names = [g if isinstance(g, str) else g.name for g in grids]
    return ("the grids " if len(names) > 1 else "the grid ") + " and ".join(names)


# These files hold the deformation model of New Zealand, and refer to some thirty others. `pyproj sync --file` takes a part of a name, so this one fetches them all
WITH_OTHERS = "nz_linz_nzgd2000"


def _refers_to_others(g) -> bool:
    return g.name.startswith(WITH_OTHERS) and g.name.endswith(".json")


def _commands(grids) -> str:
    return " and ".join(f"`pyproj sync --file {WITH_OTHERS if _refers_to_others(g) else g.name}`" for g in grids)


def _urls(grids) -> str:
    return " and ".join(g.url for g in grids)


def _short(text, longest=LONGEST) -> str:
    """A text cut at a space, if it is longer than that."""
    return text if len(text) <= longest else re.split(r"[;,.:]? \S*$", text[:longest])[0] + " ..."


def _area(op: _Op) -> str:
    return _area_named(op.area or "unknown")


def _area_named(name) -> str:
    text = _short(name)
    return text if text.endswith(" ...") else text.rstrip(".")


def _them(files, text) -> str:
    """One of TEXTS on these files, before its blanks are filled in: in the plural for more than one."""
    if len(files) > 1:
        for one, more in FOR_MORE_FILES:
            text = text.replace(one, more)
    return text


def _how(op: _Op) -> str:
    """How to get the missing files of an operation, as part of a sentence."""
    how = TEXTS["how_without_address" if op.without_address else "how_elsewhere" if op.elsewhere else "how_to_fetch"]
    return _them(op.missing, how).format(urls="" if op.without_address else _urls(op.missing), commands=_commands(op.missing))


def _again(op: _Op) -> list:
    """What stands behind a sentence that says to fetch the missing files of an operation."""
    return [] if op.without_address or op.elsewhere else [TEXTS["fetches_more"]] * any(map(_refers_to_others, op.missing)) + [_them(op.missing, TEXTS["once_there"])]


def _message(asker, used: _Op, v: _Verdict, outside: bool, idx, way, network) -> tuple:
    """The advice, and the message."""
    T = TEXTS
    alt = v.alternative.op if v.alternative else None
    say = dict(op=used.named(), stated=used.stated(), files=_files(used.grids), area=_area(used), points=_these(idx))
    lost = asker.heights and used.hands_on
    if alt is not None:
        say.update(alt=alt.named(), alt_stated=alt.stated(), for_area=f", for {_area(alt)}" if alt.area and not (asker.heights and alt.area.rstrip(".") in ("undefined", "World")) else "")
    if way is not None:
        two = isinstance(way.gives, tuple)
        names, total, grids = ((" + ".join(way.gives[0].names + way.gives[1].names), f"stated at {way.gives[0].accuracy + way.gives[1].accuracy:g} m in total",
                                way.gives[0].grids + way.gives[1].grids) if two else (way.gives.named(), way.gives.stated(), way.gives.grids))
        say.update(way=way.code[0], way2=way.code[-1], gives=names, gives_stated=total, with_grid=T["with_grid"].format(files=_files(grids)) if grids else "")
    default = lambda c: any(o.op.key == c.op.key for o in asker.listed(None))       # does PROJ have it among those it considers by default?
    more = [T["outside_too"].format(**say)] if outside else []

    if used.ballpark and not asker.heights:
        if way is None and v.status == "grid_missing" and default(v.alternative):          # the missing grid is the way
            return "avoid_ballpark", [T["uses_ballpark"].format(**say), T["grid_is_the_way"].format(**{**say, "files": _files(alt.missing), "fetch": ": " + _how(alt)}), *_again(alt),
                                      _them(alt.missing, T["without_it"])]
        s = [T["uses_ballpark"].format(**say), T["no_way" if way is None else "two_steps_give" if two else "way_gives"].format(**say)]
        if v.status == "grid_to_related_system":
            entry, side, _ = asker.related
            s.append(T["related_to" if side == "target" else "related_from"].format(**{**say, **entry}))
        lacking = v.missing or (v.alternative if v.status == "grid_missing" else None)
        return "avoid_ballpark", s + (_missing_too(lacking.op, "" if default(lacking) else T["and_not_by_default"]) if lacking else [])

    if v.lacks is not None:
        file, ends = v.lacks
        # one file has just been named; and PROJ gives no area for some operations, or the whole world
        say.update(file=" " + file if len(used.grids) > 1 else "", of_area="" if used.box in (None, (-180.0, -90.0, 180.0, 90.0)) else f" ({_area(used)})")
        s = [T["uses_grid"].format(**say), *more] + [T[k].format(**say) for k in ("part_value" if ends else "no_value", "elsewhere_many" if len(idx) > 1 else "elsewhere_one")]
        if v.missing:                                        # a height, and a file for it is missing besides
            return "check_points", s + _missing_too(v.missing.op, "" if default(v.missing) else T["and_not_by_default"])
        if lost and alt is None:
            return "check_points", s + [T["nothing_converts"], T["do_not_use"].format(height=_heights_named(asker.target, inside=True))]
        return "check_points", s + [T["without_this_grid" if alt else "nothing_converts_without_it" if asker.heights else "nothing_without_it"].format(**say)]

    if v.status == "better_installed":
        here = T["with_files_here" if alt.grids else "without_a_file"].format(files=_files(alt.grids))
        s = [T["uses"].format(**say), *more, _them(alt.grids, T["converts_is_here" if lost else "better_is_here"]).format(**{**say, "files": _files(alt.grids), "with_files_here": here})]
        if not used.ballpark:
            s.append(T["no_way" if way is None else "two_steps_give" if two else "way" if way.gives.key == alt.key else "way_gives"].format(**say))
        return "name_the_operation", s + (_missing_too(v.missing.op) if v.missing else [])

    if v.status == "grid_missing":
        need = alt.missing
        s = [T["uses"].format(**say), *more, T["converts_needs" if lost else "better_needs"].format(**{**say, "files": _files(need)})]
        again = _again(alt)
        if alt.without_address:
            nowhere = [g for g in need if g.url is None]
            s.append(_them(nowhere, T["no_address"]).format(files=_files(nowhere)))
        else:
            s.append(_them(need, T["other_address" if alt.elsewhere else "fetch_network_on" if network else "fetch"]).format(urls=_urls(need), commands=_commands(need)))
        return "install_grid", s + again + ([] if default(v.alternative) else [_them(need, T["not_by_default"]).format(so="" if again else T["so_run_again"])])

    if v.status == "grid_alternative":
        one = used.scope is not None and used.scope == alt.scope
        scope, alt_scope = (_short(o.scope or T["no_scope"], 3 * LONGEST) for o in (used, alt))
        s = [T["one_scope" if one else "scopes"].format(**say, scope=scope, alt_scope=alt_scope), *([T["outside_too_named"].format(**say)] if outside else [])]
        return "choose_by_scope", s + _its_file(alt)

    if v.status == "grid_to_related_system":
        entry, side, _ = asker.related
        way_round = "to" if side == "target" else "from"
        geo = [crs.geodetic_crs.name for crs in (asker.source, asker.target)]
        system = asker.source if side == "source" else asker.target
        say.update(entry, asked=entry["asked_name"], coincide=entry["coincide_m"], authority=used.authority, a=geo[used.inverse], b=geo[not used.inverse],
                   based=T["based_on"].format(system=_with_code(system)) if system.is_projected else "")
        s = [T["uses_registered" if used.authority else "uses"].format(**say), *more]
        s += [T[k].format(**say) for k in (f"related_none_{way_round}", f"related_{way_round}", "related_ground",
                                           f"related_use_{way_round}" + ("_projected" if system.is_projected else ""))]
        return "use_related_system", s + _its_file(alt)

    if outside:
        say["first"] = _where(asker, idx)
        s = [T["no_datum_change"], T["outside_no_change"]] if v.status == "no_datum_change" else [T["uses"], T["outside"]]
        more = [t.format(**say) for t in (*s, T["outside_look"])]
        if not lost:
            return "check_points", more
    if lost:                                                 # nothing converts the height at this place
        no = [T["none_converts"]] if v.gap is None else [T["gap_converts"].format(alt=v.gap.op.named(), alt_stated=v.gap.op.stated(), files=_files(v.gap.op.grids), lack=_lack(asker, v))]
        return "leave_the_height", (more or [T["uses"].format(**say)]) + [_capital(t) for t in no] + [T["do_not_use"].format(height=_heights_named(asker.target, inside=True))]
    if v.status == "no_datum_change":
        return "none", [T["no_datum_change"]]
    s = [T["uses_grid"].format(**say), T["none_better"]] if v.status == "grid_used" else [T["uses"].format(**say), T["none_known"]]
    if v.set_aside:                                          # a better operation is listed, and PROJ gives no address for its file
        s[-1] = T["none_better_to_fetch"]
    if v.gap is not None:
        entry = {} if v.gap.side is None else asker.related[0]
        s[-1] = _them(v.gap.op.grids, T["gap" if v.gap.side is None else "gap_related_to" if v.gap.side == "target" else "gap_related_from"]).format(
            **entry, alt=v.gap.op.named(), alt_stated=v.gap.op.stated(), files=_files(v.gap.op.grids), lack=_lack(asker, v))
    if read := [g for g in used.grids if g.read_by_proj]:
        s.insert(1, _them(read, T["reads_itself"]))
    return "none", s


def _lack(asker, v: _Verdict) -> str:
    """What the files of an operation that is at hand lack at the point."""
    return _them(v.gap.op.grids, TEXTS["lacks_part" if v.gap_ends else "lacks_date" if asker.epoch is not None and v.gap.op.dates else "lacks_all"])


def _with_the_place(asker, g, idx):
    """The group, and in its message a word on its points where they have no longitude and latitude, or lie outside the area of use of
    the source system itself. Most often their order, their unit or the system is then another than was said. It is added where the
    operation in use is a ballpark one and check found no other way, and where PROJ gives no coordinates. An undetermined group has its
    reason in its points then, and gets the advice "check_points". Nothing else changes. `idx` are the group's points by their place
    among the asker's, None where they have none."""
    T = TEXTS
    if idx is None or g.advice == "ask_with_epoch" or not (g.status == UNDETERMINED or (g.ballpark and g.way is None)) or (g.height and g.kind):      # for a height, `kind` tells of another position
        return g
    advice = "check_points" if g.status == UNDETERMINED else g.advice
    lon, lat, area = asker.lon[idx], asker.lat[idx], asker.parts[0].area_of_use
    if not (np.isfinite(lon) & np.isfinite(lat)).all():      # a group of such points only: the others are in groups of their own
        return replace(g, advice=advice, message=" ".join((g.message, T["outside_look"])))
    out = idx[:0] if area is None else idx[~_in_box((area.west, area.south, area.east, area.north), lon, lat)]
    if len(out) == 0:
        return g
    which = _these(out) if len(out) == len(idx) else T["some_points"].format(k=len(out), n=len(idx))
    number = lambda v: f"{v:.5g}" if 1e-4 <= abs(v) < 99999 else f"{round(v)}"         # never with an exponent
    first = ("the first is at " if len(out) > 1 else "it is at ") + f"longitude {number(asker.lon_as_given[out[0]])}, latitude {number(asker.lat[out[0]])}"
    said = T["outside_source"].format(which=which[0].upper() + which[1:] + (" lie" if len(out) > 1 else " lies"), system=asker.parts[0].name,
                                      area=f" ({_area_named(area.name)})" if area.name else "", first=first)
    return replace(g, advice=advice, message=" ".join((g.message, said, T["outside_look"])))


def _on_the_height(asker, default, used: _Op, idx, beside, way, advice, sentences) -> tuple:
    """The advice and the message for two kinds of height: in front what becomes of the height, and what is to be said about the position."""
    T, pair = TEXTS, (asker.source, asker.target)
    a, b = map(_heights_named, pair)
    sentences = [s.replace(" (undefined)", "") for s in sentences]       # PROJ has no name for the area that several operations have in common
    if used.hands_on:
        same, number, what, say = _becomes(pair, _run(default, (*map(float, asker.xy[idx[0], :2]), 100.0), asker.epoch)[2])
        how = "as_it_came" if same and number else "only_the_unit" if same else "not_even_the_unit" if number else "changed_on_the_way"
        head = T["not_converted"].format(a=a, b=b, becomes=T[how].format(**say))
    else:
        head = T["converted"].format(a=a, b=b, change=_change([asker.change(i) for i in idx]))
    if beside is None or way is not None:                    # a way has no ballpark step
        return advice, [head, *sentences]
    word, op = beside
    names = _parts_called(asker)
    if used.ballpark:
        if word == INSTEAD:
            s = [T["take_x_and_y"].format(**names, height_too="" if used.hands_on else T["height_too"])]
        elif word == "outside":
            s = [T["beside_outside"].format(**names, beside=op.named(), beside_area=_area(op), points=_these(idx), first=_where(asker, idx)).replace(" (undefined)", ""), T["outside_look"]]
        else:
            s = [T["beside_" + word].format(**names)]
        return "avoid_ballpark", [head, sentences[0], T["position_ballpark"], *s, *sentences[1:]]
    if word == APART:
        return "check_points", [head, sentences[0], T["two_places"].format(**names, beside=op.named(), beside_stated=op.stated()), *sentences[1:]]
    return advice, [head, *sentences, T["then_ballpark"], *([T["then_take_x_and_y"].format(**names)] if word == INSTEAD else [])]


def _change(metres) -> str:
    """What a height changes by, with its sign: one number, or the lowest and the highest."""
    low, high = (("+" if v > 0 else "-" if v < 0 else "") + _m(v) for v in (min(metres), max(metres)))
    return low if low == high else f"{low} to {high}"


def _where(asker, idx) -> str:
    """Where the first of these points lies."""
    return ("the first is at " if len(idx) > 1 else "it is at ") + f"longitude {asker.lon[idx[0]]:.5g}, latitude {asker.lat[idx[0]]:.5g}"


def _capital(sentence) -> str:
    return sentence[0].upper() + sentence[1:]


def _missing_too(op: _Op, more="") -> list:
    """The sentences on an operation whose files are missing, beside what the message is about."""
    return [_them(op.missing, TEXTS["missing_as_well"]).format(files=_names(op.missing), alt=op.named(), alt_stated=op.stated(), how=_how(op) + _them(op.missing, more)), *_again(op)]


def _its_file(op: _Op) -> list:
    """The sentences on the files of the alternative, where one is missing."""
    return [_them(op.missing, TEXTS["its_file"]).format(alt=op.named(), files=_names(op.missing), how=_how(op)), *_again(op)] if op.missing else []


def _names(grids) -> str:
    return " and ".join(g.name for g in grids)


def _these(idx) -> str:
    return "these points" if len(idx) > 1 else "this point"


def _is(crs, code) -> bool:
    from pyproj import CRS
    return crs.equals(CRS(code), ignore_axis_order=True)


def _is_based_on(crs, code) -> bool:
    """Whether a system is a projected one and the geographic system with this code is its base."""
    return crs.is_projected and crs.geodetic_crs is not None and _is(crs.geodetic_crs, code)


def _called(crs, side) -> str:
    """A system by its code, else by its name, else by its side: one from a string of parameters is called "unknown"."""
    label = _label(crs)
    return TEXTS[side] if label in ("unknown", "unnamed", "") else label


def _parts_called(asker) -> dict:
    return dict(a=_called(asker.parts[0], "the_source"), b=_called(asker.parts[1], "the_target"))


def _with_code(crs) -> str:
    """A system by its name and the code it was given by. A system made from a string of parameters can have neither."""
    label = _label(crs)
    if crs.name in ("unknown", "unnamed", ""):
        return TEXTS["a_projected_system"]
    return crs.name if label == str(crs.name)[:60] else f"{crs.name} ({label})"


# ------------------------------------------------------------------------------------------------------- check
def check(source_crs, target_crs, points, tolerance=None, epoch=None) -> CheckResult:
    """Which operation pyproj uses from one system to the other at these points, whether a grid is missing or not
    used, what to do about it, and how many metres lie between that operation and the one with the grid. For systems with
    heights also: whether pyproj converts the height there.

        r = check(31370, 3812, (152287, 176569))
        r.status, r.groups[0].message

        r = check(28355, 7855, points, tolerance=0.02)       # with the grid installed, or PROJ's network on
        r.position_difference_m, r.distance_difference_m     # one per point; one from each point to the next
        r.position_verdict, r.distance_verdict               # "within", "beyond" or "not shown"

        r = check(4979, "EPSG:31370+5710", (4.35, 50.85, 100))         # a height above the ellipsoid, to Ostend height
        r.groups[0].height, r.height_change_m                # "not_converted", (None,) without the Belgian geoid file

        r = check(9990, 3812, (4.35, 50.85), epoch=2026.99)  # from ITRF2020, in which coordinates move with the ground

    It describes what `pyproj.Transformer.from_crs(source_crs, target_crs, always_xy=True)` does with its default
    settings, in this environment, at these points. QGIS, GDAL, or a Transformer built with other options may
    choose otherwise. It describes a choice; it does not judge the accuracy on the ground.

    The systems are given as pyproj takes them: 31370, "EPSG:31370", a CRS. `points` are coordinates in the source
    system, x first (easting or longitude): one pair, or many. Points in one call can get different operations, so
    the result has groups: the points of a group have the same operation and the same diagnosis. Of more than
    1,000 points a sample is asked, spread over the area, and the result says so.

    A system with heights is a compound one, such as "EPSG:31370+5710", or one with three axes, such as 4979. A point then has three
    numbers, x, y and height, in the unit of the source; without the third the height is 0. `height` on a group says whether
    PROJ converts it. Where one of the two systems has no heights, PROJ hands a height on, and the message says with which systems to ask.

    The metres are the difference between two routes, both run by PROJ at the points: the operation in use, and the one with
    a grid the diagnosis names. They take a grid that is at hand: installed, or read by PROJ over its network. Without it
    there is no number relative to the grid, and the reason names the file. One number needs no grid: where the operation
    in use is a ballpark one and check found a way to another, the two are compared. A number says how far two routes lie
    apart, and not whether coordinates are right on the ground. `tolerance`, in metres, asks for a verdict; where there is no
    number, the message sets the stated accuracy against it instead.

    Coordinates in an ITRF, as PPP and Galileo HAS give them, move with the ground, by some centimetres a year. `epoch` is the date they hold
    for, as a rule that of the measurement: one for all points, a year with decimals. Where the result depends on it and none is given, the status
    is "undetermined" and the advice "ask_with_epoch": pyproj then takes a date of its own, or another operation, without a warning.

    check downloads nothing itself, leaves PROJ's network as it is, on or off, and changes no setting of pyproj.
    Where you have switched the network on, PROJ reads the parts of a grid it needs, as in any transformation.

    Where pyproj does not settle the answer the status is "undetermined", with the reason. No table of this package
    is read, and it works for every pair of systems pyproj knows, but for geocentric ones and height systems alone."""
    import pyproj
    from pyproj.database import get_database_metadata
    from pyproj.exceptions import CRSError, ProjError
    from pyproj.network import is_network_enabled
    xy = _points(points)
    if tolerance is not None:
        tolerance = float(tolerance)
        if not (math.isfinite(tolerance) and tolerance > 0):
            raise ValueError("tolerance must be a positive number of metres")
    epoch = _epoch(epoch)
    heights = None
    facts = dict(source_crs=_label(source_crs), target_crs=_label(target_crs), proj_version=pyproj.proj_version_str, pyproj_version=pyproj.__version__,
                 epsg_version=str(get_database_metadata("EPSG.VERSION")), network_on=bool(is_network_enabled()), points_given=len(xy), epoch=epoch)

    def unsettled(idx, reason, advice="none"):
        text = reason if reason.startswith("pyproj") else reason[0].upper() + reason[1:]
        return CheckGroup(tuple(int(i) for i in idx), UNDETERMINED, False, False, False, None, None, advice, text + ".")

    def nothing(reason):                                     # no point has an answer
        groups = [(unsettled(range(len(xy)), reason), None, None)] if len(xy) else []
        groups, metres = _in_metres(None, groups, len(xy), False, tolerance)
        return CheckResult(UNDETERMINED, tuple(groups), points_asked=0, reason=reason, height_change_m=(None,) * len(xy) if heights or xy.shape[1] == 3 else None, **facts, **metres)

    if len(xy) == 0:
        return nothing(TEXTS["no_points"])
    systems = []
    for which, value in (("source_crs", source_crs), ("target_crs", target_crs)):
        try:
            systems.append(_system(value))
        except CRSError:
            return nothing(TEXTS["unknown_system"].format(system=facts[which]))
        facts[which] = _label(systems[-1])
    for crs in systems:
        if crs.is_geocentric:
            return nothing(TEXTS["geocentric"].format(system=_label(crs)))
        if crs.is_vertical and len(crs.axis_info) < 3:
            return nothing(TEXTS["height_alone"].format(system=_label(crs)))
    finite = np.isfinite(xy).all(axis=1)
    asked = np.nonzero(finite)[0]
    asked = asked[_spread(xy[asked, :2], MOST_POINTS)] if len(asked) else asked
    three = xy.shape[1] == 3
    heights = _kind_of_heights(systems, three)
    pair, parts, names, hundred = systems, systems, ("source_crs", "target_crs"), None
    if heights:
        parts = [_horizontal(crs) for crs in systems]
        xy = np.column_stack([xy, np.zeros(len(xy))]) if xy.shape[1] == 2 else xy
    if heights == TWO_KINDS and _ends_the_process(systems, parts):
        return nothing(TEXTS["not_asked"])
    if heights not in (None, TWO_KINDS):                     # the answer is that for the two horizontal parts, wherever pyproj puts the points in the same place
        same, hundred = _itself(systems, parts, xy[asked], epoch)
        if same:
            pair, names = parts, tuple(name if _height_system(crs) is None else f"CRS({name}).to_2d()" for name, crs in zip(names, systems))
    source, target = pair
    try:
        default = pyproj.Transformer.from_crs(source, target, always_xy=True)
    except ProjError as e:
        return nothing(TEXTS["no_transformer"].format(why=_projs_words(e)))

    found, asker = [] if finite.all() else [(unsettled(np.nonzero(~finite)[0], TEXTS["not_finite"], "check_points"), None, None)], None
    if len(asked):
        try:
            asker = _Asker(source, target, xy[asked] if heights == TWO_KINDS else xy[asked, :2], parts, heights == TWO_KINDS, names, epoch)
            asker.many, asker.three = len(xy) > 1, three
            found += [(replace(g, points=tuple(asked[list(g.points)].tolist())), route, np.array(g.points)) for g, route in _groups(asker, default, unsettled, facts["network_on"])]
        except _Unsettled as e:
            found.append((unsettled(asked, str(e)), None, None))
    found.sort(key=lambda f: f[0].points[0])
    sampled = len(asked) < int(finite.sum())
    groups, metres = _in_metres(asker, found, len(xy), sampled, tolerance)
    states = {g.status for g in groups}
    status = states.pop() if len(states) == 1 else MIXED
    reason = "; ".join(g.message[:-1] for g in groups) if status == UNDETERMINED else None
    groups = [_with_the_place(asker, g, idx) for g, (_, _, idx) in zip(groups, found)]
    note = TEXTS["sample"].format(asked=len(asked), given=len(xy)) if sampled else None
    change = None
    if heights:
        change = [None] * len(xy)
        for g, (_, _, idx) in zip(groups, found):
            for i, k in zip(g.points, idx if g.height == CONVERTED else ()):
                change[i] = round(float(asker.change(k)), 6)
        if heights != TWO_KINDS:
            back = None if hundred is None else dict(zip(asked.tolist(), hundred.tolist()))
            groups = [_before_the_position(asker, heights, systems, parts, back, g, idx) for g, (_, _, idx) in zip(groups, found)]
    return CheckResult(status, tuple(groups), points_asked=len(asked), reason=reason, note=note, height_change_m=change and tuple(change), **facts, **metres)


def _before_the_position(asker, kind, systems, parts, back, g, idx) -> CheckGroup:
    """A group with one sentence on the height before its message, where the answer is about the position only. `back` is what becomes of a
    height of 100 at each point given, None where pyproj makes no Transformer for the pair with its heights."""
    if g.status == UNDETERMINED:
        return g
    T, advice = TEXTS, g.advice
    came = [back[i] for i in g.points if math.isfinite(back[i])] if back else []
    if kind == ELLIPSOID_HEIGHTS:
        said = [T["ellipsoid_heights"]]
    elif kind == SAME_HEIGHTS:
        should = 100 * _up(systems[0]) / _up(systems[1])
        same, number, what, say = _becomes(systems, max(came, key=lambda v: abs(v - should), default=should))
        how = "same_but_changed" if not same else "in_another_unit" if what else "nothing_to_convert"
        said = [T["same_heights"].format(zero=_zero(_height_system(systems[0])), becomes=T[how].format(**say))]
    else:
        advice, sides = "ask_with_heights", list(zip(systems, parts, ("the_source", "the_target")))
        far = max(came, key=lambda v: abs(v - 100), default=100.0)
        without = [_called(crs, side) if crs.name in ("unknown", "unnamed", "") else _with_code(crs) for crs, _, side in sides if _height_system(crs) is None]
        which = T["one_has" if len(without) == 1 else "both_have"].format(system=without[0], other=without[-1])
        a, b = (_called(crs, side) if _height_system(crs) else _to_ask_with(part, _called(crs, side), asker.lon[idx], asker.lat[idx]) for crs, part, side in sides)
        said = [T["no_heights" if abs(far - 100) < SAME_M else "no_heights_changed"].format(which=_capital(which), got=_plain(far)), T["ask_again"].format(a=a, b=b), T["position_only"]]
    return replace(g, height=kind, advice=advice, message=" ".join((*said, g.message)))


def _to_ask_with(crs, called, lon, lat) -> str:
    """What to ask with instead of a horizontal system, where heights count: its version with three axes, if EPSG has one; else the compound
    systems EPSG registers with it for an area that holds the points, three at most, the smaller area first."""
    from pyproj import CRS
    from pyproj.database import query_crs_info
    from pyproj.enums import PJType
    from pyproj.transformer import AreaOfInterest
    code = crs.to_3d().to_authority("EPSG", 100) if crs.is_geographic else None
    if code:
        return TEXTS["above_an_ellipsoid"].format(system=":".join(code))
    found = []
    for info in query_crs_info(auth_name="EPSG", pj_types=[PJType.COMPOUND_CRS], area_of_interest=AreaOfInterest(*_box(lon, lat)), contains=True):
        flat, height = CRS(f"EPSG:{info.code}").sub_crs_list[:2]
        if flat.equals(crs, ignore_axis_order=True):
            a = info.area_of_use
            found.append((((a.east - a.west) % 360 or 360) * (a.north - a.south), int(info.code), f"EPSG:{info.code} ({height.name.strip()})"))
    names = [name for _, _, name in sorted(found)[:3]]
    return ", ".join(names[:-1]) + " or " + names[-1] if len(names) > 1 else names[0] if names else TEXTS["with_a_height_system"].format(system=called)


@dataclass(frozen=True)
class _Route:
    """The other route for the points of a group: its operation, or the two of two steps; its result at each point; the side on
    which a related system stands in for the one asked for; whether the message has named it as the way, with its files; and
    whether it is the pair without heights. Or only `none`: why there is no number."""
    ops: tuple = ()
    to: dict = field(default_factory=dict)
    side: str | None = None
    is_the_way: bool = False
    none: str | None = None
    beside: bool = False


def _route(asker, used: _Op, v: _Verdict, way, network) -> _Route:
    """What the operation in use is compared with. The alternative the status names, if its files are at hand; for a
    ballpark operation without that, the way check found; else nothing, and the reason."""
    T, alt = TEXTS, v.alternative
    if v.lacks is not None:
        return _Route(none=_no_value([v.lacks[0]], v.lacks[1]))
    by_way = () if way is None or not used.ballpark else way.gives if isinstance(way.gives, tuple) else (way.gives,)
    if alt is not None and alt.op.usable:
        return _Route((alt.op,), asker.other, alt.side, alt.op.key == tuple(k for op in by_way for k in op.key))
    if by_way and v.status != "grid_used":
        return _Route(by_way, way.to, is_the_way=True)
    if v.status in ("no_datum_change", "grid_used"):
        return _Route(none=T["none_" + v.status])
    if v.gap is not None and alt is None:
        return _Route(none=_no_value(v.gap.op.grids, v.gap_ends))
    if alt is not None:
        lost = alt.op.missing
        how = (_how(alt.op) if alt.op.elsewhere or alt.op.without_address
               else _them(lost, T["how_fetch_network_on" if network else "how_fetch_or_network"]).format(commands=_commands(lost)))
        return _Route(none=T["none_not_at_hand"].format(files=_files(lost), how=how))
    return _Route(none=T["none_known"])


def _by_position(asker, used: _Op, v: _Verdict, idx) -> list:
    """The points of a group, split by what the pair without heights says of the position there: [(points, None or (a word for it, its operation))].

    It is asked where the operation in use, or the one the status points at, has a ballpark step for the position: INSTEAD if its own
    operation has none and an area of use that holds the point, else a word for why not. And where both operations have a stated accuracy: APART if
    their results lie farther apart than the two figures together, for then check cannot tell which of the two holds."""
    to_come = v.alternative is not None and v.alternative.op.ballpark
    if not asker.heights or not (used.ballpark or to_come or used.accuracy is not None):
        return [(idx, None)]
    said = {}
    for i in map(int, idx):
        op, _ = asker.beside(i)
        said[i] = "nothing" if op is None else "ballpark" if op.ballpark else INSTEAD if bool(op.holds(asker.lon[i], asker.lat[i])) else "outside", op
    if not (used.ballpark or to_come):
        both = np.array([i for i, (word, op) in said.items() if word == INSTEAD and op.accuracy is not None], dtype=int)
        ruler = asker.ruler = asker.ruler or _Ruler(asker)
        metres = np.zeros(len(both))
        if len(both) and ruler.back is not None:
            here, there, good, _ = ruler.places(both, _beside_route(asker, both))
            metres = np.where(good, ruler.between(here, there), 0.0)
        far = {int(i) for i, m in zip(both, metres) if m > used.accuracy + said[int(i)][1].accuracy}
        said = {i: (APART, op) if i in far else None for i, (_, op) in said.items()}
    parts = {}
    for i, beside in said.items():
        parts.setdefault(beside and (beside[0], beside[1] and beside[1].key), (beside, []))[1].append(i)
    return [(np.array(part), beside) for beside, part in parts.values()]


def _beside_route(asker, idx) -> _Route:
    """The pair without heights as the other route."""
    return _Route((asker.beside(int(idx[0]))[0],), {int(i): asker.beside(int(i))[1] for i in idx}, beside=True)


def _no_value(grids, ends=False) -> str:
    return _capital(_them(grids, TEXTS["none_part_value" if ends else "none_no_value"]).format(files=_files(grids) if grids else "the other route"))


def _groups(asker, default, unsettled, network) -> list:
    """The groups of the asker's points, by their place among them, each with the other route for its points."""
    out, failed, nowhere, by_op, asks = [], [], [], {}, {}
    runs = ((default, (asker.source, asker.target)),)
    does = asker.by_date(runs, np.arange(len(asker.xy)))
    for i in range(len(asker.xy)):
        if not (math.isfinite(asker.lon[i]) and math.isfinite(asker.lat[i])):
            nowhere.append(i)
            continue
        op, to = asker.used(default, (asker.source, asker.target), *asker.xy[i])
        instead = asker.without_date(runs, i) if does.counts[i] else None
        if instead and asker.epoch is None and (op is None or op.holds(asker.lon[i], asker.lat[i])):
            asks.setdefault(instead, []).append(i)
        elif op is None:
            failed.append(i)
        else:
            asker.in_use[i] = to
            by_op.setdefault((op.key, instead), (op, instead, []))[2].append(i)
    for instead, idx in asks.items():
        out.append((unsettled(idx, " ".join(_ask_for_the_date(asker, instead, does.of(idx), idx))[:-1], "ask_with_epoch"), None))
    if nowhere:
        out.append((unsettled(nowhere, TEXTS["no_place"].format(points=_these(nowhere))), None))
    if failed:
        said = asker.why_not(default, *asker.xy[failed[0]])
        files = list(dict.fromkeys(re.findall(r"Grid (\S+) is not available", said)))
        why = TEXTS["why_network"] if "network" in said.lower() else TEXTS["why_only_best"].format(files=_files(files)) if files else ""
        if asker.heights and not why:                        # the height takes the position along, and the pair without heights has it
            for words, text in (("grid", "why_no_height"), ("no operation matching", "why_no_operation")):
                there = [i for i in failed if words in asker.why_not(default, *asker.xy[i]).lower() and asker.beside(i)[0] is not None]
                if there:
                    out.append((unsettled(there, TEXTS["no_coordinates"].format(points=_these(there), why=TEXTS[text].format(**_parts_called(asker))), "leave_the_height"), None))
                failed = [i for i in failed if i not in there]
        if failed:
            out.append((unsettled(failed, TEXTS["no_coordinates"].format(points=_these(failed), why=why)), None))
    same = {}
    for op, instead, idx in by_op.values():
        idx = np.array(idx)
        outside = np.zeros(len(idx), bool) if op.box is None else ~op.holds(asker.lon[idx], asker.lat[idx])
        flag = dict(zip(idx.tolist(), outside.tolist()))
        parts = asker.by_place(idx) if op.changes_datum else [(idx, ())]
        for part, found in parts:
            verdicts = _settle(asker, op, part, found)
            for i, v, needs in zip(part, verdicts, _alternatives_by_date(asker, part, verdicts)):
                key = (op.key, instead, needs, v.status, flag[int(i)], v.lacks, v.gap_ends) + tuple(c and (c.op.key, c.side) for c in (v.alternative, v.missing, v.gap))
                same.setdefault(key, (op, v, flag[int(i)], instead, []))[4].append(int(i))
    for op, v, outside, instead, idx, beside in ((*g[:4], *part) for g in same.values() for part in _by_position(asker, *g[:2], np.array(sorted(g[4])))):
        ways = [(idx, None)]
        if (op.ballpark or v.status == "better_installed") and not (asker.heights and op.ballpark):              # there the pair without heights has the position
            wanted = v.alternative.op if v.status == "better_installed" else None
            ways = _find_way(asker, idx, wanted)
            if (op.ballpark or op.hands_on) and wanted is not None and any(w is None for _, w in ways):        # not that one: then any that passes
                ways = _find_way(asker, idx, None)
            if asker.moving and asker.epoch is None:         # none was found without a date: one can need it
                ways = [w for part, way in ways for w in ([(part, way)] if way is not None else _find_way(asker, part, None if op.ballpark or op.hands_on else wanted, asker.when))]
        for part, way, way_does in _ways_by_date(asker, ways):
            advice, sentences = _message(asker, op, v, outside, part, way, network)
            route = _route(asker, op, v, way, network)
            if asker.heights:
                advice, sentences = _on_the_height(asker, default, op, part, beside, way, advice, sentences)
                if op.ballpark and beside[0] != INSTEAD:
                    route = _Route(none=TEXTS["none_beside_" + beside[0]])
                elif op.ballpark or (beside and beside[0] == APART):
                    route = _beside_route(asker, part)
            said, counts = _on_the_date(asker, part, instead, does.of(part), v, way, way_does, route)
            sentences += said
            if counts and asker.epoch is None and route.none is None:
                route = _Route(none=TEXTS["none_needs_date"])
            other = v.alternative
            names = {} if other is None or other.side is None else {other.side + "_crs": asker.related[0]["related"]}
            gives = None if way is None else way.gives.public() if len(way.code) == 1 else _joined(way.gives)
            group = CheckGroup(tuple(int(i) for i in part), v.status, op.ballpark, bool(outside), v.lacks is not None, op.public(), other.op.public(**names) if other else None,
                               advice, " ".join(sentences), way.code if way else None, gives, height=(NOT_CONVERTED if op.hands_on else CONVERTED) if asker.heights else None)
            out.append((group, route))
    return out


# ------------------------------------------------------------------------------------------------- the date
def _alternatives_by_date(asker, idx, verdicts) -> list:
    """For each of these points whether the date counts for the alternative of its verdict. One whose file is missing cannot be run: there the dates in its definition tell."""
    out = [False] * len(idx)
    for c in {id(v.alternative): v.alternative for v in verdicts if v.alternative is not None}.values():
        at = [k for k, v in enumerate(verdicts) if v.alternative is c]
        for k, counts in zip(at, [bool(c.op.dates)] * len(at) if c.run is None or c.op.missing else asker.by_date(((c.run, None),), idx[at], c.side).counts.tolist()):
            out[k] = counts
    return out


def _ways_by_date(asker, ways):
    """The ways, their points split by whether the date counts for the way, and what it does there."""
    for idx, way in ways:
        does = asker.by_date(way.runs, idx) if way is not None else None
        if does is None or does.counts.all() or not does.counts.any():
            yield idx, way, does
        else:
            for which in (does.counts, ~does.counts):
                yield idx[which], way, does.of(which)


def _ask_for_the_date(asker, instead, does, idx) -> list:
    """The sentences where the result of the operation in use depends on the date, and none was given."""
    T = TEXTS
    makes = _makes("as_an_example", does, idx, year=f"{asker.when:g}") if (does.metres > SAME_M).any() else ""
    of, rule, why = _which_coordinates(asker)
    return [T["needs_date"].format(of=of, rule=rule), *why, _without_the_date("a date" if why else "one", instead, makes), T["ask_with_epoch"].format(with_the_date=T["with_the_date"])]


def _on_the_date(asker, idx, instead, does, v, way, way_does, route) -> tuple:
    """The sentences on the date for a group that has an operation, and whether the date counts for one of the two routes that are compared. `instead` and `does`
    are about the operation in use: what pyproj takes without the date, None where it plays no part, and what that makes. Of the other routes the message
    names, the way, the pair without heights and the alternative, the first for which it counts gets a sentence."""
    T, given = TEXTS, None if asker.epoch is None else f"{asker.epoch:.10g}"
    others, alt = [], v.alternative
    if way is not None:
        others.append((T["the_way_above"], way.runs, dict(), way_does, route.to is way.to))
    if route.beside:
        others.append((T["the_pair_without_heights"], ((asker._flat, asker.parts),), dict(flat=True), None, True))
    if alt is not None and alt.run is not None and not alt.op.missing:
        pair = tuple(asker.related[2] if alt.side == name else crs for name, crs in (("source", asker.source), ("target", asker.target)))
        others.append((_capital(alt.op.named()), ((alt.run, pair),), dict(side=alt.side), None, route.to is asker.other))
    counts, other = instead is not None, None
    for called, runs, how, seen, compared in others:
        seen = seen or asker.by_date(runs, idx, **how)
        if seen.counts.any():
            other, counts = other or (called, runs, how, seen), counts or compared
    lost = T["the_missing_one"].format(grids="grids" if len(alt.op.missing) > 1 else "grid") if alt is not None and alt.op.missing and alt.op.dates else None
    if given is None:
        route, (of, rule, why) = other[0] if other else lost, _which_coordinates(asker)
        return [T["route_needs_date"].format(route=route, of=of, rule=rule, with_the_date=T["with_the_date"]), *why] if route else [], counts

    x = "x, y, z" if asker.three else "x, y"
    say, s = dict(epoch=given, points=_these(idx), example=f"{x}, t = transformer.transform({x}, tt={f'[{given}] * len(x)' if asker.many else given})"), []
    if instead is not None:
        s += [T["holds_for"].format(**say), _without_the_date("it", instead, _makes("that_makes", does, idx))]
    if other:
        called, runs, how, seen = other
        say.update(route=called, both=T["both_steps"] if len(runs) > 1 else "")
        if s:
            number = _makes(None, seen, idx)
            s.append(T["route_too" if number else "route_too_unmeasured"].format(**say, number=number))
        else:
            s += [T["route_holds_for"].format(**say), _without_the_date("it", asker.without_date(runs, idx[0], **how), _makes("that_makes", seen, idx))]
    if s:
        return s, True
    s = [T["date_no_part_but" if lost else "date_no_part"].format(**say, alt=lost and lost[0].lower() + lost[1:])]
    if any(_is(crs, "EPSG:4326") or _is_based_on(crs, "EPSG:4326") for crs in asker.parts):
        s.append(T["all_of_wgs_84"])
    elif len(asker.moving) == 1:
        s.append(T["movement_left_out"].format(moving=_called_moving(asker), still=next(_datum_called(crs) for crs in asker.parts if crs is not asker.moving[0])))
    return s, False


def _called_moving(asker) -> str:
    """The system or the two whose coordinates move with the ground."""
    return " and ".join(dict.fromkeys(map(_datum_called, asker.moving)))


def _which_coordinates(asker) -> tuple:
    """For a sentence that asks for the date: the system or the two whose coordinates move with the ground, which date that is as a rule, and nothing more; or where neither does
    the date that such coordinates come with, whenever they were measured, and the sentence that says why it is asked for."""
    return (f" in {_called_moving(asker)}", TEXTS["rule_moving"], []) if asker.moving else ("", TEXTS["rule_still"], [TEXTS["rates_between"]])


def _without_the_date(one, instead, makes) -> str:
    """What pyproj does without a date, and what that makes."""
    name, dates = instead[0], [f"{d:.10g}" for d in instead[1]]
    if name == ():
        return TEXTS["without_nothing"].format(one=one)
    key = "without_another" if name else "without_references" if len(dates) > 1 else "without_reference"
    listed = f"{', '.join(dates[:-1])} and {dates[-1]}" if len(dates) > 1 else "".join(dates)
    return TEXTS[key].format(one=one, op=name, dates=listed, makes=makes)


def _makes(text, does, idx, **more) -> str:
    """How many metres the date makes at these points, in one of TEXTS or as a number alone; nothing where they cannot be told."""
    if not np.isfinite(does.metres).all():
        return ""
    low, high = _m(does.metres.min()), _m(does.metres.max())
    number = low if low == high else TEXTS["low_to_high"].format(low=low, high=high)
    if text is None:
        return number
    return TEXTS[text].format(number=number, points=_these(idx), **more) + (TEXTS["and_in_the_height"].format(number=_m(does.up.max())) if (does.up > SAME_M).any() else "")


# ------------------------------------------------------------------------------------------------- the metres
class _Ruler:
    """Measures between results in the target system, on its ellipsoid. Both results of a point are turned back into longitude
    and latitude in the same way, so that what PROJ's inverse adds to both drops out of the difference."""

    def __init__(self, asker):
        from pyproj import Transformer
        from pyproj.exceptions import ProjError
        self.asker, target = asker, asker.parts[1]
        base, self.unit, self.greenwich = _base(target)
        try:
            self.back, self.forth = (Transformer.from_crs(a, b, always_xy=True) for a, b in ((target, base), (base, target)))
        except ProjError:                                    # PROJ has only the way there for some projections, Wagner VII for one
            self.back = None
        self.geod = target.get_geod()
        self.metres = _metres_per_unit(target)

    @staticmethod
    def run(transformer, xy) -> np.ndarray:                  # lists: some versions of pyproj take an array of one for a number
        return np.array(transformer.transform(xy[:, 0].tolist(), xy[:, 1].tolist(), errcheck=False), dtype=float).T

    def between(self, p, q) -> np.ndarray:
        """The geodesic distance between places given in degrees, row by row; nan where one is not finite."""
        out, ok = np.full(len(p), np.nan), np.isfinite(p).all(axis=1) & np.isfinite(q).all(axis=1)
        if ok.any():
            out[ok] = self.geod.inv(*(v[ok, k].tolist() for v in (p, q) for k in (0, 1)))[2]
        return out

    def turned_back(self, xy) -> tuple:
        """Results in the target system as places in degrees, and by how many metres the way there and back moves each of them."""
        back = self.run(self.back, xy)
        with np.errstate(invalid="ignore"):
            return back * self.unit, (self.run(self.forth, back) - xy) * self.metres

    def moved(self, first, second, side) -> tuple:
        """For two results of one route at the same points, rows of x, y and a height if there is one: whether they lie more than SAME_M apart, and how many
        metres they do, in the position and in the height. Where PROJ's inverse is not good enough the coordinates tell whether, and the number is nan."""
        a, b, metres = first[:, :2], second[:, :2], np.full(len(first), math.nan)
        with np.errstate(invalid="ignore"):
            up = np.abs(second[:, 2] - first[:, 2]) * abs(_up(self.asker.target)) if first.shape[1] > 2 else np.zeros(len(first))
            far = np.hypot(*(a - b).T) * self.metres > SAME_M
            if side == "target":                             # results in the related system, in degrees
                metres = self.between(a, b)
            elif self.back is not None:
                (p, there), (q, here) = self.turned_back(a), self.turned_back(b)
                metres = np.where(np.hypot(*(there - here).T) <= ALLOWANCE_M / 2, self.between(p, q), math.nan)
            far = np.where(np.isfinite(metres), metres > SAME_M, far) | (up > SAME_M) | (np.isfinite(a).all(axis=1) != np.isfinite(b).all(axis=1))
        return far, np.round(metres, 6), np.round(up, 6)

    def places(self, idx, route) -> tuple:
        """Where the two results lie for each of these points, in degrees, and which of them can be compared. Two signs tell that
        PROJ's inverse is not good enough: the way there and back moves the two by different amounts, or it leads elsewhere."""
        nowhere = (math.nan, math.nan)
        first, second = (np.array([to.get(int(i), nowhere)[:2] for i in idx], dtype=float) for to in (self.asker.in_use, route.to))
        if route.side == "target":                           # the result is in the related system: the two are taken as equal
            second = self.run(self.forth, second / self.unit)
        here = np.column_stack([self.asker.lon[idx], self.asker.lat[idx]])
        places, moved, near = [], [], []
        for place, off in map(self.turned_back, (first, second)):
            moved.append(off)
            places.append(place)
            with np.errstate(invalid="ignore"):
                near.append(self.between(place + (self.greenwich, 0.0), here) <= FAR_M)
        with np.errstate(invalid="ignore"):
            good = near[0] & near[1] & (np.hypot(*(moved[0] - moved[1]).T) <= ALLOWANCE_M / 2)
        return places[0], places[1], good, np.isfinite(second).all(axis=1)


def _in_metres(asker, found, given, sampled, tolerance) -> tuple:
    """The groups with what stands behind their numbers, and the fields of the result in metres. `found` has for each group its
    points by their place among those given, the other route, and the same points by their place among the asker's."""
    T = TEXTS
    position, reason = np.full(given, math.nan), [T["none_not_asked"].format(most=MOST_POINTS)] * given
    places, member, ruler = (np.full((given, 2), math.nan), np.full((given, 2), math.nan)), np.full(given, -1), None
    allowance = np.full(given, ALLOWANCE_M)                  # for a verdict on the position
    entry = asker.related[0] if asker is not None and asker.related else None
    for k, (g, route, idx) in enumerate(found):
        at = np.array(g.points)
        member[at] = k
        none = g.message if route is None else route.none
        if none is None:
            ruler = ruler or asker.ruler or _Ruler(asker)
            none = T["none_no_inverse"] if ruler.back is None else None
        why = [none] * len(at)
        if none is None:
            places[0][at], places[1][at], good, value = ruler.places(idx, route)
            position[at] = np.round(np.where(good, ruler.between(places[0][at], places[1][at]), math.nan), 6)
            why = [None if there and ok else T["none_inverse"].format(allowance=_m(ALLOWANCE_M)) if there else _no_value(_grids(route.ops))
                   for ok, there in zip(np.isfinite(position[at]), value)]
            if route.side is not None:
                allowance[at] += entry["position_m"]         # as for a distance: what the two systems can differ
            elif not all(op.grids for op in route.ops):      # without a grid the other route is itself only as good as it is stated
                stated = _stated(route.ops)
                allowance[at] += math.inf if stated is None else stated
        for i, w in zip(at.tolist(), why):
            reason[i] = w

    pairs = max(given - 1, 0)
    distance, apart = np.full(pairs, math.nan), np.full(pairs, ALLOWANCE_M)
    if sampled:
        none = [T["none_too_many"].format(most=MOST_POINTS)] * pairs
    else:
        both = np.isfinite(position[:-1]) & np.isfinite(position[1:]) & (member[:-1] == member[1:])
        if both.any():
            by_one, by_other = (ruler.between(p[:-1][both], p[1:][both]) for p in places)
            distance[both] = np.round(by_one - by_other, 6)
            related = np.array([found[m][1].side is not None for m in member[:-1][both]])
            apart[both] += np.where(related, by_one * (entry["distance_rate"] if entry else 0.0), 0.0)
        none = [None if ok else T["none_other_group"] if m != n else reason[j] if reason[j] == reason[j + 1] else T["none_at_one"]
                for j, (ok, m, n) in enumerate(zip(both, member[:-1], member[1:]))]

    groups = []
    for k, (g, route, _) in enumerate(found):
        at = np.array(g.points)
        inside = np.nonzero((member[:-1] == k) & (member[1:] == k))[0] if not sampled else np.zeros(0, dtype=int)
        numbers = position[at], allowance[at], distance[inside], apart[inside]
        more, words = dict(position_verdict=_judge(*numbers[:2], tolerance), distance_verdict=_judge(*numbers[2:], tolerance)), []
        if np.isfinite(position[at]).any():
            related = entry if route.side is not None else None
            more.update(kind=WITH_GRID if _grids(route.ops) else WITHOUT_GRID, allowance_m=ALLOWANCE_M, relative_to=_relative_to(route.ops))
            words = _metres_in_words(g, route, related, position[at], distance[inside])
            if tolerance is not None:
                words += _verdicts_in_words(related, route, *numbers, tolerance, sampled) + _sentences(_way_against(g, tolerance))
        elif tolerance is not None:
            first, *rest = [T["no_verdict"]] if g.status == UNDETERMINED else _stated_against(g, tolerance) + _way_against(g, tolerance)
            words = [T["for_tolerance"].format(tolerance=f"{tolerance:g} m", said=first), *_sentences(rest)]
        groups.append(replace(g, message=" ".join([g.message, *words]), **more))
    asked = member >= 0
    fields = dict(position_difference_m=_numbers(position), position_reason=tuple(reason), distance_difference_m=_numbers(distance), distance_reason=tuple(none),
                  tolerance_m=tolerance, position_verdict=_judge(position[asked], allowance[asked], tolerance), distance_verdict=_judge(distance, apart, tolerance))
    return groups, fields


def _judge(numbers, allowances, tolerance) -> str | None:
    """One verdict for numbers of which some can be missing (nan)."""
    if tolerance is None:
        return None
    with np.errstate(invalid="ignore"):
        if (np.abs(numbers) - allowances > tolerance).any():
            return BEYOND
        return WITHIN if len(numbers) and (np.abs(numbers) + allowances <= tolerance).all() else NOT_SHOWN


def _numbers(values) -> tuple:
    return tuple(None if math.isnan(v) else v for v in values.tolist())


def _grids(ops) -> tuple:
    """The grid files of the operations of a route, each once."""
    return tuple({g.name: g for op in ops for g in op.grids}.values())


def _relative_to(ops) -> RelativeTo:
    paths = {name: path for op in ops for name, path in op.paths.items()}
    grids = tuple(GridRead(g.name, _sha256(paths[g.name]) if g.installed else None, None if g.installed else g.url) for g in _grids(ops))
    return RelativeTo(" + ".join(n for op in ops for n in op.names), _stated(ops), grids)


def _stated(ops) -> float | None:
    """The stated accuracy of the operations of a route together, None if one of them has none."""
    accuracy = [op.accuracy for op in ops]
    return None if None in accuracy else round(sum(accuracy), 6)


def _sha256(path) -> str:
    about = os.stat(path)
    return _sha256_of(path, about.st_size, about.st_mtime_ns)


@functools.lru_cache(maxsize=256)
def _sha256_of(path, size, changed) -> str:                  # once for a file, as long as it stays as it is
    from hashlib import sha256
    h = sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def _m(metres) -> str:
    """The size of a length in words: from a decimetre on in metres, below that in millimetres."""
    v = abs(float(metres))
    return f"{v:.3f} m" if v >= 0.1 else f"{v * 1000:.1f} mm" if v >= 0.001 else f"{v * 1000:.2g} mm"


def _span(numbers) -> str:
    """The sizes of some numbers on one line: one or two of them, or the smallest and the largest with the median."""
    v = np.abs(numbers)
    return " and ".join(_m(x) for x in v) if len(v) < 3 else f"{_m(v.min())} to {_m(v.max())}, median {_m(np.median(v))}"


def _metres_in_words(g, route, entry, position, distance) -> list:
    """The numbers of a group, in sentences. `entry` is that of the related systems, None where the status is another."""
    T, shown, files = TEXTS, np.abs(position[np.isfinite(position)]), _grids(route.ops)
    points = _these(g.points) if len(shown) == len(position) else T["some_points"].format(k=len(shown), n=len(position))
    if len({_m(v) for v in shown}) == 1:
        lie = T["at_all"].format(number=_m(shown[0]), points=points)
    elif len(position) == 2:
        lie = T["at_two"].format(number=_m(shown[0]), second=_m(shown[1]))
    else:
        lie = T["at_many"].format(low=_m(shown.min()), high=_m(shown.max()), median=_m(np.median(shown)), points=points)
    say = dict(other=_named(" + ".join(n for op in route.ops for n in op.names)), apart=lie, with_files=T["with_files"].format(files=_files(files)) if files else "",
               and_files=T["and_files"].format(files=_files(files)) if files else "")
    if entry is None:
        s = [T["apart_beside" if route.beside else "apart_way" if route.is_the_way else "apart_positions" if g.height else "apart"].format(**say)]
    else:
        s = [T["apart_related_to" if route.side == "target" else "apart_related_from"].format(
            **say, op=_named(g.operation.name), asked=entry["asked_name"], related_name=entry["related_name"], ground=entry["ground"], coincide=entry["coincide_m"])]
    d = distance[np.isfinite(distance)]
    if len(position) == 2 and len(d) == 1:
        s.append(T["same_distance"].format(allowance=_m(ALLOWANCE_M)) if abs(d[0]) <= ALLOWANCE_M else
                 T["one_distance"].format(number=_m(d[0]), longer=T["longer" if d[0] > 0 else "shorter"]))
    elif len(d):
        s.append(T["many_distances"].format(number=_m(np.abs(d).max())))
    return s


def _verdicts_in_words(entry, route, position, allowance, distance, apart, tolerance, sampled) -> list:
    """The verdicts of a group that has numbers, in sentences."""
    T, say, stated = TEXTS, {}, _stated(route.ops)
    of_itself = entry is None and not all(op.grids for op in route.ops)         # the verdict on the position allows for what the other route is stated at
    for what, numbers, extra, unit in (("position", position, allowance, "points"), ("distance", distance, apart, "pairs")):
        many = len(numbers) > 1
        with np.errstate(invalid="ignore"):
            beyond = int((np.abs(numbers) - extra > tolerance).sum())
        why = ("why_missing" if np.isnan(numbers).any() else "why_close" if entry is None else "why_close_related") if len(numbers) else "why_too_many" if sampled else "why_one_point"
        if why == "why_close" and what == "position" and of_itself:
            why = "why_way_not_stated" if stated is None else "why_close_way"
        say[what] = T[_judge(numbers, extra, tolerance)].format(
            why=T[why].format(most=MOST_POINTS, accuracy=stated, route=T["way_above" if route.is_the_way else "other_route"]),
            all_of=T["all_" + unit] if many else "", some_of=T[f"some_{unit}_beyond"].format(k=beyond, n=len(numbers)) if many else "")
    s = [T["verdicts"].format(tolerance=f"{tolerance:g} m", **say)]
    if entry is not None:
        s.append(T["related_allows"].format(position=entry["position_m"], rate=entry["distance_rate"] * 1e6))
    return s + [T["ground"]]


def _stated_against(g, tolerance, short="") -> list:
    """What is said of the tolerance in a group that has no number in metres, clause by clause: the first of these that applies. It is
    no verdict, those of such a group are "not shown". With `short`, "_short", as the last line in words has it."""
    T = TEXTS
    if g.status == "no_datum_change":
        return [T["exact" + short]]
    if g.ballpark or g.operation.accuracy_m is None:         # a ballpark operation has none, also where PROJ 9.5.1 writes 0 m for it
        return [T["not_stated" + short]]
    if g.outside_area or g.no_grid_value:
        return [T["stated_elsewhere" + short].format(points=_these(g.points))]
    size = ("within it", "more than that") if short else ("within it", "more")
    said = [T["stated" + short].format(accuracy=g.operation.accuracy_m, size=size[_more(g.operation, tolerance)])]
    if g.status == "grid_missing" and not _needs_the_date(g):
        lost = [f for f in g.alternative.grids if not (f.installed or f.read_by_proj)]
        said.append(T["stated_with_grid" + short].format(grids="grids" if len(lost) > 1 else "grid", accuracy=g.alternative.accuracy_m, size=size[_more(g.alternative, tolerance)]))
    return said + [T["estimate" + short]]


def _way_against(g, tolerance, short="") -> list:
    """The same for the way around a ballpark operation, where the message names one."""
    if not (g.ballpark and g.way) or _needs_the_date(g, TEXTS["the_way_above"]):
        return []
    if g.way_gives.accuracy_m is None:
        return [TEXTS["way_not_stated" + short]]
    size = ("within it", "more than that") if short else ("within the tolerance", "more than the tolerance")
    return [TEXTS["way_stated" + short].format(accuracy=g.way_gives.accuracy_m, size=size[_more(g.way_gives, tolerance)])]


def _needs_the_date(g, route="") -> bool:
    """Whether the message of a group asks for the date, for the route it begins that sentence with if one is named."""
    return route + TEXTS["route_needs_date"].split("{of}")[0].split("{route}")[1] in g.message


def _more(op: CheckOperation, tolerance) -> bool:
    """Whether a stated accuracy is more than the tolerance. It is kept to six decimals, so the tolerance is taken with as many: equal is within."""
    return op.accuracy_m > round(tolerance, 6)


def _sentences(clauses) -> list:
    return [c[0].upper() + c[1:] + "." for c in clauses]


def _joined(two) -> CheckOperation:
    """Two operations, one after the other, as one."""
    a, b = (o.public() for o in two)
    scope = " ".join(f"{o.name}: {o.scope}" for o in (a, b) if o.scope) or None
    return CheckOperation(f"{a.name} + {b.name}", a.codes + b.codes, round(a.accuracy_m + b.accuracy_m, 6), scope, None,
                          a.uses_grid or b.uses_grid, a.grids + tuple(g for g in b.grids if g not in a.grids))


def _projs_words(e) -> str:
    """What PROJ said when it made no Transformer, without pyproj's frame around it."""
    m = re.search(r"Internal Proj Error: (?:\w+: )?([^.()]*(?:\([^()]*\))?)", str(e))
    text = m.group(1).strip() if m else ""
    return f": {text}" if text and not re.search(r"\b(error|wrong|bug|fault|fails|ignores|overlooks|skips|silently)\b", text, re.I) else ""
