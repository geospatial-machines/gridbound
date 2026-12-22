"""Worked example 2, a direction and a distance. A boundary line of 250 m in London, in British National
Grid, converted to WGS 84 / UTM zone 30N with the 7-parameter operation, not with OSTN15. How far can its
direction and its length be off, relative to the grid?"""
import math

from gridbound import direction_bound, distance_bound

a, b = (530000.0, 180000.0), (530250.0, 180000.0)
question = dict(source_crs=27700, target_crs=32630, operation="OSGB36 to WGS 84 (6)", point_a=a, point_b=b)
d = direction_bound(**question)
s = distance_bound(**question)
print(f"length of the line            {d.length_m:.0f} m")
print(f"bound on the direction        {d.bound_arcsec:.1f} seconds of arc ({d.bound_rad:.2e} rad)")
print(f"  that is, across the line    {1000 * d.bound_rad * d.length_m:.1f} mm at its far end")
print(f"bound on the length           {1000 * s.bound_m:.1f} mm")
print(f"kind                          {d.kind}")
print(f"relative to                   {d.relative_to.name}")
print(f"direction within 10 seconds?  {d.within(math.radians(10 / 3600))}")
print(f"length within 5 mm?           {s.within(0.005)}")
