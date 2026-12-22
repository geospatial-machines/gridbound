"""Worked example 1, an area. A parcel of one hectare near Bern was surveyed in the old Swiss system
(CH1903 / LV03) and its corners were converted to ETRS89 / UTM zone 32N with the 3-parameter operation, not
with the grid CHENyx06. By how much can its area differ from what the grid would have given?"""
from gridbound import area_bound

parcel = [(600000.0, 200000.0), (600100.0, 200000.0), (600100.0, 200100.0), (600000.0, 200100.0)]
r = area_bound(source_crs=21781, target_crs=25832, operation="CH1903 to ETRS89 (1)", vertices=parcel)
print(f"area in the source system     {r.area_m2:,.0f} m2")
print(f"bound on the area difference  {r.bound_m2:.2f} m2  ({1e6 * r.bound_m2 / r.area_m2:.0f} parts per million of the area)")
print(f"largest local rate on the way {r.rate_ppm:.1f} ppm")
print(f"kind                          {r.kind}")
print(f"relative to                   {r.relative_to.name}")
print(f"within 1 m2?                  {r.within(1.0)}")
print(f"within 0.1 m2?                {r.within(0.1)}   (False: not shown to be within; it does not say the difference is larger)")
