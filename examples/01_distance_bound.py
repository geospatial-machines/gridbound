"""One bound: two points 100 m apart near Ghent, Belgian Lambert 72 to Lambert 2008,
transformed with the 7-parameter operation instead of the NGI grid."""
from gridbound import distance_bound

r = distance_bound(
    source_crs=31370, target_crs=3812,
    operation="BD72 to ETRS89 (2)",                     # or its EPSG code, 15928
    point_a=(105000.0, 195000.0), point_b=(105100.0, 195000.0),
)
print(f"length in the source system   {r.length_m:.1f} m")
print(f"bound on the distance error   {r.bound_m * 1000:.3f} mm")
print(f"largest local rate on the way {r.rate_ppm:.2f} ppm")
print(f"kind                          {r.kind}")
print(f"relative to                   {r.relative_to.name}")
print(f"                              sha256 {r.relative_to.sha256[:16]}...")
print(f"table                         {r.table_version}")
print(f"within 1 cm?                  {r.within(0.01)}")
print(f"within 0.1 mm?                {r.within(0.0001)}")
