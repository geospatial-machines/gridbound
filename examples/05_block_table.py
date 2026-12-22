"""The optional block table: the largest rate per block of about 10 km. Smaller, looser, validated on the
same pairs as the full table. It is used only when asked for."""
from gridbound import distance_bound

ch = dict(source_crs=21781, target_crs=25832, operation="CH1903 to ETRS89 (1)")
for name, a, b in (("Bern, 200 m", (600000.0, 200000.0), (600200.0, 200000.0)),
                   ("Zurich to Winterthur, 20 km", (683000.0, 247000.0), (697000.0, 261500.0))):
    full = distance_bound(**ch, point_a=a, point_b=b)
    block = distance_bound(**ch, point_a=a, point_b=b, table="block")
    print(f"{name}: full table {1000 * full.bound_m:.2f} mm, block table {1000 * block.bound_m:.2f} mm "
          f"({block.bound_m / full.bound_m:.1f} times looser)")
    print(f"    {full.table_version} / {block.table_version}")
