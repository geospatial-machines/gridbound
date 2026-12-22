"""What the library holds, and the information it gives per operation (not a bound):
the stated accuracy, the largest position difference from the grid, and the EPSG scope of both operations."""
from gridbound import available

ops = available()
print(f"{len(ops)} operations with a table\n")
for o in ops:
    if o.source_crs in ("EPSG:31370", "EPSG:28992", "EPSG:28355"):
        print(f"{o.operation}  [{o.operation_code}]   {o.source_crs} to {o.target_crs}")
        print(f"    stated accuracy                    {o.stated_accuracy_m:g} m")
        print(f"    scope                              {o.operation_scope}")
        print(f"    reference                          {o.reference}  [{o.reference_code}], grid {o.grid.name}")
        print(f"    scope of the reference             {o.reference_scope}")
        print(f"    largest position difference        {o.largest_position_difference_m:.2f} m (information, not a bound)")
        print(f"    local rate, median and largest     {o.median_rate_ppm:.1f} and {o.largest_rate_ppm:.0f} ppm")
        print(f"    tables                             {', '.join(o.variants)}; {o.pairs_validated:,} validation pairs")
        print()
