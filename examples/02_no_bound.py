"""When there is no bound, there is no number: `bound_m` is None and `reason` says why."""
from gridbound import distance_bound

ghent = (105000.0, 195000.0)
cases = {
    "a pair of systems without a table": dict(source_crs=31370, target_crs=25831, operation="BD72 to ETRS89 (2)", point_a=ghent, point_b=(105100.0, 195000.0)),
    "an operation without a table": dict(source_crs=31370, target_crs=3812, operation="BD72 to ETRS89 (1)", point_a=ghent, point_b=(105100.0, 195000.0)),
    "Baden-Württemberg, where only the block table ships": dict(source_crs=31467, target_crs=25832, operation="DHDN to ETRS89 (3)", point_a=(3513000.0, 5403000.0), point_b=(3513500.0, 5403000.0)),
    "the same question to the block table (a bound)": dict(source_crs=31467, target_crs=25832, operation="DHDN to ETRS89 (3)", point_a=(3513000.0, 5403000.0), point_b=(3513500.0, 5403000.0), table="block"),
    "Germany outside the state grids that ship (near Hanover)": dict(source_crs=31467, target_crs=25832, operation="DHDN to ETRS89 (3)", point_a=(3550000.0, 5800000.0), point_b=(3550500.0, 5800000.0), table="block"),
    "a point in the North Sea": dict(source_crs=31370, target_crs=3812, operation=15928, point_a=ghent, point_b=(35000.0, 245000.0)),
    "a point far outside the table": dict(source_crs=31370, target_crs=3812, operation=15928, point_a=ghent, point_b=(900000.0, 195000.0)),
    "a coordinate that is not a number": dict(source_crs=31370, target_crs=3812, operation=15928, point_a=ghent, point_b=(float("nan"), 195000.0)),
}
for what, kwargs in cases.items():
    r = distance_bound(**kwargs)
    print(f"{what}: bound_m={r.bound_m}, within(0.01)={r.within(0.01)}")
    print(f"    reason: {r.reason}")
