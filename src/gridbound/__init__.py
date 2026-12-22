"""gridbound: a bound, relative to a national grid, on the distance error of a coarse transformation.

    from gridbound import distance_bound
    r = distance_bound(31370, 3812, "BD72 to ETRS89 (2)", (105000.0, 195000.0), (105100.0, 195000.0))
    r.bound_m, r.reason, r.within(0.01)

Where the grid is at hand, use the grid: it gives the exact answer. See the README.
"""
from ._query import (GridRef, OperationInfo, Result, Results, area_bound, area_bounds, available, direction_bound,
                     direction_bounds, distance_bound, distance_bounds, grid_order, use_tables)

__version__ = "0.2.0"
__all__ = ["distance_bound", "distance_bounds", "direction_bound", "direction_bounds", "area_bound", "area_bounds", "available",
           "grid_order", "use_tables", "Result", "Results", "GridRef", "OperationInfo", "__version__"]
