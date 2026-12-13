"""Search paths along the glacier history: traced and saved once per start cell and direction, then only followed during the glamodat runs.

The neighbourhood search of _distance_for_point (distance_calculation.py) walks from a feature cell along the glacier
history, towards the ice or away from it. The path depends only on the glacier history, the start cell and the
direction, not on the model frame, the run or the dated condition: these only decide where on the path the search
stops. So each path is traced once (trace_path) and kept in state.search_paths (get_path). The same paths give the
signed distance to the ice margin of every analysis frame (signed_margin_distance).
"""

import hashlib
import os
import warnings

import numpy as np
from netCDF4 import Dataset

# m; how far the search goes from the start cell (also the penalty distance if nothing matches)
max_search_distance = 5000


# version of the rule that traces the paths (saved in the paths file; a file of another version is traced again)
# 1: greedy walk, at most 2 n - 1 steps, ends at a dead end or the square window (2026-12-11)
# 2: greedy walk, steps back at dead ends, ends at max_search_distance from the start (2026-12-13)
path_rule_version = 2


def _best_unvisited_neighbour(pad, cell_j, cell_i, visited, direction):
    """Best of the 8 neighbours of (cell_j, cell_i) that is not visited, has a full 3x3 neighbourhood in the window and
    is not NaN: the lowest direction * glacier history (the highest history for direction -1). Ties: the first in
    row-major order, as np.argmin in the earlier _propose_next_cell. None if there is no such neighbour."""
    best, best_value = None, np.inf
    for dj in (-1, 0, 1):
        for di in (-1, 0, 1):
            nj, ni = cell_j + dj, cell_i + di
            if (dj or di) and 1 <= nj < pad.shape[0] - 1 and 1 <= ni < pad.shape[1] - 1 \
                    and (nj, ni) not in visited and not np.isnan(pad[nj, ni]):
                value = direction * pad[nj, ni]
                if value < best_value:
                    best, best_value = (nj, ni), value
    return best


def trace_path(glacier_history, j, i, direction, dx, max_search_distance=max_search_distance):
    """Cells visited from cell (j, i) along the glacier history, without the start cell.

    direction: -1 = towards higher glacier history (towards the ice), +1 = towards lower values (away from the ice).
    The walk always goes to the best unvisited neighbour of its current cell. At a dead end (all neighbours visited)
    it steps back along its own track to the last cell that still has an unvisited neighbour and goes on from there
    (the cells on the way back are not added again). The path ends when the next cell would be farther than
    max_search_distance from the start cell, or when all cells reachable inside that distance are visited. So a
    feature without a match has really been searched until max_search_distance away.
    Returns two integer arrays (path_j, path_i) in full-grid indices, in the order the search visits them.
    """
    n = int(max_search_distance // dx)
    # window around the start cell, two cells larger than the search distance: a cell needs a full 3x3
    # neighbourhood in the window, so cells up to n + 1 away can be proposed and the distance (not the window) ends
    # the path; j0 / i0 = its first row / column in the full grid
    j0, i0 = max(j - n - 2, 0), max(i - n - 2, 0)
    pad = np.asarray(glacier_history[j0:j + n + 3, i0:i + n + 3], dtype=float)
    start_j, start_i = j - j0, i - i0
    visited = {(start_j, start_i)}
    # the current walk from the start; at a dead end the last cell is removed (one step back)
    walk = [(start_j, start_i)]
    path = []
    while walk:
        next_cell = _best_unvisited_neighbour(pad, *walk[-1], visited, direction)
        if next_cell is None:
            walk.pop()
            continue
        if np.hypot(next_cell[0] - start_j, next_cell[1] - start_i) * dx > max_search_distance:
            # the search distance is reached
            break
        visited.add(next_cell)
        walk.append(next_cell)
        path.append(next_cell)
    # window indices -> full-grid indices
    path = np.array(path, dtype=int).reshape(-1, 2)
    return path[:, 0] + j0, path[:, 1] + i0


def get_path(state, j, i, direction):
    """Path from cell (j, i) in one direction (see trace_path); traced on first use, then taken from state.search_paths."""
    # vars(state) instead of hasattr: the state class of data_loader forwards unknown attributes in __getattr__
    paths = vars(state).setdefault("search_paths", {})
    key = (int(j), int(i), float(direction))
    if key not in paths:
        paths[key] = trace_path(state.glacier_history, int(j), int(i), direction, state.dx)
    return paths[key]


def signed_margin_distance(state, j, i, frame_indices):
    """Signed distance (m) from cell (j, i) to the modelled ice margin at each model frame in frame_indices.

    Ice = lasticecover >= 0, the same ice as in the misfit search (ice free = lasticecover < 0); thk > 0 would also count
    a few metres of ice in a single frame that lasticecover ignores. If the cell is ice free, the path towards the ice (-1) is followed to the first ice cell: +distance.
    If the cell is ice covered, the path away from the ice (+1) is followed to the first ice-free cell: -distance.
    +inf / -inf where the path has no such cell (margin farther than the search distance, or the path ends before):
    the side of the margin is known, the distance is not.
    """
    frame_indices = np.asarray(frame_indices, dtype=int)
    distances = np.full(len(frame_indices), np.nan)
    start_is_ice = np.asarray(state.lasticecover[frame_indices, j, i] >= 0)

    # (direction of the path, sign of the distance, frames where the start cell is in that state)
    for direction, sign, use in [(-1.0, 1.0, ~start_is_ice), (1.0, -1.0, start_is_ice)]:
        path_j, path_i = get_path(state, j, i, direction)
        if not use.any():
            continue
        # no path (no neighbour at all): margin not found, only its side is known
        if len(path_j) == 0:
            distances[use] = sign * np.inf
            continue
        frames = frame_indices[use]
        # ice state along the path for these frames (frames x steps)
        ice_on_path = np.asarray(state.lasticecover[frames[:, None], path_j[None, :], path_i[None, :]] >= 0)
        # margin = first step where the ice state differs from the start cell
        flipped = ice_on_path != start_is_ice[use][:, None]
        found = flipped.any(axis=1)
        first = flipped.argmax(axis=1)
        # straight distance from the start cell to that step (m), as for the misfit distance
        distance = np.sqrt((path_i[first] - i) ** 2 + (path_j[first] - j) ** 2) * state.dx
        distances[np.flatnonzero(use)[found]] = sign * distance[found]
        distances[np.flatnonzero(use)[~found]] = sign * np.inf
    return distances


def median_margin_distance(state, start_cells, frame_indices):
    """Median of signed_margin_distance over the start cells of a feature (1 for a point, up to 10 for a polygon or
    line), per frame; +-inf where the margin is beyond the search distance."""
    per_cell = np.array([signed_margin_distance(state, j, i, frame_indices) for j, i in start_cells])
    with warnings.catch_warnings():
        # a frame where all start cells are NaN gives NaN; the "All-NaN slice" warning is not needed for that
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmedian(per_cell, axis=0)


# ---------------------------------------------------------------------------------------------------------------------
# Saving the paths: one NetCDF file per glacier history (config key search_paths_file, in folder_with_simulations).
# The paths of all runs that use the same glacier history are the same, so a run reads the file at the start and adds
# the paths it traced at the end. The file is only used if the glacier history, dx and max_search_distance it was made
# with are the same as now.
# ---------------------------------------------------------------------------------------------------------------------

def glacier_history_checksum(glacier_history):
    """md5 checksum of the glacier-history values: a changed glacier history gives other paths."""
    values = np.ascontiguousarray(np.asarray(glacier_history, dtype=np.float64))
    return hashlib.md5(values.tobytes()).hexdigest()


def search_paths_file(params):
    """Path of the search-paths file (folder_with_simulations / search_paths_file), or None if not configured."""
    file_name = params.get('search_paths_file')
    if not file_name:
        return None
    return os.path.join(params.get('folder_with_simulations') or '.', file_name)


def load_search_paths(state, file):
    """Read the saved paths into state.search_paths; returns how many were read (0 if the file is missing or was made
    with another glacier history, dx or max_search_distance)."""
    paths = vars(state).setdefault("search_paths", {})
    if file is None or not os.path.exists(file):
        return 0
    with Dataset(file, 'r') as ds:
        same = (ds.glacier_history_md5 == glacier_history_checksum(state.glacier_history)
                and float(ds.dx) == float(state.dx) and float(ds.max_search_distance) == float(max_search_distance)
                and int(getattr(ds, 'path_rule_version', 1)) == path_rule_version)
        if not same:
            print(f"Search paths in {file} were made with another glacier history, dx, max_search_distance or path rule; "
                  "they are not used and will be replaced.")
            return 0
        start_j, start_i = ds['start_j'][:], ds['start_i'][:]
        direction, length = ds['direction'][:], ds['length'][:]
        path_j, path_i = ds['path_j'][:], ds['path_i'][:]
    for k in range(len(start_j)):
        key = (int(start_j[k]), int(start_i[k]), float(direction[k]))
        # the steps after the path's length are fill values (-1)
        paths[key] = (np.asarray(path_j[k, :length[k]], dtype=int),
                                   np.asarray(path_i[k, :length[k]], dtype=int))
    print(f"Read {len(start_j)} search paths from {file}.")
    return len(start_j)


def save_search_paths(state, file):
    """Write all paths of state.search_paths to file (written to a temporary file first, then renamed, so a run that
    reads at the same time never sees a half-written file)."""
    paths = vars(state).get("search_paths", {})
    keys = sorted(paths)
    if file is None or not keys:
        return
    lengths = np.array([len(paths[key][0]) for key in keys], dtype=np.int32)
    # at least 1 step, so the NetCDF dimension is never 0
    n_steps = max(int(lengths.max()), 1)
    # (paths x steps), -1 after the end of each path
    path_j = np.full((len(keys), n_steps), -1, dtype=np.int32)
    path_i = np.full((len(keys), n_steps), -1, dtype=np.int32)
    for k, key in enumerate(keys):
        path_j[k, :lengths[k]] = paths[key][0]
        path_i[k, :lengths[k]] = paths[key][1]

    os.makedirs(os.path.dirname(os.path.abspath(file)), exist_ok=True)
    temporary_file = f"{file}.{os.getpid()}.tmp"
    with Dataset(temporary_file, 'w', format='NETCDF4') as ds:
        ds.createDimension('path', len(keys))
        ds.createDimension('step', n_steps)
        variables = {
            'start_j': (('path',), np.array([key[0] for key in keys], dtype=np.int32), 'row of the start cell'),
            'start_i': (('path',), np.array([key[1] for key in keys], dtype=np.int32), 'column of the start cell'),
            'direction': (('path',), np.array([key[2] for key in keys], dtype=np.float32),
                          '-1 = towards the ice (higher glacier history), +1 = away from the ice'),
            'length': (('path',), lengths, 'number of steps of the path'),
            'path_j': (('path', 'step'), path_j, 'row of each step (full grid), -1 after the end'),
            'path_i': (('path', 'step'), path_i, 'column of each step (full grid), -1 after the end'),
        }
        for name, (dims, values, description) in variables.items():
            variable = ds.createVariable(name, values.dtype, dims, zlib=True)
            variable[:] = values
            variable.long_name = description
        ds.glacier_history_md5 = glacier_history_checksum(state.glacier_history)
        ds.dx = float(state.dx)
        ds.max_search_distance = float(max_search_distance)
        ds.path_rule_version = path_rule_version
    os.replace(temporary_file, file)
    print(f"Saved {len(keys)} search paths to {file}.")
