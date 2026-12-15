"""Small synthetic-grid tests for the neighbourhood search in _distance_for_point (via _calculate_distance), and for
process_features (first evaluation, re-evaluation at every frame where the feature is overrun).

Each test checks one thing: if the feature cell does not match, does the search go in the right direction
(towards or away from the ice), skip the cells that do not match, and stop at the first cell that matches for the
right reason?

Grid (same for all tests):
- 13 rows x 21 columns, dx = 1000 m, feature in the centre cell (row 6, column 10).
- One valley along row 6: the glacier lies to the east. glacier_history (which steers the search) rises towards the
  glacier along row 6 and is flat (0) on the sides, so the search stays on row 6 and the distances are exact
  (one cell = 1000 m).
- With dx = 1000 the search window is +-5 cells (max_search_distance 5000 m), so the padded search window starts at
  row 1 / column 5, not at the grid corner. This also tests the index conversion back to the full grid.
- topg rises 10 m per column -> vertical distance (bed elevation, ice thickness does not count) = 10 m per column.
- Model frames at ages 11100, 11050, 11000; the evaluated frame is 11000. Window [11040, 11540].
  lasticecover is given per column (the same in every row): negative = ice free since |value| years,
  positive = ice covered since value years (seen from the frame).
  Tests written and adapted with the help of CLAUDE (2023-12-13)
"""

import numpy as np
import pandas as pd
import pytest
from shapely import Point
from types import SimpleNamespace

import GLAMODAT.core.distance_calculation as dc
import GLAMODAT.core.search_paths as sp

N_ROWS, N_COLS = 13, 21
ROW, COL = 6, 10            # feature cell (full grid)
DX = 1000.0
PAD_ROW0, PAD_COL0 = 1, 5   # where the padded search window starts in the full grid (ROW-5, COL-5)
TIMES = np.array([11100.0, 11050.0, 11000.0])
NOW, BEFORE = 2, 1          # frame index of 11000 (evaluated) and 11050 (youngest frame inside the window)
MIN_AGE, MAX_AGE = 11040.0, 11540.0
PENALTY = 5000              # max_search_distance in _distance_for_point


def _columns(values, default):
    """Row of length N_COLS: `values` = {column: lasticecover}, all other columns = default."""
    row = np.full(N_COLS, float(default))
    for column, value in values.items():
        row[column] = value
    return row


def _state(now, before=None):
    """Synthetic state. now / before: lasticecover per column at frame 11000 / 11050 (before defaults to now)."""
    before = now if before is None else before
    return _make_state(TIMES, [now, before, now][::-1])  # frames 11100 (unused), 11050, 11000


def _make_state(times, lasticecover_rows, thk_at_feature=None, analysis_frequency=100.0):
    """Synthetic state from one lasticecover row (per column, same in every row) per model frame.
    thk_at_feature: ice thickness at the feature cell per frame (0 everywhere else)."""
    lasticecover = np.stack([np.tile(row, (N_ROWS, 1)) for row in lasticecover_rows])
    thk = np.zeros_like(lasticecover)
    if thk_at_feature is not None:
        thk[:, ROW, COL] = thk_at_feature

    glacier_history = np.zeros((N_ROWS, N_COLS))
    glacier_history[ROW, :] = np.arange(N_COLS) - COL   # higher towards the glacier (east), only along the valley

    return SimpleNamespace(
        t=np.asarray(times, dtype=float), lasticecover=lasticecover, icefree_cummulative=np.zeros_like(lasticecover),
        thk=thk, topg=np.tile(10.0 * np.arange(N_COLS), (N_ROWS, 1)),
        glacier_history=glacier_history, x=DX * np.arange(N_COLS), y=DX * np.arange(N_ROWS), dx=DX,
        analysis_frequency=analysis_frequency, working_folder=".", debug_plots="all")


def _row(pc_cat, pc_time="-"):
    return {"geometry": Point(COL * DX, ROW * DX), "min_age": MIN_AGE, "max_age": MAX_AGE,
            "pc_cat": pc_cat, "pc_time": pc_time, "ID": "test", "site_ID": "test"}


@pytest.fixture
def search_path(monkeypatch):
    """Record the cells the search checked (full-grid (row, column)) instead of plotting them."""
    paths = []

    def record(workingdir, last_ice_pad, checked_cells, *args, **kwargs):
        paths.append([(j + PAD_ROW0, i + PAD_COL0) for j, i in checked_cells])

    monkeypatch.setattr(dc, "plot_checked_cells", record)
    return paths


def _run(state, row, first_evaluation=True):
    horizontal, vertical, sign = dc._calculate_distance(state, NOW, row, first_evaluation=first_evaluation)
    return float(horizontal), float(vertical), float(sign)


def _columns_checked(path):
    assert all(j == ROW for j, _ in path), f"search left the valley row: {path}"
    return [i for _, i in path]


def test_feature_cell_matches_no_search(search_path):
    """Ice margin passed the feature at 11300 (inside the window) -> match at the feature, no search at all."""
    state = _state(now=_columns({COL: -300}, default=-2000))
    assert _run(state, _row("ice margin")) == (0.0, 0.0, -1.0)
    assert search_path == []


def test_ice_margin_too_early_searches_towards_the_ice(search_path):
    """Model margin passed the feature too early (ice free since 12000) -> search towards the ice (east).

    Column 11: ice free since 11700 (still too early), column 12: since 11400 (inside the window) -> match 2 cells east.
    """
    state = _state(now=_columns({COL: -1000, 11: -700, 12: -400, 13: -100}, default=-2000))
    assert _run(state, _row("ice margin")) == (2000.0, 20.0, -1.0)
    assert _columns_checked(search_path[0]) == [10, 11, 12]


def test_ice_margin_still_ice_covered_searches_away_from_the_ice(search_path):
    """Feature still ice covered (model margin not far enough back) -> search away from the ice (west).

    Column 9: still ice covered, column 8: ice free since 11100 (inside the window) -> match 2 cells west.
    """
    state = _state(now=_columns({COL: 200, 9: 50, 8: -100}, default=-2000))
    assert _run(state, _row("ice margin")) == (2000.0, 20.0, -1.0)
    assert _columns_checked(search_path[0]) == [10, 9, 8]


def test_icefree_longterm_skips_cell_deglaciated_after_the_window(search_path):
    """Long-term deglaciation, feature still ice covered -> search away from the ice (west).

    Column 9 is ice free, but only since 11020 (after min_age) -> no match, column 8 (since 11100) -> match.
    """
    state = _state(now=_columns({COL: 200, 9: -20, 8: -100}, default=-2000))
    assert _run(state, _row("ice free", "long-term deglaciation")) == (2000.0, 20.0, -1.0)
    assert _columns_checked(search_path[0]) == [10, 9, 8]


def test_ice_cover_feature_ice_free_searches_towards_the_ice(search_path):
    """Ice cover, feature ice free -> search towards the ice (east).

    Column 11 is ice covered, but only since 11020 (after min_age) -> no match, column 12 (since 11300) -> match.
    """
    state = _state(now=_columns({COL: -100, 11: 20, 12: 300}, default=-2000))
    assert _run(state, _row("ice cover")) == (2000.0, 20.0, 1.0)
    assert _columns_checked(search_path[0]) == [10, 11, 12]


def test_special_case_found_at_neighbour_cell(search_path):
    """SPECIAL CASE at a neighbour cell: column 11 is ice free only since 11010 at frame 11000 (last change after the
    window), but at frame 11050 it was ice free since 11300 (margin passed inside the window) -> match 1 cell east.
    Column 12 would match with the normal rule (2 cells east). The window-frame value is only set in column 11, so a
    wrong index conversion (padded instead of full grid) would read another column and not find it.
    """
    now = _columns({COL: -1000, 11: -10, 12: -300, 13: 100}, default=-2000)
    before = _columns({11: -250}, default=-2000)
    state = _state(now=now, before=before)
    assert _run(state, _row("ice margin")) == (1000.0, 10.0, -1.0)
    assert _columns_checked(search_path[0]) == [10, 11]


def test_special_case_not_used_at_later_evaluation(search_path):
    """Same grid as above, but not the first evaluation (a re-evaluation at the frame with the most ice): the special
    case must not apply -> column 11 skipped, match in column 12.
    """
    now = _columns({COL: -1000, 11: -10, 12: -300, 13: 100}, default=-2000)
    before = _columns({11: -250}, default=-2000)
    state = _state(now=now, before=before)
    assert _run(state, _row("ice margin"), first_evaluation=False) == (2000.0, 20.0, -1.0)
    assert _columns_checked(search_path[0]) == [10, 11, 12]


def test_ice_margin_jumped_over_from_inside_the_ice(search_path):
    """Feature still ice covered -> search away from the ice (west). Column 9 is ice free, but since 12500 (far too
    early, no age match). The ice sign changed between the feature and column 9: the search jumped over the (sharp)
    ice margin, which counts as a match (the grid is too coarse to resolve the margin) -> 1000 m."""
    state = _state(now=_columns({COL: 200, 9: -1500}, default=-3000))
    assert _run(state, _row("ice margin")) == (1000.0, 10.0, -1.0)
    assert _columns_checked(search_path[0]) == [10, 9]


def test_ice_margin_jumped_over_from_outside_the_ice(search_path):
    """Feature deglaciated far too early -> search towards the ice (east). Column 11 is ice free since 11800 (still too
    early), column 12 is ice covered (no age match for an ice margin, but the sign changed) -> jumped over the ice
    margin -> match at 2000 m."""
    state = _state(now=_columns({COL: -1000, 11: -800, 12: 300}, default=-3000))
    assert _run(state, _row("ice margin")) == (2000.0, 20.0, 1.0)
    assert _columns_checked(search_path[0]) == [10, 11, 12]


def test_no_match_in_search_area_gives_penalty(search_path):
    """Everything deglaciated far too early -> search towards the ice (east) until the edge of the search area,
    no match -> penalty distance, and the search only went east."""
    state = _state(now=_columns({}, default=-2000))
    horizontal, vertical, _ = _run(state, _row("ice margin"))
    assert (horizontal, vertical) == (PENALTY, PENALTY)
    columns = _columns_checked(search_path[0])
    assert columns[0] == COL and columns == sorted(columns) and len(columns) > 1


# ---------------------------------------------------------------------------------------------------------------------
# process_features: model output every 50 years, analysis every 100 years.
#   model frames   11100  11050  11000  10950  10900   (index 0..4)
#   analysis       11100         11000         10900   (distance_array columns 0..2)
# Window [11040, 11540] -> first evaluation at 11000 (model index 2, analysis column 1); youngest frame inside the
# window is 11050. At every model frame from the first evaluation on where the feature is under the ice (median signed
# margin distance < 0, lasticecover >= 0), it is re-evaluated; the worst misfit is kept, from the next analysis frame on.
# ---------------------------------------------------------------------------------------------------------------------

PF_TIMES = [11100.0, 11050.0, 11000.0, 10950.0, 10900.0]


def _process(state, pc_cat, pc_time="-"):
    row = _row(pc_cat, pc_time)
    row["midpoint"] = row["geometry"]
    state.features_to_score = pd.DataFrame([row])
    state.start_time, state.end_time = PF_TIMES[0], PF_TIMES[-1]
    state.output_saving_frequency = 50.0
    dc.process_features(state, {"year_format": "-b2k"})
    return state.distance_array[0, :, 0], state.distance_array[0, :, 1]   # horizontal, vertical per analysis frame


@pytest.fixture
def no_thickness_plot(monkeypatch):
    monkeypatch.setattr(dc, "plot_ice_thickness_through_time", lambda *args, **kwargs: None)


def test_process_features_readvance_at_first_frame_is_penalised(search_path, no_thickness_plot):
    """Ice margin passed the feature at 11300 (frame 11050), ice came back at 11020 and is still there at 11000 with
    the most ice of the run there. First evaluation: special case -> match. But then the re-evaluation at the frame
    with the most ice (the same frame 11000) must not use the special case: the feature is ice covered, the search goes
    away from the ice (west) and finds column 9 (ice free since 11100) -> 1000 m from 11000 on.
    """
    background = _columns({}, default=-2000)
    frames = [background,
              _columns({COL: -250}, default=-2000),            # 11050: margin passed at 11300
              _columns({COL: 20, 9: -100}, default=-2000),     # 11000: ice again since 11020
              _columns({COL: -30}, default=-2000),             # 10950: ice free again
              _columns({COL: -80}, default=-2000)]             # 10900
    state = _make_state(PF_TIMES, frames, thk_at_feature=[0, 0, 50, 0, 0])
    horizontal, vertical = _process(state, "ice margin")
    np.testing.assert_array_equal(horizontal, [np.nan, 1000.0, 1000.0])
    # vertical: bed elevation at the feature (topg 100; the 50 m of ice on it do not count), at column 9 = 90 -> 10 m
    np.testing.assert_array_equal(vertical, [np.nan, 10.0, 10.0])


def test_process_features_advance_gone_before_first_frame_is_a_match(search_path, no_thickness_plot):
    """Same, but the small advance after the window is gone again at 11000 (ice free since 11010) and no ice later:
    special case at the first evaluation -> match, no re-evaluation -> 0 from 11000 on."""
    background = _columns({}, default=-2000)
    frames = [background,
              _columns({COL: -250}, default=-2000),            # 11050: margin passed at 11300
              _columns({COL: -10}, default=-2000),             # 11000: ice free again since 11010
              _columns({COL: -60}, default=-2000),
              _columns({COL: -110}, default=-2000)]
    state = _make_state(PF_TIMES, frames, thk_at_feature=[0, 0, 0, 0, 0])
    horizontal, vertical = _process(state, "ice margin")
    np.testing.assert_array_equal(horizontal, [np.nan, 0.0, 0.0])
    assert search_path == []


def test_process_features_most_ice_between_analysis_frames(search_path, no_thickness_plot):
    """Long-term deglaciation, match at 11000. A readvance has its most ice at 10950, a model frame between the
    analysis frames: that exact frame is evaluated (column 9 matches there -> 1000 m), not 10900 (where only
    column 8 would match -> 2000 m). Stored from the next analysis frame (10900) on."""
    background = _columns({}, default=-2000)
    frames = [background,
              _columns({COL: -250}, default=-2000),
              _columns({COL: -300}, default=-2000),            # 11000: ice free since 11300 -> match
              _columns({COL: 20, 9: -500}, default=-2000),     # 10950: ice again since 10970; column 9 ice free since 11450
              _columns({COL: -10, 9: -50}, default=-2000)]     # 10900: column 9 only since 10950 (too young)
    state = _make_state(PF_TIMES, frames, thk_at_feature=[0, 0, 0, 30, 0])
    horizontal, vertical = _process(state, "ice free", "long-term deglaciation")
    np.testing.assert_array_equal(horizontal, [np.nan, 0.0, 1000.0])


def _overrun_row(ice_columns, free_since=None):
    """lasticecover row of one frame: ice covered (+20) in ice_columns, ice free since free_since[column] years where
    given, ice free since 2000 years elsewhere."""
    row = _columns({c: 20 for c in ice_columns}, default=-2000)
    for column, years in (free_since or {}).items():
        row[column] = -years
    return row


def test_overrun_ice_margin_gets_the_distance_to_the_ice_margin_then(search_path, no_thickness_plot):
    """Ice margin matches at 11000 (ice free since 11300). Overrun at 10950 (ice from column 8, margin 3 cells west of
    the feature) and less at 10900 (ice from column 9). The search from the overrun feature stops at the first ice-free
    cell (jumped over the ice margin): 3000 m at 10950, 2000 m at 10900 -> the worst, 3000 m, is kept."""
    frames = [_columns({}, default=-2000),
              _columns({COL: -250}, default=-2000),
              _columns({COL: -300}, default=-2000),                        # 11000: match
              _overrun_row(range(8, N_COLS)),                              # 10950: overrun, ice from column 8
              _overrun_row(range(9, N_COLS), free_since={8: 30})]          # 10900: ice from column 9
    state = _make_state(PF_TIMES, frames)
    horizontal, vertical = _process(state, "ice margin")
    np.testing.assert_array_equal(horizontal, [np.nan, 0.0, 3000.0])
    # vertical: bed elevation at the feature (topg 100) - column 7 (topg 70)
    np.testing.assert_array_equal(vertical, [np.nan, 0.0, 30.0])


def test_ice_margin_that_only_retreats_later_stays_a_match(search_path, no_thickness_plot):
    """Ice margin matched by the special case at 11000 (margin passed at 11300, small advance after the window, gone
    again since 11010); later the ice only retreats. A few metres of thk at the feature at 10950 (ignored by
    lasticecover) do not trigger a re-check any more -> 0 from 11000 on, no search at all."""
    frames = [_columns({}, default=-2000),
              _columns({COL: -250}, default=-2000),            # 11050: margin passed at 11300
              _columns({COL: -10}, default=-2000),             # 11000: ice free again since 11010
              _columns({COL: -60}, default=-2000),
              _columns({COL: -110}, default=-2000)]
    state = _make_state(PF_TIMES, frames, thk_at_feature=[0, 0, 0, 2, 0])
    horizontal, vertical = _process(state, "ice margin")
    np.testing.assert_array_equal(horizontal, [np.nan, 0.0, 0.0])
    assert search_path == []


def test_ice_free_miss_that_gets_worse_later(search_path, no_thickness_plot):
    """Long-term deglaciation, feature under the ice at 11000 (ice from column 10): nearest cell ice free since min_age
    is column 9 -> 1000 m. The ice advances to column 8 at 10950 -> column 7 -> 3000 m, kept from 10900 on (at 10900
    columns 8 and 9 are only ice free since 10920, too young -> also 3000 m)."""
    frames = [_columns({}, default=-2000),
              _columns({}, default=-2000),
              _overrun_row(range(10, N_COLS)),                                  # 11000: miss, 1000 m
              _overrun_row(range(8, N_COLS)),                                   # 10950: further advance
              _overrun_row(range(10, N_COLS), free_since={8: 20, 9: 20})]       # 10900: back to column 10
    state = _make_state(PF_TIMES, frames)
    horizontal, vertical = _process(state, "ice free", "long-term deglaciation")
    np.testing.assert_array_equal(horizontal, [np.nan, 1000.0, 3000.0])


def test_ice_free_overrun_twice_keeps_the_worst_not_the_deepest(search_path, no_thickness_plot):
    """Long-term deglaciation, match at 11000. Overrun twice:
    10950: ice from column 9 (deepest overrun, margin -2000 m): nearest cell ice free since min_age is column 8 -> 2000 m.
    10900: ice at the feature and at column 8 (a side tongue), column 9 free only since 10930 (margin -1000 m, the
           smaller overrun): columns 9 and 8 do not count any more -> column 7, 3000 m.
    The later, smaller overrun gives the larger misfit; it is kept (checking only the deepest overrun would give 2000)."""
    frames = [_columns({}, default=-2000),
              _columns({}, default=-2000),
              _columns({}, default=-2000),                                       # 11000: match
              _overrun_row(range(9, N_COLS)),                                     # 10950: ice from column 9
              _overrun_row([8] + list(range(10, N_COLS)), free_since={9: 30})]    # 10900: feature and column 8
    state = _make_state(PF_TIMES, frames)
    horizontal, vertical = _process(state, "ice free", "long-term deglaciation")
    np.testing.assert_array_equal(horizontal, [np.nan, 0.0, 3000.0])
    np.testing.assert_array_equal(vertical, [np.nan, 0.0, 30.0])


# ---------------------------------------------------------------------------------------------------------------------
# Stored search paths (search_paths.py) and the signed distance to the ice margin.
# The path depends only on the glacier history, the start cell and the direction; the margin distance follows the same
# path to the first cell where the ice state (lasticecover >= 0) differs from the start cell: + in front of the ice (feature ice
# free, path towards the ice), - under the ice (path away from the ice).
# ---------------------------------------------------------------------------------------------------------------------

def _ice_from_column(first_ice_column):
    """lasticecover of one frame: ice covered (+500) in all columns >= first_ice_column, ice free since 2000 years
    (-2000) elsewhere (None = no ice)."""
    lasticecover = np.full((N_ROWS, N_COLS), -2000.0)
    if first_ice_column is not None:
        lasticecover[:, first_ice_column:] = 500.0
    return lasticecover


def test_path_is_traced_once_and_stays_in_the_valley():
    """Towards the ice (-1) the path goes east along the valley row, away from it (+1) west; a second request gives
    the stored path (same object), not a new search."""
    state = _state(now=_columns({}, default=-2000))
    east_j, east_i = sp.get_path(state, ROW, COL, -1.0)
    west_j, west_i = sp.get_path(state, ROW, COL, 1.0)
    assert set(east_j) == {ROW} and list(east_i) == list(range(COL + 1, COL + 1 + len(east_i))) and len(east_i) >= 3
    assert set(west_j) == {ROW} and list(west_i) == list(range(COL - 1, COL - 1 - len(west_i), -1))
    assert sp.get_path(state, ROW, COL, -1.0)[0] is east_j


def test_margin_distance_sign_in_front_of_and_under_the_ice():
    """Feature ice free, ice from column 13 -> +3000 m; feature under ice, ice from column 9 (column 8 ice free) ->
    -2000 m; no ice at all -> +inf (ice free, margin beyond the search distance)."""
    state = _state(now=_columns({}, default=-2000))
    state.lasticecover = np.stack([_ice_from_column(13), _ice_from_column(9), _ice_from_column(None)])
    np.testing.assert_array_equal(sp.signed_margin_distance(state, ROW, COL, [0, 1, 2]), [3000.0, -2000.0, np.inf])


def test_margin_distance_also_for_a_matching_feature(search_path, no_thickness_plot):
    """process_features: the margin distance is computed at every analysis frame, also where the misfit is 0.
    Ice from column 12 at 11100 (+2000), from column 11 at 11000 (+1000), from column 13 at 10900 (+3000). The feature
    (ice free long-term, ice free since 2000 years -> match) gets 0 misfit, but a margin distance at every frame."""
    state = _make_state(PF_TIMES, [_ice_from_column(c)[ROW] for c in [12, 12, 11, 11, 13]])
    _process(state, "ice free", "long-term deglaciation")
    # misfit from the frame at or just after min_age on (NaN before)
    np.testing.assert_array_equal(state.distance_array[0, :, 0], [np.nan, 0.0, 0.0])
    np.testing.assert_array_equal(state.margin_distance_array[0], [2000.0, 1000.0, 3000.0])
    # the analysis frame at or just after min_age (11040) is 11000
    assert state.margin_distance_at_min_age[0] == 1000.0


def test_search_paths_saved_and_read_again(tmp_path):
    """Paths written to the file are read back unchanged; with another glacier history they are not used."""
    state = _state(now=_columns({}, default=-2000))
    east = sp.get_path(state, ROW, COL, -1.0)
    west = sp.get_path(state, ROW, COL, 1.0)
    file = str(tmp_path / "search_paths.nc")
    sp.save_search_paths(state, file)

    same = _state(now=_columns({}, default=-2000))
    assert sp.load_search_paths(same, file) == 2
    for direction, (path_j, path_i) in [(-1.0, east), (1.0, west)]:
        np.testing.assert_array_equal(same.search_paths[(ROW, COL, direction)][0], path_j)
        np.testing.assert_array_equal(same.search_paths[(ROW, COL, direction)][1], path_i)

    other = _state(now=_columns({}, default=-2000))
    other.glacier_history = other.glacier_history * 2.0
    assert sp.load_search_paths(other, file) == 0


def test_searched_cells_are_recorded_and_mapped(tmp_path):
    """The search records the cells it checked (per direction) and the matching cell; the map is written."""
    from GLAMODAT.core.distance_calculation_debug_plots import plot_searched_cells
    state = _state(now=_columns({COL: -1000, 11: -700, 12: -400, 13: -100}, default=-2000))
    state.debug_plots = "none"
    assert _run(state, _row("ice margin")) == (2000.0, 20.0, -1.0)
    # towards the ice (east): columns 11 and 12 checked, match in 12
    assert state.searched_cells == {-1.0: {(ROW, 11), (ROW, 12)}}
    assert state.matched_cells == {(ROW, 12)}
    state.features_to_score = pd.DataFrame({"geometry": [Point(COL * DX, ROW * DX)]})
    plot_searched_cells(state, str(tmp_path / "searched_cells.png"))
    assert (tmp_path / "searched_cells.png").exists()


def test_path_steps_back_at_a_dead_end_and_ends_at_the_search_distance():
    """Towards the ice (-1): the valley row rises east to a dead end at column 13 (NaN all around). The walk steps back
    and goes north up column 11 (lower values, so it was not taken first). It ends before row 1, because (1, 11) is
    hypot(5, 1) km = 5.1 km from the feature, more than the 5 km search distance."""
    state = _state(now=_columns({}, default=-2000))
    history = np.full((N_ROWS, N_COLS), np.nan)
    history[ROW, COL:14] = [0.0, 1.0, 2.0, 3.0]     # start, then rising east to the dead end at column 13
    history[1:ROW, 11] = 0.5                        # a side valley north from column 11
    state.glacier_history = history
    path_j, path_i = sp.trace_path(history, ROW, COL, -1.0, DX)
    assert list(zip(path_j, path_i)) == [(ROW, 11), (ROW, 12), (ROW, 13), (5, 11), (4, 11), (3, 11), (2, 11)]
