# intermediate plots for debugging the distance calculation, quite important...

import os
import matplotlib.pyplot as plt
import numpy as np
import matplotlib.colors as mcolors
import cmcrameri.cm as cmc

def plot_checked_cells(workingdir, last_ice_pad, checked_cells, dx, Date_ID, current_t, min_age, max_age, palcontext, pc_time, condition_met, distance):
    # check if file already exists, then do not plot again

    # if os.path.exists(f'{workingdir}/checked_cells_{Date_ID}.png'):
    #     return
    
    custom_cmap = get_cmap_for_icecover()

    vmin = np.nanmin(last_ice_pad)
    vmax = np.nanmax(last_ice_pad)
    # depending on what is absolute values bigger, take this as vmax
    if abs(vmin) > abs(vmax):
        vmax = abs(vmin)
    else:
        vmin = -abs(vmax)

    fig, ax = plt.subplots(figsize=(8, 6))
    cax = ax.imshow(last_ice_pad, cmap=custom_cmap, origin='lower', vmin=vmin, vmax=vmax)

    # white contour line for last_ice_pad = 0
    contour = ax.contour(last_ice_pad, levels=[0], colors='white', linewidths=1, origin='lower')

    fig.colorbar(cax, ax=ax, label='Last Ice Cover (years)')
    path_x = [cell[1] for cell in checked_cells]
    path_y = [cell[0] for cell in checked_cells]
    ax.plot(path_x, path_y, color='red', marker='o', linestyle='-', linewidth=2, markersize=1, label='Path Taken')
    
    # plot start and end points
    ax.text(path_x[0], path_y[0], 'Start', color='white', fontsize=12, fontweight='bold')
    ax.text(path_x[-1], path_y[-1], 'End', color='white', fontsize=12, fontweight='bold')
    
    ax.set_title(f'Path of Cells for ID {Date_ID}\nTime: {current_t}, Age Range: [{min_age}, {max_age}], Palcontext: {palcontext}, Tperspect: {pc_time}, Matching condition found: {condition_met}\nHorizontal Distance: {np.round(distance[0], 0)} m, Vertical Distance: {np.round(distance[1], 0)} m')
    ax.set_xlabel('Grid Cell X')
    ax.set_ylabel('Grid Cell Y')
    ax.legend()

    # check if folder checked_cells exists, if not create it
    if not os.path.exists(f"{workingdir}/checked_cells"):
        os.makedirs(f"{workingdir}/checked_cells")

    plt.savefig(f'{workingdir}/checked_cells/checked_cells_{Date_ID}_{current_t}.png', bbox_inches='tight')
    plt.close()


def plot_ice_thickness_through_time(working_dir, times, ice_thickness_through_time, id, row_index, feature_type, year_format):
    import matplotlib.pyplot as plt

    # change x-axis time name depending on year_format (case-insensitive, as in data_loader.get_time_convention)
    year_format = str(year_format).strip().lower()
    if year_format == '-bp':
        x_label = 'Time (years BP (before 1950 CE))'
    elif year_format == '-b2k':
        x_label = 'Time (years b2k (before 2000 CE))'
    else:
        x_label = 'Time (years)'
        print(f"Unknown year_format: {year_format}. Using default x-axis label.")

    plt.figure(figsize=(10, 6))
    plt.plot(times, ice_thickness_through_time)
    # invert x axis
    plt.gca().invert_xaxis()
    plt.xlabel(x_label)
    plt.ylabel('Ice Thickness (m)')
    plt.title(f'This site ID {id} (type {feature_type}) has an ice thickness evolution that is not matching.')
    plt.grid()

    # make directory for icethickness plots if it does not exist
    if not os.path.exists(f"{working_dir}/ice_thickness_plots"):
        os.makedirs(f"{working_dir}/ice_thickness_plots")

    plt.savefig(f'{working_dir}/ice_thickness_plots/ice_thickness_{id}_row{row_index}.png')
    plt.close()

    # total score for gree labels
def get_cmap_for_icecover(n=256):
    """
    Return a ListedColormap suitable for ice-cover/deglacial-age plotting.
    Creates a diverging-like colormap using cmcrameri.lisbon_r with a white middle.
    """
    mid = n // 2
    cmap = mcolors.ListedColormap(np.zeros((n, 4)))
    lower_count = mid
    upper_count = n - mid - 1

    if lower_count > 0:
        cmap.colors[:lower_count] = cmc.lisbon_r(np.linspace(0.05, 0.5, lower_count))
    if upper_count > 0:
        cmap.colors[mid + 1:] = cmc.lisbon_r(np.linspace(0.5, 0.95, upper_count))

    cmap.colors[mid] = np.array([1.0, 1.0, 1.0, 1.0])  # white center
    return cmap



def plot_searched_cells(state, png_file):
    """One map of a run: glacier history, all features, the cells of all stored search paths (light) and the cells
    the distance search actually checked in this run (strong), towards the ice, away from it or both, plus the cells
    where it found a match. Probably can still be improved, but this is already a quite useful overview of how the search works."""
    import geopandas as gpd
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FuncFormatter

    searched = vars(state).get("searched_cells", {})
    matched = vars(state).get("matched_cells", set())
    x, y = np.asarray(state.x), np.asarray(state.y)
    fig, ax = plt.subplots(figsize=(10, 10 * len(y) / len(x) + 1))

    # glacier history: high = ice stayed long (the search goes there for -1), low = ice-free early
    image = ax.pcolormesh(x, y, np.asarray(state.glacier_history), cmap=cmc.grayC_r, shading='nearest')
    fig.colorbar(image, ax=ax, shrink=0.7, label='Glacier history (-)')

    # cell codes: 1 = towards the ice (-1), 2 = away from the ice (+1), 3 = both; 0 = none (transparent)
    codes = {-1.0: 1, 1.0: 2}
    colors = ['#D55E00', '#0072B2', '#CC79A7']
    cell_cmap = mcolors.ListedColormap(colors)
    # light: all cells of the stored paths (where the search would go if nothing matched)
    on_path = np.zeros((len(y), len(x)), dtype=int)
    for (start_j, start_i, direction), (path_j, path_i) in vars(state).get("search_paths", {}).items():
        on_path[path_j, path_i] |= codes[direction]
    ax.pcolormesh(x, y, np.ma.masked_equal(on_path, 0), cmap=cell_cmap, vmin=0.5, vmax=3.5, shading='nearest',
                  alpha=0.3)
    # strong: the cells checked in this run (until the match or the end of the path)
    checked = np.zeros((len(y), len(x)), dtype=int)
    for direction, code in codes.items():
        for cell_j, cell_i in searched.get(direction, set()):
            checked[cell_j, cell_i] |= code
    ax.pcolormesh(x, y, np.ma.masked_equal(checked, 0), cmap=cell_cmap, vmin=0.5, vmax=3.5, shading='nearest')
    if matched:
        ax.scatter([x[i] for j, i in matched], [y[j] for j, i in matched], s=10, marker='x', color='red',
                   linewidths=0.8, zorder=5)

    # the features themselves (points, lines and polygons)
    features = vars(state).get('features_to_score')
    if features is not None and len(features) > 0:
        gpd.GeoSeries(list(features['geometry'])).plot(ax=ax, facecolor='none', edgecolor='k', linewidth=0.8,
                                                       markersize=12, zorder=4)

    # axes in km
    km = FuncFormatter(lambda value, _: f"{value / 1000:.0f}")
    ax.xaxis.set_major_formatter(km)
    ax.yaxis.set_major_formatter(km)
    ax.set_xlabel('x (km)')
    ax.set_ylabel('y (km)')
    ax.set_aspect('equal')
    ax.set_xlim(x.min(), x.max())
    ax.set_ylim(y.min(), y.max())
    legend = [Patch(color=colors[0], label='towards the ice (-1)'),
              Patch(color=colors[1], label='away from the ice (+1)'),
              Patch(color=colors[2], label='both directions'),
              Patch(facecolor='none', edgecolor='none', label='light: whole path, strong: checked'),
              Line2D([], [], marker='x', color='red', linestyle='none', label='matching cell found'),
              Line2D([], [], marker='o', color='k', linestyle='none', markersize=3, label='feature')]
    ax.legend(handles=legend, loc='upper right', fontsize=8)
    n_checked = int((checked > 0).sum())
    ax.set_title(f'Search paths: {int((on_path > 0).sum())} cells on the paths, {n_checked} checked in this run, '
                 f'{len(matched)} matching cells')

    os.makedirs(os.path.dirname(os.path.abspath(png_file)), exist_ok=True)
    fig.savefig(png_file, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved the map of searched cells to {png_file}")
