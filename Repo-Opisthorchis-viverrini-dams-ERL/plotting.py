"""
Maps on OCN river networks: node values, pixel layers, snail habitat, rivers, dams.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

RIVER_COLOR = (0.1451, 0.1176, 0.5412)


def continuous_from_listed(cmap_listed, name='cont_cmap', N=256):
    """Discrete ListedColormap -> continuous colormap."""
    colors = np.array(cmap_listed.colors)
    return LinearSegmentedColormap.from_list(name, colors, N=N)


def palette(name, reverse=False):
    """pypalettes palette as continuous colormap."""
    from pypalettes import load_cmap
    c = continuous_from_listed(load_cmap(name), name=name)
    return c.reversed() if reverse else c


def assignSC(MSC, values):
    """Node values -> subcatchment grid."""
    values = np.asarray(values, dtype=float)
    idx = MSC.astype(int) - 1
    out = np.zeros_like(MSC, dtype=float)
    ok = idx >= 0
    out[ok] = values[idx[ok]]
    return out


def to_grid(OCN, X):
    X = np.asarray(X, dtype=float)
    if X.shape == (OCN['nNodes'],) or X.shape == (OCN['nNodes'], 1):
        return assignSC(OCN['MSC'], X.ravel())
    if X.shape == np.asarray(OCN['FD']['A']).shape:
        G = np.zeros_like(OCN['MSC'], dtype=float)
        G[OCN['geometry']['XI'] - 1, OCN['geometry']['YI'] - 1] = X.ravel()
        return G
    return X


def _runs(idx):
    """Split sorted integers into runs of consecutive values: [(start, end), ...]."""
    if idx.size == 0:
        return []
    cut = np.where(np.diff(idx) != 1)[0]
    return list(zip(np.r_[idx[0], idx[cut + 1]], np.r_[idx[cut], idx[-1]]))


def draw_borders(ax, MSC, color='black', lw=0.1, offset=0.5):
    """Subcatchment borders, drawn as one path (consecutive pixel edges merged: light vector files)."""
    xs, ys = [], []
    V = MSC[:-1, :-1] != MSC[1:, :-1]                 # vertical edges at x = i + 1
    for i in np.where(V.any(1))[0]:
        for a, b in _runs(np.where(V[i])[0]):
            xs += [i + 1 - offset, i + 1 - offset, np.nan]; ys += [a - offset, b + 1 - offset, np.nan]
    Hb = MSC[:-1, :-1] != MSC[:-1, 1:]                # horizontal edges at y = j + 1
    for j in np.where(Hb.any(0))[0]:
        for a, b in _runs(np.where(Hb[:, j])[0]):
            xs += [a - offset, b + 1 - offset, np.nan]; ys += [j + 1 - offset, j + 1 - offset, np.nan]
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle='projecting')


def draw_rivers(ax, OCN, width_factor=0.6, n_widths=40):
    """River network; line width grows with drainage area. Segments with similar width are drawn as
    one path (n_widths width classes): light vector files."""
    A = np.asarray(OCN['FD']['A']).ravel()
    X = np.asarray(OCN['FD']['X']).ravel() / OCN['cellsize']
    Y = np.asarray(OCN['FD']['Y']).ravel() / OCN['cellsize']
    down = np.asarray(OCN['FD']['downNode']).ravel().astype(int) - 1
    outlet = int(np.ravel(OCN['outlet'])[0]) - 1
    riv = np.where((A >= OCN['thrA']) & (np.arange(A.size) != outlet))[0]
    lws = width_factor * (A[riv] * 1e-1 * 1e-8) ** 0.3
    edges = np.linspace(lws.min(), lws.max() + 1e-9, n_widths + 1)
    cls = np.digitize(lws, edges) - 1
    for c in np.unique(cls):
        sel = riv[cls == c]
        xs = np.column_stack([X[sel], X[down[sel]], np.full(sel.size, np.nan)]).ravel()
        ys = np.column_stack([Y[sel], Y[down[sel]], np.full(sel.size, np.nan)]).ravel()
        ax.plot(xs, ys, color=RIVER_COLOR, lw=lws[cls == c].mean(), solid_capstyle='round')


def draw_dams(ax, OCN, ms=15):
    rp = np.where(np.asarray(OCN['ReservoirsPixel']).ravel())[0]
    if rp.size:
        X = np.asarray(OCN['FD']['X']).ravel()[rp] / OCN['cellsize']
        Y = np.asarray(OCN['FD']['Y']).ravel()[rp] / OCN['cellsize']
        ax.plot(X, Y, '^', markersize=ms, markerfacecolor='r', markeredgecolor='k', linestyle='none',
                zorder=11)


def draw_node_outline(ax, OCN, mask_nodes, color='black', lw=2):
    """Outline of a set of nodes (seeding nodes, reference node)."""
    m = assignSC(OCN['MSC'], np.asarray(mask_nodes, dtype=float)) > 0.5
    if m.any():
        ax.contour(m.T, levels=[0.5], colors=color, linewidths=lw, origin='lower', zorder=10)


def draw_frame(ax, MSC):
    nx, ny = MSC.shape
    nx -= 1
    ny -= 1
    ax.plot([-0.5, -0.5, nx + .5, nx + .5, -0.5], [-0.5, ny + .5, ny + .5, -0.5, -0.5], color='k')


def draw_map(ax, OCN, X, cmap, norm=None, alpha=0.78, origin=None, seeding=None, dams=True,
             frame=True, river_width=0.6, border_lw=0.1, ref_node=None, dam_ms=15):
    """Node-value map (burden, spreading probability)."""
    G = to_grid(OCN, X)
    im = ax.imshow(G.T, cmap=cmap, norm=norm, alpha=alpha, origin=origin, interpolation='nearest')
    if seeding is not None:
        draw_node_outline(ax, OCN, np.asarray(seeding) > 0.09)
    if ref_node is not None:
        v = np.zeros(OCN['nNodes']); v[ref_node] = 1
        draw_node_outline(ax, OCN, v)
    draw_borders(ax, OCN['MSC'], lw=border_lw, offset=0.5)
    draw_rivers(ax, OCN, width_factor=river_width)
    if dams:
        draw_dams(ax, OCN, ms=dam_ms)
    if frame:
        draw_frame(ax, OCN['MSC'])
    ax.set_axis_off()
    return im


def draw_HumBurden_Reservoirs(OCN, X, cmap=None, seeding=None, ax=None, norm=None, frame=True):
    """Map of the human worm burden."""
    ax = plt.gca() if ax is None else ax
    cmap = plt.cm.viridis if cmap is None else cmap
    return draw_map(ax, OCN, X, cmap, norm=norm, alpha=0.78, seeding=seeding, frame=frame)


def draw_spreadingprobability_Reservoirs(OCN, X, cmap=None, ax=None, vmin=0, vmax=45, frame=True):
    """Map of the spreading probability of each node."""
    ax = plt.gca() if ax is None else ax
    cmap = plt.cm.viridis if cmap is None else cmap
    im = draw_map(ax, OCN, X, cmap, alpha=0.78, frame=frame)
    im.set_clim(vmin, vmax)
    return im


def draw_habitat(OCN, habitat, ax=None, habitat_color=None, alpha=0.8, seeding=None,
                 seeding_color='black', seeding_lw=2, dam_ms=15, added=None, added_color=None):
    """Snail habitat (pixels), optionally with the habitat added by reservoirs and the seed nodes."""
    ax = plt.gca() if ax is None else ax
    habitat_color = [0.4588, 0.7804, 0.5451] if habitat_color is None else habitat_color
    G = (to_grid(OCN, np.asarray(habitat, dtype=float)) > 0).astype(int)
    colors = [[0.902, 0.902, 0.902], habitat_color]
    if added is not None:
        G[to_grid(OCN, np.asarray(added, dtype=float)) > 0] = 2
        colors.append([0.18, 0.45, 0.75] if added_color is None else added_color)
    cm = ListedColormap(colors)
    ax.imshow(G.T, cmap=cm, alpha=alpha, origin='lower', vmin=0, vmax=len(colors) - 1, interpolation='nearest')
    draw_borders(ax, OCN['MSC'], lw=0.5, offset=0.0)
    draw_rivers(ax, OCN, width_factor=0.9)
    draw_dams(ax, OCN, ms=dam_ms)
    if seeding is not None:
        draw_node_outline(ax, OCN, np.asarray(seeding) > 0.09, color=seeding_color, lw=seeding_lw)
    draw_frame(ax, OCN['MSC'])
    ax.set_aspect('equal')
    ax.set_axis_off()


def draw_layer(OCN, X, ax=None, cmap=None, alpha=0.6, vmin=None, vmax=None, cbar_label='',
               cbar_label_size=16, cbar_tick_size=14, colorbar=True, ref_node=None, dams=True, norm=None):
    """Node or pixel layer (elevation, population, fish, fish movement)."""
    ax = plt.gca() if ax is None else ax
    cmap = plt.cm.pink_r if cmap is None else cmap
    G = to_grid(OCN, X)
    im = ax.imshow(G.T, cmap=cmap, alpha=alpha, origin='lower', norm=norm, interpolation='nearest')
    if norm is None:
        im.set_clim(np.nanmin(G) if vmin is None else vmin, np.nanmax(G) if vmax is None else vmax)
    if colorbar:
        cb = plt.colorbar(im, ax=ax)
        cb.set_label(cbar_label, fontsize=cbar_label_size)
        cb.ax.tick_params(labelsize=cbar_tick_size)
    draw_borders(ax, OCN['MSC'], lw=0.5, offset=0.5)
    draw_rivers(ax, OCN, width_factor=0.9)
    if dams:
        draw_dams(ax, OCN)
    if ref_node is not None:
        v = np.zeros(OCN['nNodes']); v[ref_node] = 1
        draw_node_outline(ax, OCN, v)
    draw_frame(ax, OCN['MSC'])
    ax.set_aspect('equal')
    ax.set_axis_off()
    return im


def set_common_extent(ax, OCN, width, height, origin=None):
    """Same box (width x height pixels, map centred) for maps of networks of different size."""
    nx, ny = OCN['MSC'].shape
    cx, cy = (nx - 1) / 2, (ny - 1) / 2
    ax.set_xlim(cx - width / 2, cx + width / 2)
    if origin == 'lower':
        ax.set_ylim(cy - height / 2, cy + height / 2)
    else:
        ax.set_ylim(cy + height / 2, cy - height / 2)
    ax.set_aspect('equal', adjustable='box')
    ax.set_axis_on()
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color('k'); sp.set_linewidth(1.2)
