import os
import numpy as np
import scipy.io as sio
from scipy.spatial import cKDTree

CELLSIZE = 10000.0     # pixel size [m]


def build_OCN(name, thrA, n_dams, seed_value, portfolio=0, dam_pixels=None, data_dir="dataOCN"):
    """
    River network (Optimal Channel Network), dams and snail habitat.

    Parameters
    ----------
    name : .mat file of the OCN in ``data_dir`` (e.g. "OCN_1.mat").
    thrA : drainage-area threshold defining river pixels [m2].
    n_dams : number of dams, placed on random river pixels.
    seed_value : random seed of the network (snail habitat).
    portfolio : index of the dam portfolio (the dam locations are drawn with seed_value + portfolio).
    dam_pixels : explicit dam locations (pixel indices); overrides the random placement.

    Returns a dictionary with the subcatchment (node) structure, the river pixels, the dams and the
    snail-habitat map. Each node is a subcatchment; nodes are 0-based in the returned arrays
    (``CTC`` and ``MSC`` keep the 1-based labels of the OCN files).
    """
    np.random.seed(seed_value)
    data = sio.loadmat(os.path.join(data_dir, name))

    X = data['X'].squeeze()
    Y = data['Y'].squeeze()
    CTC = data['CTC'].squeeze()
    FD_A = data['FD_A']
    downNode = data['downNode'].squeeze()
    A = data['A'].squeeze()
    FD_Z = data['FD_Z'].squeeze()

    OCN = {'name': name, 'thrA': thrA, 'cellsize': CELLSIZE}
    NX = int(np.ceil(np.max(X / CELLSIZE)))
    NY = int(np.ceil(np.max(Y / CELLSIZE)))
    XI = np.ceil(X / CELLSIZE).astype(int)
    YI = np.ceil(Y / CELLSIZE).astype(int)
    OCN['geometry'] = {'NX': NX, 'NY': NY, 'XI': XI, 'YI': YI}

    # subcatchment map (1-based labels, 0 outside the basin)
    OCN['MSC'] = np.zeros((NX, NY))
    OCN['MSC'][XI - 1, YI - 1] = CTC
    OCN['nNodes'] = int(np.max(CTC))
    OCN['outlet'] = data['outlet'].squeeze()          # outlet pixel (1-based)
    OCN['CTC'] = CTC
    OCN['FD'] = {'A': FD_A, 'X': data['FD_X'], 'Y': data['FD_Y'],
                 'downNode': data['FD_downNode'].squeeze(), 'Z': FD_Z}

    OCN['SC_AccArea'] = A                                       # drainage area of each node
    OCN['SC_RiverLength'] = data['R_length'].squeeze()
    OCN['SC_RiverWidth'] = data['R_width'].squeeze()

    # river tree between nodes: W[n, u] = 1 if node u drains into node n
    n = OCN['nNodes']
    OCN['W'] = np.zeros((n, n))
    down_sc = -np.ones(n, dtype=int)
    for nn in range(n):
        OCN['W'][nn, np.where(downNode == (nn + 1))[0]] = 1
        if downNode[nn] > 0:
            down_sc[nn] = int(downNode[nn]) - 1
    OCN['downNodeSC'] = down_sc                 # downstream node (-1 for the outlet node)
    OCN['outletNode'] = int(np.argmax(A))

    # dams on random river pixels
    np.random.seed(seed_value + portfolio)
    river_pixels = np.where(FD_A >= thrA)[0]
    if dam_pixels is not None:
        dams = np.asarray(dam_pixels, dtype=int)
    elif n_dams > 0:
        dams = np.random.choice(river_pixels, min(n_dams, river_pixels.size), replace=False)
    else:
        dams = np.array([], dtype=int)
    OCN['nres'] = int(dams.size)
    OCN['ReservoirsPixel'] = np.zeros_like(FD_A, dtype=bool)
    OCN['ReservoirsPixel'][dams] = True
    OCN['DamPixels'] = dams
    OCN['DamNodes'] = CTC[dams].astype(int) - 1 if dams.size else np.array([], dtype=int)
    np.random.seed(seed_value)

    # snail-habitat suitability: decreases with elevation and with the distance from the river
    river = (FD_A >= thrA).squeeze()
    distance, _ = cKDTree(np.column_stack([X[river], Y[river]])).query(np.column_stack([X, Y]))
    k_dist = -np.log(0.25) / 20000
    prob = 0.8 * np.exp(-FD_Z * 0.0008) * np.exp(-k_dist * distance)
    # impoundment: higher suitability in the subcatchment hosting the dam (weaker elevation decay)
    for rp in dams:
        node_pixels = (CTC == CTC[rp])
        prob.flat[rp] = max(prob.flat[rp], 0.95)
        others = node_pixels.copy()
        others.flat[rp] = False
        prob[others] = np.exp(-FD_Z[others] * 0.00008) * np.exp(-k_dist * distance[others])
    OCN['SnailHabitatSuitability'] = np.random.rand(*FD_Z.shape) <= prob
    OCN['SC_SnailHabitat_Area'] = np.bincount(
        CTC.astype(int) - 1, weights=OCN['SnailHabitatSuitability'].astype(float),
        minlength=n) * CELLSIZE ** 2
    return OCN
