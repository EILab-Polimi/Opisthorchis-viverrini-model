import numpy as np
from zipf import zipf


def build_setup(OCN, p, total_population, seed, n_seedings=10):
    """
    Hosts, habitat and exposure of a river network.

    Human population: Zipf distribution with random ranks among nodes.
    Fish population: proportional to the river area of each node.
    Snail population: proportional to the snail-habitat area of each node.
    xi: fraction of the eggs released by humans that reach snail habitat (random, decreasing with
        the population of the node).
    seedings: the initial conditions of the invasion experiments (1-2 random nodes with human
        burden 0.1 worms/person), drawn from the same random sequence.
    """
    np.random.seed(int(seed))
    s = {'nNodes': OCN['nNodes'], 'par': dict(p)}
    n = s['nNodes']
    s['X'] = OCN['W'].copy()          # river tree (adjacency between nodes)

    river_length = OCN['SC_RiverLength'].copy()
    out = np.argmax(OCN['SC_AccArea'])
    if river_length[out] == 0:
        river_length[out] = OCN['cellsize']

    s['H'] = zipf(np.random.permutation(n), 1, 250)
    s['H'] = s['H'] / np.sum(s['H']) * total_population
    s['F'] = p['dF'] * (river_length * OCN['SC_RiverWidth'])
    s['A'] = OCN['SC_SnailHabitat_Area'].astype(float).copy()
    s['S'] = s['A'] * p['dS']
    s['chi'] = p['c'] * s['H']                     # per-capita fishing rate
    s['par']['xi'] = np.random.rand(n) * np.exp(-np.random.rand(n) * 0.00001 * s['H'])
    s['par']['epsilon'] = np.full(n, p['epsilon0'])
    s['par']['theta'] = fish_exposure(s['S'], s['A'], s['F'], p)

    s['seedings'] = []
    for _ in range(n_seedings):
        nodes = np.random.choice(n, np.random.randint(1, 3), replace=False)
        s['seedings'].append(np.sort(nodes))
    return s


def fish_exposure(S, A, F, p):
    """Cercarial force of infection on fish per unit snail prevalence (quasi-steady cercariae)."""
    with np.errstate(divide='ignore', invalid='ignore'):
        theta = p['rho_C'] * p['beta_C'] * S / A / (p['mu_C'] + p['beta_C'] * F / A)
    return np.nan_to_num(theta)
