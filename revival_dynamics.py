from functools import reduce
import warnings
import numpy as np
import scipy.sparse
from scipy.optimize import brentq, minimize_scalar
from scipy.signal import find_peaks
from scipy.sparse.linalg import expm_multiply
from majorana_algebra import pauli_matrices, pauli_on_site
from mq_imbalanced import h_eta_register_pairing


def full_spectrum(H) -> dict:
    eigenvalues, eigenvectors = np.linalg.eigh(H.toarray())
    gap_global = float(eigenvalues[1] - eigenvalues[0])

    if gap_global < 1e-10:
        raise ValueError(f"degenerate ground state, Lehmann assumes it is unique: gap={gap_global}")

    return {
        'eigenvalues': eigenvalues,
        'eigenvectors': eigenvectors,
        'ground_state': eigenvectors[:, 0],
        'gap_global': gap_global,
    }


#in our JW convention chi_{2k} chi_{2k+1} = (i/2) Z_k, so the parity is the product of Z on all qubits
def fermion_parity(joint_chi: dict) -> scipy.sparse.csr_matrix:
    n_qubits = (len(joint_chi['L']) + len(joint_chi['R'])) // 2
    Z = pauli_matrices()['Z']
    z_sites = [pauli_on_site(Z, k, n_qubits) for k in range(n_qubits)]
    return scipy.sparse.csr_matrix(reduce(lambda a, b: a @ b, z_sites))


def spectral_weights(joint_chi: dict, spectrum: dict, alpha: str, beta: str) -> dict:
    if alpha not in ('L', 'R') or beta not in ('L', 'R'):
        raise ValueError(f"alpha and beta must be 'L' or 'R', got {alpha}, {beta}")

    gs = spectrum['ground_state']
    V_dag = spectrum['eigenvectors'].conj().T
    N = len(joint_chi['L'])
    weights = np.zeros(len(gs), dtype=complex)

    #<0|chi^a|n> and <n|chi^b|0> are not conjugates of each other unless a == b, so compute both
    for chi_a, chi_b in zip(joint_chi[alpha], joint_chi[beta]):
        left = (V_dag @ (chi_a.conj().T @ gs)).conj()
        right = V_dag @ (chi_b @ gs)
        weights = weights + left * right

    return {
        'omega': spectrum['eigenvalues'] - spectrum['eigenvalues'][0],
        'weights': weights / N,
        'alpha': alpha,
        'beta': beta,
        'N': N,
    }


#inside a degenerate block the individual weights depend on the arbitrary basis of eigh, but their sum does not
def cluster_frequencies(spectral: dict, tol: float = 1e-9) -> dict:
    order = np.argsort(spectral['omega'])
    omega = spectral['omega'][order]
    weights = spectral['weights'][order]

    starts = np.concatenate(([0], np.flatnonzero(np.diff(omega) >= tol) + 1))

    return {
        'omega': np.array([block.mean() for block in np.split(omega, starts[1:])]),
        'weights': np.add.reduceat(weights, starts),
        'alpha': spectral['alpha'],
        'beta': spectral['beta'],
        'N': spectral['N'],
    }


#not gap_global in general: chi flips the fermion parity, so the first excited state can have zero weight
def lowest_active_frequency(spectral: dict, weight_threshold: float = 1e-10) -> float:
    clustered = cluster_frequencies(spectral)
    active = clustered['omega'][np.abs(clustered['weights']) > weight_threshold]

    if len(active) == 0:
        raise ValueError(f"no frequency has |weight| > {weight_threshold}")

    return float(active[0])


#sum_n weights_n exp(sign * i w_n t), in blocks of times so that memory stays bounded (~160 MB per block)
def _lehmann_sum(omega, weights, t_grid, sign, block_size=None) -> np.ndarray:
    if block_size is None:
        block_size = max(1, 10**7 // len(omega))

    result = np.empty(len(t_grid), dtype=complex)
    for start in range(0, len(t_grid), block_size):
        block = t_grid[start:start + block_size]
        result[start:start + block_size] = np.exp(sign * 1j * np.outer(block, omega)) @ weights

    return result


def green_function_lehmann(spectral: dict, t_grid: np.ndarray, block_size: int | None = None) -> np.ndarray:
    return _lehmann_sum(spectral['omega'], spectral['weights'], t_grid, -1, block_size)


#independent check of the Lehmann form: does not use the full spectrum
def green_function_direct(H, joint_chi, ground_state, E0, alpha, beta, t_grid) -> np.ndarray:
    chis_a = joint_chi[alpha]
    chis_b = joint_chi[beta]
    bras = [chi_a.conj().T @ ground_state for chi_a in chis_a]
    kets = np.column_stack([chi_b @ ground_state for chi_b in chis_b])

    G = np.zeros(len(t_grid), dtype=complex)
    for k, t in enumerate(t_grid):
        psi = expm_multiply(-1j * t * H, kets)
        G[k] = np.exp(1j * E0 * t) * sum(np.vdot(bra, psi[:, i]) for i, bra in enumerate(bras))

    return G / len(chis_a)


def transmission_amplitude(G: np.ndarray) -> np.ndarray:
    return 2 * np.abs(G)


def anticommutator_lehmann(spectral_ab: dict, spectral_ba: dict, t_grid: np.ndarray,
                           block_size: int | None = None) -> np.ndarray:
    forward = _lehmann_sum(spectral_ab['omega'], spectral_ab['weights'], t_grid, -1, block_size)
    backward = _lehmann_sum(spectral_ba['omega'], spectral_ba['weights'], t_grid, +1, block_size)
    C = forward + backward

    max_imag = np.abs(C.imag).max()
    if max_imag >= 1e-12:
        raise ValueError(f"anticommutator must be real, max |imag| = {max_imag}")

    return C.real


def time_grid_for(spectral_list: list, t_max: float, points_per_period: int = 20) -> np.ndarray:
    W = 0.0
    n_active = 0
    for spectral in spectral_list:
        clustered = cluster_frequencies(spectral)
        active = clustered['omega'][np.abs(clustered['weights']) > 1e-10]
        if len(active) > 0:
            W = max(W, float(active.max()))
            n_active = max(n_active, len(active))

    if W == 0.0:
        raise ValueError("no frequency has |weight| > 1e-10")

    dt = 2 * np.pi / (points_per_period * W)

    #memory is bounded by the Lehmann blocks, what can blow up is the compute time
    n_points = int(t_max / dt) + 1
    if n_points * n_active > 1e10:
        warnings.warn(f"long computation: {n_points} points x {n_active} active frequencies")

    return np.arange(0, t_max + dt, dt)


#in a sweep it is easy to pass a C_LR from one spectrum and weights from another
def _check_C_matches_weights(t_grid, C_LR, spectral_LR, spectral_RL):
    idx = np.linspace(0, len(t_grid) - 1, 5).astype(int)
    mismatch = np.abs(anticommutator_lehmann(spectral_LR, spectral_RL, t_grid[idx]) - C_LR[idx])
    worst = int(np.argmax(mismatch))

    if mismatch[worst] > 1e-10:
        raise ValueError(
            f"C_LR does not match the weights: mismatch={mismatch[worst]:.3e} at t={t_grid[idx[worst]]}"
        )


def arrival_time(t_grid: np.ndarray, C_LR: np.ndarray, eps: float, spectral_LR: dict, spectral_RL: dict) -> dict:
    _check_C_matches_weights(t_grid, C_LR, spectral_LR, spectral_RL)

    if not 0 < eps < 1:
        raise ValueError(f"eps must be in (0, 1), got {eps}")
    if t_grid[0] != 0:
        raise ValueError(f"t_grid must start at 0, got {t_grid[0]}")

    abs_C = np.abs(C_LR)
    S = float(abs_C.max())
    if S < 1e-12:
        raise ValueError(f"no signal: S = max |C_LR| = {S}")

    threshold = eps * S
    k = np.flatnonzero(abs_C[1:] >= threshold)[0] + 1

    def excess(t):
        return abs(anticommutator_lehmann(spectral_LR, spectral_RL, np.array([t]))[0]) - threshold

    return {
        'tau': float(brentq(excess, t_grid[k - 1], t_grid[k])),
        'eps': eps,
        'S': S,
        'tau_grid': float(t_grid[k]),
    }


def first_prominent_peak(t_grid: np.ndarray, C_LR: np.ndarray, spectral_LR: dict, spectral_RL: dict,
                         rel_prominence: float = 0.25) -> dict:
    _check_C_matches_weights(t_grid, C_LR, spectral_LR, spectral_RL)

    abs_C = np.abs(C_LR)
    S = float(abs_C.max())
    if S < 1e-12:
        return {'tau': None, 'value': None, 'prominence': None, 'peaks': []}

    indices, properties = find_peaks(abs_C, prominence=rel_prominence * S)
    peaks = [
        {'t': float(t_grid[k]), 'value': float(abs_C[k]), 'prominence': float(p)}
        for k, p in zip(indices, properties['prominences'])
    ]

    if len(peaks) == 0:
        return {'tau': None, 'value': None, 'prominence': None, 'peaks': peaks}

    k = indices[0]

    def neg_abs_C(t):
        return -abs(anticommutator_lehmann(spectral_LR, spectral_RL, np.array([t]))[0])

    refined = minimize_scalar(neg_abs_C, bounds=(t_grid[k - 1], t_grid[k + 1]), method='bounded',
                              options={'xatol': 1e-10})

    return {
        'tau': float(refined.x),
        'value': float(-refined.fun),
        'prominence': peaks[0]['prominence'],
        'peaks': peaks,
    }


#beyond ~t_H the signal is a finite-size recurrence of an almost periodic function, not traversal
def heisenberg_time(spectral: dict, weight_threshold: float = 1e-6) -> float:
    clustered = cluster_frequencies(spectral)
    active = clustered['omega'][np.abs(clustered['weights']) > weight_threshold]

    if len(active) < 2:
        warnings.warn(f"fewer than 2 frequencies with |weight| > {weight_threshold}: t_H is infinite")
        return np.inf

    return float(2 * np.pi / np.diff(active).min())


def traversal_time(spectral_LR: dict, t_min: float, t_max: float, n_grid: int = 4000) -> dict:
    if t_max <= t_min:
        raise ValueError(f"empty interval: t_min={t_min}, t_max={t_max}")

    t_grid = np.linspace(t_min, t_max, n_grid)
    T = transmission_amplitude(green_function_lehmann(spectral_LR, t_grid))

    peaks = np.flatnonzero((T[1:-1] > T[:-2]) & (T[1:-1] > T[2:])) + 1
    local_maxima = [(float(t_grid[k]), float(T[k])) for k in peaks]

    if len(peaks) == 0:
        return {'tau': None, 'T_at_tau': None, 'tau_grid': None, 'local_maxima': local_maxima}

    k = peaks[0]

    def neg_T(t):
        return -transmission_amplitude(green_function_lehmann(spectral_LR, np.array([t])))[0]

    #Lehmann is exact at any t, so refining inside the grid cell is legitimate
    refined = minimize_scalar(neg_T, bounds=(t_grid[k - 1], t_grid[k + 1]), method='bounded',
                              options={'xatol': 1e-10})

    return {
        'tau': float(refined.x),
        'T_at_tau': float(-refined.fun),
        'tau_grid': float(t_grid[k]),
        'local_maxima': local_maxima,
    }


def run_revival(
    joint_chi: dict,
    couplings_L: dict,
    couplings_R: dict,
    eta: float,
    mu: float,
    t_max: float | None = None,
    n_grid: int = 4000,
    t_min_fraction: float = 0.25,
) -> dict:

    H = h_eta_register_pairing(joint_chi, couplings_L, couplings_R, eta, mu)
    spectrum = full_spectrum(H)
    spectral = {
        alpha + beta: spectral_weights(joint_chi, spectrum, alpha, beta)
        for alpha, beta in [('L', 'L'), ('L', 'R'), ('R', 'L'), ('R', 'R')]
    }

    w1 = lowest_active_frequency(spectral['LR'])
    t_H = heisenberg_time(spectral['LR'])

    #excludes the trivial maximum near t = 0: the TFD already correlates L and R, so T_LR(0) != 0
    t_min = t_min_fraction * 2 * np.pi / w1
    if t_max is None:
        t_max = min(0.25 * t_H, 20 * 2 * np.pi / w1)

    #superseded by the arrival times of the anticommutator: this criterion needs an
    #arbitrary t_min, because G> includes the correlation the TFD already has at t = 0
    traversal = traversal_time(spectral['LR'], t_min, t_max, n_grid=n_grid)
    tau_greater = traversal['tau']
    reliable_greater = (tau_greater is not None) and (tau_greater < 0.25 * t_H)

    t_grid = time_grid_for(list(spectral.values()), t_max)
    C_LL = anticommutator_lehmann(spectral['LL'], spectral['LL'], t_grid)
    C_LR = anticommutator_lehmann(spectral['LR'], spectral['RL'], t_grid)

    tau_arrival = {
        eps: arrival_time(t_grid, C_LR, eps, spectral['LR'], spectral['RL'])['tau']
        for eps in (0.1, 0.25, 0.5)
    }
    tau_peak = first_prominent_peak(t_grid, C_LR, spectral['LR'], spectral['RL'])['tau']
    arrival_reliable = (tau_peak is not None) and all(
        tau < 0.25 * t_H for tau in [*tau_arrival.values(), tau_peak]
    )

    return {
        'gap_global': spectrum['gap_global'],
        'w1': w1,
        't_H': t_H,
        't_min': float(t_min),
        't_max': float(t_max),
        'tau_greater_first_max': tau_greater,
        'T_greater_at_tau': traversal['T_at_tau'],
        'tau_greater_over_tH': None if tau_greater is None else float(tau_greater / t_H),
        'reliable_greater': reliable_greater,
        'tau_arrival': tau_arrival,
        'tau_peak': tau_peak,
        'arrival_reliable': arrival_reliable,
        't_grid': t_grid,
        'C_LL': C_LL,
        'C_LR': C_LR,
        'T_LL': transmission_amplitude(green_function_lehmann(spectral['LL'], t_grid)),
        'T_LR': transmission_amplitude(green_function_lehmann(spectral['LR'], t_grid)),
        'T_RL': transmission_amplitude(green_function_lehmann(spectral['RL'], t_grid)),
        'T_RR': transmission_amplitude(green_function_lehmann(spectral['RR'], t_grid)),
    }
