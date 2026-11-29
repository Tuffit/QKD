from collections import defaultdict
import numpy as np
import scipy 
from scipy.sparse import csr_matrix
from itertools import combinations

def generate_couplings(n_majorana: int, J: float = 1.0, seed: int| None = None) -> dict[tuple[int,int,int,int], float]:
    couplings=dict()
    rng = np.random.default_rng(seed)
    sigma = np.sqrt(6 * J**2 / n_majorana**3)
    for i, j, k, l in combinations(range(n_majorana), 4):
        Jijkl = rng.normal(0, sigma)
        couplings[(i,j,k,l)] = Jijkl
    return couplings


def syk_hamiltonian(chi: list[scipy.sparse.csr_matrix], couplings: dict[tuple[int,int,int,int], float]) -> scipy.sparse.csr_matrix:
    dim = chi[0].shape[0]
    H = csr_matrix((dim, dim), dtype=complex)
    for (i, j, k, l), Jval in couplings.items():
        term = chi[i] @ chi[j] @ chi[k] @ chi[l]   
        H = H + Jval * term                        
    return H

DENSE_MAX_DIM = 4096

#k is the number of eigenvalues
# eigsh does not guarantee ascending order of the returned eigenpairs (its random start
# vector makes the order vary between calls near a level crossing), so taking column 0
# could return an excited state. Up to DENSE_MAX_DIM the dense solver is used (ascending
# by construction); above it, eigsh output is sorted explicitly.
def ground_state_gap(H: scipy.sparse.csr_matrix, k:int=3) -> dict:
    if H.shape[0] <= DENSE_MAX_DIM:
        dense = H.toarray() if scipy.sparse.issparse(H) else np.asarray(H)
        all_values, all_vectors = np.linalg.eigh(dense)
        eigenvalues, eigenvectors = all_values[:k], all_vectors[:, :k]
    else:
        eigenvalues, eigenvectors = scipy.sparse.linalg.eigsh(H, k=k, which='SA')
        order = np.argsort(eigenvalues)
        eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]
    ground_state = eigenvectors[:,0]
    gap= eigenvalues[1]-eigenvalues[0]
    if gap < 0:
        raise RuntimeError(f"negative gap after sorting eigenvalues: {gap}")
    degenerate =  True if gap < 1e-8 else False
    return {'eigenvalues': eigenvalues,'ground_state': ground_state, 'gap':gap, 'degenerate':degenerate}