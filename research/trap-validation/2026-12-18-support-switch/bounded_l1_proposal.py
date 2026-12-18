"""Research-only bounded weighted L1 proposal; NOT an acceptance certificate.
Inputs are dimensionless linearized rows. Hard constraints are never given slacks.
The caller must perform actual nonlinear geometry and independent acceptance checks.
"""
import numpy as np
from scipy.sparse import csr_matrix, eye, hstack, vstack
from scipy.optimize import linprog


def solve_proposal(A, b, H, h, weights, cap, radius, move_weights=None,
                   move_penalty=1e-5, time_limit=25, tolerance=1e-9):
    A, H = csr_matrix(A), csr_matrix(H)
    p, n = A.shape
    b, h, weights = map(lambda x: np.asarray(x, dtype=float), (b, h, weights))
    assert H.shape[1] == n and b.shape == (p,) and h.shape == (H.shape[0],)
    assert weights.shape == (p,) and np.isfinite(weights).all() and (weights > 0).all()
    assert np.isfinite(cap) and cap >= 0 and np.isfinite(radius) and radius > 0
    assert np.isfinite(b).all() and np.isfinite(h).all()
    # A x - s <= b, 0 <= s <= cap; H x <= h is hard.
    G = vstack([hstack([A, -eye(p, format='csr')]),
                hstack([H, csr_matrix((H.shape[0], p))])], format='csr')
    rhs = np.r_[b, h]
    cost = np.r_[np.zeros(n), weights]
    bounds = [(-radius, radius)] * n + [(0, cap)] * p
    if move_weights is not None:
        move_weights = np.asarray(move_weights, dtype=float)
        assert move_weights.shape == (n,) and np.isfinite(move_weights).all() and (move_weights > 0).all()
        assert move_penalty > 0
        I, Z = eye(n, format='csr'), csr_matrix((n, p))
        G = hstack([G, csr_matrix((G.shape[0], n))], format='csr')
        G = vstack([G, hstack([I, Z, -I]), hstack([-I, Z, -I])], format='csr')
        rhs = np.r_[rhs, np.zeros(2*n)]
        cost = np.r_[cost, move_penalty*move_weights]
        bounds += [(0, radius)] * n
    return linprog(cost, A_ub=G, b_ub=rhs, bounds=bounds, method='highs-ipm',
                   options={'time_limit':time_limit,
                            'primal_feasibility_tolerance':tolerance,
                            'dual_feasibility_tolerance':tolerance,
                            'ipm_optimality_tolerance':max(tolerance*.1,1e-12)})


def _test():
    # Conflicting soft rows, weighted solution must obey the bounded max.
    r=solve_proposal([[1],[-1]],[0,-1],csr_matrix((0,1)),[],[1,3],.75,2,[1])
    assert r.success and abs(r.x[0]-.75)<1e-7
    assert np.max(r.x[1:3]) <= .75+1e-9
    # A hard condition must not use a soft slack.
    r=solve_proposal([[1],[-1]],[0,-1],[[1]],[.4],[1,3],.75,2,[1])
    assert r.success and abs(r.x[0]-.4)<1e-7
    # Conflict exceeding capped slack must be rejected, not silently relaxed.
    r=solve_proposal([[1],[-1]],[0,-1],csr_matrix((0,1)),[],[1,1],.49,2,[1])
    assert not r.success and r.status==2
    # On a zero residual nullspace, tie-break leaves unused coordinate at 0.
    r=solve_proposal([[-1,0]],[-.2],csr_matrix((0,2)),[],[1],0.,2,[1,1])
    assert r.success and np.allclose(r.x[:2],[.2,0],atol=1e-8)
    print('4 bounded L1 / hard constraint / infeasibility / nullspace tie-break tests passed')

if __name__=='__main__':
    _test()
