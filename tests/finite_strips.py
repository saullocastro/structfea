r"""Finite strip solution of the buckling of prismatic thin-walled members

Independent reference of ``tests/test_shells_KG_inplane.py``, without any
code of ``structfea``.

Notes
-----
The strips run along the member `x`, with `y` across the strip and `k = n
\pi/L`. The sections at both ends keep their shape and are free to warp: `u =
U(y) \cos k x`, `v = V(y) \sin k x`, `w = W(y) \sin k x`, exact along `x`. `U`
and `V` are quadratic and `W` cubic across each strip, thin plates after
Kirchhoff, as in the finite strip method of Cheung (1976). The uniform axial
stress works on `(u_{,x}^2 + v_{,x}^2 + w_{,x}^2)/2`, or on `w_{,x}^2/2`
alone.

References
----------
Cheung, Y. K., Finite Strip Method in Structural Analysis, Pergamon Press,
Oxford, 1976.

"""
import numpy as np
from scipy.linalg import eigh


def buckling_stress(corners, plates, L, E, nu, n=1, inplane=True,
                    num_strips=6):
    r"""Lowest buckling stress of a member with ``n`` half-waves

    Parameters
    ----------
    corners : list
        Points ``(y, z)`` of the section.
    plates : list
        Tuples ``(i, j, t)``: corners at both sides and thickness.
    L, E, nu : float
        Length, Young's modulus and Poisson's ratio.
    n : int, optional
        Number of half-waves along the member.
    inplane : bool, optional
        Whether the stress works on the slopes of the three displacements,
        or on that of the one along the normal alone.
    num_strips : int, optional
        Number of strips of each plate.

    Returns
    -------
    sigma : float
        Compressive stress.

    """
    corners = [np.array(c, dtype=float) for c in corners]
    lines = list(corners)
    strips = []
    for i, j, t in plates:
        ids = [i] + [len(lines) + a for a in range(num_strips - 1)] + [j]
        lines += [corners[i] + (corners[j] - corners[i])*a/num_strips
                  for a in range(1, num_strips)]
        strips += [(ids[a], ids[a + 1], t) for a in range(num_strips)]
    # NOTE u, v, w and the rotation about x of each line, and U, V in the
    #      middle of each strip
    N = 4*len(lines)
    size = N + 2*len(strips)
    K = np.zeros((size, size))
    G = np.zeros((size, size))
    k = n*np.pi/L
    points, weights = np.polynomial.legendre.leggauss(5)
    S = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu)/2]])
    for s, (i, j, t) in enumerate(strips):
        d = lines[j] - lines[i]
        b = np.hypot(*d)
        c, sn = d/b
        # NOTE strip unknowns: U1 U2 U3 V1 V2 V3 W1 W1' W2 W2'
        T = np.zeros((10, size))
        T[0, 4*i] = T[1, 4*j] = T[2, N + 2*s] = T[5, N + 2*s + 1] = 1
        for q, iv, iw in ((i, 3, 6), (j, 4, 8)):
            T[iv, 4*q + 1:4*q + 3] = c, sn
            T[iw, 4*q + 1:4*q + 3] = -sn, c
            T[iw + 1, 4*q + 3] = 1
        C = E*t/(1 - nu**2)
        for x, wt in zip((points + 1)/2, weights/2*b):
            U, V, W, dU, dV, dW, ddW = np.zeros((7, 10))
            U[:3] = V[3:6] = (1 - x)*(1 - 2*x), x*(2*x - 1), 4*x*(1 - x)
            dU[:3] = dV[3:6] = np.array([4*x - 3, 4*x - 1, 4 - 8*x])/b
            W[6:] = (1 - 3*x**2 + 2*x**3, b*(x - 2*x**2 + x**3),
                     3*x**2 - 2*x**3, b*(x**3 - x**2))
            dW[6:] = ((6*x**2 - 6*x)/b, 1 - 4*x + 3*x**2,
                      (6*x - 6*x**2)/b, 3*x**2 - 2*x)
            ddW[6:] = ((12*x - 6)/b**2, (6*x - 4)/b,
                       (6 - 12*x)/b**2, (6*x - 2)/b)
            Bm = np.array([-k*U, dV, dU + k*V])
            Bb = np.array([k**2*W, -ddW, -2*k*dW])
            K += T.T @ (wt*C*(Bm.T @ S @ Bm + t**2/12*Bb.T @ S @ Bb)) @ T
            slopes = np.array([U, V, W] if inplane else [W])
            G += T.T @ (wt*t*k**2*slopes.T @ slopes) @ T
    return 1/eigh(G, K, eigvals_only=True,
                  subset_by_index=[size - 1, size - 1])[0]
