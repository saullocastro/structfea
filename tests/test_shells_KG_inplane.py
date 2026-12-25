r"""Geometric stiffness of the shells with the slopes of the three
displacements

``update_KG`` and ``update_KG_given_stress`` of the four shell elements with
the default ``inplane=1`` are checked on one element (blocks, rigid turn,
tangent of the internal forces, hourglass patterns), and the lowest buckling
loads of tubes, box, I-, cruciform and channel columns, an I-beam in bending,
a stiffened panel, a flat panel and a plate that buckles in its own plane are
compared with closed formulas and with two independent solutions,
trigonometric functions for the cylinders and the finite strips of
``tests/finite_strips.py``. ``inplane=0`` gives the matrix of the versions up
to 0.12.4, and the wrong loads that go with it.

Notes
-----
All members are simply supported: the sections at both ends keep their shape
and are free to warp. With the slope of the displacement along the normal
alone, the work of the stress on the displacements in the plane of the walls
is lost, and the load of a mode in which walls move in their own plane is too
high.

References
----------
Timoshenko, S. P. and Gere, J. M., Theory of Elastic Stability, 2nd ed.,
McGraw-Hill, New York, 1961.

"""
import sys
sys.path.append('..')

import numpy as np
import pytest
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, spsolve

import structfea
from structfea import DOF, DOUBLE, INT
from structfea.corotational import CorotationalModel
from structfea.shellprop_utils import isotropic_plate, laminated_plate
from structfea.solver import linear_buckling

from finite_strips import buckling_stress

NUM_NODES = {'Quad4': 4, 'Quad4R': 4, 'Tria3R': 3, 'Tria3DSG': 3}
NAMES = list(NUM_NODES)
E, NU = 1., 0.3


class Model:
    """Shell elements of one type on a mesh of quadrilaterals, each split
    into two triangles for the triangular elements"""
    def __init__(self, name, X, quads, thickness, rho=0.):
        self.X = np.asarray(X, dtype=float)
        self.x = self.X.flatten()
        self.N = DOF*len(self.X)
        self.data = getattr(structfea, name + 'Data')()
        probe = getattr(structfea, name + 'Probe')()
        thickness = np.broadcast_to(thickness, len(quads))
        cells = [(q, h) for q, h in zip(quads, thickness)]
        if NUM_NODES[name] == 3:
            cells = [(t, h) for (a, b, c, d), h in cells
                     for t in ((a, b, c), (a, c, d))]
        props = {h: isotropic_plate(thickness=h, E=E, nu=NU, rho=rho)
                 for h in set(thickness)}
        self.elems = []
        for k, (nodes, h) in enumerate(cells):
            elem = getattr(structfea, name)(probe)
            for i, node in enumerate(nodes):
                setattr(elem, 'n%d' % (i + 1), int(node))
                setattr(elem, 'c%d' % (i + 1), DOF*int(node))
            for K in ('KC0', 'KG', 'KCNL', 'M'):
                setattr(elem, 'init_k_' + K,
                        k*getattr(self.data, K + '_SPARSE_SIZE'))
            elem.update_rotation_matrix(self.x)
            self.elems.append((elem, props[h]))

    def matrix(self, name, u=None, stress=None, **kwargs):
        """KC0, KCNL, M or KG, the last one at ``u`` or for a uniform
        compressive ``stress`` along the global x or y axis"""
        size = getattr(self.data, name + '_SPARSE_SIZE')*len(self.elems)
        r, c = np.zeros((2, size), dtype=INT)
        v = np.zeros(size, dtype=DOUBLE)
        for elem, prop in self.elems:
            elem.update_probe_xe(self.x)
            if stress is not None:
                sigma, axis = stress
                a = ((elem.r11, elem.r12) if axis == 'x'
                     else (elem.r21, elem.r22))
                N = -sigma*prop.h*np.array([a[0]**2, a[1]**2, a[0]*a[1]])
                elem.update_KG_given_stress(*N, r, c, v, **kwargs)
                continue
            if u is not None:
                elem.update_probe_ue(u)
            getattr(elem, 'update_' + name)(r, c, v, prop, **kwargs)
        return coo_matrix((v, (r, c)), shape=(self.N, self.N)).tocsc()

    def buckling(self, held, KG, num=2):
        """Lowest load multipliers with the dofs ``held``"""
        bu = np.ones(self.N, dtype=bool)
        bu[held] = False
        KC0 = self.matrix('KC0')
        return linear_buckling(KC0[bu, :][:, bu], KG[bu, :][:, bu],
                               num_eigvalues=num)[0]


def relative_nodes(X, value, axis=0):
    return np.flatnonzero(np.isclose(X[:, axis], value))


def member(corners, plates, L, num_width, num_length, move=0.):
    """Mesh of a prismatic member along x: nodes, quadrilaterals and
    thicknesses; ``move`` shifts the inner nodes of the plates at random in
    their plane, as a fraction of the element size"""
    rng = np.random.default_rng(0)
    xs = np.linspace(0, L, num_length + 1)
    index, X, quads, thickness = {}, [], [], []

    def node(i, p, inner, step):
        key = (i, round(p[0], 9), round(p[1], 9))
        if key not in index:
            index[key] = len(X)
            d = move*rng.uniform(-1, 1, 2)*(0 < i < num_length)
            p = p + d[1]*step*inner
            X.append([xs[i] + d[0]*L/num_length, p[0], p[1]])
        return index[key]

    for a, b, t in plates:
        A, B = np.array(corners[a], float), np.array(corners[b], float)
        step = (B - A)/num_width
        for j in range(num_width):
            for i in range(num_length):
                quads.append([node(ii, A + step*jj, 0 < jj < num_width, step)
                              for ii, jj in ((i, j), (i + 1, j),
                                             (i + 1, j + 1), (i, j + 1))])
                thickness.append(t)
    return np.array(X), quads, thickness


def supported_ends(X, L):
    """Dofs of the ends that keep their shape and warp freely, and of the
    rigid translation along the member"""
    ends = np.r_[relative_nodes(X, 0.), relative_nodes(X, L)]
    middle = np.argmin(np.abs(X[:, 0] - L/2))
    return np.r_[DOF*ends + 1, DOF*ends + 2, DOF*ends + 3, DOF*middle]


# NOTE corners (y, z), plates (corner, corner, thickness) and length
MEMBERS = {
    'box': ([(0, 0), (1, 0), (1, 1), (0, 1)],
            [(0, 1, .02), (1, 2, .02), (2, 3, .02), (3, 0, .02)], 60.),
    'I': ([(-.5, 0), (0, 0), (.5, 0), (-.5, 1), (0, 1), (.5, 1)],
          [(0, 1, .05), (1, 2, .05), (3, 4, .05), (4, 5, .05), (1, 4, .05)],
          20.),
    'cruciform': ([(0, 0), (.5, 0), (0, .5), (-.5, 0), (0, -.5)],
                  [(0, 1, .01), (0, 2, .01), (0, 3, .01), (0, 4, .01)], 10.),
    'channel': ([(.5, 0), (0, 0), (0, 1), (.5, 1)],
                [(0, 1, .05), (1, 2, .05), (2, 3, .05)], 10.),
    # NOTE skin with three blades
    'panel': ([(0, 0), (.25, 0), (.5, 0), (.75, 0), (1, 0), (.25, .1),
               (.5, .1), (.75, .1)],
              [(0, 1, .01), (1, 2, .01), (2, 3, .01), (3, 4, .01),
               (1, 5, .01), (2, 6, .01), (3, 7, .01)], 3.),
}


def formula(name):
    r"""Closed formulas of the critical stress

    Notes
    -----
    Box and I-section, column with the shear stiffness `k_s A G`, Timoshenko
    and Gere (1961), Eq. (2-57): `\sigma = \sigma_E/(1 + \sigma_E/(k_s G))`.
    For the box `k_s = 20 (1 + \nu)/(48 + 39 \nu)` of a thin square tube; for
    the I-section bent about its weak axis `5/6` of the two flanges.
    Cruciform, torsion, `G t^2/b^2` with the bending of the plates along
    their length. Channel, bending and torsion coupled through the distance
    `x_0` of the shear centre to the centroid, Chapter 5 of the same book,
    without shear deformation.
    """
    L = MEMBERS[name][2]
    G = E/(2*(1 + NU))
    if name in ('box', 'I'):
        r2 = {'box': 1/6, 'I': 1/18}[name]
        ks = {'box': 20*(1 + NU)/(48 + 39*NU), 'I': 5/6*2/3}[name]
        sigma = np.pi**2*E*r2/L**2
        return sigma/(1 + sigma/(ks*G))
    if name == 'cruciform':
        t, b = .01, .5
        return G*(t/b)**2 + E*t**2/(12*(1 - NU**2))*(np.pi/L)**2
    b, h, t = .5, 1., .05
    A = (2*b + h)*t
    xc = b**2*t/A
    Is = t*h**3/12 + b*t*h**2/2
    Iw = 2*(t*b**3/12 + b*t*(b/2 - xc)**2) + h*t*xc**2
    x0 = xc + b**2*h**2*t/(4*Is)
    Cw = t*b**3*h**2/12*(3*b + 2*h)/(6*b + h)
    r2 = (Is + Iw)/A + x0**2
    sx = np.pi**2*E*Is/(A*L**2)
    st = (G*A*t**2/3 + np.pi**2*E*Cw/L**2)/(A*r2)
    beta = 1 - x0**2/r2
    return (sx + st - np.sqrt((sx + st)**2 - 4*beta*sx*st))/(2*beta)


def strips(name, inplane=True):
    corners, plates, L = MEMBERS[name]
    return min(buckling_stress(corners, plates, L, E, NU, n=n,
                               inplane=inplane) for n in range(1, 7))


@pytest.mark.parametrize('name, factor', [
    ('box', 2.001), ('I', 2.996), ('cruciform', 1.), ('channel', 1.871)])
def test_strips_against_formulas(name, factor):
    """The reference itself: the finite strips against the closed formulas,
    within 0.5 per cent, and the ratio of the loads without and with the
    in-plane slopes"""
    ref = strips(name)
    print(name, ref, formula(name), strips(name, inplane=False)/ref)
    assert np.isclose(ref, formula(name), rtol=5e-3)
    assert np.isclose(strips(name, inplane=False)/ref, factor, rtol=1e-3)


# NOTE elements across each plate and along the member, and the relative
#      difference to the finite strips on this mesh of the table of the
#      docstring below, rounded up
MEMBER_CASES = [
    ('box', 'Quad4', 4, 32, 0.004), ('I', 'Quad4', 4, 32, 0.005),
    ('cruciform', 'Quad4', 4, 32, 0.001), ('channel', 'Quad4', 4, 32, 0.001),
    ('panel', 'Quad4', 4, 32, 0.002), ('I', 'Quad4R', 8, 64, 0.03),
    ('channel', 'Quad4R', 8, 64, 0.02), ('panel', 'Tria3R', 4, 32, 0.04),
    ('channel', 'Tria3R', 4, 32, 0.04), ('channel', 'Tria3DSG', 8, 64, 0.07)]


@pytest.mark.parametrize('name, element, num_width, num_length, rtol',
                         MEMBER_CASES)
def test_members_under_axial_stress(name, element, num_width, num_length,
                                    rtol):
    r"""Lowest buckling stress against the finite strips, and with
    ``inplane=0`` against the finite strips without the in-plane slopes

    Measured ratios to the finite strips, with ``inplane=1``, 4 by 32 and 8
    by 64 elements for each plate, and their extrapolation with the square of
    the element size; those with ``inplane=0`` to the finite strips without
    the in-plane slopes differ by at most 0.016 on the coarse meshes and
    0.005 on the fine ones::

                      Quad4                  Quad4R
        box        1.0033 1.0008 1.000    1.2114 1.0528 1.000
        I          1.0034 1.0009 1.000    1.1174 1.0293 1.000
        cruciform  0.9997 0.9990 0.999    1.0156 1.0029 0.999
        channel    1.0004 0.9937 0.991    1.0700 1.0111 0.991
        panel      1.0014 0.9985 0.998    1.0620 1.0136 0.997

                      Tria3R                 Tria3DSG
        box        1.2043 1.0513 1.000    2.2833 1.3217 1.001
        I          1.0956 1.0243 1.001    1.5829 1.1472 1.002
        cruciform  0.9718 0.9920 0.999         -
        channel    1.0308 1.0044 0.996    1.2490 1.0612 0.999
        panel      1.0368 1.0086 0.999         -

    Notes
    -----
    The finite strips are thin plates, and the elements have transverse shear
    strains, which lower the torsional stiffness of the plates near their free
    edges: the channel, with `t/b` up to 0.1, converges to 0.4 to 0.9 per cent
    below the strips.
    """
    corners, plates, L = MEMBERS[name]
    X, quads, t = member(corners, plates, L, num_width, num_length)
    model = Model(element, X, quads, t)
    held = supported_ends(X, L)
    for inplane in (1, 0):
        KG = model.matrix('KG', stress=(1., 'x'), inplane=inplane)
        ratio = (model.buckling(held, KG)[0]
                 / strips(name, inplane=bool(inplane)))
        print(name, element, num_width, num_length, inplane, ratio)
        assert np.isclose(ratio, 1, rtol=rtol)


def test_lateral_buckling_of_a_beam():
    r"""Lateral-torsional buckling of a simply supported I-beam in uniform
    bending, whose compressed flange moves in its own plane, against the
    classical moment; with ``inplane=0`` the load is four times too high

    Measured ratios to the classical moment::

        elements per plate  2x24    4x48    8x96    extrapolated
        inplane=1           1.0721  1.0146  1.0006  0.996
        inplane=0           5.3549  4.2567  4.0446  3.97

    Notes
    -----
    `M = \frac{\pi}{L} \sqrt{E I_z G J (1 + \pi^2 E I_w/(G J L^2))}`, with the
    warping constant `I_w = I_z h^2/4`, Timoshenko and Gere (1961), Chapter 6.
    The moment before buckling is carried by the membrane forces of the
    flanges and of the web, `\sigma = -M z/I_y`.
    """
    b, h, t, L = .5, 1., .02, 15.
    corners = [(-b/2, -h/2), (0, -h/2), (b/2, -h/2),
               (-b/2, h/2), (0, h/2), (b/2, h/2)]
    plates = [(0, 1, t), (1, 2, t), (3, 4, t), (4, 5, t), (1, 4, t)]
    G = E/(2*(1 + NU))
    Iz = 2*t*b**3/12
    Iy = 2*b*t*h**2/4 + t*h**3/12
    J = (2*b + h)*t**3/3
    Iw = Iz*h**2/4
    M = np.pi/L*np.sqrt(E*Iz*G*J*(1 + np.pi**2*E*Iw/(G*J*L**2)))
    X, quads, thickness = member(corners, plates, L, 4, 48)
    model = Model('Quad4', X, quads, thickness)
    for inplane, exact, rtol in ((1, 1., 0.02), (0, 4.257, 1e-3)):
        size = model.data.KG_SPARSE_SIZE*len(model.elems)
        r, c = np.zeros((2, size), dtype=INT)
        v = np.zeros(size, dtype=DOUBLE)
        for (elem, prop), nodes in zip(model.elems, quads):
            elem.update_probe_xe(model.x)
            Nx = -X[list(nodes), 2].mean()/Iy*prop.h
            a = elem.r11, elem.r12
            elem.update_KG_given_stress(Nx*a[0]**2, Nx*a[1]**2, Nx*a[0]*a[1],
                                        r, c, v, inplane=inplane)
        KG = coo_matrix((v, (r, c)), shape=(model.N, model.N)).tocsc()
        # NOTE the section is symmetric, both signs of the moment buckle
        load = np.abs(model.buckling(supported_ends(X, L), KG)).min()
        print(inplane, load/M)
        assert np.isclose(load/M, exact, rtol=rtol)


def cylinder_stress(R, t, L, m, n=1, inplane=True):
    r"""Critical axial stress of a simply supported cylinder with ``m`` waves
    around and ``n`` half-waves along, exact for the thin shell strains of
    Sanders and a uniform stress, by trigonometric functions

    Notes
    -----
    `u = U \cos k x \cos m \theta`, `v = V \sin k x \sin m \theta`, `w = W
    \sin k x \cos m \theta`, `k = n \pi/L`.
    """
    k, a = n*np.pi/L, m/R
    Bm = np.array([[-k, 0, 0], [0, a, 1/R], [-a, k, 0]])
    Bb = np.array([[0, 0, k**2], [0, a/R, a**2],
                   [a/(2*R), 1.5*k/R, 2*k*a]])
    S = np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU)/2]])
    K = E/(1 - NU**2)*(Bm.T @ S @ Bm + t**2/12*Bb.T @ S @ Bb)
    G = k**2*np.diag([float(inplane), float(inplane), 1.])
    return 1/eigh(G, K, eigvals_only=True)[-1]


def cylinder(L, num_theta, num_length):
    """Mesh of a cylinder of radius 1 along the global y axis"""
    a = np.arange(num_theta)*2*np.pi/num_theta
    X = np.array([[np.cos(q), y, np.sin(q)]
                  for y in np.linspace(0, L, num_length + 1) for q in a])
    quads = [(i*num_theta + j, i*num_theta + (j + 1) % num_theta,
              (i + 1)*num_theta + (j + 1) % num_theta,
              (i + 1)*num_theta + j)
             for i in range(num_length) for j in range(num_theta)]
    ends = np.r_[relative_nodes(X, 0., 1), relative_nodes(X, L, 1)]
    middle = np.argmin(np.abs(X[:, 1] - L/2))
    held = np.r_[DOF*ends, DOF*ends + 2, DOF*middle + 1]
    return X, quads, held, ends


@pytest.mark.parametrize('element', NAMES)
def test_tube_buckles_as_a_column(element):
    r"""Tube of radius 1, thickness 0.01 and length 50, from the static state
    of end loads with ``update_KG``: 0.9891 of the load of Euler, and with
    ``inplane=0`` twice as much

    Measured with 24 by 60 and 48 by 120 cells, and extrapolated with the
    square of the element size::

        Quad4      0.9739  0.9847  0.988
        Quad4R     0.9950  0.9901  0.988
        Tria3R     0.9886  0.9878  0.988
        Tria3DSG   1.0644  1.0055  0.986
    """
    t, L = 0.01, 50.
    X, quads, held, ends = cylinder(L, 24, 60)
    model = Model(element, X, quads, t)
    f = np.zeros(model.N)
    f[DOF*ends + 1] = np.where(X[ends, 1] == 0., 1., -1.)*2*np.pi*t/24
    bu = np.ones(model.N, dtype=bool)
    bu[held] = False
    u = np.zeros(model.N)
    u[bu] = spsolve(model.matrix('KC0')[bu, :][:, bu], f[bu])
    euler = np.pi**2*E/(2*L**2)
    for inplane, exact in ((1, 0.98909), (0, 1.98432)):
        ref = cylinder_stress(1., t, L, 1, inplane=bool(inplane))/euler
        assert np.isclose(ref, exact, rtol=1e-4)
        load = model.buckling(held, model.matrix(
            'KG', u, inplane=inplane))[0]/euler
        print(element, inplane, load, ref)
        assert np.isclose(load, ref,
                          rtol=0.09 if element == 'Tria3DSG' else 0.02)


def test_cylinder_with_five_waves():
    r"""Cylinder with `R/t = 100`, `L/R = 2` under uniform axial stress: five
    waves around, 0.9268 of the classical stress, 0.9676 with ``inplane=0``;
    with the slopes of `v` and `w` but not of `u` it would be 0.9291

    Measured with 80 by 26, 120 by 38 and 160 by 50 elements, and
    extrapolated with the square of the element size from the last two::

        inplane=1  0.9539  0.9385  0.9332  0.9264
        inplane=0  0.9974  0.9805  0.9746  0.9670
    """
    t, L = 0.01, 2.
    X, quads, held, _ = cylinder(L, 60, 20)
    model = Model('Quad4', X, quads, t)
    classical = E*t/np.sqrt(3*(1 - NU**2))
    for inplane, exact in ((1, 0.9268), (0, 0.9676)):
        ref = min(cylinder_stress(1., t, L, m, n, bool(inplane))
                  for m in range(1, 15) for n in range(1, 10))/classical
        assert np.isclose(ref, exact, rtol=1e-4)
        load = model.buckling(held, model.matrix(
            'KG', stress=(1., 'y'), inplane=inplane), num=4)[0]/classical
        print(inplane, load, ref)
        # NOTE a coarse mesh, 0.982 and 1.028, see the docstring
        assert np.isclose(load, ref, rtol=0.07)


@pytest.mark.parametrize('element', NAMES)
def test_flat_panel_does_not_change(element):
    """A flat panel, 3 by 1, with three half-waves: the displacements in the
    plane and the deflection are separate problems, and the load is the same
    with and without the in-plane slopes"""
    X, quads, t = member([(0, 0), (1, 0)], [(0, 1, .02)], 3., 8, 24)
    model = Model(element, X, quads, t)
    edges = np.unique(np.r_[relative_nodes(X, 0.), relative_nodes(X, 3.),
                            relative_nodes(X, 0., 1), relative_nodes(X, 1., 1)])
    held = np.r_[DOF*edges + 2, 0, 1, DOF*relative_nodes(X, 3.)[0] + 1]
    loads = [model.buckling(held, model.matrix(
        'KG', stress=(1., 'x'), inplane=i))[0] for i in (0, 1)]
    D = E*.02**3/(12*(1 - NU**2))
    print(element, loads, 4*np.pi**2*D/.02)
    assert np.isclose(loads[1], loads[0], rtol=1e-9)


def one_element(name, warp=0., seed=1):
    """A distorted element turned in space, laminated"""
    rng = np.random.default_rng(seed)
    n = NUM_NODES[name]
    X = np.array([[0, 0, warp], [.1, .01, -warp], [.13, .09, warp],
                  [-.01, .07, -warp]])[:n]
    Q = np.linalg.qr(rng.standard_normal((3, 3)))[0]
    X = X @ (Q*np.linalg.det(Q)).T
    prop = laminated_plate(stack=[0, 30, -60, 90], plyt=0.001,
                           laminaprop=(127e9, 11e9, 0.3, 6e9, 6e9, 6e9))
    elem = getattr(structfea, name)(getattr(structfea, name + 'Probe')())
    for i in range(n):
        setattr(elem, 'c%d' % (i + 1), DOF*i)
    elem.update_rotation_matrix(X.flatten())
    elem.update_probe_xe(X.flatten())
    return elem, prop, X


def dense(name, matrix, update, *args, **kwargs):
    size = getattr(getattr(structfea, name + 'Data')(),
                   matrix + '_SPARSE_SIZE')
    r, c = np.zeros((2, size), dtype=INT)
    v = np.zeros(size, dtype=DOUBLE)
    update(r, c, v, *args, **kwargs)
    K = np.zeros((DOF*NUM_NODES[name],)*2)
    np.add.at(K, (r, c), v)
    return K


@pytest.mark.parametrize('warp', [0., 0.004])
@pytest.mark.parametrize('name', NAMES)
def test_blocks_of_the_translations(name, warp):
    r"""The block of two nodes is `s \boldsymbol{I}` by default and `s
    \boldsymbol{n} \boldsymbol{n}^\top` with ``inplane=0``, the matrix of the
    versions up to 0.12.4; the sum ``KCNL + KG`` is the same for both"""
    elem, prop, X = one_element(name, warp)
    n = NUM_NODES[name]
    normal = np.array([elem.r13, elem.r23, elem.r33])
    u = 1e-3*np.random.default_rng(2).standard_normal(DOF*n)
    elem.update_probe_ue(u)

    def given(r, c, v, **kwargs):
        elem.update_KG_given_stress(-3., 1., 2., r, c, v, **kwargs)
    for update, args in ((elem.update_KG, (prop,)), (given, ())):
        new, old = (dense(name, 'KG', update, *args, **kw)
                    .reshape(n, DOF, n, DOF)
                    for kw in ({}, {'inplane': 0}))
        s = np.einsum('imjm->ij', old[:, :3, :, :3])
        scale = np.abs(s).max()
        for K, block in ((new, np.eye(3)), (old, np.outer(normal, normal))):
            assert np.abs(K[:, :3, :, :3] - np.einsum('ij,mn->imjn', s, block)
                          ).max() < 1e-13*scale
        # NOTE eccentricity term of the rigid offsets
        assert np.array_equal(new[:, 3:], old[:, 3:])
    tangent = [dense(name, 'KCNL', elem.update_KCNL, prop, inplane=i)
               + dense(name, 'KG', elem.update_KG, prop, inplane=i)
               for i in (0, 1)]
    KG = dense(name, 'KG', elem.update_KG, prop)
    assert np.abs(tangent[1] - tangent[0]).max() < 1e-13*np.abs(KG).max()


@pytest.mark.parametrize('inplane', [0, 1])
@pytest.mark.parametrize('name', NAMES)
def test_tangent_of_the_internal_forces(name, inplane):
    """``KC0 + KCNL + KG`` against central differences of the von Kármán
    internal forces, for both values of ``inplane``; with the in-plane slopes
    in KG alone the difference is that of the terms of the slopes"""
    elem, prop, X = one_element(name)
    n = DOF*NUM_NODES[name]
    u = 5e-3*np.random.default_rng(3).standard_normal(n)

    def fint(u):
        elem.update_probe_ue(u)
        f = np.zeros(n)
        elem.update_fint(f, prop, nonlinear=1)
        return f
    h = 1e-8
    J = np.array([(fint(u + d) - fint(u - d))/(2*h)
                  for d in h*np.eye(n)]).T
    KC0 = dense(name, 'KC0', elem.update_KC0, prop)
    elem.update_probe_ue(u)
    KCNL = dense(name, 'KCNL', elem.update_KCNL, prop, inplane=inplane)
    KG = dense(name, 'KG', elem.update_KG, prop, inplane=inplane)
    error = np.abs(KC0 + KCNL + KG - J).max()/np.abs(KG).max()
    KCNL0 = dense(name, 'KCNL', elem.update_KCNL, prop, inplane=1 - inplane)
    mixed = np.abs(KC0 + KCNL0 + KG - J).max()/np.abs(KG).max()
    print(name, inplane, error, mixed)
    assert error < 1e-4
    assert mixed > 0.1


@pytest.mark.parametrize('name', NAMES)
def test_rigid_turn(name):
    r"""The nodal forces of a uniform membrane state turn with the element:
    `\boldsymbol{K}_G (\boldsymbol{\theta} \times \boldsymbol{x}) =
    \boldsymbol{\theta} \times \boldsymbol{f}`, which the slopes of `w` alone
    give for a turn about an axis in the plane only"""
    elem, prop, X = one_element(name)
    n = NUM_NODES[name]
    N = np.array([[-3., 2.], [2., 1.]])
    R = np.array([[elem.r11, elem.r12, elem.r13],
                  [elem.r21, elem.r22, elem.r23],
                  [elem.r31, elem.r32, elem.r33]])
    # NOTE nodal forces of a uniform state from the slopes at the centroid,
    #      exact for these elements
    xe = (X @ R)[:, :2]
    d = np.roll(xe, -1, 0) - np.roll(xe, 1, 0)
    area_slopes = np.column_stack([d[:, 1], -d[:, 0]])/2
    f = area_slopes @ N @ R[:, :2].T
    for i in (1, 0):
        KG = dense(name, 'KG', lambda r, c, v: elem.update_KG_given_stress(
            N[0, 0], N[1, 1], N[0, 1], r, c, v, inplane=i))
        errors = []
        for theta in R.T:
            u = np.zeros((n, DOF))
            u[:, :3] = np.cross(theta, X)
            u[:, 3:] = theta
            df = (KG @ u.flatten()).reshape(n, DOF)
            errors.append(np.abs(df[:, :3] - np.cross(theta, f)).max()
                          / np.abs(f).max())
        print(name, i, errors)
        assert max(errors[:2]) < 1e-13
        assert errors[2] < 1e-13 if i else errors[2] > 0.1


def test_quad4r_hourglass_patterns_have_no_geometric_stiffness():
    r"""The patterns `\xi \eta` of `u`, `v` and `w` have no slope at the
    centroid of any quadrilateral, so that KG of Quad4R gives them no work,
    for every stress; KG of Quad4, whose membrane has full integration, does"""
    h = np.array([1., -1., 1., -1.])
    for name in ('Quad4R', 'Quad4'):
        elem, prop, X = one_element(name)
        KG = dense(name, 'KG', lambda r, c, v: elem.update_KG_given_stress(
            -3., 1., 2., r, c, v))
        for d in range(3):
            u = np.zeros((4, DOF))
            u[:, d] = h
            work = np.abs(KG @ u.flatten()).max()/np.abs(KG).max()
            assert work < 1e-14 if name == 'Quad4R' else work > 0.1


@pytest.mark.parametrize('move', [0., 0.3])
@pytest.mark.parametrize('element', ['Quad4R', 'Quad4'])
def test_no_spurious_in_plane_modes(element, move):
    r"""A plate of 8 by 1, compressed along its length and held along its
    normal, buckles in its plane as a beam: the ten lowest loads against
    those of the finite strips, also with the nodes moved by 0.3 of the
    element size. A spurious mode would come below them"""
    corners, plates, L = [(0, 0), (1, 0)], [(0, 1, .01)], 8.
    X, quads, t = member(corners, plates, L, 8, 64, move)
    model = Model(element, X, quads, t)
    dofs = np.arange(model.N).reshape(-1, DOF)
    held = np.r_[supported_ends(X, L), dofs[:, 2:5].flatten()]
    held = np.unique(held)
    loads = model.buckling(held, model.matrix('KG', stress=(1., 'x')), num=10)
    # NOTE the deflection of these strips is far stiffer than the plate
    ref = np.sort([in_plane_stress(L, n, k) for n in range(1, 20)
                   for k in range(3)])[:10]
    print(element, move, loads/ref)
    assert np.all(loads > 0.99*ref)
    assert np.allclose(loads, ref, rtol=0.06)


def in_plane_stress(L, n, k):
    """Critical stress ``k`` of a plate of width 1 with ``n`` half-waves in
    its plane, quadratic strips"""
    m = 8
    a = n*np.pi/L
    K, G = np.zeros((2, 2*(2*m + 1), 2*(2*m + 1)))
    S = E/(1 - NU**2)*np.array([[1, NU, 0], [NU, 1, 0], [0, 0, (1 - NU)/2]])
    points, weights = np.polynomial.legendre.leggauss(4)
    for s in range(m):
        idx = np.r_[2*s:2*s + 3, 2*m + 1 + 2*s:2*m + 4 + 2*s]
        for x, wt in zip((points + 1)/2, weights/2/m):
            q = np.array([(1 - x)*(1 - 2*x), 4*x*(1 - x), x*(2*x - 1)])
            dq = np.array([4*x - 3, 4 - 8*x, 4*x - 1])*m
            o = np.zeros(3)
            B = np.array([np.r_[-a*q, o], np.r_[o, dq], np.r_[dq, a*q]])
            K[np.ix_(idx, idx)] += wt*B.T @ S @ B
            G[np.ix_(idx, idx)] += wt*a**2*(np.outer(np.r_[q, o], np.r_[q, o])
                                            + np.outer(np.r_[o, q],
                                                       np.r_[o, q]))
    return 1/eigh(G, K, eigvals_only=True)[-1 - k]


def test_vibration_under_preload():
    r"""Box column under axial stress: the square of the lowest frequency
    falls in proportion to the load, `\omega^2 = \omega_0^2 (1 -
    \sigma/\sigma_{cr})`, and vanishes at the buckling stress of the finite
    strips"""
    corners, plates, L = MEMBERS['box']
    X, quads, t = member(corners, plates, L, 4, 32)
    model = Model('Quad4', X, quads, t, rho=1.)
    bu = np.ones(model.N, dtype=bool)
    bu[supported_ends(X, L)] = False
    KC0, M, KG = (A[bu, :][:, bu] for A in (
        model.matrix('KC0'), model.matrix('M'),
        model.matrix('KG', stress=(1., 'x'))))
    critical = strips('box')
    w2 = [eigsh(KC0 + p*critical*KG, k=1, M=M, sigma=0.,
                return_eigenvectors=False)[0] for p in (0., 0.5, 0.9)]
    print(np.array(w2)/w2[0])
    assert np.isclose(w2[1]/w2[0], 0.5, atol=5e-3)
    assert np.isclose(w2[2]/w2[0], 0.1, atol=5e-3)


@pytest.mark.parametrize('element', ['Quad4', 'Tria3R'])
def test_corotational_geometric_stiffness(element):
    r"""The tube of :func:`test_tube_buckles_as_a_column` with the geometric
    stiffness of the co-rotational formulation, whose frames turn all the
    nodal forces and moments: the same load within 0.4 per cent for this
    state, which is carried by membrane forces"""
    t, L = 0.01, 50.
    X, quads, held, ends = cylinder(L, 16, 30)
    model = Model(element, X, quads, t)
    f = np.zeros(model.N)
    f[DOF*ends + 1] = np.where(X[ends, 1] == 0., 1., -1.)*2*np.pi*t/16
    bu = np.ones(model.N, dtype=bool)
    bu[held] = False
    u = np.zeros(model.N)
    u[bu] = spsolve(model.matrix('KC0')[bu, :][:, bu], f[bu])
    load = model.buckling(held, model.matrix('KG', u))[0]
    cr = CorotationalModel(model.x)
    for elem, prop in model.elems:
        cr.add(elem, prop, kinematics='corotational')
    s = 1e-6/np.abs(u).max()
    KG = cr.calc_kG(s*u, NLgeom=True)/s
    ratio = load/model.buckling(held, (KG + KG.T)/2)[0]
    print(element, ratio)
    assert np.isclose(ratio, 1, rtol=4e-3)


@pytest.mark.parametrize('element', NAMES)
def test_newton_converges_quadratically(element):
    r"""Clamped strip bent to a deflection of a tenth of its length by a tip
    load, von Kármán strains: with the default matrices Newton's method takes
    the same iterates as with ``inplane=0``, and its last residuals fall
    quadratically (2.8, 0.10, 1e-4, 2e-10 for Quad4); with ``inplane=1`` in
    ``KG`` alone, which is not the tangent, it does not converge in 60
    iterations"""
    X, quads, t = member([(0, 0), (1, 0)], [(0, 1, .05)], 5., 2, 10)
    model = Model(element, X, quads, t)
    bu = np.ones(model.N, dtype=bool)
    for node in relative_nodes(X, 0.):
        bu[DOF*node:DOF*node + DOF] = False
    # NOTE the other end held along x, which stretches the strip
    bu[DOF*relative_nodes(X, 5.)] = False
    f = np.zeros(model.N)
    f[DOF*relative_nodes(X, 5.) + 2] = 1e-6
    KC0 = model.matrix('KC0')

    def newton(inplane_KCNL, inplane_KG):
        u = np.zeros(model.N)
        residuals = []
        for i in range(60):
            fint = np.zeros(model.N)
            for elem, prop in model.elems:
                elem.update_probe_xe(model.x)
                elem.update_probe_ue(u)
                elem.update_fint(fint, prop, nonlinear=1)
            r = (f - fint)[bu]
            residuals.append(np.linalg.norm(r)/np.linalg.norm(f[bu]))
            if residuals[-1] < 1e-9:
                break
            KT = (KC0 + model.matrix('KCNL', u, inplane=inplane_KCNL)
                  + model.matrix('KG', u, inplane=inplane_KG))
            u[bu] += spsolve(KT[bu, :][:, bu], r)
        return u, residuals
    u, default = newton(1, 1)
    old = newton(0, 0)[1]
    mixed = newton(0, 1)[1]
    print(element, np.abs(u[2::DOF]).max(), len(default), len(old),
          len(mixed))
    print(np.array(default), np.array(mixed)[-4:])
    assert len(default) == len(old) < len(mixed)
    assert np.allclose(default[:-1], old[:-1], rtol=1e-5)
    # NOTE quadratic: more than two digits gained by each of the last iterates
    assert default[-2] < 1e-2*default[-3]
    assert default[-1] < 1e-2*default[-2]
