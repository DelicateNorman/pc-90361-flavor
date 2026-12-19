"""Direct 4 by 4 complex dispersion root. Diagnostics, not proof."""

import numpy as np
from scipy.optimize import brentq, root

f = 0.5
c = np.sqrt(0.75)
m = np.array([0.75, 0.25])
C = f * (m[0] ** 1.5 * m[1] + m[1] ** 1.5 * m[0]) / c
R = np.sqrt(c / C)
L = 2 * np.sqrt(c * C)
x0 = -c * c


def test(n, margin, T, order):
    eps = 2.0 ** (-n)
    K = R / eps
    z, w = np.polynomial.legendre.leggauss(order)
    s = (z + 1) / 2
    angle = np.arange(2 * order) * (np.pi / order)
    a = (np.sqrt(s[:, None]) * np.cos(angle)).ravel()
    b = (np.sqrt(s[:, None]) * np.sin(angle)).ravel()
    prob = np.repeat(w / (4 * order), 2 * order)
    H = 4 * R * m * (1 + margin)
    DN = m[::-1] / (c * np.sqrt(m))
    TN = np.sqrt(H * (f / c) / DN)

    def patch(sign, t, h, side):
        u = (x0 + t + np.sqrt(eps) * h * a) / K
        v = np.sqrt(eps) * side * b
        return np.array([u, v, sign * np.sqrt(1 - u * u - v * v)])

    def pair(sizes, t):
        return np.array(
            [patch(1 - 2 * j, t[j], sizes[j], H[j] / sizes[j]) for j in range(2)]
        )

    def make_p(weight):
        tau = f * (2 * weight - 1) - f * f
        return pair([T, T], np.array([0.5, 1.5]) + tau)

    def mean_p(weight):
        return np.array([weight, 1 - weight]) @ (make_p(weight)[:, 2] @ prob) - f

    p = brentq(mean_p, 0.65, 0.85, xtol=2e-15)
    P = make_p(p)
    N = pair(TN, [-1.5, -0.5])
    axis = np.array([0.6, 0, 0.8])
    d = np.array([-0.8, 0, 0.6])
    r2 = a * a + b * b
    cap = axis[:, None] * (1 - 2 * eps**2 * r2) + 2 * eps * np.sqrt(1 - eps**2 * r2) * (
        a * d[:, None] + b * np.array([0, 1, 0])[:, None]
    )
    Q = np.concatenate([N, cap[None, :, :]])
    system = np.vstack([np.ones(3), Q[:, 0] @ prob, Q[:, 2] @ prob])
    q = np.linalg.solve(system, [1, 0, f])
    assert q.min() > 0 and q[2] < 1
    assert np.all(np.maximum(q[:2], [p, 1 - p]) <= m * (1 + margin)), "patch mass"
    assert N[:, 0].max() < cap[0].min()
    v = np.hstack([*P, *Q])
    U = np.vstack([np.ones(v.shape[1]), v])
    w = np.kron(np.r_[p, 1 - p, -q], prob)
    for idx in (w > 0, w < 0):
        assert np.linalg.norm(U[:, idx] @ abs(w[idx]) - [1, 0, 0, f]) < 1.0e-12

    def fun(x):
        omega = x0 + 1j * c + eps * (x[0] - 1j * x[1])
        M = np.eye(4) - (U * (w / (K * v[0] - omega))) @ U.T @ np.diag([1, -1, -1, -1])
        val = np.linalg.det(M) / eps
        return [val.real, val.imag]

    estimate = L + R * C * margin + c / 8 * T**2 * np.sum(m * m) / c**2
    res = root(fun, [0, estimate], tol=2e-9)
    assert np.linalg.norm(res.fun) < 1e-6 and abs(res.x[1] - estimate) < 0.1
    return res.x[1], estimate


if __name__ == "__main__":
    print("sharp", L, "R", R)
    try:
        test(14, 0.0025, 0.1, 12)
    except AssertionError as problem:
        assert str(problem) == "patch mass"
        print("insufficient density margin rejected")
    else:
        raise AssertionError("missed patch control")
    for t in [0.7, 0.25, 0.1]:
        for n in [14, 17, 20] if t > 0.1 else [20, 23, 26]:
            v, estimate = test(n, t * t / 4, t, 12)
            u, _ = test(n, t * t / 4, t, 24)
            print(t, n, "loss", v, u, "predicted", estimate)
            assert abs(v - u) < 2e-7
