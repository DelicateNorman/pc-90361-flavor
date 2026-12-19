"""Check the exact defect budget on asymmetric finite modes (diagnostic)."""

import numpy as np

rng = np.random.default_rng(21435)
c = np.sqrt(0.75)
a = np.array([0, 0, 0.5])
m = np.array([0.75, 0.25])
J = np.diag([1, -1, -1, -1])


def sector():
    # Three randomly oriented diameters, and a pole to impose the flux.
    u, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    v = np.vstack([u, -u, [0, 0, 1.0]])
    w = rng.dirichlet(np.ones(3)) / 4
    return v, np.r_[w, w, 0.5]


def norm2(x):
    return np.vdot(x, x).real


def F(p):
    return p[0] - a @ p[1:]


def H(p):
    return np.vdot(p, J @ p).real


def residual(S, v, w, sign, e):
    u = v @ e
    W = 1 + sign * u
    mu = 1 + sign * (e @ a)
    y = (v - u[:, None] * e) / W[:, None] - (a - (e @ a) * e) / mu
    S0 = (S * W) @ w / mu
    D = mu / c**2 * ((S * W * w) @ y)
    one = w @ (W * abs(S - S0 - y @ D) ** 2)
    two = w @ (W * np.sum(abs(np.cross(y, D)) ** 2, axis=1))
    p = np.r_[S @ w, (w * S) @ v]
    x = (S * w) @ np.stack([1 + v[:, 2], 1 - v[:, 2]], axis=1) / (2 * np.sqrt(m))
    return p, x, c * c * (one + two), c * c * two


def run():
    err = omitted = 0.0
    count = 0
    for _ in range(150):
        P, g = sector()
        N, h = sector()
        v = np.vstack([P, N])
        k = rng.standard_normal(3) * rng.uniform(0.1, 3.0)
        K = np.linalg.norm(k)
        e = k / K
        # Deliberately allow overlap of the sectors (same north pole).
        M = np.diag(v @ k) - (1 - v @ v.T) * np.r_[g, -h]
        val, vec = np.linalg.eig(M)
        for j in np.flatnonzero(val.imag > 1e-4):
            S = vec[:, j]
            S = S / np.sqrt(abs(S[:7]) ** 2 @ g)
            gamma = val[j].imag
            p, x, d, dx = residual(S[:7], P, g, 1, e)
            n, y, b, dy = residual(S[7:], N, h, -1, e)
            q = p - n
            z = np.conj(p[0]) * F(p) - np.conj(n[0]) * F(n)
            T = (norm2(p[1:3]) + norm2(n[1:3])) / (2 * c) + np.vdot(p[1:3], n[1:3]).imag
            rhs = (d + b) / (2 * c) + c / 2 * norm2(y - 1j * x[::-1]) + T
            rhs += (val[j].real / K * z.real - (e @ a) / 2 * (H(p) - H(n))) / c
            rhs += (gamma * z.imag + abs(F(q)) ** 2 - c**2 * H(q) / 2) / (c * K)
            err = max(err, abs(rhs - (c - gamma)), abs(S[6] - S[-1]))
            omitted = max(omitted, abs(rhs - (dx + dy) / (2 * c) - (c - gamma)))
            count += 1
    print(
        count, "growing beam modes; maximum error", err, "omitting wedge term", omitted
    )
    assert count > 100 and err < 1.0e-8 and omitted > 0.02


if __name__ == "__main__":
    run()
