"""Independent first variation of the dispersion determinant and lower-bound tests."""

import sympy as s

i = s.I
F = s.Rational(1, 2)
A = (1 + F) / 2
B = 1 - A
a = s.sqrt(A)
b = s.sqrt(B)
c = 2 * a * b
t, w, r, j = s.symbols("t w r j", real=True)
X = s.Matrix([t + i * w, r + i * j])
Y = i * s.Matrix(X[::-1])
P = s.Matrix([[a, b], [a, -b]])
p = P * X
n = P * Y
q = p - n


def ab(z):
    return s.expand(z * s.conjugate(z))


def H(z):
    return z[0] - F * z[1]


g = s.im(s.conjugate(p[0]) * H(p) - s.conjugate(n[0]) * H(n))
coef = c * g + ab(H(q)) - c**2 * (ab(q[0]) - ab(q[1])) / 2

assert s.simplify(coef - c**2 * (X.conjugate().T * X)[0]) == 0
print("complex polar coefficient identity: ok")
h, ell = s.symbols("h ell", real=True)
u = a * (h - ell)
v = b * (h + ell)
assert s.expand(u**2 + v**2 + 2 * c * u * v - (h - F * ell) ** 2 - c**2 * h**2) == 0
for sign in [1, -1]:
    g = sign * (b - a * t) * (a**3 + b**3 * t * t) + (a - b * t) * (a**3 * t * t + b**3)
    print(
        "derivative numerator",
        s.factor((1 + t * t) * g.diff(t) - 3 * t * g, extension=s.sqrt(3)),
    )
    assert s.simplify(g.subs(t, b / a) * a**3 - F * (a**3 * B + b**3 * A)) == 0
print("squared optimum", s.expand(4 * F * (a**3 * B + b**3 * A)))

# Independent of the loss identity: time/axial block, order eps.
# W cap mass divided by eps, Z its limiting axial coordinate.
tp, tm, tn, ts, hp, hm, hn, hs, W, Z = s.symbols(
    "Tp2 Tm2 Tn2 Ts2 Hp2 Hm2 Hn2 Hs2 W Z", real=True
)
om = s.symbols("om")


def outer(j):
    return s.Matrix([[1, -j], [j, -1]])


def one(j):
    return s.Matrix([[0, -j], [j, -2]])


R0 = s.eye(2)
R1 = s.zeros(2)
dp = (A * hp - B * hm) / 16
dn = (A * hn - B * hs) / 16 - (1 + Z) * W / 2
for sector, j, m, dm, T2, H2 in [
    (1, 1, A, dp, tp, hp),
    (1, -1, B, -dp, tm, hm),
    (-1, 1, A, dn, tn, hn),
    (-1, -1, B, -W - dn, ts, hs),
]:
    t0 = sector - j * F
    shift = 2 * F * dp if sector == 1 else 0
    R0 -= sector * m * outer(j) / (t0 - om)
    den = t0 - i * c
    reply = dm / den + m * (-shift / den**2 + T2 / (4 * den**3))
    R1 -= sector * (reply * outer(j) - m * H2 * one(j) / (8 * den))
det = s.factor(R0.det())
print("dispersion", det)
assert det.subs(om, i * c) == 0
der = s.simplify(det.diff(om).subs(om, i * c))
print("root derivative", der)
det1 = s.expand((R0.subs(om, i * c).adjugate() * R1).trace())
loss = s.simplify(s.im(s.expand_complex(det1 / der)))
print("growth loss from the response matrix", s.collect(s.expand(loss), W))
independent = (
    c
    / 8
    * (
        (A**2 * tp + B**2 * tm + B**2 * tn + A**2 * ts) / c**2
        + (F / c) ** 2 * (A * hn + B * hs)
    )
)
independent += c / 2 * W * ((1 + Z) / 2 * B / A + (1 - Z) / 2 * A / B)
assert s.simplify(loss - independent) == 0
print("matches for arbitrary squared widths, cap mass and cap latitude")
k = s.symbols("k", positive=True)
assert (
    s.simplify(
        (loss.subs(Z, s.Rational(4, 5)) - loss.subs(W, 0)).subs(W, 10 / (3 * k)) - c / k
    )
    == 0
)
assert s.simplify((loss.subs(Z, 0) - loss.subs(W, 0)).subs(W, 2 / k) - c / k) != 0
print("streaming-axis substitution changes cost as expected")
