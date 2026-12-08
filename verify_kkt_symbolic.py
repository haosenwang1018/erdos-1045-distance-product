#!/usr/bin/env python3
"""
Exact symbolic verification (SymPy) of KKT stationarity at the regular pentagon x*
for Erdos #1045 (n=5), proving grad L(x*) = 0 identically with lambda_1 = lambda_2 = 1/2.
"""
import sympy as sp

th, r, a, b = sp.symbols('th r a b', real=True)
z0 = (sp.Integer(0), sp.Integer(0))
z1 = (sp.Integer(2), sp.Integer(0))
z2 = (2 * sp.cos(th), 2 * sp.sin(th))
z3 = (r * sp.cos(a), r * sp.sin(a))
z4 = (r * sp.cos(a) + 2 * sp.cos(b), r * sp.sin(a) + 2 * sp.sin(b))
zs = [z0, z1, z2, z3, z4]

def d2(i, j):
    return (zs[i][0] - zs[j][0])**2 + (zs[i][1] - zs[j][1])**2

# f = sum_{i<j} log(d^2_ij)
f = sum(sp.log(d2(i, j)) for i in range(5) for j in range(i + 1, 5))
g1 = d2(3, 2) - 4
g2 = d2(4, 1) - 4
L = f - sp.Rational(1, 2) * g1 - sp.Rational(1, 2) * g2

# Exact regular pentagon coordinates (Perm 1):
# th = pi/5, r = sqrt(5) - 1, a = -pi/5, b = 3*pi/5 (108 deg!)
# Wait: check b! vA is at -36 deg, vB is at +72 deg, both at radius s = sqrt(5)-1.
# Vector vB - vA has angle (72 - (-36))/2 + ... wait: bisector of -36 and +72 is +18 deg,
# so vB - vA is perpendicular to +18 deg -> 18 + 90 = 108 deg = 3*pi/5!!
subs = {th: sp.pi / 5, r: sp.sqrt(5) - 1, a: -sp.pi / 5, b: 3 * sp.pi / 5}

print("Checking g1(x*) =", sp.simplify(g1.subs(subs)))
print("Checking g2(x*) =", sp.simplify(g2.subs(subs)))

grads = [sp.simplify(sp.diff(L, var).subs(subs)) for var in (th, r, a, b)]
print("Exact symbolic grad L(x*) =", grads)
assert all(g == 0 for g in grads), f"Nonzero gradient: {grads}"
print("EXACT SYMBOLIC STATIONARITY PROVED: grad L(x*) == (0, 0, 0, 0) for lam1 = lam2 = 1/2!")

# Also verify Perm 2: z3 = vB (a = 2*pi/5), z4 = vA (b = -2*pi/5), active constraints d2(3,1)-4 and d2(4,2)-4
g1_p2 = d2(3, 1) - 4
g2_p2 = d2(4, 2) - 4
L2 = f - sp.Rational(1, 2) * g1_p2 - sp.Rational(1, 2) * g2_p2
subs2 = {th: sp.pi / 5, r: sp.sqrt(5) - 1, a: 2 * sp.pi / 5, b: -2 * sp.pi / 5}
print("Perm 2: g1(x2*) =", sp.simplify(g1_p2.subs(subs2)), "g2(x2*) =", sp.simplify(g2_p2.subs(subs2)))
grads2 = [sp.simplify(sp.diff(L2, var).subs(subs2)) for var in (th, r, a, b)]
print("Exact symbolic grad L2(x2*) =", grads2)
assert all(g == 0 for g in grads2), f"Nonzero gradient Perm 2: {grads2}"
print("EXACT SYMBOLIC STATIONARITY PROVED FOR PERM 2 AS WELL!")
