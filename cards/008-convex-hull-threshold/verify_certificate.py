"""Exact arithmetic checks for the support-line proof in PROBE.md.

Requires SymPy. No floating-point arithmetic or optimizer is used.
"""

import json
from pathlib import Path

import sympy as sy


def interval(expr, box):
    if expr.is_Rational:
        return expr, expr
    if expr.is_Symbol:
        return box[expr]
    if expr.is_Add:
        terms = [interval(term, box) for term in expr.args]
        return sum(lo for lo, _ in terms), sum(hi for _, hi in terms)
    if expr.is_Mul:
        lo = hi = sy.S.One
        for factor in expr.args:
            a, b = interval(factor, box)
            endpoints = (lo * a, lo * b, hi * a, hi * b)
            lo, hi = min(endpoints), max(endpoints)
        return lo, hi
    if expr.is_Pow and expr.exp.is_Integer:
        lo, hi = interval(expr.base, box)
        if expr.exp < 0:
            assert lo * hi > 0, (expr, lo, hi)
            lo, hi = 1 / hi, 1 / lo
        power = abs(expr.exp)
        endpoints = (lo**power, hi**power)
        if power % 2 == 0 and lo <= 0 <= hi:
            return sy.S.Zero, max(endpoints)
        return min(endpoints), max(endpoints)
    raise ValueError(f"Unexpected interval expression {expr}")


def positive(expr, box):
    lo, hi = interval(expr, box)
    assert lo > 0, (expr, lo, hi)


def same(left, right):
    assert sy.expand(left - right) == 0, (left, right)


def determinant(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def verify():
    path = Path(__file__).with_name("certificate.json")
    cert = json.loads(path.read_text(encoding="utf-8"))
    assert cert["schema"] == "second-angular-pair-support-obstruction-v1"
    assert cert["polynomial_coefficient_order"] == "descending"
    definitions = cert["definitions_in_order"]
    names = {name: sy.Symbol(name) for name in ["t", "z", "u", "v"] + [k for k, _ in definitions]}

    def expr(source):
        return sy.sympify(source, locals=names)

    roots = {}
    for name, data in cert["roots"].items():
        variable = names[name]
        poly = sy.Poly.from_list(data["minimal_polynomial"], variable, domain=sy.ZZ)
        lo, hi = map(sy.Rational, data["open_interval"])
        mod5 = sy.Poly(poly.as_expr(), variable, modulus=5)
        assert poly.LC() > 0 and poly.content() == 1
        assert mod5.degree() == poly.degree() and mod5.is_irreducible
        assert poly.eval(lo) * poly.eval(hi) < 0 and poly.count_roots(lo, hi) == 1
        roots[name] = (poly, lo, hi)

    t, z, a = (names[k] for k in ("t", "z", "a"))
    q, ct, st, cp, sp, cd, sd, b = (names[k] for k in ("q", "ct", "st", "cp", "sp", "cd", "sd", "b"))
    P, tlo, thi = roots["t"]
    Z, zlo, zhi = roots["z"]
    A, alo, ahi = roots["a"]
    same(Z.as_expr(), z**2 - 3)
    assert zlo > 0

    # Expand the half-angle formulas up to the candidate a, keeping t and z.
    expanded = {}
    for name, formula in definitions:
        expanded[names[name]] = expr(formula).xreplace(expanded)
    den, J, H, F, G, U, V, N = (expanded[names[k]] for k in ("den", "J", "H", "F", "G", "U", "V", "N"))
    D = G**2 + 3 * F**2

    def zero_mod_z(expr):
        numerator, _ = sy.together(expr).as_numer_denom()
        same(sy.rem(numerator, Z.as_expr(), z), 0)

    # The critical equation, cleared of denominators and squared once.
    E = sy.rem(den**2 * N**2 - 3 * H**2 * V**2 * D, Z.as_expr(), z)
    norm = sy.Poly(sy.resultant(E, Z.as_expr(), z), t)
    quotient = norm.exquo(P)
    assert quotient.count_roots(tlo, thi) == 0
    z_box = (zlo, zhi)
    end_signs = [interval(E, {t: (end, end), z: z_box}) for end in (tlo, thi)]
    assert end_signs[0][1] < 0 < end_signs[1][0] or end_signs[1][1] < 0 < end_signs[0][0]
    # Continuity gives an E-root with z positive, hence the unique P-root.
    t_box = P.refine_root(tlo, thi, eps=sy.Rational(1, 10**17))
    box = {t: t_box, z: z_box}
    for name, formula in definitions:
        box[names[name]] = interval(expr(formula), box)
    for term in (den, H, V, N):
        positive(term, box)

    # Undo the squaring. The checks above give q>0 and q^2=G^2+3F^2.
    # These symbolic identities tie the half-angle formulas to (35), (43), (44).
    zero_mod_z(expanded[ct]**2 + expanded[st]**2 - 1)
    zero_mod_z(expanded[st] + (z - 4 * expanded[b]) * expanded[ct] - z * expanded[a])
    zero_mod_z((z * expanded[ct] - expanded[st]) * G - (4 - expanded[ct] - z * expanded[st]) * z * F)
    zero_mod_z(4 * expanded[a] * expanded[sp] + 4 * expanded[b] * expanded[cp] - z * expanded[ct] - expanded[st])
    for term in (ct, cp, st, sp - st, sy.Rational(1, 2) - sp, a - sy.Rational(15, 32), sy.Rational(1, 2) - a):
        positive(term, box)
    # The angles are in the defining domain of Lemmas 2.2-2.3.
    # Proposition 2.4 identifies this a as the critical parameter.
    hlo, hhi = box[a]
    assert alo < hlo <= hhi < ahi
    binding = sy.resultant(a * V - U, Z.as_expr(), z)
    a_eliminant = sy.Poly(sy.resultant(P.as_expr(), binding, t), a)
    assert a_eliminant.exquo(A).count_roots(alo, ahi) == 0

    # The crossing equation means that the highest triangle vertex projects
    # exactly to sp above the lowest one in the rectangle frame.
    zero_mod_z((z * expanded[cd] + expanded[sd]) / 4 - expanded[sp])
    for term in (sd, cd, sp - sd / 2, z * cd - sd, z * ct - st, (cd + z * sd) / 4, b, sp - b):
        positive(term, box)
    lifts = cert["lifts"]
    assert len(lifts) == 2
    points = [{k: tuple(map(expr, xy)) for k, xy in lift["points"].items()} for lift in lifts]
    p0, p1 = points
    assert p0["L1"] == (0, sp) and p0["L2"] == (cp, 0)
    assert p1["L1"] == p0["L1"] and p1["L2"] == p0["L2"]
    x, y = (names[k] for k in ("u", "v"))
    half_turn = tuple(map(expr, cert["notation"]["half_turn"]))
    assert half_turn == (cp - x, sp - y)
    for label in ("T1", "T2", "T3"):
        u, v = p0[label]
        assert tuple(p.xreplace({x: u, y: v}) for p in half_turn) == p1[label]
    for j, want in enumerate((cd / 2, -sd / 2)):
        same(p0["T2"][j] - p0["T1"][j], want)
    same(p0["T3"][0] - p0["T1"][0], (cd + z * sd) / 4)
    crossing_residual = p0["T3"][1] - p0["T1"][1] - (z * cd - sd) / 4
    same(crossing_residual.subs(sp, (z * cd + sd) / 4), 0)

    gap = expr(cert["positive_separation"]["expression"])
    gap_lo, gap_hi = map(sy.Rational, cert["positive_separation"]["open_rational_interval"])
    assert gap_lo > 0
    positive(gap - gap_lo, box)
    positive(gap_hi - gap, box)
    for lift, p in zip(lifts, points):
        first, second = (p[k] for k in lift["horizontal_edge_pair"])
        l, r = (p[k] for k in lift["forced_coincidence"])
        assert l == r and lift["forced_coincidence"] == lift["opposite_edge_if_distinct"]
        bottom, top = map(expr, lift["rectangle_v_interval"])
        edge0, edge1 = (p[k] for k in lift["missed_edge_oriented"])
        assert edge1 == r
        same(top - bottom, b)
        if lift["horizontal_edge_side"] == "top":
            assert first[1] == second[1] == top == sp and r[1] == 0
            positive(second[0] - first[0], box)
            positive(edge0[1] - edge1[1], box)
            same(bottom - edge0[1], gap)
        else:
            assert lift["horizontal_edge_side"] == "bottom"
            assert first[1] == second[1] == bottom == 0 and r[1] == sp
            positive(first[0] - second[0], box)
            positive(edge1[1] - edge0[1], box)
            same(edge0[1] - top, gap)
        for k in lift["strictly_left_of_missed_edge"]:
            positive(determinant(edge0, edge1, p[k]), box)
        print(f"PASS: {lift['triangle_angle']}; strict edge separation in ({gap_lo}, {gap_hi})")
    print("PASS: minimal polynomials, isolated critical branch, angle equations and both support certificates")


if __name__ == "__main__":
    verify()
