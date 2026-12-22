"""Bounds on the derivatives of the maps behind a table, by interval arithmetic. See docs/PROOF.md.

For a block of the source geographic coordinates this module gives numbers M with a proof that the
derivatives of PROJ's *formulas* stay below them on the whole block:

    P   the projection of the source system        M2_P = sup |D2 P|,  m_P = inf smallest stretch of DP
    H   the Helmert chain in geographic coordinates  k1 = sup |DH - I|,  k2 = sup |D2 H|
    Q   the projection of the target system          M1_Q, M2_Q, M3_Q = sup |DQ|, |D2 Q|, |D3 Q|,  m_Q

The formulas are those of PROJ 9.8.1 (lcc.cpp, tmerc.cpp with the Poder-Engsager series, cart.cpp with
Bowring's formula, helmert.cpp with the small-angle rotation matrix). Each is evaluated on Taylor jets of
order three in the two variables longitude and latitude, whose coefficients are intervals (mpmath.iv, which
rounds outwards). Evaluated on a box, the coefficients enclose the partial derivatives on the whole box.

Needs mpmath (the optional "proof" extra).
"""
from __future__ import annotations

import math
import re

ORDER = 3
# (i, j, k): powers of longitude, latitude and of a third variable tau that is only ever needed to first order
_IDX = [(i, j, k) for i in range(ORDER + 1) for j in range(ORDER + 1 - i) for k in (0, 1)]
_Z = (0, 0, 0)


def _ctx(dps=40):
    from mpmath import iv, mp
    iv.dps = dps
    mp.dps = dps
    return iv, mp


iv, mp = _ctx()


def I(x):
    """An interval from a float (exactly), a string (a decimal, enclosed) or an interval."""
    if isinstance(x, str):
        return iv.mpf(x)
    return iv.mpf(x)


def _atan_iv(x):
    """arctan of an interval: the function is increasing, so the end points give the range; each end is
    computed with ten guard digits and then moved outwards by far more than its error."""
    with mp.workdps(iv.dps + 10):
        lo, hi = mp.atan(x.a), mp.atan(x.b)
        pad = mp.mpf(10) ** (-(iv.dps + 5))
        return iv.mpf([lo - pad, hi + pad])


def _asin_iv(x):
    """arcsin of an interval inside (-1, 1), through arctan."""
    return _atan_iv(x / iv.sqrt(1 - x * x))


def _tan_iv(x):
    return iv.sin(x) / iv.cos(x)


class OffBranch(ValueError):
    """A block reaches a place where a formula written here is not PROJ's: PROJ brings a longitude difference
    into (-pi, pi] and takes arctangents with two arguments; the formulas here are one smooth branch."""


def _within(x, limit):
    """Refuse unless the interval x lies strictly inside (-limit, limit)."""
    if not (iv.mpf(abs(x)).b < limit.a):
        raise OffBranch("a longitude difference leaves the branch of the formula")


def _positive(x):
    """Refuse unless the interval x is strictly positive."""
    if not (x.a > 0):
        raise OffBranch("the denominator of an arctangent is not positive on the block")


class Jet:
    """f(lam, phi, tau) to third order in (lam, phi) and first order in tau: c[(i, j, k)] encloses
    (1 / i! j!) d^(i+j+k) f / dlam^i dphi^j dtau^k on the box."""
    __slots__ = ("c",)

    def __init__(self, c):
        self.c = c

    @staticmethod
    def const(v):
        z = I(0)
        return Jet({k: (I(v) if k == _Z else z) for k in _IDX})

    @staticmethod
    def var(box, which):
        """The variable lam (which = 0), phi (1) or tau (2) on the interval `box`."""
        z = I(0)
        c = {k: z for k in _IDX}
        c[_Z] = box
        c[((1, 0, 0), (0, 1, 0), (0, 0, 1))[which]] = I(1)
        return Jet(c)

    def __add__(self, o):
        if not isinstance(o, Jet):
            c = dict(self.c)
            c[_Z] = c[_Z] + I(o)
            return Jet(c)
        return Jet({k: self.c[k] + o.c[k] for k in _IDX})

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-o if isinstance(o, Jet) else -I(o))

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            o = I(o)
            return Jet({k: v * o for k, v in self.c.items()})
        out = {k: I(0) for k in _IDX}
        zero = I(0)
        for (i, j, k), a in self.c.items():
            if a == zero:
                continue
            for (p, q, r), b in o.c.items():
                if i + j + p + q <= ORDER and k + r <= 1 and not b == zero:
                    key = (i + p, j + q, k + r)
                    out[key] = out[key] + a * b
        return Jet(out)

    __rmul__ = __mul__

    def compose(self, f):
        """f(self), given [f(a), f'(a), f''(a)/2, f'''(a)/6] as intervals at a = the range of self."""
        a = self.c[_Z]
        d = Jet({k: (I(0) if k == _Z else v) for k, v in self.c.items()})
        d2 = d * d
        d3 = d2 * d
        f0, f1, f2, f3 = f(a)
        out = d * f1 + d2 * f2 + d3 * f3
        out.c[_Z] = f0
        return out

    def sin(self):
        return self.compose(lambda a: (iv.sin(a), iv.cos(a), -iv.sin(a) / 2, -iv.cos(a) / 6))

    def cos(self):
        return self.compose(lambda a: (iv.cos(a), -iv.sin(a), -iv.cos(a) / 2, iv.sin(a) / 6))

    def exp(self):
        return self.compose(lambda a: (iv.exp(a), iv.exp(a), iv.exp(a) / 2, iv.exp(a) / 6))

    def log(self):
        return self.compose(lambda a: (iv.log(a), 1 / a, -1 / (2 * a * a), 1 / (3 * a * a * a)))

    def sqrt(self):
        def f(a):
            s = iv.sqrt(a)
            return s, 1 / (2 * s), -1 / (8 * a * s), 1 / (16 * a * a * s)
        return self.compose(f)

    def recip(self):
        return self.compose(lambda a: (1 / a, -1 / (a * a), 1 / (a * a * a), -1 / (a * a * a * a)))

    def atan(self):
        def f(a):
            q = 1 + a * a
            return _atan_iv(a), 1 / q, -a / (q * q), (3 * a * a - 1) / (3 * q * q * q)
        return self.compose(f)

    def asin(self):
        def f(a):
            q = 1 - a * a
            r = iv.sqrt(q)
            return _asin_iv(a), 1 / r, a / (2 * q * r), (1 + 2 * a * a) / (6 * q * q * r)
        return self.compose(f)

    def tan(self):
        return self.sin() / self.cos()

    def atanh(self):
        def f(a):
            q = 1 - a * a
            return iv.log((1 + a) / (1 - a)) / 2, 1 / q, a / (q * q), (1 + 3 * a * a) / (3 * q * q * q)
        return self.compose(f)

    def sinh(self):
        def f(a):
            e, m = iv.exp(a), iv.exp(-a)
            s, c = (e - m) / 2, (e + m) / 2
            return s, c, s / 2, c / 6
        return self.compose(f)

    def cosh(self):
        def f(a):
            e, m = iv.exp(a), iv.exp(-a)
            s, c = (e - m) / 2, (e + m) / 2
            return c, s, c / 2, s / 6
        return self.compose(f)

    def __truediv__(self, o):
        if isinstance(o, Jet):
            return self * o.recip()
        return self * (1 / I(o))

    def pow(self, p):
        """self ** p for a positive self and a real number p (an interval)."""
        return (self.log() * p).exp()


# ------------------------------------------------------------------------------------------ PROJ's formulas
def _ellipsoid(par):
    """a and es (eccentricity squared) of the ellipsoid named in a PROJ step, as intervals."""
    import pyproj
    if "ellps" in par:
        e = pyproj.get_ellps_map()[par["ellps"]]
        a = I(float(e["a"]))
        if "rf" in e:
            f = 1 / I(float(e["rf"]))
        elif "b" in e:
            f = 1 - I(float(e["b"])) / a
        else:
            f = I(0)
    else:
        a = I(par["a"])
        f = 1 / I(par["rf"]) if "rf" in par else (1 - I(par["b"]) / a if "b" in par else I(0))
    return a, f * (2 - f), f


def parse_step(step: str) -> dict:
    """'inv proj=lcc lat_0=90 ...' as a dict; numbers stay strings so that they can be enclosed."""
    out = {}
    for tok in step.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k.lstrip("+")] = v
        else:
            out[tok.lstrip("+")] = True
    return out


def _deg(v):
    return I(v) * iv.pi / 180


def _pm(par):
    """The prime meridian of a step, in radians east of Greenwich. PROJ's own values for the named ones."""
    v = par.get("pm")
    if v is None:
        return I(0)
    named = {"greenwich": I(0), "paris": I(2) + I(20) / 60 + I("14.025") / 3600,            # 2d20'14.025"E
             "lisbon": -(I(9) + I(7) / 60 + I("54.862") / 3600)}                            # 9d07'54.862"W
    key = str(v).lower()
    if key in named:
        return named[key] * iv.pi / 180
    return _deg(v)


_KNOWN = {"lcc": {"proj", "lat_0", "lon_0", "lat_1", "lat_2", "k_0", "x_0", "y_0", "ellps", "a", "rf", "b", "pm"},
          "tmerc": {"proj", "lat_0", "lon_0", "k", "k_0", "x_0", "y_0", "ellps", "a", "rf", "b", "pm"},
          "utm": {"proj", "zone", "south", "ellps", "a", "rf", "b"},
          "sterea": {"proj", "lat_0", "lon_0", "k", "k_0", "x_0", "y_0", "ellps", "a", "rf", "b", "pm"},
          "somerc": {"proj", "lat_0", "lon_0", "k", "k_0", "x_0", "y_0", "ellps", "a", "rf", "b", "pm"},
          "nzmg": {"proj", "lat_0", "lon_0", "x_0", "y_0", "ellps"}}


def make_projection(step: str):
    """The forward projection of a PROJ step as a function of jets (lam, phi), radians east of Greenwich
    and north, giving (x, y) in metres. None if the method, or any parameter of the step, is not one this
    module has."""
    par = parse_step(step)
    name = par.get("proj")
    if name not in _KNOWN or set(par) - _KNOWN[name] or par.get("inv"):
        return None
    a, es, f = _ellipsoid(par)
    e = iv.sqrt(es)
    x0, y0 = I(par.get("x_0", "0")), I(par.get("y_0", "0"))
    pm = _pm(par)

    if name == "utm":
        zone = int(par["zone"])
        par = dict(par, lon_0=str(zone * 6 - 183), lat_0="0", k="0.9996", x_0="500000", y_0="10000000" if par.get("south") else "0")
        x0, y0 = I(par["x_0"]), I(par["y_0"])
        name = "tmerc"

    if name == "lcc":
        phi1 = _deg(par["lat_1"])
        phi2 = _deg(par["lat_2"]) if "lat_2" in par else phi1
        phi0 = _deg(par["lat_0"]) if "lat_0" in par else phi1
        lon0 = _deg(par.get("lon_0", "0"))
        k0 = I(par.get("k_0", par.get("k", "1")))

        def msfn(s, c):
            return c / iv.sqrt(1 - es * s * s)

        def tsfn_iv(phi):
            s = iv.sin(phi)
            return iv.exp(e * iv.log((1 + e * s) / (1 - e * s)) / 2) * iv.cos(phi) / (1 + s)

        m1, ml1 = msfn(iv.sin(phi1), iv.cos(phi1)), tsfn_iv(phi1)
        if "lat_2" in par and par["lat_2"] != par["lat_1"]:
            n = iv.log(m1 / msfn(iv.sin(phi2), iv.cos(phi2))) / iv.log(ml1 / tsfn_iv(phi2))
        else:
            n = iv.sin(phi1)
        c = m1 * iv.exp(-n * iv.log(ml1)) / n
        if abs(abs(float(par.get("lat_0", par["lat_1"]))) - 90.0) < 1e-8:     # PROJ: rho0 = 0 at a pole
            rho0 = I(0)
        else:
            rho0 = c * iv.exp(n * iv.log(tsfn_iv(phi0)))

        def fwd(lam, phi):
            s = phi.sin()
            ts = ((s * e).atanh() * e).exp() * phi.cos() / (s + 1)
            rho = ts.pow(n) * c
            dl = lam - (lon0 + pm)
            _within(dl.c[_Z], iv.pi)                       # PROJ wraps the longitude difference at pi; this formula does not
            th = dl * n
            return rho * th.sin() * (a * k0) + x0, (rho * th.cos() * -1 + rho0) * (a * k0) + y0
        return fwd

    if name == "tmerc":
        lon0 = _deg(par.get("lon_0", "0"))
        phi0 = _deg(par.get("lat_0", "0"))
        k0 = I(par.get("k_0", par.get("k", "1")))
        if par.get("approx") or par.get("algo"):
            return None
        n = f / (2 - f)                                   # third flattening
        # PROJ 9.8.1, latitudes.cpp: geographic -> conformal (C[chi,phi]) and conformal -> rectifying (C[mu,chi])
        cbg_t = [["-2", "2/3", "4/3", "-82/45", "32/45", "4642/4725"], ["5/3", "-16/15", "-13/9", "904/315", "-1522/945"],
                 ["-26/15", "34/21", "8/5", "-12686/2835"], ["1237/630", "-12/5", "-24832/14175"], ["-734/315", "109598/31185"],
                 ["444337/155925"]]
        gtu_t = [["1/2", "-2/3", "5/16", "41/180", "-127/288", "7891/37800"], ["13/48", "-3/5", "557/1440", "281/630", "-1983433/1935360"],
                 ["61/240", "-103/140", "15061/26880", "167603/181440"], ["49561/161280", "-179/168", "6601661/7257600"],
                 ["34729/80640", "-3418889/1995840"], ["212378941/319334400"]]

        def frac(s_):
            p, _, q = s_.partition("/")
            return I(p) / I(q or "1")

        def series(table):
            out = []
            for k, row in enumerate(table, start=1):
                tot, pw = I(0), n ** k
                for cf in row:
                    tot, pw = tot + frac(cf) * pw, pw * n
                out.append(tot)
            return out

        cbg, gtu = series(cbg_t), series(gtu_t)
        qn = k0 * (1 + n * n / 4 + n ** 4 / 64 + n ** 6 / 256) / (1 + n)
        z = phi0 + sum(cbg[k - 1] * iv.sin(2 * k * phi0) for k in range(1, 7))
        zb = -qn * (z + sum(gtu[k - 1] * iv.sin(2 * k * z) for k in range(1, 7)))

        def fwd(lam, phi):
            chi = phi
            for k in range(1, 7):
                chi = chi + (phi * (2 * k)).sin() * cbg[k - 1]
            dl = lam - (lon0 + pm)
            sc, cc = chi.sin(), chi.cos()
            _positive((cc * dl.cos()).c[_Z])               # atan2(sin chi, cos chi cos dl) is this arctangent only where that is positive
            xi = (sc / (cc * dl.cos())).atan()            # atan2(sin chi, cos chi cos dl), with cos chi cos dl > 0
            eta = (cc * dl.sin()).atanh()                 # asinh(tan Ce) of PROJ, the same number
            cn, ce = xi, eta
            for k in range(1, 7):
                cn = cn + (xi * (2 * k)).sin() * (eta * (2 * k)).cosh() * gtu[k - 1]
                ce = ce + (xi * (2 * k)).cos() * (eta * (2 * k)).sinh() * gtu[k - 1]
            return ce * (a * qn) + x0, (cn * qn + zb) * a + y0
        return fwd

    if name == "sterea":                                  # PROJ 9.8.1: sterea.cpp on gauss.cpp
        lon0, phi0 = _deg(par.get("lon_0", "0")), _deg(par.get("lat_0", "0"))
        k0 = I(par.get("k_0", par.get("k", "1")))
        sphi, cphi2 = iv.sin(phi0), iv.cos(phi0) ** 2
        R = iv.sqrt(1 - es) / (1 - es * sphi * sphi)
        C = iv.sqrt(1 + es * cphi2 * cphi2 / (1 - es))
        chi0 = _asin_iv(sphi / C)
        ratexp = C * e / 2
        srat0 = iv.exp(ratexp * iv.log((1 - e * sphi) / (1 + e * sphi)))
        K = _tan_iv(chi0 / 2 + iv.pi / 4) / (iv.exp(C * iv.log(_tan_iv(phi0 / 2 + iv.pi / 4))) * srat0)
        sinc0, cosc0, R2 = iv.sin(chi0), iv.cos(chi0), 2 * R

        def fwd(lam, phi):
            es_ = phi.sin() * e
            srat = (((es_ * -1 + 1) / (es_ + 1)).log() * ratexp).exp()
            gphi = ((phi * 0.5 + iv.pi / 4).tan().pow(C) * srat * K).atan() * 2 - iv.pi / 2
            _within((lam - (lon0 + pm)).c[_Z], iv.pi)
            glam = (lam - (lon0 + pm)) * C
            sinc, cosc, cosl = gphi.sin(), gphi.cos(), glam.cos()
            k = (sinc * sinc0 + cosc * cosl * cosc0 + 1).recip() * (k0 * R2)
            return k * cosc * glam.sin() * a + x0, k * (sinc * cosc0 - cosc * cosl * sinc0) * a + y0
        return fwd

    if name == "somerc":                                  # PROJ 9.8.1: somerc.cpp
        lon0, phi0 = _deg(par.get("lon_0", "0")), _deg(par.get("lat_0", "0"))
        k0 = I(par.get("k_0", par.get("k", "1")))
        hlf_e = e / 2
        cp2 = iv.cos(phi0) ** 2
        c = iv.sqrt(1 + es * cp2 * cp2 / (1 - es))
        sp = iv.sin(phi0)
        sinp0 = sp / c
        phip0 = _asin_iv(sinp0)
        cosp0 = iv.cos(phip0)
        sp = sp * e
        K = iv.log(_tan_iv(iv.pi / 4 + phip0 / 2)) - c * (iv.log(_tan_iv(iv.pi / 4 + phi0 / 2)) - hlf_e * iv.log((1 + sp) / (1 - sp)))
        kR = k0 * iv.sqrt(1 - es) / (1 - sp * sp)

        def fwd(lam, phi):
            sp_ = phi.sin() * e
            inner = ((phi * 0.5 + iv.pi / 4).tan().log() - ((sp_ + 1) / (sp_ * -1 + 1)).log() * hlf_e) * c + K
            phip = inner.exp().atan() * 2 - iv.pi / 2
            _within((lam - (lon0 + pm)).c[_Z], iv.pi)
            lamp = (lam - (lon0 + pm)) * c
            cp = phip.cos()
            phipp = (phip.sin() * cosp0 - cp * lamp.cos() * sinp0).asin()
            lampp = (cp * lamp.sin() / phipp.cos()).asin()
            return lampp * (kR * a) + x0, (phipp * 0.5 + iv.pi / 4).tan().log() * (kR * a) + y0
        return fwd

    if name == "nzmg":                                    # PROJ 9.8.1: nzmg.cpp. Everything is fixed in the code.
        fixed = {"lat_0": -41.0, "lon_0": 173.0, "x_0": 2510000.0, "y_0": 6023150.0}
        if par.get("ellps") != "intl" or any(float(par.get(k, v)) != v for k, v in fixed.items()):
            return None
        bf = [(.7557853228, 0.0), (.249204646, 0.003371507), (-.001541739, 0.041058560), (-.10162907, 0.01727609),
              (-.26623489, -0.36249218), (-.6870983, -1.1651967)]
        tpsi = [.6399175073, -.1358797613, .063294409, -.02526853, .0117879, -.0055161, .0026906, -.001333, .00067, -.00034]
        to_sec5 = I(2.062648062470963551564733573)
        lon0, phi0 = _deg("173"), _deg("-41")
        a = I(6378388.0)

        def fwd(lam, phi):
            dphi = (phi - phi0) * to_sec5
            pr = Jet.const(tpsi[-1])
            for cf in reversed(tpsi[:-1]):
                pr = pr * dphi + cf
            zr, zi = pr * dphi, lam - lon0
            _within(zi.c[_Z], iv.pi)
            ar, ai = Jet.const(bf[-1][0]), Jet.const(bf[-1][1])
            for cr, ci in reversed(bf[:-1]):
                ar, ai = zr * ar - zi * ai + cr, zr * ai + zi * ar + ci
            ar, ai = zr * ar - zi * ai, zr * ai + zi * ar
            return ai * a + I(2510000.0), ar * a + I(6023150.0)
        return fwd

    return None


def make_helmert(steps: list[str]):
    """The Helmert chain of a coarse pipeline, [cart, helmert, inv cart], as a function of jets
    (lam, phi, tau) giving (lam', phi') in radians.

    tau runs from 0 to 1 and switches the chain on: the Helmert transformation is X + tau (A X + T - X) and the
    target ellipsoid has a and f moved by tau from the source ellipsoid to the target one. At tau = 1 this is
    PROJ's chain. At tau = 0 it is Bowring's formula applied to a point of the ellipsoid it belongs to, where
    the formula is exact: the identity. So the chain minus the identity is the integral over tau of the
    derivative with respect to tau, and that derivative is small term by term, with nothing to cancel.
    `lam_c` is a longitude near the block, used to keep arctan on one branch."""
    p1, ph, p2 = (parse_step(s) for s in steps)
    if p1.get("proj") != "cart" or ph.get("proj") != "helmert" or p2.get("proj") != "cart" or not p2.get("inv"):
        return None
    if set(ph) - {"proj", "x", "y", "z", "rx", "ry", "rz", "s", "convention"}:
        return None                                        # exact rotations, rates, a pivot: not in this module
    if set(p1) - {"proj", "ellps", "a", "rf", "b"} or set(p2) - {"proj", "inv", "ellps", "a", "rf", "b"}:
        return None
    a1, es1, f1 = _ellipsoid(p1)
    a2, _, f2 = _ellipsoid(p2)
    tx, ty, tz = (I(ph.get(k, "0")) for k in ("x", "y", "z"))
    arc = iv.pi / 180 / 3600
    rx, ry, rz = (I(ph.get(k, "0")) * arc for k in ("rx", "ry", "rz"))
    scale = 1 + I(ph.get("s", "0")) / 1000000
    conv = ph.get("convention")
    if any(k in ph for k in ("rx", "ry", "rz")) and conv not in ("position_vector", "coordinate_frame"):
        return None
    # PROJ's small-angle matrix, coordinate frame; transposed for the position vector convention
    R = [[I(1), rz, -ry], [-rz, I(1), rx], [ry, -rx, I(1)]]
    if conv == "position_vector":
        R = [[R[j][i] for j in range(3)] for i in range(3)]
    # A - I, with A = scale * R
    M = [[scale * R[i][j] - (1 if i == j else 0) for j in range(3)] for i in range(3)]

    def chain(lam, phi, tau, lam_c):
        s, c = phi.sin(), phi.cos()
        nn = (s * s * (-es1) + 1).sqrt().recip() * a1
        X, Y, Z = nn * c * lam.cos(), nn * c * lam.sin(), nn * s * (1 - es1)
        X2 = X + tau * (X * M[0][0] + Y * M[0][1] + Z * M[0][2] + tx)
        Y2 = Y + tau * (X * M[1][0] + Y * M[1][1] + Z * M[1][2] + ty)
        Z2 = Z + tau * (X * M[2][0] + Y * M[2][1] + Z * M[2][2] + tz)
        at = tau * (a2 - a1) + a1                          # the ellipsoid, moved from the source to the target one
        ft = tau * (f2 - f1) + f1
        est = ft * (ft * -1 + 2)
        e2s = est / (est * -1 + 1)
        bda = ft * -1 + 1
        # Bowring's formula as in PROJ's cart.cpp, in units of the semi-major axis
        xd, yd, zd = X2 / at, Y2 / at, Z2 / at
        p = (xd * xd + yd * yd).sqrt()
        pb = p * bda
        norm = (zd * zd + pb * pb).sqrt()
        cth, sth = pb / norm, zd / norm
        y_phi = zd + sth * sth * sth * e2s * bda
        x_phi = p - cth * cth * cth * est
        _positive(x_phi.c[_Z])                             # atan2(y, x) of PROJ is this arctangent only for x > 0: not at a pole
        phi2 = (y_phi / x_phi).atan()
        # atan2(Y, X), turned by lam_c so that the argument of arctan stays small
        cl, sl = iv.cos(lam_c), iv.sin(lam_c)
        _positive((xd * cl + yd * sl).c[_Z])               # the point stays within a quarter turn of lam_c
        lam2 = ((yd * cl - xd * sl) / (xd * cl + yd * sl)).atan() + lam_c
        return lam2, phi2
    return chain


# ------------------------------------------------------------------------------------------ norms of derivatives
def _mag(x):
    return abs(x).b if hasattr(abs(x), "b") else abs(x)


def _sup(x):
    """An upper bound of |x| over the interval, as a float rounded up."""
    v = iv.mpf(abs(x)).b
    return float(mp.mpf(v) * (1 + mp.mpf(10) ** -14)) if v != 0 else 0.0


def norms(jx, jy, tau=0):
    """Upper bounds on |D f|, |D2 f|, |D3 f| for f = (x, y), derivatives in longitude and latitude, as
    Frobenius norms of the tensors of partial derivatives (which bound the operator norms). With tau = 1:
    the same for the derivative of f with respect to tau, and first the bound on that derivative itself."""
    out = []
    for order in ((0, 1, 2) if tau else (1, 2, 3)):
        tot = 0.0
        for j in (jx, jy):
            for i in range(order + 1):
                k = (i, order - i, tau)
                d = _sup(j.c[k]) * math.factorial(k[0]) * math.factorial(k[1])      # the partial derivative itself
                tot += math.comb(order, i) * d * d                                    # counted once per ordering
        out.append(math.sqrt(tot) * (1 + 1e-12))
    return out


def min_stretch(jx, jy):
    """A lower bound on the smallest singular value of the Jacobian of (x, y) over the box: that of the
    matrix of interval midpoints, less the Frobenius norm of the half-widths."""
    ent = [jx.c[(1, 0, 0)], jx.c[(0, 1, 0)], jy.c[(1, 0, 0)], jy.c[(0, 1, 0)]]
    mid = [float(mp.mpf(e_.mid)) for e_ in ent]
    rad = math.sqrt(sum(float(mp.mpf(e_.delta)) ** 2 for e_ in ent)) * 0.5000001 + 1e-9 * max(abs(m) for m in mid)
    a_, b_, c_, d_ = mid
    f_ = a_ * a_ + b_ * b_ + c_ * c_ + d_ * d_
    det = a_ * d_ - b_ * c_
    smin = math.sqrt(max(0.0, 0.5 * (f_ - math.sqrt(max(f_ * f_ - 4 * det * det, 0.0)))))
    return max(0.0, smin * (1 - 1e-12) - rad)


def split_pipeline(definition: str):
    return [s.strip() for s in definition.split(" step ")[1:]]


def coarse_parts(definition: str):
    """A coarse pipeline as (source projection step, Helmert chain steps, target projection step), or None
    if it is not: inverse projection, [push], cart, helmert, inverse cart, [pop], projection."""
    steps = [s for s in split_pipeline(definition) if not re.match(r"proj=(push|pop) ", s + " ")]
    if len(steps) != 5 or not steps[0].startswith("inv "):
        return None
    return steps[0][4:], steps[1:4], steps[4]


def _op_norm(j1, j2):
    """An upper bound on the largest singular value of the Jacobian of (j1, j2) over the box: that of the
    matrix of interval midpoints, plus the Frobenius norm of the half-widths."""
    ent = [j1.c[(1, 0, 0)], j1.c[(0, 1, 0)], j2.c[(1, 0, 0)], j2.c[(0, 1, 0)]]
    mid = [float(mp.mpf(e_.mid)) for e_ in ent]
    rad = math.sqrt(sum(float(mp.mpf(e_.delta)) ** 2 for e_ in ent)) * 0.5000001 + 1e-9 * max(abs(m) for m in mid)
    a_, b_, c_, d_ = mid
    f_ = a_ * a_ + b_ * b_ + c_ * c_ + d_ * d_
    det = a_ * d_ - b_ * c_
    return math.sqrt(0.5 * (f_ + math.sqrt(max(f_ * f_ - 4 * det * det, 0.0)))) * (1 + 1e-12) + rad


class Formulas:
    """The three maps of one coarse operation and its reference: P, the Helmert chain, Q."""

    def __init__(self, source_step, helmert_steps, target_step):
        self.steps = (source_step, list(helmert_steps), target_step)
        self.P = make_projection(source_step)
        self.Q = make_projection(target_step)
        self.H = make_helmert(helmert_steps)
        self.ok = None not in (self.P, self.Q, self.H)

    def block(self, box, pad):
        """The constants of one block. `box` = (lam0, lam1, phi0, phi1) in radians, source coordinates; `pad` =
        the largest grid shift in the block, radians. All numbers are upper bounds (m_* lower bounds), floats."""
        l0, l1, p0, p1 = box
        lam, phi = Jet.var(iv.mpf([l0, l1]), 0), Jet.var(iv.mpf([p0, p1]), 1)
        px, py = self.P(lam, phi)
        _, m2p, _ = norms(px, py)
        m_p = min_stretch(px, py)
        # the Helmert chain minus the identity, through its derivative in tau over tau in [0, 1]
        lc, pc = 0.5 * (l0 + l1), 0.5 * (p0 + p1)
        hl, hp = self.H(lam, phi, Jet.var(iv.mpf([0, 1]), 2), iv.mpf(lc))
        h_max, k1, k2 = norms(hl, hp, tau=1)
        # at the centre of the block, the chain itself (tau = 1): how far it moves the point, and its Jacobian
        cl, cp = self.H(Jet.var(iv.mpf(lc), 0), Jet.var(iv.mpf(pc), 1), Jet.const(1), iv.mpf(lc))
        hc = [cl.c[_Z] - iv.mpf(lc), cp.c[_Z] - iv.mpf(pc)]
        jc = [cl.c[(1, 0, 0)] - 1, cl.c[(0, 1, 0)], cp.c[(1, 0, 0)], cp.c[(0, 1, 0)] - 1]
        mid = lambda x: float(mp.mpf(x.mid))
        rad = lambda xs: math.sqrt(sum(float(mp.mpf(x.delta)) ** 2 for x in xs)) + 1e-25
        grow = (h_max + pad) * (1 + 1e-9)
        qx, qy = self.Q(Jet.var(iv.mpf([l0 - grow, l1 + grow]), 0), Jet.var(iv.mpf([p0 - grow, p1 + grow]), 1))
        _, m2q, m3q = norms(qx, qy)
        return dict(M2_P=m2p, m_P=m_p, k1=k1, k2=k2, h_max=h_max, M1_Q=_op_norm(qx, qy), M2_Q=m2q, M3_Q=m3q,
                    hc=(mid(hc[0]), mid(hc[1])), hc_rad=rad(hc), jc=tuple(mid(x) for x in jc), jc_rad=rad(jc),
                    half=0.5 * math.hypot(l1 - l0, p1 - p0) * (1 + 1e-12))

    def point(self, lon_deg, lat_deg, shift):
        """At one point (degrees; shift = the grid's shift there in radians): the source position, the coarse
        result and the reference result by the formulas, in 40 digits. Returns three (x, y) pairs of floats."""
        lam, phi = iv.mpf(lon_deg) * iv.pi / 180, iv.mpf(lat_deg) * iv.pi / 180
        jl, jp = Jet.const(lam), Jet.const(phi)
        f = lambda pair: tuple(float(mp.mpf(v.c[_Z].mid)) for v in pair)
        hl, hp = self.H(jl, jp, Jet.const(1), lam)
        return (f(self.P(jl, jp)), f(self.Q(hl, hp)),
                f(self.Q(Jet.const(lam + iv.mpf(float(shift[0]))), Jet.const(phi + iv.mpf(float(shift[1]))))))


_worker_formulas = None


def _worker_init(steps):
    global _worker_formulas
    _worker_formulas = Formulas(*steps)


def _worker_block(job):
    key, box, pad = job
    try:
        return key, _worker_formulas.block(box, pad)
    except Exception:                                      # an interval that cannot be divided by, and the like
        return key, None


EPS_NODE_M = 2.0e-7          # assumed: what the scan takes from PROJ at a lattice node is within this of the formulas (checked on a sample)


class Margin:
    """The interval-checked constants a and b of the cells of a grid (docs/PROOF.md, section 4)."""

    def __init__(self, formulas: Formulas, block_deg=0.25, eps_node=EPS_NODE_M):
        self.F = formulas
        self.block_deg = block_deg
        self.eps_node = eps_node
        self.cache = {}
        self.blocks = 0
        self.failed = 0
        self.curvature = 0.0          # largest M2_P / m_P^3 over the blocks: bounds the second derivative of the inverse projection
        self.stretch = 0.0            # largest |DQ| over the blocks, metres per radian

    _NAMES = ("M2_P", "k1", "k2", "M1_Q", "M2_Q", "M3_Q", "hc0", "hc1", "hc_rad", "j00", "j01", "j10", "j11", "jc_rad", "half")

    def _steps(self, g):
        return max(1, int(self.block_deg / g.dlon + 1e-9)), max(1, int(self.block_deg / g.dlat + 1e-9))

    def _job(self, g, vi, vj):
        """The box of block (vi, vj) of grid g, in radians, and the largest shift at its nodes."""
        import numpy as np
        rad = math.pi / 180.0
        kx, ky = self._steps(g)
        ia, ib = vi * kx, min(g.nx - 1, (vi + 1) * kx)
        ja, jb = vj * ky, min(g.ny - 1, (vj + 1) * ky)
        pad = float(np.hypot(g.lon_shift[ja:jb + 1, ia:ib + 1].astype(np.float64),
                             g.lat_shift[ja:jb + 1, ia:ib + 1].astype(np.float64)).max()) * (1 + 1e-12)
        # the block, and 1.01e-4 of a cell around it: PROJ continues a grid that far beyond its edge
        px, py = 1.01e-4 * g.dlon * rad + 1e-12, 1.01e-4 * g.dlat * rad + 1e-12
        box = ((g.west + ia * g.dlon) * rad - px, (g.west + ib * g.dlon) * rad + px,
               (g.south + ja * g.dlat) * rad - py, (g.south + jb * g.dlat) * rad + py)
        return (g.index, vi, vj), box, pad

    def _store(self, key, k):
        self.blocks += 1
        if k is None:
            self.failed += 1
            self.cache[key] = None
            return
        self.curvature = max(self.curvature, k["M2_P"] / k["m_P"] ** 3 if k["m_P"] > 0 else math.inf)
        self.stretch = max(self.stretch, k["M1_Q"])
        self.cache[key] = dict(M2_P=k["M2_P"], k1=k["k1"], k2=k["k2"], M1_Q=k["M1_Q"], M2_Q=k["M2_Q"], M3_Q=k["M3_Q"],
                               hc0=k["hc"][0], hc1=k["hc"][1], hc_rad=k["hc_rad"], j00=k["jc"][0], j01=k["jc"][1],
                               j10=k["jc"][2], j11=k["jc"][3], jc_rad=k["jc_rad"], half=k["half"])

    def prepare(self, g, i0, j0, nx, ny, workers=None):
        """Compute the constants of every block that the cells (j0 .. j0 + ny - 1, i0 .. i0 + nx - 1) of grid g
        touch, on several processes. The numbers are the same as without this call; it only saves time."""
        import os
        kx, ky = self._steps(g)
        jobs = [self._job(g, vi, vj) for vj in range(j0 // ky, (j0 + ny - 1) // ky + 1) for vi in range(i0 // kx, (i0 + nx - 1) // kx + 1)
                if (g.index, vi, vj) not in self.cache]
        if workers is None:                                # GRIDBOUND_WORKERS, else four at most
            workers = int(os.environ.get("GRIDBOUND_WORKERS", min(4, os.cpu_count() or 1)))
        if len(jobs) < 64 or workers < 2:
            return
        import multiprocessing as mpr
        with mpr.get_context("spawn").Pool(workers, initializer=_worker_init, initargs=(self.F.steps,)) as pool:
            for key, k in pool.imap(_worker_block, jobs, chunksize=8):
                self._store(key, k)

    def cell_ab(self, g, i0, j0, nx, ny, detail=False):
        """a and b (metres, in cell coordinates) for the cells of grid g whose south-west nodes are
        (j0 .. j0 + ny - 1, i0 .. i0 + nx - 1). inf where the interval evaluation fails."""
        import numpy as np
        rad = math.pi / 180.0
        e1, e2 = g.dlon * rad * (1 + 1e-12), g.dlat * rad * (1 + 1e-12)
        kx, ky = self._steps(g)
        sl = g.lon_shift[j0:j0 + ny + 1, i0:i0 + nx + 1].astype(np.float64)
        sp = g.lat_shift[j0:j0 + ny + 1, i0:i0 + nx + 1].astype(np.float64)
        c = {(a, b): (sl[a:ny + a, b:nx + b], sp[a:ny + a, b:nx + b]) for a in (0, 1) for b in (0, 1)}      # (eta, xi)
        diff = lambda u, v: (u[0] - v[0], u[1] - v[1])
        g1 = [diff(c[(0, 1)], c[(0, 0)]), diff(c[(1, 1)], c[(1, 0)])]            # along xi, at eta = 0 and 1
        g2 = [diff(c[(1, 0)], c[(0, 0)]), diff(c[(1, 1)], c[(0, 1)])]            # along eta, at xi = 0 and 1
        G1 = np.maximum(np.hypot(*g1[0]), np.hypot(*g1[1]))
        G2 = np.maximum(np.hypot(*g2[0]), np.hypot(*g2[1]))
        Tw = np.hypot(g1[1][0] - g1[0][0], g1[1][1] - g1[0][1])
        # the blocks
        bi, bj = (i0 + np.arange(nx)) // kx, (j0 + np.arange(ny)) // ky
        names = self._NAMES
        K = {n: np.full((ny, nx), np.inf) for n in names}
        for vj in np.unique(bj):
            rj = np.nonzero(bj == vj)[0]
            for vi in np.unique(bi):
                ri = np.nonzero(bi == vi)[0]
                key = (g.index, int(vi), int(vj))
                if key not in self.cache:
                    _, box, pad = self._job(g, int(vi), int(vj))
                    try:
                        self._store(key, self.F.block(box, pad))
                    except Exception:                      # an interval that cannot be divided by, and the like
                        self._store(key, None)
                k = self.cache[key]
                if k is not None:
                    for n in names:
                        K[n][np.ix_(rj, ri)] = k[n]
        up = 1 + 1e-9
        with np.errstate(invalid="ignore", over="ignore"):
            R = K["half"]
            # d: how far apart the two arguments of Q can be, |H(v) - v - s(x)|
            d = np.max([np.hypot(K["hc0"] - c[q][0], K["hc1"] - c[q][1]) for q in c], axis=0) + K["k1"] * R + K["hc_rad"]
            # D1, D2: |c_xi - w_xi| and |c_eta - w_eta|, with c = H(v(x)) and w = v(x) + s(x)
            u1 = (K["j00"] * e1, K["j10"] * e1)
            u2 = (K["j01"] * e2, K["j11"] * e2)
            D1 = np.maximum(np.hypot(u1[0] - g1[0][0], u1[1] - g1[0][1]), np.hypot(u1[0] - g1[1][0], u1[1] - g1[1][1])) \
                + (K["k2"] * R + K["jc_rad"]) * e1
            D2 = np.maximum(np.hypot(u2[0] - g2[0][0], u2[1] - g2[0][1]), np.hypot(u2[0] - g2[1][0], u2[1] - g2[1][1])) \
                + (K["k2"] * R + K["jc_rad"]) * e2
            c1, c2 = (1 + K["k1"]) * e1, (1 + K["k1"]) * e2
            w1, w2 = e1 + G1, e2 + G2
            M1, M2, M3 = K["M1_Q"], K["M2_Q"], K["M3_Q"]
            Nxx = M3 * d * c1 * c1 + M2 * D1 * (c1 + w1) + M1 * K["k2"] * e1 * e1
            Nyy = M3 * d * c2 * c2 + M2 * D2 * (c2 + w2) + M1 * K["k2"] * e2 * e2
            Nxy = M3 * d * c1 * c2 + M2 * (D1 * c2 + w1 * D2) + M1 * K["k2"] * e1 * e2 + M2 * 0.5 * (w1 + w2) * Tw
            a = 0.5 * np.hypot(Nxx + Nxy, Nyy + Nxy) * up + 2 * math.sqrt(2) * self.eps_node
            b = 0.5 * K["M2_P"] * (e1 + e2) * math.hypot(e1, e2) * up + 2 * math.sqrt(2) * self.eps_node
        a = np.where(np.isfinite(a), a, np.inf)
        b = np.where(np.isfinite(b), b, np.inf)
        if detail:                                         # for the checks that try to break the proof
            return a, b, dict(Nxx=Nxx, Nyy=Nyy, Nxy=Nxy, Pxx=K["M2_P"] * e1 * e1, Pyy=K["M2_P"] * e2 * e2, Pxy=K["M2_P"] * e1 * e2,
                              d=d, D1=D1, D2=D2, K=K)
        return a, b
