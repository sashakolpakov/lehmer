"""Exact bounds for the two tails at 626/625 and the positive range at 1.0014.

Run with Python 3. The checks concern only the explicit inequalities in the
proofs. They use no enumeration of prime cycles or conjectural estimates.
"""

from fractions import Fraction as F


def log_bounds(x):
    assert x > 0
    y = (x - 1) / (x + 1)
    center = sum(2 * y**i / i for i in range(1, 19, 2))
    radius = 2 * abs(y)**19 / (19 * (1 - y*y))
    return center - radius, center + radius


def low(x):
    return log_bounds(x)[0]


def high(x):
    return log_bounds(x)[1]


def atanh_bounds(x):
    a, b = log_bounds((1 + x) / (1 - x))
    return a / 2, b / 2


H_LOW = F(".34657359")
H_HIGH = F(".34657360")
DELTA = F(1, 625)


def kl_upper(r, z):
    return r * high(r / z) + (1 - r) * high((1 - r) / (1 - z))


def profile(q, alpha, r, z, t):
    """Enclose qJ, F', and M from one row of lower endpoints."""
    p_lo, p_hi = q * alpha * H_LOW, q * alpha * H_HIGH
    z_hi = z + F(".000001")
    t_hi = t + F(".000001")
    assert z + p_hi*z*(1-z) < r < z_hi + p_lo*z_hi*(1-z_hi)
    assert t*(3-(1-r)*t) < r < t_hi*(3-(1-r)*t_hi)
    s_hi = (1 - 3*t) / (3 - t)
    s_lo = (1 - 3*t_hi) / (3 - t_hi)
    j_lo = q * (H_LOW + low((1-s_hi**2) / (1-t*t)) / 2)
    j_hi = q * (H_HIGH + high((1-s_lo**2) / (1-t_hi**2)) / 2)
    f_lo = low(1 + p_lo / (1 - p_lo*z))
    f_hi = high(1 + p_hi / (1 - p_hi*z_hi))
    m_hi = (
        q*H_HIGH*r - p_lo*z
        + q*((1-r)*high(1-t*t) + r*high(1-s_lo**2))/2
        - r*low(1+p_lo*(1-z_hi)) - (1-r)*low(1-p_hi*z_hi)
    )
    return j_lo, j_hi, f_lo, f_hi, m_hi


def bracket(q, alpha, left, right, derivative_cap):
    r, z, t = map(F, left)
    r2, z2, t2 = map(F, right)
    j_lo, j_hi, f_lo, f_hi, m_hi = profile(q, alpha, r, z, t)
    j2_lo, j2_hi, f2_lo, f2_hi, _ = profile(q, alpha, r2, z2, t2)
    assert j_lo > f_hi and j2_hi < f2_lo
    assert j2_hi - f_lo < F(derivative_cap)
    if q == F(".86"):
        assert F(".000028") < j_lo - f_hi <= j_hi - f_lo < F(".000029")
        assert F("-.000026") < j2_lo - f2_hi <= j2_hi - f2_lo < F("-.000025")
        assert m_hi < F("-.0002447")
    return m_hi + F(derivative_cap) * (r2 - r)


def crossing():
    r, z, t = map(F, (".84", ".784478", ".2843"))
    s = (1 - 3*t) / (3 - t)
    score = H_LOW*(r - (1+DELTA)*z) + ((1-r)*low(1-t*t) + r*low(1-s*s))/2
    assert score > F(".01083092") > H_HIGH/32
    assert kl_upper(r, z) < F(".009780")

    for row in [
        ("0", ".139", ".91", ".000011", ".004926"),
        (".139", ".202", ".87", ".000065", ".004904"),
        (".202", ".202", ".86", ".000298", ".004937"),
    ]:
        a, b, q, tangent, cost = map(F, row)
        assert low(1-q*atanh_bounds(b)[1]) - q*high(1-b) > tangent
        assert q*(H_LOW/64 + DELTA*atanh_bounds(a)[0]) - DELTA**2/2 > cost

    q = F(".86")
    t, s = F(".202"), F(".142")
    assert q*(DELTA**2 - DELTA*atanh_bounds(t)[0]) < F("-.000279")
    assert (1-3*t)/(3-t) < s
    assert (1+q)*(t-s+s*t) - (1-q) > F(".024")
    maximum = bracket(q, 1 + DELTA,
                      (".914", ".883205", ".307375"),
                      (".915", ".884502", ".307682"), ".00013")
    assert maximum < F("-.0002445")
    assert q*H_LOW/64 - maximum > F(".004901")


def positive_range():
    q, r = F(".95"), F(".92")
    t_lo, t_hi = F(".309216"), F(".309217")
    assert t_lo*(3-(1-r)*t_lo) < r < t_hi*(3-(1-r)*t_hi)
    s_hi = (1-3*t_lo) / (3-t_lo)
    score = H_LOW*(r-F(".89181")) + ((1-r)*low(1-t_hi**2)+r*low(1-s_hi**2))/2
    assert score > F(".005417") > H_HIGH/64
    for a, left, right, cap, cost in [
        ("1", (".849", ".795423", ".287150"), (".851", ".797909", ".287779"),
         ".000928", ".004482"),
        ("1.0014", (".839", ".782974", ".283995"), (".841", ".785435", ".284626"),
         ".000563", ".004853"),
    ]:
        assert bracket(q, F(a), left, right, ".0003") < F(cap)
        assert kl_upper(r, F(".89181")/F(a)) < F(cost)
        assert F(cap) + 2*F(cost) < q*H_LOW/32


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that bounds are checked.")
    assert H_LOW < low(F(2))/2 < high(F(2))/2 < H_HIGH
    crossing()
    positive_range()
    print("Exact crossing and positive-range bounds passed.")
