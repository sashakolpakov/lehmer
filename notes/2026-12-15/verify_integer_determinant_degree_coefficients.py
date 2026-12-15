"""Enumerate the complete degree-8, 10 and 12 integer determinant coefficients.

Run with Python 3 and PARI/GP's `gp` executable on PATH. All tests are exact.
The contribution of P is floor((2 Delta_(d^2-1) / Delta_(d^2))^d).
"""

from collections import Counter
from math import isqrt
from subprocess import run


def trace_candidates(degree):
    """Generate a superset of the reciprocal inputs with positive weight."""
    # Positive weight implies R <= 2 and M(P) <= sqrt(2). Each inverse
    # pair contributes at most 2 cosh(j t) to |s_j|, t its outer log radius.
    # The sum of these t is log M(P). Since cosh(a)+cosh(b) <= 1+cosh(a+b)
    # for a,b >= 0, |s_j| <= d-2+2^(j/2)+2^(-j/2). The square of the last
    # two terms' sum is 2^j+2+2^(-j), so its integer floor is the bound below.
    bounds = [0] + [degree - 2 + isqrt((1 << j) + 2) for j in range(1, 81)]
    candidates = []
    prefix_count = 0

    def extend(coefficients, traces):
        nonlocal prefix_count
        k = len(coefficients)
        if k <= degree // 2:
            previous = sum(coefficients[j] * traces[k - j] for j in range(1, k))
            low = -bounds[k]
            first = low + (-previous - low) % k
            for value in range(first, bounds[k] + 1, k):
                coefficient = -(value + previous) // k
                extend(coefficients + [coefficient], traces + [value])
            return

        prefix_count += 1
        poly = coefficients + coefficients[-2::-1]  # descending order
        for k in range(degree // 2 + 1, len(bounds)):
            value = -sum(poly[j] * traces[k - j] for j in range(1, min(k, degree + 1)))
            if k <= degree:
                value -= k * poly[k]
            if abs(value) > bounds[k]:
                return
            traces.append(value)
        if max(map(abs, poly)) <= 2 ** (degree + 1):
            candidates.append(poly)

    extend([1], [0])
    return prefix_count, candidates


def possible_torsion_orders(degree):
    # Galois acts on at most d(d-1) ordered pairs of distinct roots. A
    # quotient of order m has degree phi(m), and m <= 2 phi(m)^2 by the
    # prime-power formula. The sieve returns every possible m other than 1.
    bound = degree * (degree - 1)
    limit = 2 * bound**2
    phi = list(range(limit + 1))
    for prime in range(2, limit + 1):
        if phi[prime] == prime:
            for multiple in range(prime, limit + 1, prime):
                phi[multiple] -= phi[multiple] // prime
    return [m for m in range(2, limit + 1) if phi[m] <= bound]


PARI = r"""
gram_determinants(P) = {
  my(d = poldegree(P), G = matrix(d,d), c = vector(d,i,i==1)~, previous);
  \\ c holds the power-basis coordinates of successive powers of X mod P.
  \\ Complementary minors give Delta_k = det(sum_{j<k+d} c_j c_j^T).
  for (j=1,d^2+d-1,
    G += c*c~;
    c = vector(d,i,if(i==1,0,c[i-1]) - c[d]*polcoef(P,i-1))~;
  );
  previous = matdet(G);
  [previous, matdet(G+c*c~)]
};

direct_determinants(A) = {
  my(d = #A-1, k = d^2, ac, T);
  ac = vector(d+1,i,sum(j=1,d+2-i,A[j]*A[j+i-1]));
  T = matrix(k,k,i,j,if(abs(i-j)>d,0,ac[abs(i-j)+1]));
  [matdet(T[1..k-1,1..k-1]), matdet(T)]
};

stable_by_resultant(P) = {
  my(d = poldegree(P), quotients, division, factors);
  \\ At each root a of P, P(a*y) vanishes precisely at the quotients b/a.
  quotients = polresultant(P,subst(P,x,x*y),x);
  division = divrem(quotients,(y-1)^d);
  if (division[2]!=0 || subst(division[1],y,1)==0, error("diagonal multiplicity"));
  factors = factor(division[1])[,1];
  for (j=1,#factors, if(poliscyclo(factors[j]), return(0)));
  1
};

stable_by_powers(P, orders) = {
  my(d = poldegree(P), p = 1000003, reduced, root = Mod(x,P));
  reduced = Mod(Mod(1,p)*x,Mod(1,p)*P);
  for (j=1,#orders,
    \\ Full degree mod p certifies linear independence in the rational
    \\ power basis. On an inconclusive reduction, use the exact Q-algebra.
    if (poldegree(minpoly(reduced^orders[j])) < d,
      if (poldegree(minpoly(root^orders[j])) < d, return(0));
    );
  );
  1
};

process_poly(A, orders) = {
  my(P=Pol(A), d=#A-1, determinants, weight, checked, stable);
  if (!polisirreducible(P), return([0,0,0,0,0]));
  if (poliscyclo(P), return([1,0,0,0,0]));
  determinants = gram_determinants(P);
  if (determinants[1]<=0 || determinants[2]<=determinants[1], error("invalid Gram ratio"));
  weight = floor((2*determinants[1]/determinants[2])^d);
  checked = (d==8 || weight>0);
  if (checked && direct_determinants(A)!=determinants, error("direct Gram mismatch"));
  if (!weight, return([1,1,0,0,checked]));
  stable = stable_by_resultant(P);
  if (stable!=stable_by_powers(P,orders), error("torsion tests disagree"));
  [1,1,weight,stable,checked]
};
"""


def audit_degree(degree):
    prefix_count, candidates = trace_candidates(degree)
    commands = [PARI, f"orders={possible_torsion_orders(degree)};"]
    # Exercise both outcomes of each torsion test, including an irreducible
    # quartic with a nontrivial root pair a,-a, before auditing the census.
    for poly, expected in (("x^4-4*x^2+1", 0), ("x^2-3*x+1", 1)):
        commands.append(
            f'if(stable_by_resultant({poly})!={expected} || '
            f'stable_by_powers({poly},orders)!={expected},error("torsion control"));'
        )
    # GP prints each vector with brackets and commas. Do not evaluate output.
    commands.extend(f"print(process_poly({a},orders));" for a in candidates)
    result = run(["gp", "-fq"], input="\n".join(commands) + "\n", capture_output=True, text=True)
    if result.returncode or result.stderr.strip():
        raise RuntimeError(f"PARI/GP failed: {result.stderr.strip()}")
    lines = result.stdout.splitlines()
    if len(lines) != len(candidates):
        raise ArithmeticError("missing exact results from PARI/GP")
    counts = Counter()
    weights = Counter()
    for line in lines:
        if not (line.startswith("[") and line.endswith("]")):
            raise ArithmeticError(f"unexpected output: {line}")
        irreducible, noncyclotomic, weight, stable, direct = map(int, line[1:-1].split(","))
        counts["irreducible"] += irreducible
        counts["noncyclotomic"] += noncyclotomic
        counts["positive"] += weight > 0
        counts["direct"] += direct
        if stable:
            weights[weight] += 1
    stages = (prefix_count, len(candidates), counts["irreducible"], counts["noncyclotomic"],
              counts["positive"], counts["direct"])
    return stages, dict(sorted(weights.items()))


if __name__ == "__main__":
    expected = {
        8: ((4793, 265, 51, 46, 6, 46), {1: 4, 2: 2}),
        10: ((57047, 1143, 254, 252, 24, 24), {1: 8, 2: 4, 4: 4, 5: 2, 7: 2, 9: 2, 19: 2}),
        12: ((782037, 5757, 1565, 1559, 26, 26), {1: 2, 2: 6, 3: 8, 6: 2, 7: 2, 10: 4, 15: 2}),
    }
    for degree, reference in expected.items():
        stages, histogram = audit_degree(degree)
        if (stages, histogram) != reference:
            raise ArithmeticError(f"degree {degree}: {stages}, {histogram}")
        value = sum(weight * multiplicity for weight, multiplicity in histogram.items())
        print(f"A_{degree} = {value}   contributing weights {histogram}", flush=True)
