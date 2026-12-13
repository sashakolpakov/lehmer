# Minimal failing weighted power masks with only twenty-five signed returns

Let $t$ be the positive root of $t^3+t^2=1$. For $k\ge0$ use the seven positions $I=(0,1,2,3,5,7,12)$ and the additional positions
```math
       17+5j\quad (0\le j\lt k),\qquad 16+5k .
```
Of all the subset sums on these $k+8$ powers, exactly one exceeds the cap of one when nonempty subsets have weight $2^{-|S|}$. Its value is $1$ and its weight is $1+2^{-k-5}$. Deleting **any** single position makes every fiber pass. For every $k$ there are exactly 25 signed returns, counting the zero vector, and no signed return has full support. These statements hold also at every root of $X^3+X^2-1$ modulo every sufficiently large prime $p$ whenever the positions fit in the prescribed double-logarithmic width.

Thus an inclusion-minimal weighted failure on actual prime power positions can have unbounded size, a vanishing excess above the cap, and a bounded total number of signed returns. This rules out charging a fixed positive amount of excess or exponentially many signed certificates to the size of every minimal failed mask in a deletion argument. It leaves open a uniform lower bound for the best passing mask.

## Compressing one tail into a single position

We have $1=t+t^5=t^2+t^3$. Iterating the first identity shows that the added tail has sum $t^{16}$. Distinct signed tail words have distinct values. In decreasing order the ratio between consecutive terms is at most $t^4<1/3$. At the largest disagreement the coefficient has magnitude at least one, whereas twice the sum of all later terms is smaller than that term.

The seven-position head has no nonzero signed sum of absolute value smaller than $t^{16}$, as the finite certificate below verifies. Every signed relation therefore uses the tail with all coefficients zero, all equal to $1$, or all equal to $-1$. Indeed in a nonzero tail contribution its absolute value is at most the sum of the whole tail, and equality forces every term to have the same sign. Consequently the signed returns are in bijection with those on the eight positions $`I\cup\{16\}`$, replacing the last sign by a constant sign throughout the tail. The eight-position list has 25 returns, all of proper support.

For binary words a partly used tail can coincide only with the identical tail pattern. Its fiber weight is the corresponding head weight multiplied by the weight of that tail pattern. Empty and full tails can coincide with one another according to the eight-position model, with the weight $2^{-k-1}$ in place of $1/2$ for the full tail. In the head alone the weight at $1$ is exactly one, from the singleton and the pairs $1=t+t^5=t^2+t^3$. In the eight-position model the only excess is $1/32$ at $1$. Substituting the tail for position 16 multiplies that excess by $2^{-k}$. All other fibers continue to pass.

After deleting any tail site there are no coincidences among different residual tail patterns, and the head passes. After deleting a head site the restricted eight-position model already passes, so substituting the tail also preserves the cap. The checks below include the empty word at zero. The real powers are all positive, so its removal has no effect at any nonzero target.

## Finite certificate

The code uses coordinates in the integral basis $1,t,t^2$ of the order $\mathbb Z[t]$. The cubic is irreducible by the rational-root test. Unit-coordinate interval arithmetic suffices to compare the absolute values of the signed head sums with $t^{16}$. The peak weights after each deletion in the compressed model are computed with denominator $2^7$, excluding the empty target.

```python
from fractions import Fraction
from itertools import product

powers = [(1, 0, 0)]
for j in range(16):
    a, b, c = powers[-1]
    powers.append((c, a, b-c))
head = (0, 1, 2, 3, 5, 7, 12)
sites = head + (16,)
zero = (0, 0, 0)
one = powers[0]

def value(indices, digits):
    return tuple(sum(u*powers[j][i] for j, u in zip(indices, digits))
                 for i in range(3))

lo, hi = Fraction(7548776662, 10**10), Fraction(7548776663, 10**10)
assert lo**3 + lo**2 < 1 < hi**3 + hi**2 and 3*hi**4 < 1

def positive(v):
    return sum(min(c*lo**i, c*hi**i) for i, c in enumerate(v)) > 0

def sub(v, w):
    return tuple(a-b for a, b in zip(v, w))

for digits in product((-1, 0, 1), repeat=7):
    v = value(head, digits)
    if v == zero:
        continue
    mag = v if positive(v) else tuple(-a for a in v)
    assert mag == powers[16] or positive(sub(mag, powers[16]))

returns = [s for s in product((-1, 0, 1), repeat=8)
           if value(sites, s) == zero]
assert len(returns) == 25 and all(0 in s for s in returns)

def masses(indices):
    out = {}
    for s in product((0, 1), repeat=len(indices)):
        y = value(indices, s)
        out[y] = out.get(y, 0) + 2**(len(indices)-sum(s))
    return out

assert masses(head)[one] == 128
assert [(v, n) for v, n in masses(sites).items() if n > 256] == [(one, 264)]
peaks = []
for j in sites:
    mass = masses(tuple(i for i in sites if i != j))
    peaks.append(max(n for v, n in mass.items() if v != zero))
assert peaks == [96, 100, 96, 100, 96, 128, 128, 128]
```

## Transfer to prime fields

The two nonreal conjugates of $t$ have modulus $t^{-1/2}$ by the product of the roots, so its Mahler measure is $1/t<2$. Put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Every nonzero native signed-word value of width $a$ has absolute norm at most $a^3(1/t)^{a-1}<p$ for sufficiently large $p$. Reduction at any root of the cubic therefore preserves every signed return and every binary fiber of the mask when $16+5k<a$. If the modular root has order $r$, then $p$ divides the nonzero norm of $t^r-1$, whose absolute value is at most $8(1/t)^r$. Since $1/t<2$, this forces $r\ge\lceil\log_2p\rceil$ for all sufficiently large $p$. There are arbitrarily large primes with such roots. For any finite list of primes take a large positive multiple $m$ of all of them. Every prime divisor of $m^3+m^2-1>1$ lies outside the list. [Prime-field lifting at this width](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)
