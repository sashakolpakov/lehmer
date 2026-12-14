# Counting binary words that share roots with a polynomial

Let $S(T)=\sum_{k=0}^{N-1}\varepsilon_k T^k$, with independent fair binary digits. Fix a polynomial $C(T)\in\mathbb Q[T]$. The following bound controls the chance that $S-C$ shares many roots with a test polynomial. The shared roots can depend on the word, and their multiplicities count. The degree and coefficients of the test can vary with $N$.

Take coprime nonzero rational polynomials $A,B$ with $B/A\ne\pm X^h$ for every integer $h$, and put $F(X,Y)=YA(X)-B(X)$. Choose integers $m,n$ with $n>0$ and $\gcd(m,n)=1$. Let $H(T)$ be $F(T^m,T^n)$ with its initial Laurent monomial removed. Assume $H$ is nonzero of degree $D_0\ge1$. For the exponent pairs $(i,j)$ of the nonzero terms of $F$, let $w$ be the range of $i$ and $D$ the range of $mi+nj$ (maximum minus minimum). Thus $D_0\le D$, including when projected terms cancel. Choose $1\le u\le n$ and $L\ge1$ with $nL\le N$, all integers. Put

```math
 b=(u-1)D/n+w\left(L-1+\max_{0\le i\lt u}\{mi/n\}\right),
```

where braces denote fractional part. For every integer $1\le e\le D_0$, the following bounds hold.

For each prescribed monic divisor $U\mid H$ of degree at least $e$, if $b<e$ then $\Pr(U\mid S-C)\le 2^{-uL/3}$.

If $b< e^2/D_0$, then

```math
  \Pr\!\left(\deg\gcd(H,S-C)\ge e\right)
       \le \frac{e-b}{e^2/D_0-b}\,2^{-uL/3}.                    \tag{1}
```

If $b<2e-D_0$, the prefactor can be replaced by one.

If $b<e$, the same probability is at most $\tau(H)2^{-uL/3}$, where $\tau(H)$ counts monic divisors over $\mathbb Q$. Any of these bounds can be truncated at one. We use $\gcd(H,0)$ equal to the monic associate of $H$.

## A strip of the original word

Use the $uL$ sites $(i,j-\lfloor mi/n\rfloor)$ with $0\le i<u$ and $0\le j<L$. They give distinct ordinary positions $(mi\bmod n)+nj$ inside $[0,nL)$ because $m$ is invertible modulo $n$. Hold all outside bits fixed. A difference of two words in this slice is the evaluation at $(T^m,T^n)$ of a Laurent polynomial $V(X,Y)$ supported on these sites.

Write $P,Q$ for the Newton polygons (convex hulls of exponent sites) of $F,V$ when $V\ne0$. The polygon $Q$ lies in a parallelogram with sides $(u-1)(1,-m/n)$ and $`(0,L-1+\max_{i<u}\{mi/n\})`$, with $0\le i<u$ in the maximum. The normalized mixed area of $P$ with a segment $[0,v]$ is the range of $\det(v,z)$ for $z\in P$, by the area formula for adding a segment. Monotonicity and additivity under Minkowski sum therefore give mixed area at most $b$ for $P,Q$.

The map of complex Laurent rings taking $(X,Y)$ to $(T^m,T^n)$ is onto by Bézout's identity. If a degree-$`a`$ divisor of $H$ divides $V(T^m,T^n)$, the intersection algebra of $F,V$ maps onto the quotient of $\mathbb C[T^{\pm1}]$ by that divisor, of dimension $a$. This includes repeated roots since $H(0)\ne0$. The rational graph $F$ is absolutely irreducible in the Laurent ring by coprimality. Unless $F\mid V$, its torus intersection with $V$ has length at most $b$ by Bernstein's upper bound, including multiplicities. Consequently whenever the common degree exceeds $b$, the words have the same value on the rational graph. [Bernstein's bound for isolated torus roots, Theorem 1.1](https://www3.ams.stonybrook.edu/~coutsias/papers/FLEX/BKKroot.pdf#page=2)

Among fair bits on any set of $k$ distinct sites, each value of the formal sum of $X^i(B/A)^j$ in $\mathbb Q(X)$ has probability at most $2^{-k/3}$. This holds uniformly in the rational function and the mask. In the prescribed-divisor test all successful words in a slice thus belong to a single formal class, proving the first bound. The union bound over rational divisors proves the third. [One-third theorem on arbitrary masks](../2026-12-13/binary-subset-sums-on-every-rational-graph-over-the-integers.md#an-explicit-bound-of-one-third-of-a-bit-per-site)

## Allowing a different divisor for each word

Within one slice, choose one successful word $S_i$ from each of its $t$ different formal classes. Give every complex root of $H$ as many labeled slots as its multiplicity. A multiplicity $v$ at a root occupies its first $v$ slots. From the slots for $\gcd(H,S_i-C)$ retain any $e$. Two lists intersect in at most $b$ slots. Indeed every shared slot is counted in the degree common to $H$ and $S_i-S_j$, so more than $b$ would force equal formal classes. If $t>0$, and $k_z$ counts the lists using slot $z$, then

```math
 t^2e^2/D_0\le\sum_z k_z^2\le te+t(t-1)b.
```

This gives the prefactor in (1), uniformly in the outside bits. When $2e-D_0>b$, two lists cannot coexist. Multiplying the list bound by the largest probability of one formal class proves (1).

## Consequences in a prime cyclic group

Fix any prime $p$, multiplier $x\ne0\bmod p$, and endpoint $y$. For every binary word in the fiber $S(x)=y$, compare it with a fixed anchor $C$ (for example a word in that same fiber). Suppose a fraction $\rho>0$ of a **largest** fiber passes at least one of a specified collection of tests $\deg\gcd(H_j,S-C)\ge e_j$. The collection and anchor may depend on $p,x,y$. If $U_j$ is any of the preceding probability upper bounds for test $j$, then the number $Y_N$ of different subset sums satisfies

```math
                            Y_N\ge\rho/\sum_j U_j.                    \tag{2}
```

Indeed the largest fiber has at least $2^N/Y_N$ words and the full cube has at most $2^N\sum_j U_j$ successful words. The same proof allows a different fixed anchor for each test. The gcds in this test are computed on the ordinary integer difference polynomial over $\mathbb Q$.

For example, fix $0<\delta\le1$ and use tests with $e\ge\delta D$, $nL\ge N/2$ and $wL\le\delta^2 D/4$. Take $u=\lceil\delta^2 n/4\rceil$. Then $b<\delta^2 D/2\le e^2/(2D_0)$. Each test has probability at most $(2/\delta)2^{-\delta^2 N/24}$. For $K$ such tests, even if each successful collision uses a different test and a different divisor, (2) gives

```math
                         Y_N\ge \frac{\rho\delta}{2K}\,2^{\delta^2 N/24}.       \tag{3}
```

The dependence on $\delta$ improves to linear for all tests of degree $D_0=O(N)$, even when their coefficients are unrestricted. An irreducible rational factor of $H$ can divide $S-C$ for two distinct binary words only if it divides their signed difference. After removal of an initial monomial and change of sign, that difference is a monic integer polynomial with unit constant term whose roots have modulus at most two, by comparison with a geometric series outside radius two. Thus every such shared factor is a monic integer polynomial with constant term $\pm1$ and roots of modulus at most two. The other irreducible factors together account for at most $D_0$ exceptional words, since each divides $S-C$ for at most one word.

There are $\exp(O(k^2))$ possible shared irreducibles in degrees up to $k$, by the elementary symmetric coefficient bounds $|a_i|\le 3^k$. Their multiplicities in a divisor have at most $(1+D_0)^{\exp(O(k^2))}$ possibilities. For degrees above $k$, the sum of multiplicities in $H$ is at most $D_0/k$, giving at most $2^{D_0/k}$ further choices. Take $k$ of order $\sqrt{\ln(2+D_0)}$ with a sufficiently small absolute coefficient. The prescribed-divisor bound then gives, for $b<e$,

```math
 \Pr\!\left(\deg\gcd(H,S-C)\ge e\right)
 \le D_0\,2^{-N}
       + \exp\!\left(O\!\left(\frac{D_0}{\sqrt{\ln(2+D_0)}}\right)\right)2^{-uL/3}.
```

If $e\ge\delta D$, $wL\le\delta D/2$ and $nL\ge N/2$, take $u=\lceil\delta n/2\rceil$. Then $b<e$ and the passing probability is at most $2^{-\delta N/12+o(N)}$, uniformly for $D_0\le C_0N$ with $C_0$ fixed. Consequently a collection of $e^{o(N)}$ such tests capturing an $e^{-o(N)}$ share of a largest fiber gives

```math
                             Y_N\ge 2^{\delta N/12-o(N)}.              \tag{4}
```

When $nL=(1-o(1))N$ and $wL=o(D)$, one can take $u=\max(0,\lceil n(e-wL)/D\rceil)$. The passing probability improves to $2^{-\delta N/3+o(N)}$ for bounded $D_0/N$. The fixed proportional losses in (4) allow the strip to occupy just half of the interval and its vertical side to consume half of the common degree.

Conversely, along any sequence with $Y_N=e^{o(N)}$, the fraction of a largest fiber passing any of those tests is at most $2^{-\delta N/12+o(N)}$. Establishing coverage for the high-order multipliers in general, or proving positive growth for fibers that escape these tests, is open.

### Tests with more than two rows

The estimate with subexponential divisor cost also covers reducible equations with any fixed number of rows. Let $F$ now be a primitive integral Laurent polynomial of vertical width $r\ge1$, with every rational irreducible factor having two-dimensional Newton polygon. Use the same $H,D,D_0,w,b$ and require $H\ne0$. There are at most $r$ distinct rational irreducible factors $G$ since their positive vertical widths add under multiplication. Each primitive factor has logarithmic Mahler measure at least $h_r=(\ln2)/(r(8r+1))$ by the partial-degree theorem. On any $k$ distinct sites its largest formal atom is at most $\exp(-k I(h_r))$, where for $t=\sqrt{1-e^{-2h}}$,
```math
                    I(h)=\tfrac12[(1+t)\ln(1+t)+(1-t)\ln(1-t)].
```
[Partial-degree lower bound](../../research/lehmer-mahler-measure/short-periods-for-polynomials-in-residue-strips.md#an-elementary-arithmetic-certificate-for-the-torus-measure) · [Formal atom bound](../2026-12-13/what-one-large-binary-fiber-forces-on-the-common-factors-of-its-returns.md#a-peak-bound-that-survives-arbitrary-gaps)

For a prescribed divisor of degree $e>b$, fix the outside bits and one passing word in the slice, if any. The difference with every other passing word must share a complex component with $F$ by the same intersection-algebra argument. Since the difference has rational coefficients, it is divisible by the full rational irreducible factor containing that component. Indeed its geometric factors form one Galois orbit, up to scalars, for a rational irreducible polynomial in characteristic zero. Consequently the passing words agree with the fixed word modulo **at least one** of at most $r$ factors, giving conditional probability at most $r\exp(-uL I(h_r))$. The word used as reference is included in this union. Apply the preceding rational-divisor count as before. For fixed $r$ and $\delta$, under the width and degree assumptions of (4) the passing probability is at most $\exp(-\delta I(h_r)N/4+o(N))$. This allows the coefficients, horizontal widths, factors and coprime directions to vary. Factors of zero area would require a separate bound on their formal atom.

### Adaptive choices from partial subset sums

The number of available tests can be arbitrarily large when the choice for one word carries little information. Take a proportion $\rho$ of a largest fiber. Draw $S$ uniformly on this part and choose any passing test $J$, using a random choice if desired. The test includes its anchor. Let $U_j$ be an upper bound for the passing probability of test $j$ on the full fair cube. In bits one has

```math
 \log_2 Y_N\ \ge\ \log_2\rho+
             \mathbb E\!\left[\log_2(1/U_J)\right]-I(S;J).
```

Here $I(S;J)=H(S)-H(S\mid J)$ is mutual information for Shannon entropy in bits. Indeed the conditional law given $J=j$ is supported on at most $2^N U_j$ words, whereas $H(S)\ge N+\log_2\rho-\log_2Y_N$. In particular an average description of the selected test using $o(N)$ bits suffices when the individual probability bounds are exponential.

There is a version involving only ordinary subset counts. Suppose a function fixed at this input chooses a passing test from $k$ partial subset sums of the word modulo $p$ on that same proportion $\rho$ of a largest fiber. Each partial sum must use a subset of the original positions with bit one. Each reading therefore takes at most $Y_N$ values, so the procedure can choose at most $Y_N^k$ tests. If all tests it chooses have full-cube passing probability at most $2^{-\eta N}$, then

```math
                       Y_N^{\,k+1}\ge \rho\,2^{\eta N}.
```

The positions read may be chosen adaptively, provided the output test (including any choice of anchor) is determined by the $k$ reported sums. With fixed $k$ and $\rho=2^{-o(N)}$, a uniform $\eta>0$ gives a uniform positive exponent. Constructing such a rule for general high-order multipliers is also open.

The same counting argument tolerates a prescribed number of digit errors. For a test with passing probability $2^{-\eta N}$, at most $2^{-\eta N}\sum_{i=0}^t\binom Ni$ of the cube is within $t$ bit flips of any passing word, by counting Hamming balls. Thus (2) or the adaptive inequality applies with this larger bound if the test returns only an approximate match. For $t\le\epsilon N$ and $0<\epsilon<1/2$ the exponent loss in bits per site is at most $-\epsilon\log_2\epsilon-(1-\epsilon)\log_2(1-\epsilon)$.

### Computing the gcd in the original prime field

Suppose $C$ is a binary word, $N\ge2$, and $H$ is normalized to a primitive integer polynomial. For the coefficient Euclidean norm $`\|H\|_2`$, assume

```math
                         p>\|H\|_2^{N-1} N^{D_0/2}.
```

Under this condition the gcd degree used in the test can be computed over $\mathbb F_p$ for **every** binary word and every choice of binary anchor simultaneously. Indeed the two degrees survive reduction when $S-C\ne0$. Each minor of the Sylvester matrix of $H,S-C$ has absolute value at most the displayed right-hand side by Hadamard, since it uses at most $N-1$ rows from $H$ and at most $D_0$ rows of norm at most $\sqrt N$ from the signed difference. A largest nonzero minor survives modulo $p$, so the rank and hence the gcd degree agree in both characteristics. The zero difference obeys the claim directly. For the width $N=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ this height restriction holds for all sufficiently large $N$ whenever $D_0=O(N)$ and $`\ln\|H\|_2`$ is bounded by a fixed power of $N$.

## At one algebraic number

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with $F(\alpha^m,\alpha^n)=0$. Its minimal polynomial divides $H$. For a full ordinary block of length $nL$, put

```math
 u=\max\left(0,\left\lceil n(d-wL)/D\right\rceil\right),\qquad \gamma=(\ln2)/3 .
```

We have $u\le n$ since $d\le D$. If $u>0$ the strip bound gives $b<d$, and every fiber at $\alpha$ has probability at most $\exp(-\gamma uL)$. In particular, if $Y_N(\alpha)$ counts the ordinary binary sums at $\alpha$, for every $N,L\ge1$,

```math
 \frac{\ln Y_N(\alpha)}N
 \ \ge\ \gamma\frac{d-wL}{D} -\frac{d\ln(10nL)}{nL}.                          \tag{5}
```

Here the block length $nL$ can exceed $N$. At a join with right block length $nL$, an endpoint has at most $(10nL)^d$ pairs of left and right **values**. Iterating the join and taking the ordinary exponential growth rate proves (5), because subadditivity puts every finite normalized log count above this rate. [Carry count at a join and the limiting argument](which-plane-subset-sums-survive-at-an-individual-power.md#passing-from-one-rectangle-to-every-ordinary-width)

For example, if $D\le2d$ and $\ln Y_N(\alpha)/N\le\gamma/8$, take $L=\lceil(16D/(\gamma n))\ln(20nD/\gamma)\rceil$ when $D\ge n$. Write $Z=20nD/\gamma$. Then $10nL\le 10n+(160D/\gamma)\ln Z\le Z^3$, and the last term in (5) is at most $3\gamma d/(16D)$. Rearranging gives $wL\ge 9d/16$. This is a lower bound on the horizontal span of **every** rational graph through the two powers under these degree hypotheses. Conversely, if $Dw\ln(2nD)=o(nd)$ and $d/D$ stays positive, choose an integer $L$ with $wL=o(d)$ and $D\ln(10nL)=o(nL)$ along any such growing sequence with $d/w\to\infty$. For instance take $L=\lceil\sqrt{dD\ln(2nD)/(wn)}\rceil$ when $w>0$. Equation (5) then gives $\ln Y_N(\alpha)/N\ge(\gamma-o(1))d/D$ simultaneously for every $N$. These bounds permit both coprime powers to vary.

## An exact count at a prime

Take $F=1+X+Y$, $(m,n)=(2,7)$ and $L=2$. Here $H=T^7+T^2+1=(T^2+T+1)P$, where $P=T^5-T^4+T^2-T+1$. Modulo two the quintic has neither a linear factor nor the irreducible quadratic factor, so it is irreducible over $\mathbb Q$. With $u=4$ the mixed area bound is $3+1+6/7<5$. All 164 formal values on those eight sites remain distinct modulo $P$. On all fourteen sites 6,528 formal values give 3,118 values modulo $P$, with at most nine formal values per native value. At $x=110$ and the prime $p=P(110)=15958701991$ the ordinary word has exactly the same partition. On this full binary cube with $C=0$, the counts for gcd degrees $0,2,5,7$ are respectively $15248,1097,10,29$. Both proper divisors actually occur. The largest prime fiber has 53 binary words.

The following calculation enumerates the pairs of integer remainders and separately checks the native counts modulo the prime. A common factor $Y$ clears the negative powers in the formal strip and preserves every equality.

~~~python
from collections import Counter, defaultdict
from math import comb, isqrt

def add(v, w):
    return tuple(a + b for a, b in zip(v, w))

def powers(coeffs, length):
    v = (1,) + (0,) * (len(coeffs) - 1)
    result = []
    for _ in range(length):
        result.append(v)
        v = tuple(a - v[-1] * b for a, b in zip((0,) + v[:-1], coeffs))
    return result

fifth = powers((1, -1, 1, 0, -1), 14)
third_roots = powers((1, 1), 14)
p, x = 15958701991, 110
assert all(p % k for k in range(2, isqrt(p) + 1))

def check(columns):
    words = [((0,) * 10, (0,) * 5, (0,) * 2, 0)]
    for i in range(columns):
        for j in range(2):
            t = j - (2*i)//7 + 1
            exponent = (2*i) % 7 + 7*j
            f = tuple((-1)**t * comb(t, k-i) if 0 <= k-i <= t else 0
                      for k in range(10))
            words += [(add(a, f), add(b, fifth[exponent]),
                       add(c, third_roots[exponent]), (r + pow(x, exponent, p)) % p)
                      for a, b, c, r in words]
    fibers = defaultdict(set)
    for a, b, c, r in words:
        fibers[b].add(a)
    assert len({(b, r) for a,b,c,r in words}) == len(fibers)
    residues = Counter(r for a,b,c,r in words)
    assert len(residues) == len(fibers)
    degrees = Counter(5*(not any(b)) + 2*(not any(c)) for a,b,c,r in words)
    return len({a for a,b,c,r in words}), len(fibers), max(map(len, fibers.values())), max(residues.values()), dict(degrees)

assert check(4)[:3] == (164, 164, 1)
assert check(7) == (6528, 3118, 9, 53, {0:15248, 2:1097, 5:10, 7:29})
~~~
