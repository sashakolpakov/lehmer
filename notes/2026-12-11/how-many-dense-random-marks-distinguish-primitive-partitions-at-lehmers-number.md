# How many dense random marks distinguish primitive partitions at Lehmer's number?

Fix Lehmer's Salem number $`\lambda`$. Each occupied site of a signed word has value $`v_i=\epsilon_i\lambda^i`$. A mark colors each site independently red or blue with probability one half each. For every part of a primitive zero partition, record the sum of its red sites. Its blue reading is the negative of its red reading. One can retain the unordered list of readings at each mark separately, or retain the vector of readings for each part and permute the parts only once.

For any **fixed** number of independent marks, with probability tending to one some fixed words of width $`n`$ have $`\exp(cn)`$ complete primitive partitions with identical readings even when the vectors stay attached to the individual parts. All parts have at most seven sites. On a subword selected after seeing the marks, the common list of red readings can also be required to be $`M`$-dissociated at each mark, for any fixed $`M`$. This means that no nonzero integer coefficient vector with entries in $`[-M,M]`$ sums to zero. The multiplicity is exponential in the original width, with a constant depending on the number of marks and $`M`$. The example is at a fixed Mahler measure. [Colored readings in the original finite-group formulation](independent-colored-sums-inside-primitive-partitions-of-an-ordinary-prime-power-list.md)

## An exact twelve-site switch

The word has positive sites $`1,3,22,23`$ and negative sites $`6,7,8,9,12,16,17,21`$. The following two rows each give a complete primitive partition.

| Partition | First part | Second part |
| --- | --- | --- |
| First | $`A=\{3,6,9,21,22\}`$ | $`B=\{1,7,8,12,16,17,23\}`$ |
| Second | $`C=\{3,8,9,16,17,22\}`$ | $`D=\{1,6,7,12,21,23\}`$ |

Write $`z_E`$ for the red reading on $`E`$. The event $`z_A=z_C`$ also gives $`z_B=z_D`$, since the full red reading is fixed. It occurs precisely when the five sites of $`A\mathbin{\triangle}C`$ all receive the same color. The corresponding reversed alignment $`z_A=z_D`$ occurs precisely when the seven sites of $`A\mathbin{\triangle}D`$ all receive the same color. These two sets of sites are disjoint. Thus the probabilities of agreement in fixed order and in arbitrary order are respectively

```math
  \frac1{16},\qquad \frac1{16}+\frac1{64}-\frac1{16\cdot64}
  =\frac{79}{1024}.
```

Of the $`4096`$ equally likely red masks, $`208`$ with fixed alignment and $`248`$ with either alignment also have $`z_A,z_B`$ linearly independent over $`\mathbb Q`$. The following standalone certificate reduces all powers in the integral power basis of $`P(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$. It checks primitivity, the color conditions and both independence counts.

```python
from itertools import combinations

lower = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)
power = (1,) + (0,) * 9
columns = []
positive = {1, 3, 22, 23}
for index in range(24):
    sign = 1 if index in positive else -1
    columns.append(tuple(sign * value for value in power))
    shifted = (0,) + power[:-1]
    power = tuple(x - c * power[-1] for x, c in zip(shifted, lower))

A, B = {3, 6, 9, 21, 22}, {1, 7, 8, 12, 16, 17, 23}
C, D = {3, 8, 9, 16, 17, 22}, {1, 6, 7, 12, 21, 23}
assert A.isdisjoint(B) and C.isdisjoint(D) and A | B == C | D

def subsets(sites):
    for size in range(len(sites) + 1):
        yield from map(set, combinations(sorted(sites), size))

def reading(sites):
    return tuple(sum(columns[i][j] for i in sites) for j in range(10))

for part in (A, B, C, D):
    assert [s for s in subsets(part) if not any(reading(s))] == [set(), part]

fixed = unordered = fixed_independent = unordered_independent = 0
for red in subsets(A | B):
    u, v, w, z = [reading(part & red) for part in (A, B, C, D)]
    assert (u == w) == (len(red & (A ^ C)) in (0, 5))
    assert (u == z) == (len(red & (A ^ D)) in (0, 7))
    matches = (u == w and v == z)
    either = matches or (u == z and v == w)
    rank_two = any(u[i]*v[j] != u[j]*v[i] for i, j in combinations(range(10), 2))
    fixed += matches
    unordered += either
    fixed_independent += matches and rank_two
    unordered_independent += either and rank_two
assert (fixed, unordered, fixed_independent, unordered_independent) == (256, 316, 208, 248)
```

At the ordinary prime width $`n=24`$, the same switch is already present at the primitive root $`y=7164205`$ modulo $`p=16777337`$. In place of rational independence, the same $`208`$ and $`248`$ masks give $`2`$-dissociated red pairs in the prime field. The following continuation certifies the order and the exact finite-field counts. The displayed order is $`p-1`$, which also proves primality.

```python
p, y = 16777337, 7164205
assert p.bit_length() - 1 == 24
assert p - 1 == 2**3 * 67 * 113 * 277 and pow(y, p-1, p) == 1
assert all(pow(y, (p-1)//q, p) != 1 for q in (2, 67, 113, 277))
assert (pow(y, 10, p) + sum(c*pow(y, i, p) for i, c in enumerate(lower))) % p == 0

def prime_reading(sites):
    return sum((1 if i in positive else -1)*pow(y, i, p) for i in sites) % p

for part in (A, B, C, D):
    assert [s for s in subsets(part) if prime_reading(s) == 0] == [set(), part]

fixed = unordered = fixed_dissociated = unordered_dissociated = 0
for red in subsets(A | B):
    u, v, w, z = [prime_reading(part & red) for part in (A, B, C, D)]
    matches = (u, v) == (w, z)
    either = matches or (u, v) == (z, w)
    good = all((a*u+b*v) % p for a in range(-2, 3) for b in range(-2, 3) if a or b)
    fixed += matches
    unordered += either
    fixed_dissociated += matches and good
    unordered_dissociated += either and good
assert (fixed, unordered, fixed_dissociated, unordered_dissociated) == (256, 316, 208, 248)
```

## Repeating the switch at the original prime width

Place translations of this word at $`jL`$ on disjoint tiles, for fixed $`L\ge24`$. There are $`b=n/L+O(1)`$ full tiles in width $`n`$. Under $`t`$ independent fair marks the number of tiles that agree in the fixed alignment at every mark is binomial with parameters $`b,16^{-t}`$. On each successful tile choose either partition; on every other tile choose the first partition. These choices produce distinct complete primitive partitions of the same fixed word, with identical part vectors at all marks. If $`b16^{-t}\to\infty`$, with probability tending to one the fiber has at least $`2^{b16^{-t}/2}`$ elements, by the ordinary binomial tail bound. For separate unordered readings the parameter improves to $`(79/1024)^t`$.

At fixed $`t`$ this is exponential in $`n`$. For growing $`t`$, at least one of the fixed-alignment switches survives with high probability when $`\ln n-t\ln16\to+\infty`$. When this difference tends to $`-\infty`$, the probability that any of these same fixed-alignment switches survives tends to zero. For local switches allowing independent alignments at different marks the exact denominator in the threshold is $`\ln(1024/79)`$. The upper threshold here counts just the nominated individual switches, and other collisions could still occur.

For dissociation, fix $`M\ge1`$ and restrict a successful tile to the $`208`$ fixed-alignment independent masks at **every** mark. The set of nonzero real values $`a z_A+b z_B`$ from these masks and integers $`|a|,|b|\le M`$ with $`(a,b)\ne(0,0)`$ is finite. Let $`d>0`$ and $`D`$ be its minimum and maximum absolute values. Choose $`L\ge24`$ so that $`D/(\lambda^L-1)<d`$. In a proposed relation across tiles, the highest contributing tile $`j`$ has magnitude at least $`d\lambda^{jL}`$. All lower tiles have combined magnitude smaller than this by geometric summation. Therefore the entire common list is $`M`$-dissociated within each mark separately. With $`t`$ fixed there are, with high probability, at least $`b(208/4096)^t/2`$ successful tiles. Take their union as the subword. Every switch is then free and all the marks themselves retain their originally sampled colors. This does not assert joint dissociation across different marks.

The conclusions transfer to every sufficiently large prime $`p`$ admitting a degree-one reduction $`y`$ of this fixed Salem number at $`n=\lfloor\log_2 p\rfloor`$. After translating within this window, a nonzero candidate relation with coefficients bounded by $`M`$ has nonzero integral norm of magnitude at most $`(2Mn)^{10}\lambda^{n-1}<p`$ eventually for fixed $`M`$. This preserves the distinction of the readings, primitivity, and the stated dissociation. There are positive-density dyadic sets of primes with such a reduction of order greater than $`\sqrt p`$ at Lehmer's number. [Native-to-prime transfer and order estimate](../2026-12-09/how-many-primitive-factorizations-one-signed-power-word-can-have.md)

## Logarithmically many fair marks recover every partition at a fixed arity cap

The upper bound holds directly on ordinary prime power lists at $`n=\lfloor\log_2p\rfloor`$ for all sufficiently large $`p`$ and every multiplier of order at least $`2n`$. Fix a part-size cap $`s\ge3`$. Join two sites in a graph if some primitive signed zero of size at most $`s+2`$ contains both, allowing all choices of signs. Its maximum degree $`\Delta`$ is bounded in terms of $`s`$ alone. Indeed there are $`O_s(n)`$ primitive signed zeros of those sizes among the first $`2n`$ powers by the sparse-relation count. Each distinct template which fits in the original width, normalized by translating its minimum exponent to zero, has at least $`n`$ translates there. Thus there are $`O_s(1)`$ such templates, and a given site belongs to at most $`s+2`$ of their translates per template. The same bounded-degree assertion holds at a fixed Salem source by the primitive exponent-gap bound. [Sparse-relation count at arbitrary relative phases, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases) · [Native exponent-gap bound](a-common-interval-for-nondegenerate-representations-by-signed-powers.md#splitting-at-a-gap)

Write $`N[i]`$ for the site $`i`$ and its neighbors. Suppose each edge $`i,j`$ has a mark with only $`i,j`$ red on $`N[i]\cup N[j]`$. Fix any permitted true partition. A false primitive candidate $`B'`$ cannot be contained in one true part, by primitivity. Choose $`i,j\in B'`$ belonging to different true parts. They form an edge and their sum $`v_i+v_j`$ is nonzero. Indeed a multiplier of order at least $`2n`$ has no two equal or opposite powers on the window. The same holds at the real Salem source. The isolating mark reads $`v_i+v_j`$ on $`B'`$, since its sites all belong to $`N[i]`$.

A true part containing $`i`$ or $`j`$ has all its sites in the cleared neighborhood and reads just the corresponding singleton. If a true part disjoint from $`\{i,j\}`$ had reading $`v_i+v_j`$, add its red terms to $`-v_i-v_j`$ and refine the resulting signed zero into primitive signed zeros. The primitive summand containing $`i`$ must include a red site of the true part, since neither $`v_i`$ nor $`v_i+v_j`$ vanishes. That site is a neighbor of $`i`$, contradicting the chosen coloring. Thus the candidate's reading is absent from the observed unordered list at this mark. Every true part passes every test, so the lists can be supplied in unrelated orders.

There are at most $`n\Delta/2`$ edges. Each cleared neighborhood has size at most $`2(\Delta+1)`$, so independent fair marks fail the universal isolation condition with probability at most $`n\Delta\exp(-t\,2^{-2(\Delta+1)})`$. A sufficiently large constant depending only on $`s`$ times $`\ln n`$ marks recovers every permitted partition of every signed word simultaneously with probability tending to one. Together with the switch at this fixed Salem number and its high-order prime reductions, this gives the sharp **order** in the worst case for caps $`s\ge7`$.

There is a quantitative bound even below the exact recovery threshold. Let $`U`$ consist of the endpoints of all edges without an isolating mark and all their neighbors. Fix one partition in a fiber of identical readings. Every different part of another partition in that fiber contains a nonisolated pair split across true parts, by the preceding test. It lies entirely in $`U`$ since its sites are pairwise adjacent. All parts meeting the complement of $`U`$ are therefore shared throughout the fiber. Choose the part of the least remaining occupied site at each step. If at most $`T_s=O_s(1)`$ candidate parts contain any site, taking $`T_s\ge1`$, and every counted part has at least $`g`$ sites, then any fiber has at most $`T_s^{|U|/g}`$ members. The same finite template count supplies $`T_s`$.

Put $`\rho=2^{-2(\Delta+1)}`$. Each failed edge adds at most $`2(\Delta+1)`$ sites to $`U`$, giving $`\mathbb E|U|/n\le\Delta(\Delta+1)e^{-\rho t}`$. Membership of a site in $`U`$ depends only on signatures at graph distance at most three from it. Sites at distance greater than six therefore have independent membership indicators, so $`\mathop{\mathrm{Var}}(|U|)\le n(\Delta+1)^6`$. Consequently, with probability tending to one, simultaneously for all signed words and all transcripts, the logarithm of the fiber size per input site is at most $`C_s e^{-c_s t}+o_s(1)`$. The error can be taken uniform in $`t`$ by Chebyshev's inequality. For each fixed $`t`$ the repeated switch gives at least $`c16^{-t}`$ in the same normalization at Lehmer's number and its high-order reductions. Thus the worst exponential ambiguity rate decays exponentially in the number of fair marks in this order of limits.

At the same arbitrary prime a fixed number depending only on $`s`$ of **designed marks each covering exactly $`\lfloor n/2\rfloor`$ sites** already recovers every such partition. To see this, color the square of the graph, in which sites at distance one or two are adjacent. Use $`k=4(\Delta+2)^2`$ colors and impose a capacity $`\lceil 2n/k\rceil`$ on each color. Greedy coloring works since at most $`\Delta^2`$ colors conflict with neighbors and at most $`k/2`$ colors are full. For each pair of colors $`c,d`$ and each subset of at most $`2\Delta`$ other colors, construct one mark red on every site of colors $`c,d`$ and blue on every site of the specified forbidden colors, filling arbitrarily to $`\lfloor n/2\rfloor`$ red sites. For sufficiently large $`n`$ this is possible: the two required classes together occupy at most $`2\lceil 2n/k\rceil`$ sites and the forbidden classes occupy at most $`2\Delta\lceil 2n/k\rceil<n/2`$. For an edge $`i,j`$ its two colors differ from the colors of every other site in $`N[i]\cup N[j]`$, by the distance-two coloring. The corresponding choice of forbidden colors gives an isolating mark. The number of marks depends only on $`k,\Delta`$. This construction uses the multiplier to design the marks before the signed word or its partition is chosen.

There is a different conclusion when the marks may be designed. At any fixed real radix $`\lambda>1`$ choose $`R\ge3`$ so large that

```math
     \frac{1+\lambda^{R/2}}{\lambda^R-1}< \min(1,\lambda-1).
```

Use $`\binom R2`$ marks, each red on a pair of residue classes modulo $`R`$. Each has asymptotic density $`2/R`$. The red powers in any one mark have distinct binary subset sums. Indeed, after a shift the occupied residues have representatives $`0,d`$ with $`1\le d\le R/2`$. In a putative signed difference the highest nonempty two-site cluster contributes at least $`\min(1,\lambda-1)`$ times its scale; the lower clusters contribute at most the left side of the display times that scale. The same uniqueness holds after any fixed signs on the sites. Each individual red reading therefore identifies its complete red support. Any two sites occur together in at least one of these marks, so checking whether a decoded support contains both identifies the whole partition with no arity bound. These designed positive-density marks need only the original unordered lists.
