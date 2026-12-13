# Minimal forbidden words in chronological binary endpoint representatives

For a nonzero element $y$ of the prime field, let $S_j$ be the set of binary sums of the first $j$ powers of $y$, with $S_0=\{0\}$, and put $Y_j=|S_j|$. Read the largest exponent first and select the lexicographically least representative of each endpoint. Let $F_j$ count the words of length $j$ which are absent from these representatives while both their end truncations occur. A smaller representative of any contiguous factor could replace that factor, so all proper factors of such a forbidden word occur. The following gives a necessary condition directly in the finite group and an arithmetic family testing its sharpness.

## A large number of words first fail together

Take $n=\lfloor\log_2 p\rfloor$ and write $g=\ln Y_n$. Along any sequence with $\operatorname{ord}_p(y)>p^{1/3}$ and $g=o(n)$, let $d$ be the first forbidden length. Then $d\to\infty$ and at some width
\[
 d\le j\le (1+o(1))g/\ln 2,\qquad
 F_j\ge 2^j\exp\!\left(-O(j\ln d/d)\right).                         \tag{1}
\]
In particular the lengths are unbounded and sublinear in $n$, and $\ln F_j/j\to\ln2$.

To verify the claim on $d$, a fixed bound would give, on a subsequence, the same nonzero signed return polynomial. Strip any initial zero coefficients and normalize the leading sign. Some fixed monic irreducible factor $P$, with constant term $\pm1$, vanishes at the marked roots on a further subsequence. A cyclotomic factor would bound their orders, so $P$ has a root of modulus $B>1$ by Kronecker's theorem and the unit condition. Choose $b$ with $B^b>2$. Binary words in every $b$-th position give distinct native endpoints by geometric domination. At width $m=\lfloor c_P n\rfloor$, a nonzero native difference has absolute norm at most $m^{\deg P}M(P)^{m-1}<p$ for a fixed sufficiently small $c_P>0$. Thus the same exponentially many endpoints occur in the prime field, contradicting $g=o(n)$.

For an alphabet of $q$ symbols with a factorial language of size $U_m$ at width $m$, and minimal forbidden counts $V_j$, one has
\[
 U_m\ge qU_{m-1}-\sum_{j=1}^m V_jU_{m-j}.                              \tag{2}
\]
A bad one-letter extension of an allowed prefix ends in a minimal forbidden factor, preceded by an allowed word. If $\sum_{j=1}^m V_j b^{-j}\le q/b-1$ with $1<b<q$, induction gives $U_l\ge bU_{l-1}$ for every $l\le m$. In the induction use $U_{l-j}\le U_{l-1}b^{1-j}$ for $1\le j\le l$.

Apply (2) to the binary representatives with $b=2/(1+\epsilon)$, where $\epsilon=10\ln d/d$. For large $d$, if $F_j<(2/(1+2\epsilon))^j$ for every $d\le j\le n$, the weighted sum is bounded by $\sum_{j\ge d}((1+\epsilon)/(1+2\epsilon))^j<\epsilon$. This would force $Y_n\ge b^n$. At a width violating that bound, the end truncation gives $F_j\le2Y_{j-1}\le2Y_n$, proving (1).

One can see the conclusion of (1) as a boundary adjacency without testing words. Put $A=yS_{j-2}$ and $u=y^{j-1}$. A minimally forbidden word has the form $1wb$, with $b\in\{0,1\}$ and canonical interior $w$ of sum $s\in A$. Indeed a leading zero and a canonical suffix always give a canonical word. Its canonical high prefix forces $s+u\notin A$. Since its low suffix is canonical, a strictly smaller representative of the full word must begin with zero. Hence $s+u+b\in A+\{0,1\}$, and necessarily $s+u+2b-1\in A$. Each $s$ has one canonical interior and permits at most two $b$. Consequently (1) gives at least $F_j/2$ distinct points of
\[
             ((A+u)\setminus A)\cap((A+1)\cup(A-1)).                  \tag{3}
\]

The test also holds on every block width $k$ satisfying $q=Y_k>4$ and $g/\lfloor n/k\rfloor<\ln(q/2)$. Use the $q$ canonical $k$-site words as an alphabet and let $V_{j,k}$ count noncanonical block tuples whose two end-block truncations are canonical. This factorial language has $U_j=Y_{jk}$. If $V_{j,k}\le(q/4)^j$ throughout $2\le j\le\lfloor n/k\rfloor$, the sum in (2) at $b=q/2$ is at most $\sum_{j\ge2}2^{-j}=1/2$. The resulting growth contradicts the hypothesis. Thus at some width
\[
  2\le j\le \min\left(\lfloor n/k\rfloor,\frac{g+\ln q}{\ln(q/4)}\right),
            \qquad V_{j,k}>(q/4)^j.                                    \tag{4}
\]
The upper bound on $j$ follows from $V_{j,k}\le qY_{(j-1)k}$. The block width can be chosen after seeing the prime and multiplier.

## Near-maximal growth with one length carrying every minimal obstruction

Take an integer $t\ge2$ and let $1<\beta<2$ be the positive multinacci root $\beta^t=1+\beta+\cdots+\beta^{t-1}$. The native high-first canonical words at $\beta$ are exactly those avoiding a one followed by $t$ zeros. Replacing $10^t$ by $01^t$ decreases the word and preserves its value. To prove distinctness of the avoiding words, consider two words at their highest differing bit and normalize that power to one. After the one, each complete group of $t$ digits must contain a one, since the first run of $t$ zeros after a one would realize the forbidden pattern. With $N$ later digits, the larger word's normalized value minus the smaller one's is at least
\[
       1-\sum_{1\le s\le N,\ t\nmid s}\beta^{-s}>0.
\]
Indeed $\sum_{s\ge1,\ t\nmid s}\beta^{-s}=1$ by the defining equation. This proves strict separation, and termination of the replacements proves the language assertion.

Choose $D$ with $[\mathbb Q(\beta^{1/D}):\mathbb Q(\beta)]=D$. The $D$ residue classes of the positions are independent over $\mathbb Q(\beta)$, so a representative is canonical precisely when each lane avoids $10^t$. Every minimal forbidden contiguous word therefore has the single length $j=tD+1$, and
\[
                         F_{tD+1}=2^{tD-t}.                             \tag{5}
\]
Only its first, last and $t-1$ equally spaced interior bits are prescribed. Every other position is free.

For fixed $t$, the number of avoiding words of length $m$ is comparable, with constants depending only on $t$, to $\beta^m$. After the initial one the suffix has no run $0^t$. The counts of these suffixes satisfy the $t$-step Fibonacci recursion once their length reaches $t$, by splitting according to the length of the first zero run. The identity $\sum_{i=1}^t\beta^{-i}=1$ bounds their ratios to $\beta^m$ above and below by the extreme initial ratios. Summing over the possible initial zero lengths gives the claimed comparability. The full $D$-lane count consequently has $\ln Y_n=n\ln\beta+O_t(D)$.

These examples occur in high-order prime fields. For fixed $t$ there are arbitrarily large prime choices of $D$ giving full relative degree. Otherwise, for $K=\mathbb Q(\beta)$, $a=\beta^{1/D}$, and $e=[K(a):K]<D$, one has $N_{K(a)/K}(a)^D=\beta^e$. Bezout's identity makes $\beta$ a $D$-th power in $K$. The possible $D$-th roots in $K$ are algebraic integers with all conjugates bounded uniformly in $D$, hence finitely many by their bounded monic coefficients. A single such root cannot serve two different exponents because $\beta>1$. This excludes all but finitely many prime $D$. For fixed $t,D$, split primes have positive density by Chebotarev, and primes with a reduction of order at most $p^{1/3}$ have density zero by summing $\ln|N(a^k-1)|=O_{t,D}(k+1)$ through $k\le(2X)^{1/3}$ in a dyad. The multinacci root is Pisot, and full radical degree gives $M(a)=M(\beta)=\beta<2$. Consequently at all sufficiently large split primes every binary equality through natural width is native, by $n^{\deg(a)}\beta^{n-1}<p$. Taking $t,D\to\infty$ and then sufficiently large primes gives simultaneously $\ln Y_n/n\to\ln2$, $j=o(n)$, and $\ln F_j/j\to\ln2$ at the only forbidden length up to $n$. For $t=2$ there are also examples with $D\asymp\sqrt n$ on a fixed positive proportion of primes in every sufficiently large dyad. [Multinacci Pisot units](a-weighted-coloring-test-for-the-original-binary-positions.md#an-exact-test-for-a-whole-family-of-signed-relations) · [Golden radical prime realizations](the-least-period-of-a-proper-palette-at-high-order-golden-radicals.md#two-colors-on-a-fixed-positive-proportion-of-primes)

Finally, for every fixed prime the language consists of leading zeros followed by labels of lexicographically first shortest paths from zero in the directed graph with steps $z\mapsto yz+b$, $b\in\{0,1\}$. A canonical word starting with one gives a new endpoint at its particular width, since all shorter representations may be padded with zeros. Adding each nonzero power increases the support at least by one until the group is filled. Thus no canonical word starting with one has length $p$ or more. The bilateral shift all of whose factors are canonical is the singleton zero shift at every prime. At $y=2$, by contrast, all words through $\lfloor\log_2p\rfloor$ are canonical by integer binary expansion, and its order exceeds $p^{1/3}$ on a density-one set by the same norm product. Finite-width estimates are essential for distinguishing growth at the natural observation time.
