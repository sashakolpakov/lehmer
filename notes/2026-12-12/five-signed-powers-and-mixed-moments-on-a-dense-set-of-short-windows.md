# Five signed powers and mixed moments on a dense set of short windows

Let $G$ be a nonzero integer Laurent polynomial whose coefficients have sum of absolute values at most five. Shift its lowest exponent to zero and let $N$ be its resulting degree. Every nontorsion algebraic unit $\alpha$ with $G(\alpha)=0$ satisfies

```math
       [\mathbb Q(\alpha):\mathbb Q]\ge N/70,\qquad
       M(\alpha)\ge 1+31/840000.                                      \tag{1}
```

The earlier cost-six classification gives the measure floor in (1), including repeated exponents. We record the degree estimate as well and apply it to five short intensity windows. Their moments agree with the independent-phase formula at high-order prime reductions of radicals of any source below this measure threshold. For any fixed number $r$ of windows, the same formula holds simultaneously on a set containing at least a constant fraction of the possible disjoint windows. The fraction depends only on $r$. For sources below (1), among all ordered $r$-tuples of starts in $[0,T]$ the fraction that can fail is $O_r((k/(T+1))^5)$, where $k$ is the window length cap and $T\ge k$. [Integral factors at cost five and six](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#factors-of-the-integer-relation)

The cost-five measure bound, including repeated coefficients, also appears in the earlier classification of cost-six returns. Here it is used to control overlapping windows and their exact Fourier moments. [Earlier factor bound and finite-field classification](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md)

## Repeated powers in a signed five-term relation

Write $d=[\mathbb Q(\alpha):\mathbb Q]$. With five distinct terms their coefficients all have modulus one and the signed pentanomial degree bound already gives $d\ge N/70$. With two or three distinct terms some end gap $a$ is at least $N/2$. Reverse the polynomial and replace $\alpha$ by $\alpha^{-1}$ when necessary to put that gap at the top. At an exterior conjugate of maximum modulus $R$, the triangle inequality gives $R^a\le4$. Since $d\ln R\ge(\ln 2)/4$ we obtain $d\ge a/8$. The house inequality follows from Dimitrov for reciprocal units and from Smyth's measure bound for nonreciprocal units. A single term has no unit root. [Signed pentanomial degree bound](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545) · [Smyth, Theorem 1](https://doi.org/10.1112/blms/3.2.169)

At four distinct terms at most one coefficient has modulus two and all others have modulus one. One of the two outer pairs therefore has both coefficients of modulus one. Orient that pair at the top, with exponents $N,N-s$, and write $a=N-t$ for the second-lowest exponent. The lower terms have total coefficient length at most three. In this setting the proof of the top-three-exponent estimate gives $d\ge t/35$. The following details explain how the doubled coefficient enters.

Write the minimal polynomial of the oriented unit as $g(Z^q)$ for maximal $q$ a power of two. With $y=\alpha^q$ in this orientation, put $e=d/q$. The squares of the roots of $g$ are all distinct, since a pair of opposite roots would make $g$ even. In the basis $1,\alpha,\ldots,\alpha^{q-1}$ over $\mathbb Q(y)$ the exponents in the class of $N$ yield a relation on their own. If $q\nmid s$, comparing its leading term at the largest modulus $R$ of a conjugate of $y$ gives $R^{t/q}\le3$. The house bound then gives $d\ge t/35$.

If $q\mid s$, put $m=s/q$, $U=t/q$. At each exterior conjugate of $y$ with modulus $R$ the two leading coefficients give, for a fixed $`\lambda\in\{-1,1\}`$,

```math
   R^{U-m}|y^m-\lambda|\le3,\qquad R^U(1-R^{-m})\le3 ,
```

where $y$ in the first expression denotes that conjugate. These are precisely the hypotheses used in the signed top-three estimate. For $U\le40m$ that estimate applies the house inequality to $U\ln R\le\ln(10U/m)$ and gives $e\ge U/35$. For $U\ge40m$ one has $R^m<5/4$, so $R^{U-m}|1-y^{jm}|\le32$ for $j=2,4$. The deformed slit estimate for $g$ gives $e\ge (U-17m)/20\ge U/35$. Both estimates use only the displayed tail bound, the lack of opposite conjugates and the two unit leading coefficients. This proves $d\ge t/35$. [Top-three estimate and its two cases](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md#the-top-three-exponents)

If $a\le N/2$, then $t=N-a\ge N/2$. If $a>N/2$, the gap at the bottom gives $d\ge a/8$ by the same triangle inequality at the inverse unit. These alternatives prove the degree bound in (1). Dobrowolski's sparse-factor inequality for a monic noncyclotomic irreducible divisor of a polynomial with $u$ nonzero coefficients gives $M(\alpha)\ge1+0.31d/(u!N)$. Taking $u\le5$ proves (1). [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## What a short window measures at a prime

Fix a nontorsion unit $\alpha$, let $n=\lfloor\log_2p\rfloor$, prescribe $1\le k=k(n)=o(n)$ and fix an integer $r\ge2$ and $0<\tau<1/r$. Put $T=\lfloor p^\tau\rfloor$. For a mark $x\in\mathbb F_p^\times$, intervals $I_i=[t_i,t_i+k_i)\cap\mathbb Z$ with $0\le k_i\le k$, and one uniformly sampled $h\in\mathbb F_p$, write

```math
   F_{I_i}(h)=\prod_{j\in I_i}\cos^2(\pi h x^j/p),\qquad
   m_j=\#\{i:j\in I_i\}.
```

On a positive proportion of the primes in every sufficiently large dyad the constructions below give a mark $x$ of order greater than $\sqrt p$. Its ordinary binary support has log size $n h(\alpha)+o(n)$, with $h(\alpha)=\lim_v v^{-1}\ln|S_v(\alpha)|$. The reference moment throughout is

```math
  \mathbb E_h \prod_i F_{I_i}(h)
       =\prod_{j:\,m_j>0}4^{-m_j}\binom{2m_j}{m_j}.                    \tag{2}
```

To see the transfer, choose on each dyad a prime $b$ between $B$ and $2B$, where $B=\max(k,\lceil\sqrt n\rceil)$, and use $\beta^b=\alpha$. For large $b$ its degree over $\mathbb Q(\alpha)$ is $b$, and $M(\beta)=M(\alpha)$. Expand the product of intensities using digits $0,\pm1$ at each occurrence of a site. At $\beta$ the expansion separates into coordinates indexed by exponent modulo $b$. Each window uses each coordinate at most once. Thus a nonzero coefficient pattern contributing to a native Fourier return forces some coordinate to contain a zero sum of at most $r$ signed powers of $\alpha$ in which collecting terms leaves a nonzero polynomial.

All these native equalities and inequalities persist at the selected primes for all normalized starts in $[0,T]$ simultaneously. In a dyad $[X,2X)$ the number of patterns to test is $O_r((1+(2X)^\tau)^{r-1}3^{rk})$ after moving the smallest start to zero. A nonzero native value at $\beta$ has integer norm of log magnitude at most $b[\mathbb Q(\alpha):\mathbb Q]\ln(rk)+(\lceil(2X)^\tau\rceil+k)\ln M(\alpha)$. Thus at most $X^{r\tau+o(1)}$ dyadic primes divide such a norm. The high-order reduction and support estimate use only the fixed field of $\alpha$ for splitting, exclude $p\equiv1\pmod b$, and preserve the support exponent by averaging norms of differences between distinct representatives. They apply on the same dyad after the preceding exclusions. Fourier inversion now gives (2) whenever coefficientwise cancellation accounts for every native return on the tested sites. [Radical reduction, norm estimate and full-width support](four-short-orbit-windows-with-independent-intensity-moments.md)

If $M(\alpha)<1+31/840000$, inequality (1) excludes every nonzero coordinate polynomial for $r\le5$. Hence (2) holds for **all** five windows, allowing all overlaps and repetitions, with $0<\tau<1/5$. If Lehmer fails, a diagonal sequence of these marks gives $|S_n(x)|=p^{o(1)}$. Indeed fixed units of arbitrarily small log measure have $h(\alpha)\le\ln M(\alpha)$ and each fixed unit supplies arbitrarily large eligible primes. This also allows a prescribed density-one set of primes.

## The exact excess at Lehmer's number

Let $\alpha$ now be Lehmer's real root of

```math
       L(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
```

For five distinct sites, every five-term relation, up to a common exponent shift and overall sign, has the form $1-T^u-T^v-T^w+T^N$. The list of $(u,v,w,N)$ is

```math
 (5,6,7,12),\ (3,7,11,14),\ (2,10,11,15),\ (4,5,13,15),
 \ (1,13,16,19),\ (3,6,18,19).
```

The list follows from an integer enumeration of the distinct-site cases. There are no nontrivial signed relations with at most four occurrences at this reciprocal unit, by applying the inverse embedding to the vanishing sum. [Enumeration of the distinct-site shapes](../2026-12-09/the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md#a-sharp-fifth-power-scale-for-moving-reciprocal-sources) · [Four summands including repetitions](four-short-orbit-windows-with-independent-intensity-moments.md#the-four-summands-in-one-exponent-class)

Here is a complementary certificate excluding any five-occurrence relation with a repeated site, after collecting terms. By (1) its span is at most $700$. Choose a repeated term and normalize its exponent to zero and its sign to $+1$. The remaining at most three terms would represent $-2$ using signed powers with nonzero exponents of absolute value at most $700$, and possibly further $+1$ terms. Zero pads a shorter sum. On power-basis representatives modulo $L$, apply the additive map given by taking the dot product with $(12345^i)_{0\le i<10}$ modulo $q=2^{127}-1$. The images exclude the required three-term sum. The two recurrences below multiply by $\alpha$ and $\alpha^{-1}$ respectively, using $L(0)=1$.

```python
from itertools import combinations_with_replacement

q = 2**127 - 1
low = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)
probe = tuple(pow(12345, i, q) for i in range(10))
values = {0, 1}
forward = backward = (1,) + (0,) * 9
for _ in range(700):
    forward = tuple((a - forward[-1] * c) % q
                    for a, c in zip((0,) + forward[:-1], low))
    backward = tuple((a - backward[0] * c) % q
                     for a, c in zip(backward[1:] + (0,), low[1:] + (1,)))
    for vector in (forward, backward):
        value = sum(a * b for a, b in zip(vector, probe)) % q
        values.update((value, -value % q))

assert len(values) == 2802
assert all((-2 - a - b) % q not in values
           for a, b in combinations_with_replacement(values, 2))
```

For the five intervals, count the residue classes modulo $b$ in which all five windows supply a position and the five resulting exponents, after subtracting their common residue and dividing by $b$, give one of the six shapes up to translation. Call the count $v$. At the selected primes the exact moment is the right side of (2) multiplied by $(17/16)^v$. Indeed a native return vanishes separately in each coordinate of the power basis. In a counted coordinate the five distinct exponents contribute the baseline $2^{-5}$, with two extra sign choices of weight $4^{-5}$ apiece. All other coordinates have only the coefficientwise cancellations already counted in (2). Independent expansion over the coordinates multiplies their contributions. In particular starting five windows of length $k$ at $b$ times $0,5,6,7,12$ gives $v=k$. The excess factor then grows exponentially in the shallow window length.

## Arbitrarily many windows at selected starts

For fixed $r$ and any nontorsion unit $\alpha$, consider minimal vanishing sums of at most $r$ signed powers $\sum_i\epsilon_i\alpha^{e_i}=0$, where minimal means that no proper nonempty subsum vanishes. Up to a common shift of all exponents there are $O_r(1)$ such ordered patterns. Divide by the negative of the last term and fix the signs. The remaining $s-1$ coordinates lie in the group $\langle\alpha\rangle^{s-1}$ of rank $s-1$. The unit equation theorem bounds the number of nondegenerate solutions solely in terms of $s$ and the rank. Nontorsion makes the exponent difference for each coordinate unique. This includes independent choices of repeated powers. Let $D$ collect all nonzero absolute exponent differences arising in those patterns. Its size is $O_r(1)$ uniformly in $\alpha$. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Take the grid of starts $0,k,2k,\ldots,\lfloor T/k\rfloor k$. Join two distinct starts by an edge if their absolute distance differs by at most $k-1$ from $bu$ for some $u\in D$. For each $u$ the possible neighbors in each direction occupy an interval of length less than $2k$, containing at most two grid points. The degree is at most $4|D|$. Greedy selection gives a set of at least $(1+\lfloor T/k\rfloor)/(1+4|D|)$ starts with no such edges.

At these starts (2) holds for every tuple of up to $r$ windows, including repeated starts and different lengths at those starts. In fact, freely cancel opposite terms at each exponent in a putative nonzero coordinate return. Choose a minimal vanishing sublist of the remaining terms. Its exponents cannot all be equal since all remaining terms at any one exponent have the same sign. Any two distinct exponents in the sublist give physical sites separated by exactly $bu$ for some $u\in D$. They cannot come from windows with the same start, since those have length at most $k\le b$. The two starts must therefore be neighbors, contradicting the selection. This proves the claimed uniform fraction of the grid, even as the sources vary.

There is also an estimate using every start in $[0,T]$. Assume $M(\alpha)<1+31/840000$, and count ordered $r$-tuples of integer starts for which some lengths at most $k$ could fail (2). The minimal sublist just used has $s\ge6$ occurrences by (1). Its occurrences belong to distinct window labels since a window has at most one site in the coordinate. For each choice of the $s$ labels and their normalized signed pattern, fix the first start among them. Each other labeled start differs from it by $b(e_i-e_1)$ with an error of magnitude at most $k-1$. Thus the number of bad tuples is at most

```math
           O_r\!\left(\sum_{s=6}^r(2k-1)^{s-1}(T+1)^{r-s+1}\right).
```

Division by $(T+1)^r$ gives the asserted $O_r((k/(T+1))^5)$ bound. The estimates require fixed $r$ before taking the prime limit. For six distinct signed powers, a sparse factor of very small measure could still occur in a section made from a trinomial and its reversal. The unit-equation argument controls how many time configurations it can affect. A uniform gap for every such six-term factor remains open. [The residual six-term family](../../solved-conjectures/research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md)
