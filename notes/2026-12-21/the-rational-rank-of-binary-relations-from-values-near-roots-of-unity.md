# The rational rank of binary relations from values near roots of unity

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\beta$, of degree $d$ and log Mahler measure $H\le 1/400$. Define $`m_*(P)`$ to be the first width $m>d$ at which the rational span of signed relations

```math
             \sum_{i=0}^{m-1}c_i\beta^i=0,\qquad c_i\in\{-1,0,1\}
```

has dimension $m-d$. These are exactly the differences of two binary words with equal sums. Once attained, the rank formula holds at all greater widths by shifting the fitting multiples of $P$.

For an integer $B\ge 2d$, define a product near each point $\zeta$ of the unit circle, with the distances cut off from below,

```math
         R_B(P,\zeta)=\prod_{P(\alpha)=0}\max(B^{-1},|\zeta-\alpha|).
```

Let $B(P)$ be the least such integer satisfying

```math
 \boxed{\displaystyle
     \left(\prod_{\mathop{\mathrm{ord}}\zeta=q}
          R_B(P,\zeta)\right)^{1/\varphi(q)}\le B
               \quad\text{for all }q\text{ with }\varphi(q)\le2d .}   \tag{1}
```

There are only orders $q\le8d^2$ to check since $\varphi(q)^2\ge q/2$. The parameter exists with $\ln B(P)=O(d)$ since every product at a point is bounded by $2^d e^H$.

**Theorem.** For an absolute constant $C$,

```math
             \boxed{\displaystyle
         B(P)/4\le m_*(P)\le d^C B(P)^4.}                             \tag{2}
```

In particular polynomial width for rational rank along a family is equivalent to a polynomial bound in (1). The test averages over a complete primitive orbit. It can ignore a large value at a single point of a large orbit. The lower cutoff on distances is used even if the ordinary resultant is one.

The [earlier rank theorem (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) gives the unconditional $`\ln m_*\ll\sqrt d\ln(2d)`$. The [degree bound with a loss of rank](the-degree-bound-with-a-loss-of-binary-rank.md) shows that near the lower coefficient $9/4$ this becomes $o(\sqrt d\ln d)$.

## Necessity

Take $`m=m_*(P)`$. For every $q$ some signed relation $W=PA$ of width $m$ has $A$ nonvanishing at the primitive $`q`$th roots. Otherwise the span would consist of multiples of $`P\Phi_q`$ and would miss $P$. Here $A$ is integral by monic division. On the circle of radius $1/m$ about any such $\zeta$, $`|W|\le em`$. The circular mean of $`\ln|P|`$ there equals $`\ln R_m(P,\zeta)`$ by Jensen's formula for each linear factor. The mean of $`\ln|A|`$ is at least $`\ln|A(\zeta)|`$. The latter logarithms sum to a nonnegative number over the primitive orbit by the nonzero integral resultant. Thus the geometric mean in (1) is at most $em$ even at cutoff $1/m$. Increasing $B$ to $4m$ proves the lower bound in (2).

## A bound on every orthogonal quotient

We first work with an arbitrary monic irreducible unit polynomial $Q$ of degree $d$, with $`H_Q=\ln M(Q)\le 1/100`$. Suppose $2d\le B\le\exp(O(d))$, with a fixed implied constant, and suppose the geometric means in (1) for $Q$ at cutoff $1/B$ are at most $B^2$ whenever $\varphi(q)\le d$. We show that at some width $w\le d^{O(1)}B$ the lattice

```math
       \Lambda_w(Q)=\{A\in\mathbb Z[X]:\deg A\lt w,\ Q\mid A\}
```

has the following property. Every orthogonal quotient by a primitive sublattice, of quotient rank $l$, has determinant at most $t^l$ for $t=d^{40}B^{3/2}$. All coefficient norms and covolumes below are Euclidean. We work for sufficiently large $d$, as bounded degree and bounded measure leave only finitely many polynomials.

Take $`W_0=d^{20}B`$ and $t=d^{40}B^{3/2}$. At each width $`j\in[W_0,2W_0]`$ minimize

```math
              \ln\det M+(j-\mathop{\mathrm{rank}} M)\ln t
                    \qquad(M\subseteq\Lambda_j(Q)),
```

using the greatest rank in case of equality. Write $`d+r_j`$ for the resulting codimension. The [fitting lattice estimates](covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer) give

```math
           r_j(\ln t-H_Q)\le \tfrac d2\ln j+dH_Q .
```

Indeed the full lattice has log determinant at most $`jH_Q+(d/2)\ln j`$ and every rank $l$ sublattice has log determinant at least $`lH_Q`$. Thus $`0\le r_j\le d`$. By [nesting and the equal codimension lemma](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension), these codimensions cannot increase. There is a pair of consecutive equal codimensions. At its upper width $w$ the minimizing lattice is the full lattice of fitting multiples of a primitive polynomial $QC$ with $`\deg C=r=r_w`$ and $C(0)\ne0$.

Comparing its cost with the cost of the full lattice and using the same lower bound per rank gives

```math
       (w-d-r)\ln M(C)+r(\ln t-H_Q)
                                    \le \tfrac d2\ln w+dH_Q .
```

Consequently $\ln M(C)\ll d\ln w/w$. This excludes every nonunit factor and every nontorsion unit factor by the [degree lower bound](the-second-term-in-the-fourth-root-bound.md) in degrees at most $d$. Hence up to sign $C$ is a product of cyclotomic polynomials. It can have repetitions.

We will prove that if $r>0$ then

```math
            \frac{\det\Lambda_w(Q)}{\det\Lambda_w(QC)}
                           \le (2e\sqrt d\, B^{3/2})^r .                  \tag{3}
```

This contradicts minimality, which requires the ratio to be at least $t^r$. Thus $`\Lambda_w(Q)`$ itself minimizes. Every orthogonal quotient by a primitive sublattice, of quotient rank $l$, has determinant at most $t^l$ by testing the sublattice.

## Interpolation at the roots that occur in the minimizing polynomial

For (3) use the complex coefficient spaces, with the Hermitian norm extending the real one. Write $`s_\zeta`$ for the multiplicity of a distinct root $\zeta$ of $C$. On a polynomial $A$ use the $r$ functionals

```math
            A\longmapsto A^{(i)}(\zeta)/i!,
                         \qquad 0\le i\lt s_\zeta .
```

Denote their combined map by $J$. Its kernel consists of multiples of $C$. The quotient of the two lattices in (3) has basis given by $QX^i$, $`0\le i<r`$, modulo the smaller lattice, by monic division. In the orthogonal projection off the smaller span, the volume of this basis is the ratio in (3). For any $r$ complex polynomials $`A_l`$ with $`\deg A_l<w-d`$ and invertible matrix $`[JA_l]`$, it follows that

```math
    \frac{\det\Lambda_w(Q)}{\det\Lambda_w(QC)}
       \le\frac{|\det[JX^i]_{0\le i\lt r}|}{|\det[JA_l]|}
                                     \prod_l\|QA_l\|_2.              \tag{4}
```

In fact the maps $A\mapsto JA$ and $`A\mapsto\mathop{\mathrm{proj}}(QA)`$ have the same kernel. Changing basis in their common quotient multiplies both volumes by the same absolute determinant. Orthogonal projection only reduces norms. Hadamard on the rows bounds the numerator by $`\prod_\zeta d^{s_\zeta^2/2}`$ since the row of order $i$ has length at most $`\sqrt d\,d^i`$.

Take $L=d^{12}B$, $a=d^4$ and use the polynomials

```math
   K_\zeta(X)=\frac1L\sum_{j=0}^{L-1}(\bar\zeta X)^j,\qquad
   A_{\zeta,l}(X)=(X-\zeta)^l K_\zeta(X)^a,\qquad 0\le l\lt s_\zeta .
```

Their degrees fit. In the block with the same $\zeta$ their matrix is triangular with diagonal one. We detail the bound on all other blocks. Distinct centers have distance at least $c d^{-4}$ by their orders. On the circle of radius $1/L$ about another center, the geometric series formula gives $`|K_\zeta|\ll d^4/L`$, since $`|X|^L\le e`$. Cauchy's estimate bounds every off-block entry by $3^d L^d(O(d^4/L))^a$. In any block the entry is at most $\exp(O(d\ln w))$ by the coefficient $1$-norm bound $2^l$ for $`A_{\zeta,l}`$ and differentiation. All permutations involving an off-block entry therefore have total absolute contribution $o(1)$, since $\ln w=O(d)$ while $a=d^4$. Thus $`|\det[JA_{\zeta,l}]|\ge1/2`$.

On $`|X|=1`$ within distance $1/(dB)$ of $\zeta$, comparison of every factor gives $`|Q(X)|\le e R_B(Q,\zeta)`$. Outside, $`|K_\zeta(X)|\le 2dB/L`$ and $`|Q(X)|\le 2^d e^{H_Q}`$. Since $`R_B(Q,\zeta)\ge B^{-d}`$, keeping one copy of $`K_\zeta`$ for integration gives everywhere

```math
      |Q(X)A_{\zeta,l}(X)|
          \le e R_B(Q,\zeta)(dB)^{-l}|K_\zeta(X)|.
```

The normalized circle $L^2$ norm of $`K_\zeta`$ is $1/\sqrt L$. In (4) the factors $d^{-l}$ cancel all but $d^{r/2}$ from the numerator. The product of $`R_B(Q,\zeta)^{s_\zeta}`$ over centers is at most $B^{2r}$ by the complete primitive orbits, each with constant multiplicity. This proves (3) since $L\ge B$.

## Short multiples spanning the rational space

At the selected width $w$, put $`\Lambda=\Lambda_w(Q)`$ and let $`\Lambda^*`$ be its dual in its span. Each rank $l$ sublattice of $`t\Lambda^*`$ has determinant at least one. Indeed after saturation before scaling it is dual to the orthogonal quotient of $\Lambda$ by its kernel. By [Regev and Stephens-Davidowitz, Theorem 1.2](https://arxiv.org/pdf/1611.05979#page=2), for $\sigma=10t(\ln w+2)$,

```math
              \sum_{\xi\in\Lambda^*\setminus\{0\}}
                             e^{-\pi\sigma^2\|\xi\|^2}\le1/2 .
```

Consequently there are integral polynomials in $\Lambda$ spanning its rational space with

```math
                 \max_{|z|=1}|A(z)|\le
                        O(\sigma\sqrt{w\ln(2w)})
                         \le d^{O(1)} B^2 .                           \tag{5}
```

Here are details. Give $A\in\Lambda$ probability proportional to $`\exp(-\pi\|A\|^2/\sigma^2)`$. By Poisson summation any translate of the Gaussian sum is between $1/3$ and one times the unshifted sum. Thus for every unit vector $u$ in the span, completing the square gives

```math
        \tfrac13 e^{s^2\sigma^2/(4\pi)}
        \le \mathbb E e^{s\langle u,A\rangle}
        \le e^{s^2\sigma^2/(4\pi)}
                            \qquad(s\in\mathbb R).
```

At $s=5/\sigma$ the left side exceeds two. By Cauchy–Schwarz on the event $\langle u,A\rangle\ne0$, using the upper bound at $2s$, the probability of that event exceeds an absolute positive constant. On the other hand, real and imaginary evaluations on the unit circle are linear functionals of norm at most $\sqrt w$. The upper bound and exponential Markov inequality give simultaneous bounds $O(\sigma\sqrt{w\ln(2w)})$ at $100w^2$ equally spaced points except with probability smaller than that same constant. The grid controls the supremum within a factor two since all coefficients are bounded by the supremum and hence the angular derivative is bounded by $w^2$ times that supremum. The vectors satisfying the bound cannot lie in any hyperplane. This proves (5), using $\ln w=O(d)$.

## From the short multiples to binary relations

Take $B=B(P)$ and first suppose $\beta^2$ has degree $d$. Its minimal polynomial $Q$ has $`H_Q=2H`$. For $\xi^2=\zeta$ on the unit circle,

```math
           R_B(Q,\zeta)\le R_B(P,\xi)R_B(P,-\xi),
```

since the larger of $`|\xi-\alpha|`$ and $`|\xi+\alpha|`$ is at least one. As $\zeta$ runs through primitive roots of order $q$ with $\varphi(q)\le d$, the two preimages run through whole primitive orbits of size at most $2d$. Thus the means for $Q$ are at most $B^2$ for every $\varphi(q)\le d$. This is precisely the range needed in the proof of (3), since $r\le d$.

Let $`L_n`$ be the integer span of signed relations for $\beta$ of width $n$. For even $n$ and any polynomial $A$ in (5), the [omitted-site character test (3)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-character-test-on-the-omitted-sites) gives

```math
  \#\{0\le i\lt n/2-w:X^{2i}A(X^2)\notin L_n\}
       \ll d\ln(8n)\max_{|z|=1}|A(z)|^2.                            \tag{6}
```

Indeed the odd sites alone give at least $e^{nH}$ readings by the [contracting volume bound](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) at $\beta^2$. The character argument then gives errors on even sites of total squared size $O(d\ln(8n))$. Convolving with the coefficients of $A$ kills the character of the native readings because $A(\beta^2)=0$. Parseval costs the squared supremum in (6), and averaging over characters of $`\mathbb Z^n/L_n`$ detects nonzero classes. The degree need not be the minimum degree of a relation for this argument.

Take $n$ even of size $`d^{C_1}B^4`$ with an absolute exponent sufficiently large. Since $\ln B=O(d)$, the right side in (6) is smaller than $n/2-w$. Thus the monic gcd $G$ of signed relations at width $n$ divides some shift of $A(X^2)$ for each $A$ in a spanning list from (5). It has nonzero constant term by trimming initial zeros. Since $Q$ is in the rational span of that list,

```math
              P(X)\mid G(X)\mid Q(X^2)=\pm P(X)P(-X).
```

The two factors are distinct up to associates by the full degree of $\beta^2$. If both divide $G$, every binary equality also holds at $-\beta$. Thus the even and odd sums are separately determined by their sum. There would be at least $e^{2nH}$ distinct readings, contradicting the [norm packing bound](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#one-length-and-one-rank-per-degree) of $e^{nH}(8n)^d$ since $nH>d\ln(8n)$ by the degree estimate. Consequently $G=P$. As in the [finite Bézout argument](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank), reducing coefficients in a gcd identity modulo a signed relation with nonzero constant term puts $P$ in the rational span at width $2n$. Shifting and using that signed relation to extend the consecutive run of multiples gives full rank at $3n$.

Finally if $`\deg\beta^2<d`$, the degree halves and $`P(X)=P_0(X^2)`$ with $`P_0`$ the minimal polynomial of $\beta^2$. Log measure is preserved. We have $`B(P_0)\le B(P)`$, since for $\xi^2=\zeta$ the same two-distance inequality now gives $`R_B(P_0,\zeta)\le R_B(P,\xi)`$ by pairing opposite roots of $P$. The whole preimage of a primitive orbit of size at most $d$ consists of complete orbits of sizes at most $2d$. Binary relations split by parity over $\mathbb Q(\beta^2)$, giving $`m_*(P)\le 2m_*(P_0)`$. Iterate until squaring preserves degree, with product of the factors two at most $d$. This proves (2).
