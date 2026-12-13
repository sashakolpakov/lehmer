# One product of two-term sums at the minimizing prime

Use the prescribed prime and multiplier at width $n$ from the construction of the minimum binary support. Thus $2^n<p<2^{n+1}$ and $x$ attains the minimum over eligible multipliers on a short prefix of width $w\le\log n$. All the signed relations on that prefix split modulo $p$. For large $n$ there is a nonempty signed collision there. Take any such collision, strip initial zeros, and change sign to produce a monic polynomial $F$ with constant coefficient a sign. Its unique monic irreducible rational factor $P$ vanishing at $x$ modulo $p$ has degree $d<w$, and its roots are nontorsion units. At any root $\alpha$, write $H=\log M(\alpha)$, so that $H\le(25/44)\log 2$. All lengths and logarithms below use natural logarithms, apart from the binary width convention for the prime. [Marked prime, height ceiling and the equality of binary partitions](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

Let $Y$ be the set of all roots of $P$ in the same prime field as $x$. Take the product of two-term ordinary subset sums, one at each multiplier in $Y$. If $[u]_p$ denotes the representative of a residue in $[-(p-1)/2,(p-1)/2]$, put
```math
       R_n=\left|\left[\prod_{y\in Y}(1+y^{n-1})\right]_p\right|.
```
Each factor uses positions zero and $n-1$ in the original word. This single positive integer satisfies
```math
      \left|\frac{\log R_n}{n-1}-H\right|
            \ll\frac{d^3\log(2d)\log(2n)}{n-1}.
```
The constant is absolute. In particular Lehmer's conjecture is equivalent to the existence of a fixed $c>0$ with $R_n\ge e^{cn}$ at infinitely many of the prescribed widths. Under Lehmer the inequality holds at every sufficiently large width for some $c>0$. Determining whether the finite products have such a lower bound is open.

## Selecting the conjugate multipliers from the finite data

The roots of different irreducible factors of $F$ stay disjoint modulo $p$, and each irreducible factor has distinct roots there for large $n$. Indeed degrees are at most $w$, $M(F)\le\sqrt w$ by Parseval and Jensen, and the coefficient sums of monic factors are at most $2^w\sqrt w$. The logarithms of their nonzero pairwise resultants and discriminants are $O(w^2+w\log(2w))$ by the Sylvester determinant. This is $o(\log p)$. The same argument with two input relations shows that the factor at $x$ does not depend on which relation is chosen.

An equivalent finite selection rule uses only the modular roots of the one signed relation and centered coefficients. Among nonempty subsets of its distinct modular roots containing $x$, choose a smallest subset whose monic product polynomial has all centered coefficients of magnitude at most $B=\lceil 2^w\sqrt w\rceil$. This recovers exactly $Y$. To see this, the true packet qualifies by the coefficient bound. For any qualifying subset, let $Q$ be the monic integral lift of its polynomial coefficients. Divide $F$ by $Q$ over the integers. The remainder reduces to zero since the modular root set is distinct and every selected root belongs to $F$. Each monic division step multiplies the coefficient sum bound by at most $1+(w+1)B$, so every remainder coefficient has logarithmic size $O(w^2+w\log(2w))$. The remainder vanishes over the integers. The unique irreducible factor at $x$ therefore divides $Q$, so every qualifying packet includes the true one. This rule requires neither a choice of archimedean embedding nor an integer factorization.

## Recovering the growth rate at one prescribed exponent

Let $u$ be any nontorsion algebraic unit of degree $d$ and log measure $H\le1$. Write $A_k=|N_{\mathbb Q(u)/\mathbb Q}(1+u^k)|$. For each conjugate $z$, use $v=z$ if $|z|\le1$ and $v=1/z$ otherwise. Then
```math
  \log A_k=kH+\sum_z\log|1+v^k|.
```
Each term is at most $\log2$. For the lower bound, the principal logarithm has $|\log v|\le H+\pi$, since the largest positive or negative conjugate log modulus is at most $H$ by the unit product formula. Choose an odd integer $a$ nearest to $k\arg(v)/\pi$. One has $|a|\le k+1$, and $\Lambda=k\log v-a\log(-1)$ is nonzero with imaginary part in $[-\pi,\pi]$. When $|1+v^k|<1/2$, the principal logarithm of $-v^k$ equals $\Lambda$ and has magnitude at most $2|1+v^k|$ by its convergent power series around one.

The two-logarithm theorem of Baker and Wüstholz gives $\log|\Lambda|\ge-C d^2\log(2d)\log(2k)$. Indeed the two modified heights are $O(1/d)$: the logarithmic height over this degree-$`d`$ field is $H$ for the unit and zero for $-1$, and both selected logarithms are bounded. The integer linear form has modified height $O(\log(2k))$, and the theorem's constant for two logarithms is $O(d^4\log(2d))$. Summing the resulting lower estimate at all $d$ embeddings gives the claimed $O(d^3\log(2d)\log(2k))$ total error. [Wüstholz's account of the theorem and height normalizations, pp. 5–6](https://assets.cambridge.org/97805218/07999/excerpt/9780521807999_excerpt.pdf#page=6)

At the marked prime, the signed integer norm reduces to the displayed modular product by complete splitting. Its absolute value is at most $2^d\exp((n-1)H)<p/2$ for all large $n$. Thus centered reduction gives precisely its magnitude, including when the signed norm is negative. The error divided by $n-1$ tends uniformly to zero since $d\le\log n$. If Lehmer holds every $H$ is bounded away from zero. Conversely, if Lehmer fails then the infimum of binary growth rates is zero, and the optimizing prefixes have normalized log size tending to zero. The ordinary binary growth comparison bounds $0.44\min(H,\log2)$ by that normalized log size, hence $H\to0$ along the full sequence. This proves both implications. [Convergence of the short minima](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Growth comparison, Theorem 1](https://arxiv.org/pdf/1810.13363#page=2)

There is a direct counting interpretation. Let $A$ be multiplication by $\alpha$ on the integral basis $1,\alpha,\ldots,\alpha^{d-1}$ of its order, acting on the associated real torus $\mathbb R^d/\mathbb Z^d$. Since $A^k+I$ has nonzero determinant, the solutions of $A^k t=-t$ form a finite subgroup of order $|\det(A^k+I)|=A_k$. The cyclic prime product gives that exact count at $k=n-1$, even as the dimension changes.

## An elementary estimate using a few neighboring exponents

The same equivalence can be obtained using at most $d+1$ products and no estimate for linear forms in logarithms. Put $L=n-1$. For $j=0,\ldots,d$ take $k_j$ to be the largest positive integer at most $L$ of 2-adic valuation $j$. They exist for large $n$ since $2^{d+1}\le2n^{\log2}=o(n)$. Each $k_j>L-2^{d+1}$. For any real $\theta$, at most one of these integers can satisfy
```math
         |\exp(2\pi i k_j\theta)+1|<1/(10n).
```
Indeed it would give an odd $a_j$ with $|2k_j\theta-a_j|<1/(10n)$, using $`|e^{2\pi it}+1|\ge 2\,\mathrm{dist}(2t,2\mathbb Z+1)`$. If two such approximations exist, the integer $k_i a_j-k_j a_i$ has absolute value below one. It cannot vanish because the two terms have distinct 2-adic valuations.

Use this at the arguments of all $d$ conjugates, leaving at least one exponent $k$ that avoids every bad arc. For every radius $r\in[0,1]$ the elementary inequality $|1+re^{it}|\ge |1+e^{it}|/2$ follows by minimizing over $r$, or by the triangle inequality $|1+e^{it}|\le|1+re^{it}|+1-r\le2|1+re^{it}|$. Hence every normalized factor $|1+v^k|$ at that $k$ is at least $1/(20n)$. The largest of the $d+1$ values $k_j^{-1}\log A_{k_j}$ differs from $H$ by at most $O(d\log(2n)/(n-2^{d+1}))$. Every underlying norm is again recovered exactly from its centered prime residue. The argument applies to an arbitrary choice of $d$ nonzero complex numbers before the prime reduction and requires no spacing or linear independence among their angles.

## A loss for splitting the minimizing word into residue classes

Write $K_m(u)=|S_m(u)|$ over a characteristic-zero field. Suppose a nonempty signed relation on at most $m$ sites has $t$ occupied coefficients and admits no proper nonempty vanishing signed subsum. For every $1\le a<m$, translate the relation within the $m$ sites so it crosses the cut after $a$. This is possible using its two extreme sites since its occupied span is positive and less than $m$. Both resulting pieces have nonzero values. Joining the two independent parts of widths $a,m-a$ therefore obeys
```math
          K_m(u)\le(1-2^{-t})K_a(u)K_{m-a}(u).
```
For the count, allow arbitrary subsets outside the occupied sites on both sides and compare the two patterns of bits given by the relation's positive and negative parts. Each distinct pair of background values gives a distinct edge between two domain pairs in $S_a(u)\times S_{m-a}(u)$ with the same joined value. The edge displacement is fixed and nonzero. These edges form a forest since the additive group has no torsion. The number of distinct edges is at least $2^{-t}K_a(u)K_{m-a}(u)$, by restoring the occupied sites one bit at a time. The image has at most the number of vertices minus this many edges.

Every nonempty collision contains a signed relation with no proper vanishing subsum. At an exact minimizing width $w$ for nontorsion units, with minimum less than $2^w$, the common gcd of the within-support spacings of all such minimal subsums is consequently one. If that gcd were $g>1$, decompose every signed relation by repeatedly removing one minimal subsum. Each class modulo $g$ would then carry an independent binary endpoint in base $\alpha^g$. Concatenating the class lengths into a single word in this latter base would give a strictly smaller total than their product, by the cut bound. There is a relation in that base at width at most $\lceil w/g\rceil$, obtained by compressing any minimal subsum. This supplies the contradiction. In particular an exact minimizing factor cannot have the form $P_0(T^r)$ for $r>1$, since its degree-$`r`$ residue classes above $\mathbb Q(\alpha^r)$ would be independent. [Finite compression identity](../../solved-conjectures/research/lehmer-mahler-measure/compressing-the-shortest-binary-return-in-a-prime-cycle.md#compression-preserves-the-support-bound-at-the-original-width)

Primitivity alone does not repair a lower bound for the four-term statistic at general high-order marks. Fix $1<\lambda\le2$. The primitive reciprocal polynomials $T^{2\ell}-T^{\ell+1}-T^\ell-T^{\ell-1}+1$ at large fixed primes $\ell$ have $H\to0.25133\ldots$ as $\ell\to\infty$, and a positive contracting root $z=e^{-a_\ell}$ with $a_\ell<2/\ell<\log\lambda$. Their conjugates remain distinct at every positive power. At this contracting conjugate the proposed four-term input $[(1+z^b)(1+z^{mb})]^{\lceil\lambda^b\rceil}$ has logarithm at least $(\lambda z)^b/2$. Every ordinary output has absolute value at most $(1-z)^{-1}$. Thus all sufficiently large indices fail, uniformly in $m$. On each fixed field these native failures transfer to every sufficiently large reducing prime at the original menu widths, since a nonzero difference has log absolute norm $O_\ell(w^2 2^w)=o(\log p)$ at the four-term width $w=\lfloor(\log_2\log p)/2\rfloor$. Such fixed fields have positive-density splitting primes of high order by the same fixed-field argument used to select the marked primes. They provide primitive, positive-growth examples that the four-term test misses for every preassigned $\lambda>1$. This example makes no assertion that these fields minimize at any width. [Annular family, primitivity and radial estimate](a-primitive-reciprocal-family-with-an-explicit-mahler-annulus-count.md) · [Four-term tests](when-four-term-power-tests-force-growth-of-the-ordinary-prime-sums.md)

## Points of exact period and primes of exact multiplicative order

Keep $k=n-1$ and the integral toral automorphism $A$ above. The number $U_k$ of points satisfying $A^k t=-t$ with least period exactly $2k$ obeys
```math
 0\le A_k-U_k\le 2^d\bigl(1+\omega(k)e^{kH/3}\bigr),\qquad
 U_k/A_k=1-O(\exp(-(2/3-o(1))kH)).
```
Here $\omega(k)$ is the number of distinct prime factors. Indeed points with period dividing $k$ have $2t=0$. Every other proper period divides $2k/q$ for some odd prime $q\mid k$. On those points $A^{k/q}t=A^kt=-t$ since $q$ is odd, giving the upper bound by the norms $A_{k/q}$. The house theorem gives $H\gg1/d$, which with $d\le\log n$ makes the error in the single-exponent logarithmic estimate $o(kH)$ uniformly. The $U_k/(2k)$ primitive orbits therefore have the same exponential rate. More exactly, for $k_o$ the odd part of $k$ and $B_j=2^{\dim_{\mathbb F_2}\ker(A^j-I\bmod 2)}$ one has
```math
       U_k=\sum_{q\mid k_o}\mu(q)(A_{k/q}-B_{k/q}).
```
After removing the 2-torsion points, an antiperiodic point at $k$ of period $2j$ satisfies $j\mid k$ with $k/j$ odd, and is antiperiodic at $j$. This gives the formula by ordinary Möbius inversion over the odd divisors. [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

There is also an exact-order statistic using ordinary finite residues and integer gcds. For $N=2k>2$ put
```math
    C_N=\left[\prod_{y\in Y}\Phi_N(y)\right]_p,\qquad
    D_N=C_N\big/\prod_{\ell\mid N,\ \ell\ {\rm prime}}
                                  \ell^{v_\ell(C_N)} .
```
The values are positive integers for large widths. The identity
```math
       \Phi_{2k}(T)=\prod_{q\mid k_o}(1+T^{k/q})^{\mu(q)}
```
computes the modular product using only products and inverses of two-term sums. Every denominator is nonzero since the corresponding native norm is a nonzero integer of magnitude below $p/2$. Use prime ideals of the full ring of integers $\mathcal O_K$ of $K=\mathbb Q(\alpha)$, with the residue-field size as ideal norm. Then $D_N$ is exactly the product of the norm contributions from prime ideals dividing $\Phi_N(\alpha)$ at which $\alpha$ reduces to an element of multiplicative order $N$. It satisfies
```math
  \log D_N
    = \varphi(N)H+
      O\big(2^{\omega(N)}d^3\log(2d)\log(2N)+d\log N\big).
```
Consequently $\log D_N/\varphi(N)=H(1+o(1))$ uniformly, including if $H\to0$. This is another equivalence to Lehmer: the positive lower bound sought is on $\log D_N/\varphi(N)$. Unconditionally $D_N>1$ and $D_N\equiv1\bmod N$ for all large $n$. In particular every such marked unit has a secondary finite-field reduction of exact multiplicative order $2(n-1)$. These secondary finite fields may be extension fields of their prime fields.

For the size of $C_N$, apply the single-exponent norm estimate at every $k/q$ in the displayed identity. Since $\sum_{q\mid k_o}\mu(q)k/q=\varphi(2k)$ this gives the estimate with error $O(2^{\omega(N)}d^3\log(2d)\log(2N))$ prior to removing factors above $N$. The native norm of $\Phi_N(\alpha)$ is positive since $N>2$ and all real values of $\Phi_N$ are positive. It is below $p/2$ since $\varphi(2k)\le k$, $H\le(25/44)\log2$, and the error is $o(n)$. Here $2^{\omega(N)}=O_\epsilon(N^\epsilon)$ follows by absorbing the finitely many rational primes smaller than $2^{1/\epsilon}$. Thus the centered residue $C_N$ recovers precisely the integral norm.

To bound the excluded valuation fix a prime ideal above a rational prime $\ell\mid N$, with valuation normalized to value group $\mathbb Z$, ramification index $e$ and residue degree $f$. Write $N=s\ell^a$ with $(s,\ell)=1$ and $a\ge1$. If the ideal divides $\Phi_N(\alpha)$ then the reduction of $\alpha$ has exact order $s$ by $\Phi_N\equiv\Phi_s^{\varphi(\ell^a)}\bmod\ell$. The valuation of $\Phi_N(\alpha)$ equals
```math
 v((1+T)^\ell-1)-v(T),\qquad T=\alpha^{s\ell^{a-1}}-1 .
```
Indeed every other factor in $(\alpha^{s\ell^a}-1)/(\alpha^{s\ell^{a-1}}-1)$ reduces to a nonzero element at an element of order $s$. Write $v_0=v(T)\ge1$. In the binomial expansion the two possible terms of lowest valuation have valuations $e+v_0$ and $\ell v_0$. Unless $(\ell-1)v_0=e$, the increment is thus at most $e$. If equality holds in this exceptional comparison, every previous powering step from $\alpha^s$ had valuation strictly below $e/(\ell-1)$ and multiplied that valuation by $\ell$. Thus $\ell^{a-1}\le e/(\ell-1)$, $e\ge\ell-1$ and $\ell^a\le2e$. Also $s\le\ell^f-1\le \ell^{d/(\ell-1)}\le2^d$. This forces $N\le2d2^d$, impossible here since $d\le\log n$ and $N=2(n-1)$. All the excluded valuations are therefore at most $e$. Their total norm contribution has log at most $d\sum_{\ell\mid N}\log\ell\le d\log N$.

At all remaining ideals the residue characteristic is coprime to $N$ and the reduced root of $\Phi_N$ has exact order $N$. Each contributing ideal norm is therefore one modulo $N$, as is their product $D_N$. For the relative estimate use $\varphi(N)\ge\sqrt{N/2}$, $H\gg1/d$, and $2^{\omega(N)}=O(N^{1/4})$. These give $o(\varphi(N)H)$ for the total error. The whole argument works simultaneously at the same marked unit for every integer $j$ in $[n/2,n-1]$ with $N=2j$. The resulting primitive prime ideals are disjoint for distinct $j$ since their residue orders differ. At least $\lfloor n/2\rfloor/d$ distinct secondary rational primes appear across these orders for all sufficiently large $n$, since each rational prime has at most $d$ prime ideals above it.

At the three finite examples in the prescribed-mark construction, the common polynomial is $T^2+T-1$ and the other modular root is $-1-x$. The signed residues before taking absolute values and the exact cyclotomic products are as follows. These small widths are direct computations.

| $n$ | Prescribed $p$ | Prescribed $x$ | Signed product at $n-1$ | $N$ | $C_N=D_N$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 21 | 2097169 | 234275 | 15129 | 40 | $41^2$ |
| 22 | 4194409 | 749395 | -24476 | 42 | $211$ |
| 23 | 8388841 | 1280530 | 39605 | 44 | $89^2$ |

For instance the last column can also be checked by taking the resultant of $T^2+T-1$ and the corresponding cyclotomic polynomial. Each displayed prime norm factor is one modulo its indicated order.

## Independent products of the ordinary two-term sums

There is an unconditional exponential product already on the secondary fields of every marked unit. Put $m=\lfloor n/2\rfloor$. Choose one ideal of exact order $2j$ at each $\lceil n/2\rceil\le j<n$, as above. Its norm is at least $2j+1\ge n+1$. The squarefree product of these ideals has norm at least $(n+1)^m$. The product of their distinct underlying rational primes is at least $(n+1)^{m/d}\ge\exp((1/2-o(1))n)$ since the sum of residue degrees above any rational prime is at most $d$. Keeping just one ideal for each distinct rational characteristic also leaves at least $m/d$ ideals of norm at least $n+1$. Their joint reduction preserves all ordinary binary distinctions at width $n$. A nonzero difference has absolute norm at most $n^d e^{(n-1)H}$, whose logarithm is at most $((25/44)\log 2+o(1))n<n/2-o(n)$, whereas divisibility by every retained ideal would force a larger norm. Thus the joint additive image in these secondary fields is precisely the original labeled partition. Its own size remains the question about ordinary subset sums.

For every fixed $\epsilon>0$ there is an absolute-in-the-field constant $C_\epsilon$ such that in a degree-$`d`$ nontorsion unit field with $H\le1$, at most $C_\epsilon(1+d)^{3+\epsilon}$ positive indices $j$ fail to have a prime ideal where the unit has exact order $2j$ and $1+\alpha^j$ vanishes. Indeed the possible failures of the valuation bound above $\ell\mid2j$ cost at most $d(d+1)$ exceptional indices in total, even without $2j>2d2^d$. At each prime ideal with $\ell-1\le e\le d$, the residue order $s$ is fixed. The strictly increasing sequence $v(\alpha^{s\ell^b}-1)$ can equal $e/(\ell-1)$ for at most one $b$, so this ideal can cause an excess valuation in only one $\Phi_{s\ell^{b+1}}$. There are at most $d$ ideals for each of the primes $\ell\le d+1$. For all other $2j$, the same norm calculation gives
```math
 \log D_{2j}\ge \varphi(2j)H
   -O\big(2^{\omega(2j)}d^3\log(2d)\log(2j)+d\log(2j)\big).
```
This statement here is in the native field, with $D_{2j}$ the part of the positive norm prime to $2j$. Uniformly $H\gg_\eta (1+d)^{-\eta}$ for every fixed $\eta>0$ by Dobrowolski. Also $2^{\omega(2j)}\ll_\eta j^\eta$ and $\varphi(2j)\gg_\eta j^{1-\eta}$, the last by $\varphi(r)\ge r/2^{\omega(r)}$. Taking $\eta$ sufficiently small in terms of $\epsilon$ makes the right side strictly positive for $j\ge C_\epsilon(1+d)^{3+\epsilon}$. The bounded indices and the exceptional ramified ones account for the claimed total. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

The binomials $1+\alpha^j$ at all indices with such an ideal are jointly multiplicatively independent, including modulo roots of unity. In any finite multiplicative relation inspect the largest index with a nonzero exponent. At its chosen primitive ideal the binomial there has positive valuation, and every smaller binomial has zero valuation because exact order $2j$ excludes $\alpha^i=-1$ for $0<i<j$. This contradicts the relation. In particular the fair random product
```math
           V(\alpha)=\prod_{j=1}^{n-1}(1+\alpha^j)^{\epsilon_j},
              \qquad \Pr(\epsilon_j=0)=\Pr(\epsilon_j=1)=1/2
```
has maximum atom at most $2^{-(n-1)+C_\epsilon(1+d)^{3+\epsilon}}$. Condition on all bits outside the independent set to get this bound. These prescribed binomials each have just two occupied sites. For comparison, a larger alphabet of arbitrary ordinary words permits many independently prime-labeled factors. [Independence for unrestricted ordinary inputs](which-primes-can-label-multiplicatively-independent-ordinary-subset-sums.md)

At every prescribed primary prime the independent binomials from a shorter prefix keep all their subset products distinct after reduction. More precisely, take any fixed $0<a<1$ and $m=\lfloor a\sqrt{2\log p/H}\rfloor$. For two different native products at indices $j\le m$ their nonzero difference has logarithmic absolute norm at most
```math
               (m+1)d\log2+\tfrac12 m(m+1)H<\log p
```
for large $n$. Use $H\gg1/d$ and $d\le\log n$ for the lower-order term. Therefore all but $O_\epsilon((1+d)^{3+\epsilon})$ indices of this prefix give a multiplicatively dissociated set in the primary prime field. In particular the original $n-1$ binomials have at least $\exp((a\log 2-o(1))\sqrt{2\log p/H})$ subset products at every such input.

For almost all primes there is a much larger primary count using the whole word. Work in $2^n<p<2^{n+1}$ with the dictionary of all nonconstant monic irreducible factors of signed hosts of degree at most $\log n$ and nonzero constant coefficient. Its size is $n^{O(1)}$. Consider its nontorsion unit factors of log measure at most one. For one factor and two independent fair tapes the excess of the modular collision probability at any reducing root over the native collision probability is caused only by primes dividing the nonzero integral norm of the difference of the two products. Its log magnitude is $O(dn+n^2)$ by the preceding bound at $m=n-1$. Thus the number of dyadic prime divisors per nonzero difference is $O(n)$, uniformly. Sum over possible reducing primes first, then average the tapes and sum the polynomial-size dictionary. This bounds by $n^{O(1)}$ the sum over primes and factors of the maximum excess over any reducing root (with empty maximum zero). Consequently, for any fixed $A>2$ there is $B=B(A)$ such that outside $O(2^n/n^A)$ primes, simultaneously at every eligible root of every such factor,
```math
  \Pr(V(x)=V'(x))
       \le 2^{-(n-1)+C_\epsilon(1+d)^{3+\epsilon}}+n^B/2^n .
```
Cauchy–Schwarz gives the reciprocal as a lower bound on the number of distinct subset products. In particular at $d\le\log n$ the original product support is $p^{1-o(1)}$ outside that exceptional set. If $d^{3+\epsilon}=O(\log n)$ it is at least $p/n^{O(1)}$.

One may incorporate this last bound into the deterministic prime choice while keeping the original objective. Use the permitted cap $w\le\sqrt{\lceil\log\log(n+3)\rceil}$. At each possible prefix width require the candidate prime to pass the original splitting and order conditions and also require that every eligible multiplier attaining the short minimum have at least $2^n/n^{B+3}$ full-width binomial subset products. The additional requirement is a test of finite sets at that prime. For each fixed sufficiently large $w$, the originally passing primes have positive fixed relative density in every large dyad. Their short minimizers have log measure at most $(25/44)\log2$, degree less than $w$, and a factor in the dictionary. The exceptional set above has relative density tending to zero, so there are still passing primes at each fixed such $w$. The maximal passing width tends to infinity. The earlier proof that the ordinary additive support tends to the infimum in normalized logarithmic scale uses only the original conditions and therefore applies to this strengthened selection. The same truly minimizing marks thus have almost $p$ distinct products of the $n-1$ two-term sums, within a polynomial in $\log p$. The elementary factors live in the ordinary additive word. Their products can have coefficient multiplicities and large degrees when expanded as polynomials in the original multiplier.
