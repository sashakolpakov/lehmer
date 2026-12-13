# Counting failing weighted multipliers in a group of finite rank

For a nontorsion algebraic unit $z$, write $D_a(z)$ for the largest number of positions among $1,z,\ldots,z^{a-1}$ one can retain with total weight at most one at every subset sum. Each nonempty subset $S$ contributes $2^{-|S|}$, and the empty subset contributes zero. Let $G_a$ be the squarefree integer polynomial whose roots are the units with $D_a(z)\le\lfloor\delta a\rfloor$, where $0<\delta<1/12$ is fixed. The finite catalogue theorem gives $\ln M(z)\le H_0=12(\ln2)\delta$ at every root, where $M$ is Mahler measure. [Catalogue theorem and its prime-field interpretation](the-polynomial-of-all-failing-weighted-power-masks.md)

Fix a finite-dimensional rational subspace $V$ of $\overline{\mathbb Q}^{\times}/\mu_\infty$, the multiplicative group modulo all roots of unity. Its inverse image allows all roots, integer powers, products and root-of-unity multiples of a fixed finite list. The number of distinct complex roots of $G_a$ whose classes lie in $V$ is
```math
                        c(V,\delta)a^2+O_{V,\delta}(a\ln(2a)).          \tag{1}
```
The coefficient has the explicit formula (3) below and is rational when $\delta$ is rational. There is also a criterion allowing $V$ to change with $a$. To prove the uniform positive fraction, it suffices to capture all but $o(a^2)$ roots of $G_a$ in subspaces of one fixed finite dimension along an unbounded sequence of widths. The choice of $V$ at one width may depend on its entire catalogue.

## A finite list giving each root exactly once

Choose representatives of generators of $V$ and a number field $K$ containing them. Put $A=K(\mu_\infty)$. Each unit $\beta$ whose class belongs to $V$ has a positive power in $A$. The finite extension $A(\beta)/A$ is Galois. Its automorphisms multiply $\beta$ by a subgroup of roots of unity of order $j=[A(\beta):A]$, since all roots of unity already lie in the ground field. Thus $\gamma=\beta^j\in A$. The binomial equation and scalar extension from $\mathbb Q(\gamma)$ to $A$ give
```math
    [\mathbb Q(\beta):\mathbb Q(\gamma)]=j,\qquad
    \ln M(\beta)=\ln M(\gamma).
```
The measure equality uses $h(\gamma)=j h(\beta)$ for absolute logarithmic height $h$.

There is $c_K>0$ such that $h(\gamma)\ge c_K$ for every nontorsion element of $A$. Indeed each belongs to $K(\mu_s)$ for some $s$, an abelian extension of the fixed number field $K$. The relative height bound there has relative degree one and a constant uniform in $s$. Consequently the set $\mathcal S$ of nontorsion units $\gamma\in A$ whose class lies in $V$ and whose log measure is at most $H_0$ is finite. Their degrees are at most $H_0/c_K$, and the coefficients of their monic minimal polynomials are bounded by $2^{\deg\gamma}e^{H_0}$. [Amoroso and Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

For each $\gamma\in\mathcal S$ let $g_\gamma$ be the largest integer $q$ for which $\gamma$ has a $`q`$th root in $A$. Such a $q$ is at most $h(\gamma)/c_K$. The set of possible $q$ is closed under taking least common multiples. In fact if two roots exist, choose a common root of degree the least common multiple in $\overline{\mathbb Q}$. Its powers giving the two specified root degrees belong to $A$ up to roots of unity. Those two exponents are coprime, and Bézout gives the common root in $A$. Thus all the possible $q$ are divisors of $g_\gamma$.

All $j$ roots of $T^j=\gamma$ have degree $j$ over $A$ exactly when $(j,g_\gamma)=1$. Indeed if their common degree is $l<j$, the automorphism calculation gives $l\mid j$ and $\beta^l\in A$, exhibiting a $`(j/l)`$th root there. Conversely a common prime divisor $q$ of $j$ and $g_\gamma$ gives $\beta^{j/q}\in A$. This proves that the pairs $(\gamma,j)$ with $(j,g_\gamma)=1$ enumerate without repetition all the roots under the measure cutoff and in the specified subspace, before imposing the weighted test.

## The exact contribution of one root degree

For a fixed $\gamma$ let $B_m$ be its largest passing mask with the empty subset **included** with weight one at zero. It satisfies $1\le B_m\le m$ for $m\ge1$. Restriction and rescaling give $B_{m+n}\le B_m+B_n$. Also $`B_{m+1}-B_m\in\{0,1\}`$. Put $b=\lim_m B_m/m=\inf_m B_m/m$. [Full and nonempty weights](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#recovering-the-limiting-density-when-the-empty-word-is-omitted)

For $\beta^j=\gamma$ of degree $j$ over $A$ and $j\le a$, put $m=\lfloor a/j\rfloor$ and $s=a-mj$. The powers at indices in one class modulo $j$ are a scalar multiple of the first $m$ or $m+1$ powers of $\gamma$. Powers $1,\beta,\ldots,\beta^{j-1}$ are independent over $\mathbb Q(\gamma)$, so two words have the same endpoint exactly when their endpoints agree separately in every class. The full endpoint masses therefore multiply. The optimum full mask size is exactly $Q=(j-s)B_m+sB_{m+1}$. In particular all $j$ roots have identical weighted ranks. At $j\ge a$ the full list is independent.

For the nonempty optimum one has $Q\le D_a(\beta)\le Q+C_m$, uniformly in $a,j$ at each fixed $m$. Every class violating the full cap has a full endpoint of mass at least $1+2^{-(m+1)}$ by the dyadic weights. If $N$ classes violate it, multiplying their maximum full masses gives at least $(1+2^{-(m+1)})^N$. Every full mass of a passing nonempty mask is at most two, including the zero endpoint. Thus one may take $C_m=(m+1)\lfloor\ln2/\ln(1+2^{-(m+1)})\rfloor$. This accounts for all zero sums in the nonempty convention.

With $u=j/a$, the ratio $Q/a$ is exactly
```math
 F_\gamma(u)=((m+1)u-1)B_m+(1-mu)B_{m+1},\qquad
     \frac1{m+1}\le u\le\frac1m.                                      \tag{2}
```
This continuous function is at least $b$, since the total number of sites is $(j-s)m+s(m+1)$. It tends to $b$ at zero. The slope of each piece is $B_m-m(B_{m+1}-B_m)$. A zero slope requires $B_m=m$ and $B_{m+1}=m+1$, in which case the piece has constant value one. Thus level $\delta$ has only finitely many crossings on each closed subinterval away from zero.

For an example with a strict difference between the two ranks, let $\gamma$ be the real root of $T^3+T+1$ and let $\beta^2=\gamma$. The cubic is irreducible and $\gamma<0$, so the extension has degree two over the real field $\mathbb Q(\gamma)$. On the four sites at $\gamma$ the only nonzero signed relations are the two signs of the cubic. The zero fiber has full weight $9/8$ and the largest nonzero full fiber has weight $9/16$. The first three powers are independent, so $B_4=3$. At eight sites for $\beta$ the full optimum is six. Using all eight gives nonempty weight $(9/8)^2-1=17/64$ at zero and at most $(9/8)(9/16)=81/128$ elsewhere. Hence the nonempty optimum is eight.

## The coefficient and the critical case

The coefficient in (1) is
```math
 c(V,\delta)=\sum_{\gamma\in\mathcal S}
        \frac{\varphi(g_\gamma)}{g_\gamma}
                \int_{\{0\lt u<1:\ F_\gamma(u)<\delta\}} u\,du .          \tag{3}
```

If $b>\delta$, the full optimum already exceeds the rank cutoff at every $j$. If $b=\delta$, a root can count only when $Q=\delta a$. If $s>0$, both $B_m=\delta m$ and $B_{m+1}=\delta(m+1)$ would be necessary, since both sizes occur. Their difference would be a noninteger. Thus $j\mid a$ and all such roots of this seed together number at most $\sum_{j\mid a} j\le a(1+\ln a)$.

Suppose $b<\delta$. Choose $m_0$ with $B_{m_0}/m_0<\delta$. Partition each index class modulo $j$ into disjoint $m_0$-site blocks and a remainder. If a passing nonempty mask violates the full cap on $N$ blocks, multiplying their offending full endpoint masses yields some full mass at least $(1+2^{-m_0})^N$, even if there are extra coincidences in the sum of their endpoints. Hence $N$ is bounded in terms of $m_0$ alone. It follows that
```math
 D_a(\beta)\le (B_{m_0}/m_0)a+(m_0-1)j+O_{m_0}(1).
```
Choose a fixed rational $c>0$ sufficiently small. Every permitted $j\le ca$ then gives $D_a(\beta)<\delta a$ for all large $a$, and $F_\gamma<\delta$ on $(0,c]$ after decreasing $c$ if necessary.

On $[c,1]$ there are only finitely many linear pieces, hence bounded $C_m$. Since each piece meeting the cutoff has nonzero integer slope, the tests $D_a(\beta)\le\lfloor\delta a\rfloor$ and $F_\gamma(j/a)<\delta$ differ at only $O_{\gamma,\delta}(1)$ indices $j$. Each index contributes at most $a$ roots. The set of indices satisfying the latter inequality is cut out by a finite union of intervals in $j/a$, including the interval at zero. On each interval ordinary summation in residue classes modulo $g_\gamma$ gives $`a^2(\varphi(g_\gamma)/g_\gamma)\int u\,du+O_{\gamma,\delta}(a)`$. For rational $\delta$ all interval endpoints are rational by (2). This proves (1) and (3). A seed contributes a strictly positive coefficient exactly when $b<\delta$.

## Allowing the group to change with the width

Suppose the uniform positive-fraction problem fails. For every fixed $0<\delta<1/12$ and integer $R\ge0$ one can choose $R+1$ multiplicatively independent nontorsion units $\alpha_i$ with $\ln M(\alpha_i)<\delta\ln(3/2)$. Indeed failure supplies units with positive log measure arbitrarily close to zero. Given the previously chosen units, put them in a fixed field $K$. If $\alpha^q\in K$ for some positive $q$, the relative conjugates over $K$ differ by roots of unity. Thus $\eta=N_{K(\alpha)/K}(\alpha)$ is nontorsion and $h(\eta)=[K(\alpha):K]h(\alpha)\le\ln M(\alpha)$. The heights of nontorsion units in $K$ have positive minimum when that set is nonempty. A sufficiently small next unit has no nonzero power in $K$ and is independent of its predecessors modulo torsion. [Independent small units and the finite-group criterion](../../research/lehmer-mahler-measure/exceptional-binary-multipliers-outside-bounded-rank-multiplicative-progressions.md#independent-families-of-algebraic-sources) · [Equivalence for weighted masks](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

For each $\alpha_i$ the number of possible length-$`m`$ subset sums is at most $(6m)^{\deg\alpha_i}M(\alpha_i)^{m-1}$. A full passing mask of size $k$ needs at least $(3/2)^k$ distinct endpoints, by summing its weights. Hence its limiting full density is at most $\ln M(\alpha_i)/\ln(3/2)<\delta$. Apply (3) on its own line with $K=\mathbb Q(\alpha_i)$. The element $\gamma=\alpha_i$ appears in the finite list and gives a positive coefficient. Thus each of the $R+1$ lines contributes at least $`c_*a^2`$ roots for all sufficiently large $a$, with $`c_*>0`$ common to this finite collection.

A rational subspace of dimension $R$, chosen even after the roots at width $a$ are given, can contain at most $R$ of these independent lines. Its intersection with any remaining line contains no nontorsion class. At least $`c_*a^2`$ roots are therefore outside it. Conversely a uniform positive fraction gives some sufficiently small $\delta>0$ for which all catalogues are empty. This proves the stated criterion. Establishing the required bound for some $R,\delta$ remains open.

## An exceptional set that can be removed directly in the prime group

Let $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Fix $R\ge1$ and $0\le\eta<1/((R+1)(R+2))$. Permit arbitrary generators $z_1,\ldots,z_R\in\mathbb F_p^\times$, chosen separately at each prime. They cover every residue $y$ satisfying
```math
             y^u=\prod_{h=1}^R z_h^{v_h},\qquad
             1\le u\le p^\eta,\qquad |v_h|\le p^\eta .                 \tag{4}
```
It suffices to show that for some fixed $0<\delta<1/12$ a choice of these generators covers all but $o(a^2)$ eligible multipliers with $D_a(y)\le\delta a$ at every sufficiently large prime. The following stronger contrapositive quantifies where this criterion would fail.

If the uniform positive fraction fails, fix any $\epsilon>0$ and $\delta$ in the stated range. In every sufficiently large dyad $X=2^{n-1}<p\le2X$, at least an $\exp(-a^\epsilon)$ fraction of its primes have the following property. For **each choice** of (4) there are $\gg a^2$ multipliers outside its covered set with order greater than $\sqrt p\exp(-a^\epsilon)$ and rank less than $\delta a$. For each choice a whole one of $R+1$ prescribed families survives. The surviving family can depend on the choice. The implied constant can depend on the fixed parameters and source units.

Use the independent units $\alpha_i$ chosen above, $1\le i\le R+1$, and take one fixed normal field $F$ containing every conjugate of all these units. Choose $c>0$ so small that the tile estimate above gives $D_a(y)<\delta a$ for every $y^j=\bar\alpha_i$, $1\le j\le ca$. This upper bound also holds on reduction. All native coincidences on the fixed tiles persist, and the bound on the number of violating tiles uses only multiplication of their full masses. Write $U=\lfloor ca\rfloor$ and take a fixed $0<s<\min(1,\epsilon)$. Let $L$ be the least common multiple of all integers up to $U$ whose prime factors are at most $U^s$. Then $\ln L=O_s(U^s)$. Adjoin to $F$ the $`L`$th roots of unity and the $`L`$th roots of every conjugate of all the seeds. The smooth-index splitting estimate gives a prime fraction $\exp(-O(U^s))$ in the dyad splitting completely in this growing normal field. Its proof applies to the finite list: each additional fixed conjugate multiplies both the degree bound and the root-discriminant bound by at most $L$. The resulting estimates $\ln [E:\mathbb Q],\ln\mathrm{rd}(E)=O(U^s)=o(\ln n)$ retain the same relative-error prime count. [Smooth splitting estimate and its discriminant and exceptional-zero bounds](realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#smooth-dilation-indices-and-the-frequency-of-quadratic-amplification)

Choose one common reduction place at such a prime. Enforce $\mathop{\mathrm{ord}}_p(\bar\alpha_i)>\sqrt{2X}\exp(-a^\epsilon)$ for all $i$ by discarding the primes dividing some $N_{F/\mathbb Q}(\alpha_i^e-1)$ up to that order. Summing the log norms $O_F(e+1)$ loses a fraction $O(\exp(-2a^\epsilon)+X^{-1/2})$. For each seed, all $j$ roots of $y^j=\bar\alpha_i$ are available for every $j\le U$ with prime factors at most $U^s$. Their order is at least that of the seed, and lists at different $j$ for the same seed are disjoint since a repeated root would have order at most $U$. The sum of these $j$ is asymptotic to $\rho(1/s)U^2/2$ by the fixed-parameter smooth-number estimate, where $\rho$ is the Dickman function. [Weighted smooth count, equation (4)](realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#smooth-dilation-indices-and-the-frequency-of-quadratic-amplification)

Finally, put $T=\lceil(2X)^\eta\rceil$. If (4) met all the seed families, choose one such $y_i$ with $y_i^{j_i}=\bar\alpha_i$ from each. The $(R+1)$ by $R$ matrix of the exponents $v_{ih}$ admits a nonzero integer vector $(t_i)$ in its left kernel with $\max |t_i|\le R!T^R$. Indeed for rank $l>0$ take $l$ independent columns, $l$ independent rows on them and one extra row. The signed maximal minors of those $l+1$ rows give the vector, extended by zeros. If the rank is zero take a coordinate vector. Raising the covered equations to these powers and multiplying cancels every generator. Raising the resulting relation to $\prod_i j_i$ gives
```math
       \prod_i\bar\alpha_i^{e_i}=1,\qquad
       e_i=u_it_i\prod_{h\ne i}j_h,\qquad
       0<\max_i |e_i|\le B=R!T^{R+1}U^R.
```
Every corresponding native product differs from one by multiplicative independence. Each nonzero integral norm of this difference has log absolute value $O_F(B+1)$ by multiplication over the archimedean embeddings, with the seeds fixed units. Taking the product over the $O_R((B+1)^{R+1})$ possible vectors excludes $O((B+1)^{R+2}/\ln X)$ primes. This is $X^{\eta(R+1)(R+2)+o(1)}$ or less, negligible against the splitting count. At all remaining primes every progression (4) misses a whole family. The two deletions together leave at least the claimed fraction for large $a$. This proves the prime-group criterion with the prescribed width and count. [Generator elimination for binary support exceptions](../../research/lehmer-mahler-measure/exceptional-binary-multipliers-outside-bounded-rank-multiplicative-progressions.md)
