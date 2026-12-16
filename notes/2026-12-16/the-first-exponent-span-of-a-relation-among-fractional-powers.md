# The least exponent span of a relation among fractional powers

Let $\alpha$ be a nontorsion algebraic unit, $d=[\mathbb Q(\alpha):\mathbb Q]$, and $H=d\,h(\alpha)=\ln M(\alpha)$. Write $K=\mathbb Q^{\rm ab}=\mathbb Q(\mu_\infty)$, $E=K(\alpha)$ and $D=[E:K]$. Choose compatible powers $\alpha^t$ for $t\in\mathbb Q$. A term with exponent $t$ has the form $c\zeta\alpha^t$, with $c\in\mathbb Q^\times$ and $\zeta$ a root of unity. A relation is a vanishing sum of terms. It is nondegenerate if no nonempty proper subsum vanishes. Its span is the difference between its greatest and least exponent.

Let $w$ be the largest positive integer $m$ with $\alpha^{1/m}\in E$. This integer exists. Among all nondegenerate relations of positive span the **least span** is

~~~math
                   s(\alpha)=\frac{D}{w}.                              \tag{1}
~~~

More precisely, for a nondegenerate relation of positive span $\Delta$, let $Q$ be the least common denominator of its exponent differences. Then

~~~math
 Q\mid w,\qquad Q\Delta\ge D,\qquad
 H\Delta\ge\frac{d}{1.4\cdot10^{42}}
             \left(\frac{\ln\ln(5D)}{\ln(2D)}\right)^4
             >10^{-45}.                                                \tag{2}
~~~

These bounds are independent of the number of terms and of the sizes of the rational coefficients. They give a uniform exponential estimate for ordinary subset sums in a prime cyclic group whenever a relation is observed in any fixed interval of exponents. The interval bounds their **differences**, so its location can vary.

## Proof of the least-span formula

The exponents $t$ for which $\alpha^t\in E$ form an additive subgroup containing $\mathbb Z$. If it contains $a/b$ in lowest terms, Bézout's identity puts $1/b$ in the subgroup. For any admissible $m$ we have $K(\alpha^{1/m})=E$ and $h(\alpha^{1/m})=H/(dm)$. The relative height estimate with abelian degree $D$ therefore gives

~~~math
 m\le 1.4\cdot10^{42}\,\frac{HD}{d}
             \left(\frac{\ln(2D)}{\ln\ln(5D)}\right)^4.                \tag{3}
~~~

The denominators are bounded and their least common multiple is attained by Bézout. The subgroup is exactly $w^{-1}\mathbb Z$. Formula (3) uses the explicit constant in Rovera's recent preprint. An unspecified absolute constant suffices for the qualitative statements. [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2)

For any finite relation choose a positive common denominator $L$ and put $\gamma=\alpha^{1/L}$. The extension $E(\gamma)/E$ is Galois and its group embeds into $\mu_L$ by $\sigma\mapsto\sigma(\gamma)/\gamma$. Each term is a character eigenvector. Two terms have the same character exactly when their quotient is in $E$, or equivalently when their exponents differ by an element of $w^{-1}\mathbb Z$. The distinct character spaces are linearly independent over $E$, as follows by the character projections. Nondegeneracy therefore puts all terms in a single coset of $w^{-1}\mathbb Z$. This proves $Q\mid w$.

Factor out the smallest power of $\alpha$ in the relation and group equal exponents. Every grouped coefficient is a nonzero element of $K$, since its terms form a nonempty proper subsum. This gives a polynomial over $K$ of degree $Q\Delta$ vanishing at $\alpha^{1/Q}$. Since $Q\mid w$, the root generates $E$ over $K$, whence $Q\Delta\ge D$. Taking $m=w$ in (3) proves the main lower bound of (2). For the numerical bound use $\ln\ln(5D)>0.47$, $D\le d$, and $\inf_{x\ge1}x/(\ln(2x))^4=e^4/(2\cdot4^4)$.

For attainment take the minimal polynomial of $\alpha^{1/w}$ over $K$. Its degree is $D$ and its constant term is nonzero. Expand each nonzero coefficient as a finite rational linear combination of roots of unity, using a cyclotomic field containing all the coefficients. Substituting $\alpha^{1/w}$ now gives a relation of span $D/w$. Partition its terms into minimal vanishing subsums. Some subsum crosses exponents, since each grouped coefficient is nonzero. The lower bound just proved forces this subsum to have the full span $D/w$. This proves (1), including the existence of a minimizing relation.

## Ordinary binary subset sums at the original multiplier

Write $n=\lceil\log_2p\rceil$, $Y_n(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$, and $g=\ln Y_n(x)/n$. Use the following finite-field test. Take $2\le k\le n/(\ln n)^2$, integers $|a_i|\le n^4$, $1\le b_i\le n^4$, elements $y_i\in\mathbb F_p^\times$ with $y_i^{b_i}=x^{a_i}$, and nonzero integers $|c_i|\le p^{(1-(\ln n)^{-1/2})/k}$. Suppose $\sum_i c_i y_i=0$ is nondegenerate, with positive span $\Delta$ of the $a_i/b_i$. On a density-one set of primes, simultaneously for all these data, the following hold.

* For each fixed $A>0$, $\Delta\le A$ and $\operatorname{ord}_p(x)\ge n$ imply $Y_n(x)\ge \exp(c(A)n)$ for some $c(A)>0$. In particular one can take $A=1$ while allowing $k$ to grow through its full range.
* Along sequences with $\operatorname{ord}_p(x)\ge n$ and $\Delta\to\infty$, one has $g\ge(9/4-o(1))(\ln\ln\Delta/\ln\Delta)^3$.
* If $\operatorname{ord}_p(x)>2n^2$ and either $\Delta\le 10^{-45}$ or $Q>C(\ln(2n))^4$ for a sufficiently large absolute $C$, then $Y_n(x)>\sqrt p/(\sqrt{\ln p}\,\ln\ln p)$. Here $Q$ is computed directly from the rational exponent differences in the observed modular relation.

Indeed the simultaneous norm sieve lifts each such modular relation at a marked root to a nondegenerate relation at its algebraic source. Each lifted term is a root-of-unity twist of the corresponding power. When $g$ is sufficiently small and $\operatorname{ord}_p(x)\ge n$, the measured-rate inverse gives a nontorsion source of degree $d<n$ with $H\le g+O(e^{-c_0/g})$ for absolute $c_0>0$. Now (2) rules out $g\to0$ at bounded $\Delta$. At growing $\Delta$ it suffices to consider a sequence with $g\to0$. Finiteness in bounded degree gives $d\to\infty$, while (2) yields $d\ll H\Delta(\ln(2d))^4$ and hence $\ln d\le(1+o(1))\ln\Delta$. Louboutin's bound for $H$ gives the second assertion because $t\mapsto\ln t/t$ decreases for $t>e$. [Simultaneous lifting and measured-rate inverse](what-one-rational-relation-among-many-fractional-powers-forces-at-the-original-multiplier.md#transferring-many-fractional-readings-at-once) · [Louboutin's degree bound](https://doi.org/10.4064/aa-86-4-325-342)

Under the square-root upper threshold the inverse instead gives a source with $d<n$ and $H<1$. The order bound excludes cyclotomic sources. Then $H\Delta>10^{-45}$ and (3) gives $Q\le w\ll(\ln(2n))^4$. This proves the third assertion by contraposition. [Inverse at the square-root threshold](../2026-12-11/when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold)

## What a fixed span makes finite

Fix $A>0$ and a height ceiling $H_0$. The nontorsion units with $s(\alpha)\le A$ and $H\le H_0$ form an effectively finite set. Inequality (2) bounds $d$ effectively since $d/(\ln(2d))^4\to\infty$. The coefficient of degree $d-j$ in the minimal polynomial has absolute value at most $\binom dj e^{H_0}$. For each resulting candidate, (3) bounds the radical indices to test. Both $D$ and the condition $\alpha^{1/m}\in K(\alpha)$ can be read in a finite Galois group. Choose a finite normal field $N$ containing $\alpha$, the chosen radical, and $\mu_m$. The group over $K$ acting on $N$ is the commutator subgroup of $\operatorname{Gal}(N/\mathbb Q)$ because its fixed field is $N\cap K$. Thus $D$ is the orbit length of $\alpha$ under that subgroup, and the radical belongs to $K(\alpha)$ precisely when the stabilizer of $\alpha$ fixes it.

The least span can also be observed at finite primes. Fix $\alpha$, and let $s_p(x)$ be the least positive span in the finite-field test above, with value infinity for an empty set. On a density-one set of primes, every root $x$ of the minimal polynomial of $\alpha$ satisfies $s_p(x)\ge s(\alpha)$. This follows by applying the norm sieve to just that polynomial, whose fixed height changes only the constant in its norm estimate. In the other direction choose a finite normal field containing $\alpha$ and all the terms of one minimizing relation from (1). Each term $\zeta\alpha^{a/b}$ satisfies a root equation with the same rational exponent after multiplying $a,b$ by the order of $\zeta$. The finitely many resulting parameters and cleared coefficients eventually meet the finite-field bounds. At a completely split prime each conjugate relation reduces into $\mathbb F_p$, and its nonzero proper subsums remain nonzero outside finitely many primes by their norms. Consequently $s_p(x)=s(\alpha)$ at every reduced root for relative density one of those completely split primes. They have positive density by Chebotarev.

The uniform exponential estimate now covers every fixed span, independent of the number of terms. The remaining multipliers may have no admissible positive-span relation in any prescribed fixed interval. The estimates above alone place no uniform upper bound on their least span.
