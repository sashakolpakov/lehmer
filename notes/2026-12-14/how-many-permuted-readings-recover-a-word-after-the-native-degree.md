# How many permuted readings recover a word after the native degree?

At a prime multiplier $x$, the unknown data are the $a$ bits of a single word. Each reading permutes the same $a$ powers $1,x,\ldots,x^{a-1}$ and returns the ordinary weighted sum of the bits. Suppose every signed equality at $x$ lifts at these sites to a nontorsion algebraic unit $\alpha$ of degree $d$. Write $L=\lfloor a/d\rfloor$ and suppose $d,L\to\infty$. All logarithms are natural.

The same conclusions hold with a **purely finite hypothesis** in place of the lift: $x^a\ne1$ and the $a$-site list's first $d$ powers have distinct sums with coefficients in $`\{0,1,\ldots,\lfloor L/2\rfloor\}`$. In this version $d$ is any width passing that finite test, with no assigned algebraic degree.

* With probability tending to one, independent uniform permutations chosen in advance distinguish **every** word using $(2\ln3+o(1))L/\ln L$ readings.
* Using $(2\ln2+o(1))L/\ln L$ such readings identifies a fraction tending to one of all words. The same number achieves **worst-case recovery** in two rounds. Only the choice of the second list of permutations depends on the first list's outputs.
* For any prescribed family of at least $e^{\gamma a}$ candidate words, $\gamma>0$ fixed, some **single** permuted reading has collision entropy at least $(1/2-o(1))d\ln L$ on the uniform candidates. In particular the family may be one fiber of prior modular measurements, with any prescribed target. Every such family has this guarantee.

The bounds are uniform in the native unit. Each leading constant in a sufficient reading count means that any fixed larger constant suffices asymptotically. For factorial widths $a=d\lceil\ln d\rceil$ the worst-case count is at most $(2\ln2+o(1))\ln d/\ln\ln d$. The degree-rank argument alone gives $\lceil a/d\rceil$ readings. The lift assumption holds at the original eligible double-logarithmic widths with a collision. In its absence when the original list already has distinct subset sums, a single reading suffices. A constant bound for all eligible inputs remains open. [Degree-rank bound](../2026-12-13/how-many-permutations-recover-a-word-from-the-rank-of-its-signed-relations.md) · [Permutation type count and height-dependent estimates](../2026-12-13/random-permutations-that-recover-every-subset-of-a-prime-power-list.md) · [Original prime lift](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## How often one difference survives a reading

Use integral power-basis coordinates $v_i$ for $\alpha^i$. Each successive group of $d$ vectors is rationally independent, as is the final incomplete group. A random permutation assigns an arbitrary fixed ternary difference uniformly over its symbol counts. Let $P_t$ bound the probability of any prescribed endpoint for that assignment, when $t$ of its $a$ symbols differ from its most frequent symbol. For $1\le t\le2a/3$,

```math
 P_t\le C(1+t)J(Lt/(3a))^d,\qquad
 J(u)=\int_0^1 e^{-u\sin^2(\pi s)}\,ds.                              \tag{1}
```

Sample all symbols independently with their observed empirical probabilities and condition on their counts. The conditioning costs at most $C(1+t)$. Indeed, the nonmajority count is binomial with integer mean $t$, and, conditional on that count, the number in one of the other two categories is binomial with its prescribed integer mean. For both, the mean is a mode and the variance is at most $t$. Chebyshev's inequality in an interval of radius $2\sqrt{1+t}$ gives probability at least $c/\sqrt{1+t}$ to each required mode. Deterministic categories also satisfy this bound.

The majority probability is at least $1/3$ and the next largest at least $t/(2a)$. Their symbols differ by an integer $h$ with $|h|=1$ or $2$. The squared modulus of the one-site characteristic function at $s$ equals one minus the sum of $4p_jp_k\sin^2(\pi(j-k)s)$ over unordered distinct symbols. Its modulus is thus at most $\exp[-t\sin^2(\pi h s)/(3a)]$. Fourier inversion on the dual torus bounds any point mass by the integral of the product over sites. Discard the final incomplete group and apply Hölder with exponent $L$ to the full groups. The phases $h\langle v_i,\xi\rangle$ in any one group are independent uniform circle variables, since those integer vectors have full rank. This gives (1). In particular $J(u)<1$ for $u>0$, and $J(u)\le C_0/\sqrt u$ by $\sin(\pi s)\ge 2s$ on $[0,1/2]$.

For sparse differences there is a different estimate, valid before conditioning on locations:

```math
 P_t\le \frac{a^t}{(a)_t}
        \left(\frac{\lceil t/2\rceil(L+1)}{a}\right)^{t/2}.           \tag{2}
```

Subtract the majority symbol, changing the target by a fixed vector. Place the remaining prescribed nonzero coefficients first at independent uniform indices, then condition the indices to be distinct. The prefactor is the reciprocal of that conditioning probability. Write $f(\xi)=a^{-1}\sum_i\exp(2\pi i\langle v_i,\xi\rangle)$. The integral bounding any point mass of the independent-position sum is at most $`\|f\|_t^t`$ by Hölder, since all nonzero coefficient dilations preserve Haar measure. For $h=\lceil t/2\rceil$, an independent group of $s$ vectors has unnormalized $`2h`$th Fourier moment at most $h!s^h$: in a surviving expansion term the two ordered $h$-tuples have identical multiplicities. By the triangle inequality in $L^{2h}$ and Cauchy–Schwarz across groups, $`\|f\|_t\le \sqrt{h(L+1)/a}`$. This proves (2).

## Separating a prescribed candidate family

Let $\mathcal F$ be any family with $M$ candidates. A dense difference has $t\ge a/\ln L$. Its probability in (1) is at most $\exp[-(1/2-o(1))d\ln L]$. Here $\ln a=o(d\ln L)$, even with no relative growth assumption between $d$ and $L$. For fixed $w\in\mathcal F$, the number of possible competitors with $t<a/\ln L$ is at most $3\sum_{t<a/\ln L}2^t\binom at=e^{o(a)}$. Consequently the expected collision probability of one permuted reading on two independent uniform candidates is at most

```math
                e^{o(a)}/M+\exp[-(1/2-o(1))d\ln L].
```

This proves the single-reading claim since $d\ln L=o(a)$.

For any fixed $c>0$, choose $k\ge cL/\ln L$ independent readings. With probability tending to one they exclude **all** nonzero nondense differences on the full cube. Constant nonzero differences cannot survive because the sum of the powers is nonzero. Here are the details for the other differences.

* For $1\le t\le d/16$, (2) gives $P_t\le(4t/d)^{t/2}$ for all sufficiently large $L$. Indeed $(a)_t/a^t\ge(1-t/a)^t$, $\lceil t/2\rceil\le t$ and $(L+1)/a\le(1+1/L)/d$. There are at most $3(2ea/t)^t$ signed differences with given $t$. Since $k/\ln L\to\infty$, the bound after $k$ readings is summable with total $o(1)$: use $\ln(a/t)\le\ln(2L)+\ln(d/t)$ and $d/t\ge16$.
* For $d/16<t\le d\sqrt L$, (1) gives $P_t\le e^{-c_1d}$ for some absolute $c_1>0$, uniformly eventually. For bounded $u=t/d\ge1/16$, the factor $C(1+t)$ costs $O(\ln d)=o(d)$. For unbounded $u$, $\ln J(Lt/(3a))\le C_2-\tfrac12\ln u$ and $\ln(1+t)=O(\ln d+\ln(1+u))$. The log count of all differences in this range is $O(d\sqrt L\ln L)=o(kd)$.
* For $d\sqrt L<t<a/\ln L$, (1) gives $P_t\le e^{-(1/4-o(1))d\ln L}$. There are only $e^{o(a)}$ such differences, so their total survival probability tends to zero.

Only dense differences remain to be counted. For the whole cube there are at most $3^a$, and for a prescribed word there are at most $2^a$ competitors. The union bound gives the first two nonadaptive assertions, with uniform failure probability tending to zero at a fixed word for the smaller constant. More generally, if $M\le e^{\delta a}$, at most $M^2$ distinct differences occur in $\mathcal F$. Thus any fixed $c>4\delta$ suffices to separate the entire family, and any $c>2\delta$ suffices at a fixed candidate. These estimates are uniform over choices of $\mathcal F$, while the successful permutations can depend on it.

## Making every remaining fiber small in the first round

Use $k_0\ge(2\ln2+\epsilon)L/\ln L$ independent first-round permutations. For each fixed $\delta,\epsilon>0$, with probability tending to one **every** resulting fiber has fewer than $e^{\delta a}$ words. This needs a bound for tuples of competitors, since an estimate on the fraction of ambiguous inputs alone does not control the worst fiber.

Choose a fixed integer $s>2\ln2/\epsilon$ and a small fixed $\eta>0$ with $h(\eta)+\eta\ln2<\delta$, where $h$ is binary entropy in nats. Any family with $e^{\delta a}$ words contains $w_0,\ldots,w_s$ such that each $w_j$, $j\ge1$, differs on more than $\eta a$ sites from every vector in the real span of the constant vector and $w_0,\ldots,w_{j-1}$. Indeed, after deleting $r$ coordinates, a subspace of dimension at most $s+1$ admits at most $2^{s+1}$ binary patterns on the remaining coordinates by pivot projection. The number within Hamming distance $\eta a$ of this space is therefore at most $2^{s+1}\sum_{r\le\eta a}\binom ar2^r<e^{\delta a}$ eventually.

The coordinate patterns $z_i=(w_{1i}-w_{0i},\ldots,w_{si}-w_{0i})$ place at least $\eta a$ sites outside every affine hyperplane in $\mathbf R^s$. Otherwise, solve the affine relation on its agreeing sites for the last word with nonzero coefficient. On discarding the patterns occurring fewer than $\eta a/(2\cdot3^s)$ times, the remaining patterns still affinely span. Choose affinely independent frequent patterns $u_0,\ldots,u_s$.

Assign all patterns independently to the sites according to the empirical pattern distribution and then condition on the observed counts. This conditioning costs at most $(a+1)^{3^s}$: one may select counts successively by binomials at their integer means, each a mode of probability at least $1/(a+1)$. The modulus of the one-pattern Fourier transform at $y\in\mathbf T^s$ is at most

```math
 \exp\!\left[-c_{s,\eta}\sum_{j=1}^s
              \sin^2(\pi\langle u_j-u_0,y\rangle)\right].
```

This follows from the same squared-modulus identity as in (1), using the $s$ pairs of frequent patterns. In Fourier inversion take $y=(\langle v_i,\xi_1\rangle,\ldots,\langle v_i,\xi_s\rangle)$ at site $i$. The integer matrix of the $s$ pattern differences is nonsingular, so transforming the tuple of Haar frequencies by it again gives independent Haar frequencies. For each transformed frequency the full-basis Hölder estimate in (1) applies. The probability the entire tuple has a common reading is at most

```math
         (a+1)^{3^s} J(c_{s,\eta}L)^{sd}
            \le \exp[-(s/2-o(1))d\ln L].
```

There are at most $2^{(s+1)a}$ ordered tuples. After the $k_0$ readings their expected surviving count with the stated hyperplane property tends to zero, since $(s+1)\ln2-s(\ln2+\epsilon/2)<0$. This excludes every large fiber simultaneously.

For each remaining fiber choose a second list of $k_1\ge cL/\ln L$ permutations with $c>4\delta$ that separates that fiber, by the preceding single-difference estimate. These choices give a deterministic two-round procedure once a successful first list has been chosen. Taking arbitrarily small fixed $\delta,\epsilon$ proves the stated worst-case upper bound. Permutations and target-based second-round choices can be obtained by finite search at the prime. All uses of the lift require only that a collision of two binary readings at the prime is a collision of the same pair at the native unit.

## A direct finite test on the original prime list

Assume $x\in\mathbf F_p^\times$, $x^a\ne1$, and that the first $d$ positions pass the digit test above, with $d,L\to\infty$. The full blocks inherit that test by scaling. The same bounds follow using only finite Fourier analysis. A nonzero constant difference cannot survive: $x\ne1$ by the digit test eventually, and the sum of all powers is $(x^a-1)/(x-1)\ne0$.

Write $N=\lfloor L/2\rfloor$. In the single-pattern bound the squared Fourier modulus is at most $g(s)=1-\lambda\sin^2(\pi h s)$ with $\lambda=2t/(3a)$ and $`h\in\{1,2\}`$. After full-block Hölder, majorize each $`L`$th power in a block by $g^N$. As a polynomial in $e^{2\pi i h s}$, $g^N$ has frequencies $-N,\ldots,N$. A zero sum of these frequency indices times the $d$ site values must have every index zero by the digit test: subtract the two allowed nonnegative digit words and cancel $h$ modulo $p$. Thus the finite average over the dual of the product of the $d$ factors equals the product of their circle constant coefficients, exactly. Each coefficient is at most $J(N\lambda)$, giving (1) with $Lt/(3a)$ replaced by $2Nt/(3a)$. This has the same asymptotic estimates.

For the tuple estimate, if $q$ lower bounds the frequencies of $u_0,\ldots,u_s$, its one-pattern squared modulus is at most $1-4q^2\sum_j\sin^2(\pi\langle u_j-u_0,y\rangle)$. Majorize by the product of $1-4q^2\sin^2(\pi\langle u_j-u_0,y\rangle)$ over $j$. The matrix with rows $u_j-u_0$ has nonzero integer determinant of magnitude at most $(2\sqrt{s})^s$. As $p\ge(N+1)^d$, it is invertible over $\mathbf F_p$ eventually for fixed $s$. The transformed frequencies are independent uniform elements of the finite dual group. Full-block Hölder and the same degree-$`N`$ expansion now give $J(4Nq^2)^{sd}$ before conditioning on counts.

For (2) in the finite setting, a universal constant factor inside the parentheses suffices. Each full or partial block is binary-dissociated. On a block of $b$ positions let $W$ be the sum of their characters at one uniform dual frequency. For either coordinate $Z=\mathop{\rm Re} W$ or $Z=\mathop{\rm Im} W$, its moment generating function satisfies $\mathbf E e^{uZ}\le e^{bu^2}$ for $|u|\le1/2$. Indeed $e^v\le(1+v)e^{v^2}$ for $|v|\le1/2$, and, writing $Z_i$ for the individual character coordinates, the average of $\prod_i(1+uZ_i)$ equals one. Every nonconstant term carries a nonzero signed sum by dissociation. For $0\le y\le b$ optimize the exponential tail with $u=y/(2b)$; beyond $b$ each coordinate has zero tail. The resulting Gaussian tail gives $`\|W\|_t\le C\sqrt{bt}`$, including $t=1$. Applying the triangle inequality over blocks in the sampling argument of (2) gives $P_t\le (a^t/(a)_t)(C^2 t(L+1)/a)^{t/2}$. Use a sufficiently small absolute $c_0$ in the sparse range $t\le c_0d$ and then start the intermediate estimate there instead of $d/16$. This verifies all single-reading, simultaneous and adaptive bounds directly at the original prime.

The constant $2\ln2$ for nonadaptive recovery of almost all words is sharp if only the basis-block hypothesis and nonzero total are imposed. For $L$ repetitions of one $d$-vector basis, a fair input gives $d$ independent binomial counts. One reading has entropy at most $\tfrac d2\ln L+O(d)$ by adding independent uniform noise on $[-1/2,1/2]$ to each count and comparing with a Gaussian of the same variance. Recovery with error $o(1)$ requires joint entropy $(1-o(1))dL\ln2$ by conditioning on error, and nonadaptive joint entropy is at most the sum of the individual entropies. This comparison uses repeated bases as an abstract list. It leaves open the number of readings needed in the worst case for powers of a nontorsion unit.
