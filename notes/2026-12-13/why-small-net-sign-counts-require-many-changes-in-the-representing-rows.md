# Why small net sign counts require many changes in the representing rows

Write a signed representation of one as $v(T)=\sum_{j=1}^{n-1}v_jT^j$ with ternary coefficients and $v(\alpha)=1$. In any finite ensemble use $\mathbb E$ for its uniform average and put $`E=\|\mathbb E v\|_2^2`$, where the norm is that of the coefficient vector. Repetitions are allowed. For every fixed $A$ there is a $c(A)>0$, independent of the width, degree and nontorsion algebraic unit $\alpha$, with both of the following properties.

1. If $`\mathbb E\|v\|_1\le A`$, then $E\ge c(A)$. The longest individual word may have arbitrarily many sites.
2. For any one common stride $q\ge1$ and sign $`\eta\in\{-1,1\}`$, if $`\mathbb E\|(1-\eta T^q)v\|_1\le A`$, then $E\ge c(A)$. At sign $+1$ this counts total variation along the residue classes modulo $q$, with the rows padded by zeros at each end. At sign $-1$ it counts variation after alternating the signs along each class.

Both assertions also hold for unrestricted rows at the original prime width $n=\lceil\log_2p\rceil$ at every mark of order greater than $(\log p)^2$, outside $n^{O_A(1)}$ primes at each width. In particular, vanishing sign counts in the sparse prime formulation require that the mean row weight and the mean variation at *every* common stride diverge, after discarding a single subexponential set of primes as specified below. [The sparse sign-count formulation](a-sparse-sign-count-test-at-the-original-binary-width.md)

## Short primitive relations and a localized linear functional

For any positive integer $h$, all primitive signed relations of length at most $h$ at a fixed nontorsion unit have at most $D(h)$ possible differences between two exponent sites, for a bound independent of the unit. Length here counts terms with multiplicity. Normalize by the smallest exponent, keep its sign, and divide by that term. The other powers give a nondegenerate unit equation in at most $h-1$ variables in a multiplicative group of rank at most $h-1$. The quantitative unit-equation theorem bounds the number of solutions in terms of $h$ alone. Because the multiplier is nontorsion, each normalized power determines its exponent. Absorb the finitely many signs, choices of two sites, and arities into $D(h)$. Repeated equal exponents are allowed in the unit equation, and a cancelling pair at one site supplies only difference zero. Primitivity means that no nonempty proper selection of the signed terms vanishes. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27) · [Normalized signed templates](../../solved-conjectures/research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md#how-long-the-relations-must-be)

Use either $G=1$ or $G=1-\eta T^q$ and set $w=Gv$. There is an absolute $\delta>0$ and a real sequence $(a_j)_{j\ge0}$ satisfying $|a_j|\le1$ such that the coefficient pairing with $a$ vanishes on every integral multiple of the minimal polynomial and satisfies $\langle a,G\rangle\ge\delta$. Here and below the pairings involve finite polynomials. A proof uniform in $q$ is given in the next section.

Let $m$ be a cap for $`\|w\|_1`$. On the nonnegative integer sites join distinct indices whose difference comes from a primitive relation of length at most $m+2$. The graph has degree at most $D(m+2)$. If $S$ is the support of $G$ and $R=\lceil4(m+2)/\delta\rceil$, put

```math
       \chi_j=\max(0,1-\mathrm{dist}(j,S)/R),\qquad u_j=\chi_j a_j.
```

Take $\chi_j=0$ on components missing $S$. The vector $u$ has at most $B(m)=2(1+D(m+2))^{R+1}$ occupied sites and each coefficient has modulus at most one. For a row with $`\|w\|_1\le m`$, decompose the signed list of all terms in $w-G$ into disjoint primitive zero subsums, keeping copies at the same site as separate terms. This uses $w(\alpha)=G(\alpha)$. In each piece all occupied sites are adjacent or identical, so $\chi$ varies by at most $1/R$. Pairing that piece with any one constant times $a$ gives zero. Thus the absolute error on pairing it with $u$ is at most its length divided by $R$. Summing, and using $\chi=1$ on $S$, proves

```math
                 \langle u,w\rangle\ge3\delta/4.                       \tag{1}
```

This construction uses exactly the small words for which equality needs to be known. For every other ternary input word, whether it is a representation or not, $`|\langle u,w\rangle|\le\min(\|w\|_1,2B(m))`$.

More precisely, at each fixed cap $m$ with $`t=\|w\|_1`$ the distribution of row sizes satisfies

```math
  (3\delta/4)\Pr(t\le m)
   \le 2\sqrt{B(m)E}
           +\mathbb E\big[\min(t,2B(m))\mathbf1_{t>m}\big] .
```

In particular, when $E\to0$ the proportion above any fixed cap has limit inferior at least $3\delta/(8B(m)+3\delta)$. This tests frequency as well as the single largest row.

Assume $`\mathbb E\|w\|_1\le A`$, increasing $A$ to at least one. Take $m_0=\lceil8A\rceil$, $J=\lceil16A/\delta\rceil$, and successive integers $m_{i+1}>\max(m_i,32 A B(m_i)/\delta)$ for $i<J$. For some $i<J$ the mean of $`\|w\|_1`$ restricted to $`m_i<\|w\|_1\le m_{i+1}`$ is at most $A/J$. At that level the short words have probability at least $7/8$ by Markov's inequality. The contribution in absolute value from words longer than $m_{i+1}$ is at most $2B(m_i)A/m_{i+1}$. Consequently (1) gives $\langle u,\mathbb E w\rangle\ge\delta/2$. Cauchy–Schwarz and $`\|\mathbb E w\|_2\le2\|\mathbb E v\|_2`$ give $E\ge\delta^2/(16 B(m_i))$. Taking the minimum of these finitely many explicit bounds proves the two assertions. This use of several caps allows arbitrarily long rows in the ensemble without a uniform bound on their individual weights.

## Detecting the target at a unit

For $G=1$ take $a_j=\Re(z^j)$ at a contracting conjugate $z$. For a reciprocal unit and $G=1-\eta T^q$, some nonexpanding conjugate $z$ has $|G(z)|\ge1/2$. Otherwise all nonexpanding $z$ have $|z|^q>1/2$, and at their inverses one has $|G(z^{-1})|=|G(z)|/|z|^q<1$. All conjugates then satisfy $|G|<1$, contradicting the nonzero integral norm of $G(\alpha)$. Rotate $z^j$ by a constant unit complex number before taking real parts to get the required real functional.

For a nonreciprocal unit, Smyth's theorem gives $H=\log M(\alpha)\ge h_0>0$ absolutely. Let $B$ be the finite Blaschke product with the contracting conjugates as zeros, so $|B(0)|=e^{-H}$. The Hardy-space distance of $G=1-\eta T^q$ to $BH^2$ is bounded below by a constant depending only on $h_0$. To see this, take any $f\in BH^2$ and write $`b=\|f-G\|_2<1/2`$. Jensen's inequality for $f/B$ and $|f(0)|\ge1-b$ imply

```math
       h_0+\log(1-b)\le\int_0^1\log|f(e^{2\pi it})|\,dt .
```

For any $a>0$ the right side is at most $`\int_0^1\log(|1-e^{2\pi it}|+a)\,dt+b/a`$. Indeed use $|f|\le|G|+|f-G|$ and $\log(1+s)\le s$, then the distribution of $|G|$ on the circle. The integral tends to zero as $a\downarrow0$, since $\log|1-e^{2\pi it}|$ is integrable with mean zero. Fixing a small $a$ and then a small $b$ gives the claimed positive lower bound. The normalized projection of $G$ onto $H^2\ominus BH^2$ now has real Taylor coefficients, by conjugation symmetry. They give a sequence bounded by one which annihilates all multiples of the minimal polynomial and pairs with $G$ to its distance. [Smyth's nonreciprocal gap](https://teorth.github.io/optimizationproblems/constants/40a.html) · [Blaschke model for the sign count](one-sided-signed-representations-that-detect-the-full-mahler-measure.md#the-averaged-polynomial-and-its-least-possible-norm)

## Transfer with a polylogarithmic number of exceptional primes

For $q\ge n$ the two shifted supports are disjoint and $`\|Gv\|_1=2\|v\|_1`$, so use $G=1$. Otherwise $G(1-v)$ has degree less than $2n$, leading coefficient of magnitude one, constant term one, and at most $m_J+2$ terms counting multiplicity whenever $`\|Gv\|_1\le m_J`$. There are $n^{O_A(1)}$ possible such polynomials over all $q,\eta$ and $v$. By the sparse-pair resultant argument, outside $n^{O_A(1)}$ primes of this width, whenever one such polynomial vanishes at $x$, all the others vanishing there share a marked monic irreducible unit factor $P$ of the first. The degree bound $2n$ still rules out any marked cyclotomic factor at order greater than $(\log p)^2$ for sufficiently large $p$. At a root $\alpha$ of the resulting $P$, $G(\alpha)\ne0$ since $\alpha$ is nontorsion. Hence each of the prime rows with $`\|Gv\|_1\le m_J`$ satisfies $v(\alpha)=1$. If the mean cap holds, at least one such row exists. These are the only evaluations needed for (1) and the argument with successive caps. [Sparse-pair resultant proof](how-many-disjoint-signed-representations-lift-from-one-prime-cycle.md#one-anchor-suffices)

There is also one exceptional set with $\exp(o(n))$ primes at each width that works eventually for every fixed $A$. In the preceding enumeration allow up to $\lfloor\sqrt n\rfloor$ terms counting multiplicity. There are at most $(4n+2)^{O(\sqrt n)}$ candidates, and each resultant and factor choice costs only a polynomial factor in $n$. This threshold eventually exceeds the fixed $m_J+2$ for each $A$.

## Rows may choose among several comparable strides

Fix $L$ and $C\ge1$. Given a common menu of at most $L$ pairs $(q_l,\eta_l)$ with positive integer strides satisfying $\max q_l\le C\min q_l$, allow each row to choose its best pair. The conclusion still holds if

```math
             \mathbb E\min_l\|(1-\eta_l T^{q_l})v\|_1\le A.           \tag{2}
```

The bound on $E$ now depends only on $A,L,C$. Put $G=\prod_{l:q_l<n}(1-\eta_l T^{q_l})$, with the empty product equal to one. If the chosen stride is below $n$, the other factors increase the variation by at most $2^{L-1}$. When it is at least $n$, its variation equals $`2\|v\|_1`$, and $`\|Gv\|_1\le 2^L\|v\|_1`$. Thus (2) bounds the mean of $`\|Gv\|_1`$ by $2^{L-1}A$. The degree is below $(L+1)n$ for $G(1-v)$, and $`\|G\|_1\le2^L`$. Each signed coefficient of $Gv$ has magnitude at most $2^L$. These fixed bounds replace the corresponding constants in the template, cutoff and resultant arguments.

For a nonempty product, detection at a reciprocal unit again works on a single nonexpanding conjugate. Write $`q_*`$ for the smallest remaining stride. If some nonexpanding $z$ has $`|z|^{q_*}\le1/2`$, all factors there have magnitude at least $1/2$. Otherwise $|z|^{\sum_l q_l}>2^{-LC}$ at every nonexpanding conjugate. By reciprocity and $|G(z^{-1})|=|G(z)|/|z|^{\sum_lq_l}$, at least one nonexpanding conjugate has $|G(z)|\ge2^{-LC}$, since $G(\alpha)$ has nonzero integral norm. In these sums and products use only the remaining menu entries.

For nonreciprocal units the Hardy-space argument persists uniformly. On the unit circle $\int\log|G|=0$, $|G|\le2^L$, and $\Pr(|G|<t)\le O_L(t^{1/L})$ for $0<t<1$, by discarding the union where an individual factor has magnitude below $t^{1/L}$. Thus $\int [\log(|G|+a)-\log|G|]\to0$ uniformly as $a\downarrow0$. For example, split at $|G|=\sqrt a$: above this value the difference is at most $\sqrt a$, and below it integration of the stated tail controls the negative logarithm uniformly. This supplies the bounded detector for the new target. The constants and exceptional sets now also depend on the fixed menu size and comparability constant, but do not depend on the strides themselves.

The constants deteriorate rapidly with the mean cap. The proof excludes bounded mean weights and bounded mean variation at any common stride or comparable menu. It gives no absolute lower bound on $E$ for ensembles allowing these quantities to diverge.
