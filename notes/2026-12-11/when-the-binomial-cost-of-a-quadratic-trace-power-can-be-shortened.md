# When the binomial cost of a quadratic trace power can be shortened

For $n=\lfloor\log_2p\rfloor$ and $x\in\mathbb F_p^\times$, write $L_n(z;x)$ for the least coefficient one-norm of an integer polynomial $U$ of degree below $n$ with $U(x)=z$. Repeated sites and both signs are allowed. For $2j<n$ the ordinary expansion of $(2-x^2)^j$ has cost $3^j$.

* At every sufficiently large prime and every $x^2\ne-1$, this expansion admits a strict integral saving whenever $2j<n$ and $j\ge(1+\delta)\sqrt{\log_3 p}$, for any fixed $\delta>0$. The proof below gives a finite inequality for $j$. At order four the full cost is necessary whenever $2\cdot3^j<\sqrt p$. Moreover, for each fixed $j$ there are nontorsion algebraic examples whose high-order reductions have exact cost $3^j$ on a positive-density set of primes.
* At every $x$ of order greater than twelve, every target has cost $O(p^\nu)$ with $\nu=(1-\log_2\theta)/3=0.1981049228\ldots$, where $\theta^3=\theta+1$, $\theta>1$. Thus $L_n((2-x^2)^j;x)=O(p^\nu)<3^j$ for all $j\ge n/8$. This bound includes powers whose ordinary expansion extends beyond the window. The exponent $\nu$ is sharp for the largest cost over all targets. The repository already determines the corresponding degree-and-measure extremum and its value at binary width. Here we apply it at floor width and verify the constant order cutoff. [General diameter exponent](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#the-largest-possible-diameter-exponent) · [Evaluation at binary width](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-worst-exponents-for-reversing-binary-power-sums.md#the-two-maximizing-degrees-at-the-binary-width)
* The real coefficient optimization at a native algebraic root has a different exact threshold. At the roots of $T^{3g}+T^g-1$ for odd $g$, the tight window through $T^{2j}$ has minimum cost $3^j$ precisely for $2j<5g$. This remains true past the first binary relation at degree $3g$.

## An integral word that reduces the cost

Let $P$ be a monic polynomial of degree $d$ vanishing at the mark, in characteristic zero or modulo $p$. Suppose $P(i)\ne0$. The integer polynomial

```math
                    V(T)=P(T)P(-T)
```

has only even powers, vanishes at the mark, and satisfies $V(i)=|P(i)|^2\ge1$. If each $|[T^{2r}]V|$ is at most $\binom jr2^{j-r}$ for $0\le r\le d\le j$, subtracting $V$ from the binomial expansion leaves every coefficient with its original weak sign. The cost drops by exactly $V(i)$, because evaluation at $i$ on the even sites reads their alternating signs. Factoring $V$ as a polynomial in $T^2$, whose roots are the squared roots of $P$, gives

```math
                   |[T^{2r}]V|\le \binom dr M(P)^2 .
```

For $d\le j-1$ the ratio $\binom jr2^{j-r}/\binom{j-1}r=j2^{j-r}/(j-r)$ is at least $2j$. Thus the construction works whenever $d<j$ and $M(P)^2\le2j$. It also works at $j=d$ if $M(P)\le\sqrt2$, since the leading coefficient has absolute value one.

In particular, any signed relation $F$ of degree $D\le j$ suffices if $x^2\ne-1$. If $F(i)\ne0$ use $F$ up to leading sign. Each coefficient of $F(T)F(-T)$ is bounded by $D+1$ by direct convolution. For $r<j$ the binomial coefficient with its power of two is at least $2j$, and the final coefficient has absolute value at most one. If $F(i)=0$, remove all factors $T^2+1$. The remaining signed-normalized monic polynomial still vanishes at $x$, has degree at most $D-2$ and square measure at most $`\|F\|_2^2\le D+1`$. This proves the claim also when every available signed relation initially vanishes at $i$.

## Why a prime-field shortcut exists by a square-root exponent

Put $D_n=\max_zL_n(z;x)$ and $A=2\sqrt{\mathrm e}/\pi$. We use the following order-free intermediate step of the diameter inverse. If $w>2\ln p/n$ and $D_n>Ane^w$, it yields a primitive irreducible integral $P$ vanishing at $x$ and integers

```math
 1\le d=\deg P\le k\le\lfloor(\ln p)/w\rfloor,\qquad
                 (n-2k)\ln M(P)+kw<\ln p .                         \tag{1}
```

In the cited proof a zero high rank at any prefix bounds the diameter above by $Ane^w$. Otherwise the last consecutive equal pair of positive ranks gives the determinant inequality and a marked factor of degree at most $k$. Both steps precede the order test. That test excludes cyclotomic factors when needed later. Since $x\ne0$, $P$ also has nonzero constant term. [Prefix covering and equal ranks](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter) · [Determinant inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

If $w>3\ln2$ and $p<2^{n+1}$, (1) forces $M(P)<2$. Indeed $M(P)\ge2$ would give a left side at least $n\ln2+k(w-2\ln2)>(n+1)\ln2$. Both nonzero extreme coefficients are bounded in absolute value by the Mahler measure, so $P$ is monic up to sign and has unit constant term. This excludes nonunit linear factors as well as nonunits of larger degree.

Now suppose $2j<n$, $x^2\ne-1$, $j\ge2$, and put $w=j\ln3-\ln(2An)$. Concrete sufficient inequalities are

```math
          w>\max(3\ln2,2\ln p/n),\qquad jw>\ln p.                   \tag{2}
```

If cost $3^j$ were minimal, then $D_n\ge3^j>Ane^w$, so (1) gives $d\le k<j$. The irreducible $P$ cannot vanish at $i$, since that would make it $T^2+1$ up to sign. Its square measure is below $4\le2j$. The preceding integral word strictly shortens the expansion inside the same window. For every fixed $\delta>0$, $j\ge(1+\delta)\sqrt{\log_3 p}$ implies (2) for sufficiently large $p$, because $\ln n=o(\sqrt{\ln p})$.

## Exact cost obstructions at prime-field marks

If $x^2=-1$, evaluation of integer words modulo $p$ factors through $\mathbb Z[i]$. For $`\|U\|_1<3^j`$ we have $U(i)\ne3^j$ and $|3^j-U(i)|<2\cdot3^j$. A modular representation would make the nonzero integer norm of this difference divisible by $p$. This proves exact cost $3^j$ whenever $2\cdot3^j\le\sqrt p$, with the constant word attaining it at every width.

For any fixed $j\ge1$, take a multiple $g$ of four and put $\alpha=i\theta^{-1/g}$. Then $\alpha^g=\theta^{-1}$, $|\alpha|<1$ and $2-\alpha^2=2+\theta^{-2/g}$. Choose $g$ large enough that $(2+\theta^{-2/g})^j>3^j-1$. No integer word of cost below $3^j$ can represent the power natively at this embedding, regardless of its degree. The minimal polynomial of $\alpha$ divides the polynomial for $\theta^{-1}$ with $T^g$ substituted, hence $M(\alpha)\le\theta<2$. At a prime with a root $x$, each putative cheaper word in the ordinary window gives a nonzero integral norm at most $(2\cdot3^j)^{\deg\alpha}\theta^{n-1}<p$ for all sufficiently large $p$. This rules out every such word simultaneously. Completely split primes have positive density by Chebotarev. Deleting the dyadic prime divisors of the norms of $\alpha^m-1$ for $m\le(\log_2(2p))^2$ costs only a polynomial in $\log p$ primes per dyad by the geometric bound on those norms. The remaining marks have order greater than $n^2$. [Split-prime and order argument](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

## A sharp arbitrary-target bound at the ordinary width

Use (1) with $w=(\ln p)/6+1$. Either $D_n=O(np^{1/6})$ or a signed-normalized monic unit polynomial $P$ marks $x$, with $d\le k\le5$ and $M(P)<2$ as above. The coefficient bounds $|[T^{d-r}]P|\le\binom dr M(P)$ leave a fixed finite list. A cyclotomic polynomial in these degrees has root order among $1,2,3,4,5,6,8,10,12$. Its reduction can only decrease the order. Thus $\mathop{\mathrm{ord}}_p(x)>12$ suffices to exclude the cyclotomic cases in (1). Degree one leaves only $T-1$ and $T+1$ once nonunits have been excluded.

For each remaining fixed label the scaled ideal lattice and rounding on the first and last power bases give the signed-cost bound

```math
                    D_n\ll_P (pM(P)^{-n})^{1/d}+n .
```

The constants are uniform on the finite list. Floor width changes $M(P)^{-n}$ by at most a fixed factor relative to $p^{-\log_2 M(P)}$. It remains to bound $(1-\log_2 M(P))/d$. [Fixed-label signed diameter, equation (5)](../../solved-conjectures/research/lehmer-mahler-measure/zuks-link-for-geometric-generators-in-a-prime-field.md#the-cost-at-a-fixed-algebraic-reduction-is-attained)

Every nontorsion quadratic unit has measure at least the golden ratio $\varphi$ by its integral trace and norm. For norm $+1$ the absolute trace must be at least three, and for norm $-1$ it must be at least one. Thus its exponent is below $1/6$ since $\varphi^3>4$. Every nonreciprocal unit has measure at least $\theta$ by Smyth. This settles degrees three, four and five for these factors. An irreducible reciprocal polynomial of odd degree greater than one would have a self-inverse root, so only reciprocal quartics remain.

Such a quartic is $T^2Q(T+1/T)$ with $Q$ monic integral quadratic. If $M(P)\le6/5$, each root $z$ has radius in $[5/6,6/5]$. Each trace $b=z+1/z$ has $|b|\le61/30$ and $|\mathop{\mathrm{Im}}b|\le11/30<1/2$. Nonreal roots of an integral monic quadratic have imaginary magnitude at least $1/2$, by its integer discriminant. Thus both traces are real. At least one lies outside $[-2,2]$ by Kronecker's theorem. For its nearest endpoint $a=\pm2$ this would give $0<|Q(a)|\le(1/30)(2+61/30)<1$, a contradiction. The quartic exponent is therefore less than $3/16$ since $(6/5)^4>2$. Finally $\nu>3/16$ follows from $\theta<4/3$ and $(4/3)^{16}<2^7$. This proves $D_n=O(p^\nu)$, including the alternative $D_n=O(np^{1/6})$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

At roots of the plastic polynomial, the scaled embedding box contains at most $(1+2R\theta^{(n-1)/3})^3$ native values representable at cost $R$. Consequently $D_n\gg p^\nu$ at every such large prime. The polynomial has a root on a density-$`2/3`$ set of primes by its $S_3$ Galois group, and orders at most twelve are excluded by finitely many fixed resultants. This establishes sharpness over arbitrary targets. [Embedding box estimate (3)](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold) · [Plastic root primes](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#the-density-of-primes-at-the-two-consecutive-exponents)

The strict inequality $\nu<(\log_2 3)/8$ is equivalent to $27\theta^8>256$. Direct substitution gives $(13247/10000)^3-13247/10000-1<0$, hence $\theta>13247/10000$, and $27(13247/10000)^8>256$ by integer arithmetic. Thus for $j\ge n/8$ the bound $O(p^\nu)$ is smaller than $3^j$ by a fixed power of $p$, even after floor rounding.

## An exact native interval from a bounded coefficient functional

Fix an odd positive integer $g$ and let $y$ satisfy $P_g(y)=0$ for $P_g(T)=T^{3g}+T^g-1$. Its cubic seed $U^3+U-1$ has one real root in $(2/3,3/4)$ and a complex pair, so its measure lies in $(4/3,3/2)$. The seed has no inverse pair. In fact adding the seed and its reciprocal gives $U^2+U$, and neither $0$ nor $-1$ is a common root. Thus no irreducible factor of $P_g$ is reciprocal and none is cyclotomic. Its full measure is less than $3/2<\theta^2$, so Smyth prevents two nonreciprocal factors. Hence $P_g$ is irreducible.

Real coefficient optimization here is in $\mathbb R[T]/(P_g)$, the real span of the native power-basis lattice. For the tight window $0,\ldots,2j$, a real functional with values $v_s$ on the monomials descends to this quotient window precisely when

```math
                    v_t=v_{t+g}+v_{t+3g}\qquad(0\le t\le L=2j-3g).
```

These tests are all shifts of the monic minimal polynomial that fit inside the window. If $|v_s|\le1$ and $v_{2r}=(-1)^r$, the functional witnesses cost at least $3^j$. For $L<2g$, impose the given even-site values and start all odd sites at zero. For each even $t$ with $0\le t\le L$, set $v_{t+3g}=(-1)^{t/2}$. None of these changes touches an index $t'+g$ for another such $t'$, since their starts lie in an interval of length less than $2g$. They are also all above $L$. An odd-indexed recurrence then has zero left side and opposite even values on the right, since their separation is $2g$ with $g$ odd. Every even-indexed recurrence holds by construction. This proves exact real and integer minimum $3^j$ for $2j<5g$, including widths exceeding $3g$.

For $2j\ge5g$ use the integer relation

```math
       (1+T^g-T^{2g})P_g=-1+2T^{2g}+T^{4g}-T^{5g}.
```

Adding it to the expansion decreases the even-site cost by two. At the sites $0,2g,4g$ their original signs are respectively positive, negative and positive, and the coefficient at $2g$ has magnitude at least two. The odd site $5g$ costs one. Thus strict saving starts at exactly the stated threshold.

The universal sufficient threshold $j=\deg F$ for a signed relation is attained in unbounded degrees. For every $d\equiv3\bmod12$, $d\ge3$, take $F=T^d+T-1$. A reciprocal pair would give $U+V=U^{-1}+V^{-1}=1$ at $U=y^d,V=y$, hence $UV=1$ and $y+y^{-1}=1$. This forces $y$ primitive sixth and $d\equiv5\bmod6$, which is excluded. Thus every irreducible factor is nonreciprocal, and $M(F)\le\sqrt3<\theta^2$ gives irreducibility by Smyth. For $j<d$ set $L=2j-d<d-1$ and prescribe the even-site signs as above. Start all odd values at zero and put $v_{t+d}=(-1)^{t/2}$ for each even $0\le t\le L$. None of these touched odd sites equals $s+1$ for $0\le s\le L$ or lies at most $L$. They therefore satisfy $v_t=v_{t+1}+v_{t+d}$ for even $t$. For odd $t$ the right side cancels since $d-1\equiv2\bmod4$. This proves equality throughout $j<d$. At $j\ge d$ the integral polynomial $F(T)F(-T)$ gives strict saving since $F(i)=-1$. Thus the first discount in this family occurs exactly at $j=d$.
