# A short prefix bound from inverse roots and degree drops

For a nontorsion algebraic unit $\alpha$ of degree $d$ and an upper bound $Y$ on the log count at length $N$, put

~~~math
 S_v(\alpha)=\ln\left|\sum_{i=0}^{v-1}\{0,\alpha^i\}\right|,\qquad
 L=\ln(N/Y),\qquad Z=\frac{\sqrt{N d L}}Y,\qquad X=d Z L,\qquad B=X/\sqrt L .
~~~

## The bound

**Theorem.** Fix $\delta>0$. Suppose $S_N(\alpha)\le Y$, $L$ is sufficiently large and $Z\ge e^{\delta L}$. For every $1\le v\le N$,

~~~math
 \boxed{\displaystyle
 S_v(\alpha)\gg
  \min\{v,\ X,\ B(v/B)^{1/7}\ln^{3/7}(2+v/B)\}.}                       \tag{1}
~~~

If $s=S_v(\alpha)/v$ is sufficiently small and $\lambda=\ln(1/s)$, we have the more direct form

~~~math
           S_v(\alpha)\gg X\min\{1,\sqrt{\lambda/(Ls^{1/3})}\}.        \tag{1a}
~~~

The constants may depend on $\delta$. In particular, if $N\asymp d z^4\ln z$ and $S_N(\alpha)\ll d z\ln z$ for large $z$, one can take $Y$ a fixed multiple of $d z\ln z$ and obtain $Z\asymp z$, $L\asymp\ln z$. Thus (1) includes the [fourth root case at a prime](the-binary-count-at-the-fourth-root-scale-and-on-masked-layers.md#the-prefix-estimate). Varying $Y$ gives an [unconditional product estimate at a prime](an-unconditional-product-bound-for-two-binary-counts-at-one-prime.md#the-product-bound).

There is no assumption on the relation of $Z$ to $\ln d$, on minimality among units, or on ratios of conjugates. The [earlier three sevenths estimate](../2026-12-24/a-three-sevenths-bound-for-binary-prefixes.md#two-consequences-for-subset-sums) used a bound on the measure in terms of the degree.

The proof uses two observations. If many distinct roots of one short relation polynomial power to $\alpha$ at different prime exponents, their factors can be tested together. If instead many prime powers of $\alpha$ have smaller degree, the relevant conjugates can overlap. We count the overlaps using pairs of generators of cyclic groups. A repeated group lets us divide the lengths by a product of primes while preserving the short rate.

## A determinant comparison with a shared factor

Write $d_A=\deg A$, $H_A=\ln M(A)$ and $t_w(A)$ for the log Euclidean volume of the $w-d_A$ fitting coefficient shifts of $A$. In this proof all polynomials used with this notation are monic integral with unit constant term. Put $T_A=\sum_z\mathrm{mult}_z(A)^2$ over distinct roots.

We use the [two-width determinant bounds (1) and (2)](../2026-12-24/a-two-width-bound-from-all-the-nontorsion-roots.md#the-inequality). Suppose $G$ has only nontorsion roots, $f=d_G$, $D=d_F$,

~~~math
 t_W(G)\le Y,\quad t_w(F)\le S,\quad
 2f\le W,\quad 2D\le w\le W,\qquad
 \ell=\ln(W/Y),\quad U=\sqrt{Wf\ell}/Y .
~~~

For large $\ell$ and $S/(w\ell)$ sufficiently small we use

~~~math
 \min\{U,U^2f/D\}\ll\sqrt{T_F/f}+S/(f\ell).                             \tag{2}
~~~

When $\mu=\ln(w/S)$ is large we also use

~~~math
 S\gg f\min\{U\ell,\ U\sqrt{\ell\mu},\ U^{4/3}\mu\}.                    \tag{3}
~~~

These hold if $G\mid F$. In that case the two-width theorem also allows $G$ to contain torsion roots provided $2d_G\le W$, using for $f$ the total nontorsion degree. In both estimates we can decrease $f$ in the definition of $U$ and on both sides by monotonicity.

We will also use (2)–(3) when $G$ is purely nontorsion and the polynomials share a factor of degree at least $n$, possibly a vanishing fraction of $d_G$. Suppose $S\ll Y$, $d_G\ll Y$, $d_G+d_F\le w$ and

~~~math
             \ln(w/d_G)\gg\ln(W/n)\to\infty .
~~~

Put $J=\gcd(G,F)$. The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives $t_w(J)\ll Y$. Since $WH_J\le WH_G\le2Y$, the [comparison of shift excesses (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
           t_W(J)\ll t_w(J)+d_J+WH_J\ll Y .
~~~

Indeed $\ln(W/d_J)/\ln(w/d_J)$ is bounded. Use (2)–(3) with $J\mid F$, a constant multiple of $Y$ as budget and $n$ in place of $f$. This proves the comparisons with no factor $d_G/n$ in the cost.

## Setting up a failed bound

It suffices to exclude any sequence with $L\to\infty$ and, for $S=S_v(\alpha)$, $s=S/v$, $\lambda=\ln(1/s)$,

~~~math
            s\to0,\qquad S=o(X),\qquad
            S^2 s^{1/3}=o(d^2 Z^2 L\lambda).                           \tag{4}
~~~

Indeed on a violation of (1) by a factor tending to zero the first two conditions hold. For $v>2B$ the violation implies $S\le\sqrt{vB}$ eventually, so $\ln(2+v/B)\ll\lambda$. For $v\le2B$ this comparison is automatic. Raising the third term of (1) to power $7/3$ then gives (4). A failure of (1a) with $s\to0$ gives (4) directly.

If the minimal polynomial is $P_0(T^u)$ with $u$ maximal, replace $\alpha$ by $\alpha^u$, $d$ by $d/u$, and the two lengths by their integer parts after division by $u$. The log counts at these lengths are bounded by the old ones divided by $u$ because $1,\ldots,\alpha^{u-1}$ are independent over $\mathbb Q(\alpha^u)$. The first $\min(v,d)$ positions are independent over $\mathbb Q$, so $v/d\to\infty$. Floors have negligible relative effect. Keep $S/u,Y/u$ as the two budgets, and relabel. The new $L$ differs by $o(1)$, the ratio of the new $Z$ to the old tends to one and we may decrease $\delta$ by a factor of two. Thus (4) still holds with $S$ an upper bound. From now on the minimal polynomial $P$ of $\alpha$ has no pure substitution $P_0(T^u)$ with $u>1$.

We explain the polynomial bounds used below. At a length $w$ with binary log count at most $D_0=o(w)$, set $\rho=D_0/w$, $\lambda_0=\ln(1/\rho)$. The [binary kernel estimates](../2026-12-24/linear-growth-through-a-shorter-width-from-the-powered-lists.md#choosing-the-prime-interval), [quadratic multiplicity estimate](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) and [total nontorsion bound](../2026-12-24/the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) give a multiple $F$ of the minimal polynomial with

~~~math
 t_w(F)\ll D_0,\qquad d_F\le T_F\ll D_0/\lambda_0,\qquad
 f_F\ll D_0\rho^{1/3}/\lambda_0,                                       \tag{5}
~~~

where $f_F$ counts nontorsion roots with multiplicity. The [log number of binary remainders modulo this whole polynomial](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) is $O(D_0)$ since $wH_F\ll D_0$.

Use (5) at $v$ with budget $S$ to get $F$, and at $N$ with budget $Y$ to get $`G_*`$. Take in each case the primitive gcd of the rows of the greatest-rank minimizing lattice at price $\ln\sqrt2$, as in the [native kernel estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Then $`G_*\mid F`$ by nesting under zero padding. With $`f_*`$ the nontorsion degree of $`G_*`$, (5) gives

~~~math
 d\le f_*\ll Ye^{-L/3}/L,\qquad
 Z^2=e^L dL/Y\ll e^{2L/3},\qquad X\ll Y .
~~~

Thus $\ln Z\asymp L$, and $\ln(N/d)=2L+\ln L-2\ln Z\asymp L$. We have $\lambda=O(L)$ since $S\gg d$. Apply (3) to $`G_*\mid F`$ with full nontorsion degree $`f_*`$. Here $\ell\asymp L$, $`U\asymp Z\sqrt{f_*/d}`$ and the third entry of (3) is larger than the second. We obtain

~~~math
                 S\gg (f_*/d)^{3/2}d Z\sqrt{L\lambda}.
~~~

Thus (4) gives $\lambda=o(L)$ and $`f_*/d\ll(L/\lambda)^{1/3}`$. Apply [removal of torsion with a marked divisor](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#the-degree-after-removing-torsion) to $`G_*`$ keeping $P$. The cost factor there is bounded since $`(f_*/d)\ln(2f_*/d)\ll L`$ and $`N/d_{G_*}\gg e^L`$. We have obtained a purely nontorsion $G$ satisfying

~~~math
                P\mid G,\qquad d\le d_G\ll d L^{1/3},\qquad t_N(G)\ll Y.
~~~

In particular $d_G/d=Z^{o(1)}$. The parameters satisfy

~~~math
  \lambda=o(L),\quad v/d=Z^{1+o(1)},\quad
  b=\frac{S^2}{d^2 Z^2 L\lambda}\gg1,\qquad b=o(s^{-1/3}).              \tag{6}
~~~

## Testing many primes at once

Take the primes $r$ in $[T,2T]$, where $T=c\lambda/s$ for a sufficiently small absolute $c>0$. Their number is $\asymp 1/s$ by the prime number theorem, and $T=Z^{o(1)}$. We will use the following calculation twice.

For the calculation let $\beta$ be a nontorsion algebraic unit of degree $n$ with minimal polynomial $P_\beta$. Use parameters
$1\le a=Z^{o(1)}$, $Y_0=nY/d$ and

~~~math
 W\asymp nN/(ad),\quad u/n=Z^{1+o(1)},\quad
 S_0/u\asymp s,\qquad
 S_0\ll nS/(ad).
~~~

Assume we have polynomials $G_0,F_0$ divisible by $P_\beta$, with $G_0$ purely nontorsion, $n\le d_{G_0}\le n Z^{o(1)}$, $t_W(G_0)\ll Y_0$, and $F_0$ satisfying (5) at $u$ with budget $S_0$. In the first application use $\beta=\alpha$, $n=d$, $a=1$, $W=N$, $u=v$, $S_0=S$. In the second application the implicit constants for $S_0/u$ and (5) are bounded independently of $c$. In both applications

~~~math
 \ln(W/Y_0)\asymp L,\qquad \sqrt{WnL}/Y_0\asymp Z/\sqrt a,\qquad
            S_0\ll Y_0/a .
~~~

Write $`F_i^*`$ and $`G_i^*`$ for the powered layers at $r$ of $F_0,G_0$. For any polynomial $J$ the multiplicity at $z$ in $`J_i^*`$ is the $i$-th largest multiplicity among the $r$ preimages of $z$. These are monic integral polynomials, the degrees sum to $d_J$, and [interleaving (7)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives

~~~math
                 \sum_{i=1}^r t_w(J_i^*)\le t_{rw}(J)
                                  \qquad(w>d_J).                       \tag{7}
~~~

Volumes are nondecreasing and subadditive in the number of shifts. Also $t_{rw}(A(T^r))=r t_w(A)$ by separating the residue classes of the shifts.

Take $w=\lfloor u/r\rfloor$, large compared with $d_{F_0}$ by (5) and the choice of $c$. Choose $0.95r\le j\le0.98r$ with $`t_w(F_j^*)\ll S_0/r`$ by (7). We have $`d_{F_j^*}\le d_{F_0}/j`$. Form

~~~math
 I=\gcd(F_0,\mathop{\mathrm{lcm}}(F_1^*,F_j^*(T^r))),\qquad A=F_0/I .
~~~

All the lcms fit at $w$ by the choice of $c$. The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives $t_w(I)\ll S_0$, since $`t_w(F_1^*)\ll S_0`$ and $`t_w(F_j^*(T^r))\ll S_0`$. Thus $t_w(A)\ll S_0$ by the [quotient estimate](../2026-12-24/removing-torsion-by-minimizing-over-marked-divisors.md#bounding-the-quotient) at a common number of shifts $w-d_{F_0}$, followed by subadditivity. Here and below we use the quotient estimate with the width a sufficiently large multiple of the larger degree. The two input costs and the larger degree bound the quotient cost.

Every torsion root of $F_0$ is covered with full multiplicity by $I$. At an order coprime to $r$ use the preimage of the same order in $`F_1^*`$. At an order divisible by $r$, at least $r-1$ rotations by $r$-th roots of unity have that same order. Only one can lose the $r$-part, and only when the order is divisible by $r$ exactly once. Thus $j\le r-1$ suffices for $`F_j^*(T^r)`$. Hence

~~~math
             d_A\ll S_0 s^{1/3}/\lambda,\qquad T_A\ll S_0/\lambda .
~~~

If $P_\beta\mid A$, apply (2) to $G_0,A$ with budgets $O(Y_0),O(S_0)$ at $W,w$ using the shared degree $n$. Indeed $S_0/(wL)\ll\lambda/L=o(1)$ and $\ln(w/d_{G_0})\asymp L\asymp\ln(W/n)$. The lcm fits since $d_A\ll S_0 s^{1/3}/\lambda=o(w)$ and $d_{G_0}=o(w)$. This yields

~~~math
 \min\left\{\frac Z{\sqrt a},\frac{Z^2 n\lambda}{a S_0s^{1/3}}\right\}
              \ll \sqrt{S_0/(n\lambda)}+S_0/(nL).                    \tag{8}
~~~

The square root is at most $Z^{1/2+o(1)}$ while both entries on the left are at least $Z^{1-o(1)}$. The other term is $o(Z/a)$ and its ratio to the second entry is $O(bs^{1/3}/a)=o(1)$. This contradicts (8). Thus every tested prime satisfies at least one of

~~~math
 \begin{aligned}
 &\text{some root of }F_0\text{ has }r\text{-th power }\beta,           &&\text{(I)}
 \\ &F_j^*(\beta^r)=0.                                                     &&\text{(II)}
 \end{aligned}
~~~

If $[\mathbb Q(\beta):\mathbb Q(\beta^r)]=1$, (II) is impossible. In fact $`G_1^*,F_j^*`$ then share a factor of degree $n$. Use (3) at $\lfloor W/r\rfloor,w$ with budgets $O(Y_0),O(S_0/r)$ respectively by (7) and the shared-factor comparison. The same width checks hold since $`d_{G_1^*}\le d_{G_0}`$ and $`d_{F_j^*}\le d_{F_0}/j`$. Here $U\asymp Z/\sqrt{ar}$, $\ell\asymp L$ and $\mu\asymp\lambda$. This gives

~~~math
      S_0\gg n Z\sqrt{r L\lambda/a},\qquad b\gg ar ,
~~~

contrary to (6). In this and later applications with $U=Z^{1+o(1)}$, $\ell\asymp L$, $\mu\asymp\lambda$, the minimum in (3) is comparable to $U\sqrt{L\lambda}$.

### Counting all the inverse roots

We claim that the number of primes satisfying (I) is $O(b/a)$. Let $k_r\ge1$ be the number of distinct roots of $F_0$ whose $r$-th power is $\beta$. Form

~~~math
 K_r=\gcd(F_0,G_0(T^r)),\qquad
 J_r=K_r/\gcd(K_r,F_{k_r+1}^*(T^r)),\qquad F_{r+1}^*=1 .
~~~

No root above $\beta$ in $K_r$ is deleted. Above each root $z$ of $G_0$ at most $k_r$ positions remain, since each has original multiplicity strictly above the $(k_r+1)$-st in that fiber. Each retained multiplicity is at most the multiplicity at $z$ in $G_0$. By conjugacy above $\beta$ and by the moduli of the roots,

~~~math
       k_r n\le d_{J_r}\le k_r d_{G_0},\qquad
                      H_{J_r}\le (k_r/r) H_{G_0}.                      \tag{9}
~~~

At width $u$ all lcms fit with ample room, since $r d_{F_0}\ll c u$ and $r d_{G_0}=o(u)$. The substituted polynomials cost $O(r Y_0)$ and $O(r S_0)$ respectively by splitting residues and using (7) at $\lceil u/r\rceil$ for the latter. The gcd and quotient estimates give $t_u(J_r)\ll r Y_0$.

For any such polynomial we can increase the width to $w'\ge u$ with $\ln(w'/d_{J_r})=O(L)$ at a cost bounded by

~~~math
             t_{w'}(J_r)\ll t_u(J_r)+d_{J_r}+w'H_{J_r}.                \tag{10}
~~~

This is the [comparison of shift excesses (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $\ln(u/d_{J_r})\asymp L$ by (9). We use it also for other polynomials with the same logarithmic comparisons.

Group the primes by $k\le k_r<2k$ for dyadic $k$. In a nonempty group of $M$ primes take the lcm $J$ of their $J_r$ at width $W'=\lfloor T^2 W/k\rfloor$. Equations (9)–(10) and $W H_{G_0}\ll Y_0$ give

~~~math
          kMn\le d_J\le kMn Z^{o(1)},\qquad t_{W'}(J)\ll M T Y_0 .
~~~

The lower degree comes from the roots above the conjugates of $\beta$, since their positive absolute logarithmic heights are divided by distinct primes. All the degrees fit since $k,M,T=Z^{o(1)}$. Now $J\mid F_0$ and all roots of $J$ are nontorsion. Use $kMn$ for the degree in (3) at $W',u$. We have $U\asymp Z/\sqrt{aM}$, so

~~~math
        S_0\gg k n Z\sqrt{M L\lambda/a},\qquad M\ll b/(a k^2).
~~~

Summing over the bins proves the claim. In particular, since (II) is impossible without a degree drop,

~~~math
 \#\{r\in[T,2T]\text{ prime}:\mathbb Q(\beta^r)=\mathbb Q(\beta)\}
                       \ll b/a .                                      \tag{11}
~~~

## Organizing the drops by conjugacy

Return to $\beta=\alpha$. By (6) and the bound for (I), $\gg1/s$ primes remain. Each satisfies (II) and has

~~~math
 1< e_r=[\mathbb Q(\alpha):\mathbb Q(\alpha^r)] \lt r .
~~~

Indeed the first inequality follows from (11) after discarding any primes without a drop, and equality to $r$ would make $P$ a polynomial in $T^r$ by composing the minimal polynomial of $\alpha^r$ with $T^r$.

Write $R_0$ for the product of these remaining primes, $E=\mathbb Q(\alpha^{R_0})$, and take the splitting field $E(\alpha,\mu_{R_0})$ over $E$, with $\mu_h$ the group of $h$-th roots of unity. With a primitive root $\zeta$ of order $R_0$, the Galois action on $\alpha\zeta^i$ is affine on the indices $i\bmod R_0$.

There is no nonidentity translation in this group. A power of such a translation would have prime order $r$ and make all $r$ twists of $\alpha$ conjugate. Conjugating this statement gives the same property at each conjugate of $\alpha$, so $P$ would be a polynomial in $T^r$. It follows that projection to the linear part is injective, and the group is abelian.

For each $r\mid R_0$ some element fixing $\alpha^r$ acts nontrivially on $\mu_r$. Otherwise this subgroup acts by translations on the $r$ roots of $T^r-\alpha^r$, making the orbit of $\alpha$ have size one or $r$. Its size is $e_r$. The resulting affine map modulo $r$ with nonidentity linear part has a unique fixed point, which all commuting elements preserve. Combining these points gives a fixed $\delta\in\alpha\mu_{R_0}$, hence $\delta\in E$. The quotient $\alpha/\delta$ has nonzero exponent in each prime coordinate by $e_r>1$. Choose $\zeta=\alpha/\delta$.

Put $U_r=(\mathbb Z/r)^\times$ and let $H\le \prod_{r\mid R_0}U_r$ be the group of linear parts. Using the Chinese remainder theorem, define

~~~math
       \mathcal D=(\prod U_r)/H,\qquad
       C_r=\mathop{\mathrm{image}}(U_r\longrightarrow\mathcal D),
       \qquad a_r=|C_r| .
~~~

A twist $\delta\zeta^i$ with unit index has degree $d$ since its $R_0$-th power generates $E$ and its orbit over $E$ has size $|H|$. Two such twists are conjugate over $\mathbb Q$ exactly when they represent the same element of $\mathcal D$, since any conjugacy fixes their common $R_0$-th power. In particular

~~~math
 e_r=|H\cap U_r|,\qquad a_r=(r-1)/e_r .
~~~

The unit-index twists in $\alpha\mu_r$ correspond to $C_r$, with each label occurring $e_r$ times. There is just one nonunit index among the $r$ twists. By (II), at least $0.95r$ twists are roots of $F$. Consequently a set $D_r\subseteq C_r$ of at least $0.94a_r$ distinct labels occurs in $F$ for large $T$.

### Controlling the number of different groups

At each such $r$, choose a layer $`G_i^*`$ with $\lceil e_r/2\rceil\le i\le e_r$ and $`t_{\lfloor N/r\rfloor}(G_i^*)\ll Y/e_r`$ by (7). It vanishes at $\alpha^r$, has degree $O(d_G/e_r)$ and log measure $O(rY/(e_r N))$. Put

~~~math
                      B_r=\gcd(F,G_i^*(T^r)).
~~~

This includes every label of $D_r$. We have

~~~math
            a_r d\ll d_{B_r}\ll a_r d_G,\qquad t_N(B_r)\ll a_r Y .     \tag{12}
~~~

The degree follows from the conjugacy description and the degree of the substitution. For the volume first take the gcd at $v$ where both polynomials fit with room to spare. The substitution costs $O(rY/e_r)$ by splitting the shifts, and $F$ costs $O(S)=O(Y)$. Then use (10) with $\ln(v/d_{B_r})\asymp L$ and $NH_{B_r}\ll rY/e_r$.

Starting with an empty set $D$, add a prime and adjoin $D_r$ to $D$ whenever $|D_r\setminus D|\ge a_r/20$. Stop when no such prime remains. Put $h=\sum a_r$ over the selected primes and take the lcm $J$ of their $B_r$. Its degree is between $c_1 hd$ and $C_1 h d_G$ for absolute positive constants by the new labels, each representing a distinct degree-$`d`$ polynomial. Also $t_N(J)\ll h Y$ by (12), with $h=Z^{o(1)}$ so all the lcms fit. Apply (3) to $J\mid F$ at $N,v$ using degree $c_1 hd$ and $U\asymp Z/\sqrt h$ to obtain

~~~math
             S\gg d Z\sqrt{h L\lambda},\qquad |D|\le h\ll b .         \tag{13}
~~~

Every $C_r$ now has at least $0.85a_r$ elements in $D$. In a cyclic group of order $a_r$, the fraction of ordered pairs failing to generate it is at most

~~~math
      \sum_{p\mid a_r,\ p\ {\rm prime}}\frac1{p^2}
       \le\sum_{n\ge2}\frac1{n^2}
       \le\frac14+\frac19+\frac1{16}+\int_4^\infty x^{-2}\,dx<0.68.
~~~

Indeed a proper subgroup is contained in one of prime index. As $0.85^2>0.68$, each distinct group is generated by at least one pair from $D^2$. A pair determines its subgroup. Thus there are $O(b^2)$ different groups. Some one group of order $a\ll b$ occurs for a set $\mathcal R$ of primes with

~~~math
                       |\mathcal R|\gg 1/(s b^2),           \tag{14}
~~~

where the ratio to $b$ tends to infinity by (6).

## Removing all the drops in one group

Let $R=\prod_{r\in\mathcal R}r$. For $Q\mid R$ put $e_Q=[\mathbb Q(\alpha):\mathbb Q(\alpha^Q)]$. For $Q>1$,

~~~math
 e_Q=|H\cap\prod_{r\mid Q}U_r|=\varphi(Q)/a,\qquad Q/e_Q\asymp a .      \tag{15}
~~~

Indeed the image of this product in $\mathcal D$ is the one common group. The ratio $\varphi(Q)/Q$ is bounded below since $\sum_{r\mid Q}1/r=O(1)$ for primes in $[T,2T]$. We use $e_1=1$.

Set $\eta=\alpha^R$. **For every $r\in\mathcal R$ we have $\mathbb Q(\eta^r)=\mathbb Q(\eta)$.** To check this, work over $\mathbb Q(\alpha^{rR})$ in the splitting field obtained by adjoining $\alpha$ and $\mu_{rR}$. The same translation argument shows that its affine group on indices modulo $rR$ is abelian, including when $r^2\mid rR$. Some element $\sigma$ fixing $\alpha^r$ has linear part $a_\sigma\ne1\bmod r$, as before. Its translation part $b_\sigma$ is divisible by $R$. For any group element $\tau$, commutation gives

~~~math
              (1-a_\sigma)b_\tau=(1-a_\tau)b_\sigma\pmod {rR}.
~~~

Thus $r\mid b_\tau$ and $\tau$ fixes $\alpha^R$, as asserted.

### The short count after taking the power

Take any $r\in\mathcal R$. Each of the $\ge0.94a$ labels from $D_r$ gives $e_R$ distinct roots of $F$ with $R$-th power $\eta$. Indeed their indices form an orbit of the subgroup in (15) with $Q=R$ under multiplication on unit indices, starting at a twist in $\alpha\mu_r$. Different labels give disjoint orbits. This supplies $l\gg R$ distinct roots $z_1,\ldots,z_l$ above $\eta$.

Put $n=d/e_R$, $u=\lfloor v/R\rfloor$. Since $v/R\asymp n(v/d)/a$, this has $u/n=Z^{1+o(1)}$. Consider binary polynomials

~~~math
                 \sum_{i=0}^{l-1} T^i A_i(T^R),\qquad \deg A_i\lt u .
~~~

Their remainders modulo $F$ determine all $A_i(\eta)$, by the invertible Vandermonde matrix on the $z_j$. The joint log count modulo $F$ is $O(S)$ by (5) and the remainder bound following it. Thus

~~~math
                        S_u(\eta)\ll S/R .                              \tag{16}
~~~

Using only one conjugacy class here could lose the unbounded factor $a$.

### The long polynomial after taking the power

Put $W=\lfloor N/R\rfloor\asymp nN/(ad)$. We need a polynomial $G_0$ containing the minimal polynomial of $\eta$, of degree at most $n Z^{o(1)}$ and cost $O(Y/e_R)$ at $W$. The product $R$ can be too large for direct interleaving. Adjoin its primes one at a time. At a partial product $Q$ maintain a purely nontorsion polynomial $J$ vanishing at $\alpha^Q$ with

~~~math
       e_Q\left(\frac{d_J}{d_G}+\frac{t_{\lfloor N/Q\rfloor}(J)}{Y}\right)
                           \le 1+t_N(G)/Y .
~~~

Start with $G$. For the next prime $r$, $\lfloor N/(Qr)\rfloor>d_J$ because $Q/e_Q\ll a$ and $ar d_G/d=Z^{o(1)}$. The first $e_{Qr}/e_Q$ layers at $r$ all vanish at $\alpha^{Qr}$. Among these take the one minimizing the sum inside parentheses at the next width. Its value is at most $e_Q/e_{Qr}$ times the previous one by (7) and the degree sum. This preserves the displayed bound with no loss at each step. The last polynomial is the required $G_0$.

Apply (5) at $u$ to $\eta$ using a sufficiently large fixed multiple $S_0$ of $S/R$ as budget, by (16). This supplies $F_0$ for the second application of (11). We have $S_0/u\asymp s$ and $S_0\ll nS/(ad)$ by (15). The constants in these comparisons come from the fixed fraction of labels, the bound on $\varphi(R)/R$, and the original remainder estimate, all independent of $c$. Thus the original choice of $c$ can serve both applications.

Every prime of $\mathcal R$ preserves the degree of $\eta$. Equation (11) gives $|\mathcal R|\ll b/a$, contradicting (14). This excludes (4) and proves (1) and (1a).
