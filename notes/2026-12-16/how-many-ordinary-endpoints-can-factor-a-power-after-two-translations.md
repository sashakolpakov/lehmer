# How many ordinary endpoints can factor a power after two translations?

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and let $x$ have multiplicative order at least $n$ in $\mathbb F_p^\times$. Write $S$ for the set of distinct ordinary sums of subsets of $1,x,\ldots,x^{n-1}$, $Y=|S|$, and $g=(\ln Y)/n$. For nonzero $t$ put
~~~math
 I(t)=\max_{a,b\in\mathbb F_p}\#\{(z,w)\in S^2:(z-a)(w-b)=t\}.
~~~
Fix $0<\kappa<1/2$. On a set of primes of relative density one, uniformly over all eligible $x$ with $g$ sufficiently small in terms of $\kappa$, and all integers $|j|\le p^\kappa$, both signs satisfy
~~~math
 \frac{\ln(2+I(\pm x^j))}{\ln Y}
    \ll \frac{\ln v}{v^{1/5}},\qquad v=\ln(1/g).                    \tag{1}
~~~
Thus **$Y^\eta$ matches suffice for a positive original growth exponent** for every fixed $\eta>0$. Both centers can be chosen arbitrarily after seeing the endpoints. The bound is subpower in $Y$ as $g\to0$ and applies to distinct endpoints, irrespective of the number of words representing each endpoint. The earlier all-prime estimate in the middle range of power exponents gives $O(gY)$ matches, while the density-one bound valid for every product value gives $O(Y/\ln(1/g))$. [Earlier hyperbola bounds](../2026-12-15/how-much-of-an-ordinary-subset-sum-set-can-lie-on-a-modular-hyperbola.md)

## An additive bound for one coset of units

Let $F$ be a number field of degree $d$ and let $S'$ be the distinct binary sums of any list of algebraic integers in $F$. Set $Y'=|S'|$. For any $B\subseteq S'$, suppose there are $a,\lambda\in F$ with $\lambda\ne0$ such that $B\subseteq a+\lambda\Gamma$ for a multiplicative group $\Gamma\subset F^\times$ of rank $r$. For every integer $h\ge2$,
~~~math
 \ln (\max(1,|B|))\le \ln 2+
 \frac{\lceil\log_2(h+1)\rceil}{h}\ln Y'
       + 4h^3(h+hr+1)\ln(8h).                                       \tag{2}
~~~
Choose a complex embedding and rotate an open half-plane through zero to contain at least half of $(B-a)/\lambda$. One can avoid boundary points as the set is finite. No sum of any nonempty list of elements from this half-plane is zero. For any fixed sum of $h$ elements, division by that sum gives a linear equation with fixed nonzero coefficients on $\Gamma^h$ of rank $hr$. All its occurring ordered solutions are nondegenerate, including those with repetitions. The quantitative unit-equation theorem bounds their number by $(8h)^{4h^4(h+hr+1)}$. There are at most $|hS'|$ different sums since the affine normalization is invertible on these sums. In $hS'$ each site has a digit in $[0,h]$. Expressing those digits in binary gives $|hS'|\le(Y')^{\lceil\log_2(h+1)\rceil}$. Count the ordered tuples and take the $h$th root. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

Now let distinct pairs in $(S')^2$ satisfy $(z-a)(w-b)=t$, where $a,b\in F$ can be nonintegral and $t$ is an algebraic unit. At any finite place, if $a$ is nonintegral, then $|z-a|=|a|$ for every pair. If $b$ is nonintegral the corresponding equality $|w-b|=|b|$ again fixes $|z-a|$. If both are integral, both factors must be units at that place. It follows that $(z-a)/(z_0-a)$ is a unit of $F$ for any two matched points. Thus (2) applies to the entire set of matched inputs with $r\le d-1$, by Dirichlet's unit theorem. More generally when the product is a unit outside a specified set of $s$ finite places, use the group of units outside these places of rank at most $d-1+s$. The argument does not require either center to belong to the binary set.

## Interpolating every pair and the prescribed product

On $X=2^{n-1}<p<2X$, the measured-rate inverse at sufficiently small $g$ supplies a monic irreducible nontorsion unit polynomial $P$ marked at $x$ with complex root $\alpha$. Its degree and logarithmic measure satisfy
~~~math
  d\ll ng/v,\qquad H=\ln M(P)\ll g,\qquad
  Y_n(\alpha)\le \exp(n(g+O(e^{-c/g}))).
~~~
The list of all such labels of bounded measure and degree at most $n$ has size $X^{o(1)}$. Fix a small $\rho>0$ with $8\rho+2\kappa<1$. By taking the upper bound on $g$ small enough, keep only labels with native support size $Y'\le X^\rho$ and choose one word for every native endpoint. Every such endpoint reduces to the value of that word. [Measured-rate inverse and fiber estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For each label sieve all nonzero norms of native endpoint differences. Suppose now that at least three different modular pairs satisfy $(z-a)(w-b)=t\ne0$. The inputs and outputs are each distinct. The matrix of rows $(z_i,w_i,1)$ at any three of the pairs is invertible modulo $p$. A line meets this nonsingular hyperbola at most twice, as is also seen by substituting its linear equation into the product. Over the native field denote its determinant by $D$, so $D\ne0$. Cramer's rule for the three equations $z_iw_i=B z_i+A w_i+C$ gives coefficients $B=D_B/D,A=D_A/D,C=D_C/D$. The generic equation $(z-A)(w-B)=C+AB$ specializes to the required one.

For each additional pair sieve the nonzero norms of the determinant with rows $(z_i,w_i,1,z_iw_i)$ on the four pairs. Also sieve for each triple and exponent $|j|\le(2X)^\kappa$ the nonzero norms of
~~~math
                 D_C D+D_A D_B\mp\alpha^j D^2.
~~~
All these expressions are algebraic integers, including at negative $j$ since $\alpha$ is a unit. Each determinant or product contains only boundedly many endpoint factors per monomial, with bounded integer coefficients. At any conjugate $\beta$, an endpoint has modulus at most $n\max(1,|\beta|)^{n-1}$. Thus the norms have log absolute value $O(d\ln(2n)+(n+|j|)H)$, using $M(\alpha^{-1})=M(\alpha)$ for negative $j$. The dyadic cost including the list, the eight endpoints and all exponents is at most $X^{8\rho+2\kappa+o(1)}$ prime divisors. The endpoint difference sieve is included in this estimate. Summing dyads preserves relative density one.

Outside this exceptional set, $Y'=Y$ bijectively. All modular incidences on each selected hyperbola lift to the single native equation with the two Cramer centers and **unit** product $\pm\alpha^j$. Apply (2) with $r\le d-1$. Since $d/\ln Y\ll1/v$, taking $h=\lfloor v^{1/5}\rfloor$ gives (1). The additive constants are harmless since $d\ge1$ implies $1/\ln Y\ll1/v$. Fewer than three pairs already satisfy the bound.

## Every prime in the sparse representation range

There is an absolute $c_0>0$ with the following variant at **every sufficiently large prime**. Count only the pairs whose two endpoints have binary representatives of weight at most $k\ge1$. At every eligible multiplier of sufficiently small $g$, (1) bounds this count for $|j|\le c_0 n/g$ whenever
~~~math
                    \ln(2k)\le c_0 v/g .
~~~
Indeed at a conjugate replace the preceding coefficient bound $n$ by $k$ in the determinants. Their log norms, including endpoint differences, are at most $C(d\ln(2k)+(n+|j|)H)<\ln p$ under these assumptions after fixing $c_0$ sufficiently small. Therefore all the needed identities of these sparse representatives lift at this individual prime. In (2) use the full native support, whose log is at most $n(g+O(e^{-c/g}))=(1+o(1))\ln Y$ by the same inverse. This proves the sparse assertion. Taking $k=n$ shows that even at unrestricted primes and with unrestricted weights, $Y^\eta$ matches at any $|j|\le n$ force $g\gg_\eta(\ln\ln n)/\ln n$ for all sufficiently large $n$. Indeed otherwise both the displayed sparsity condition and the small-rate unit-equation bound exclude so many matches.

The unit-product condition permits arbitrary translations, but requires arithmetic information about the product value. Neither the existence of a rich hyperbola of this kind at every eligible multiplier nor the uniform positive original exponent follows from (1).

## The first width at which many inverses can appear

For fixed $0<\eta<1$ define $m_\eta$ to be the least width for which at least $Y^\eta$ distinct nonzero members $z$ of the original $S$ have $z^{-1}\in S_{m_\eta}(x)$. At large eligible inputs this width exists since full periods allow arbitrary multiples of one. On a density-one set of primes, every sequence with $g\to0$ satisfies
~~~math
                  \liminf\frac{g m_\eta}{\ln p}\ \ge\ 1.              \tag{3}
~~~
The right side is the predicted covering threshold obtained by extrapolating the original support rate. This test asks only for a fixed small power of the original endpoints to acquire an inverse. In particular a uniform estimate $m_\eta=O(\ln p)$ for all eligible inputs on density-one primes would force positive original growth. A bound $m_\eta\le(1-\epsilon)(\ln p)/g$ with any fixed $\epsilon>0$ would also suffice on the small-rate inputs.

Here is the sieve at this larger width. Use the preceding dyads and bounded-measure list, of cardinality $\exp(O(n/\ln n))$. Take $T=X\exp(-n/\sqrt{\ln n})$. For each label with $2\le Y'\le X^\rho$ put
~~~math
                  k=\left\lfloor\frac{\ln T}{\ln Y'}\right\rfloor-1,
                  \qquad m=kn .
~~~
Take $\rho<1/4$ so $k\ge1$ eventually. The native endpoints at width $m$ number at most $(Y')^k$, by splitting into $k$ consecutive length-$n$ words. For one representative of each original and each long native endpoint test $zw-1$ and discard prime divisors of every nonzero norm. Their count is at most $Y'(Y')^k\le T$ per label before counting primes. The log absolute norm per test is $O(d\ln(2m)+(m+n)H)$ and $m=O(n^2)$ since $Y'\ge2$. Thus the total number of discarded dyadic primes is at most $T\exp(O(n/\ln n))n^{O(1)}=o(X/\ln X)$. At all remaining marks the short set and native short set are already in bijection, and any modular inverse hit at width $m$ lifts to a product equal to one. All those short endpoints are therefore native algebraic units. Equation (2) bounds their number by $Y^{O(\ln(v)/v^{1/5})}$, using $Y'=Y$. As $g\to0$, this is eventually below $Y^\eta$. Finally $mg=k\ln Y\ge\ln T-2\ln Y=(1-o(1))\ln p$, proving (3). The lower bound does not supply a uniform upper estimate on $m_\eta$.

## Allowing the long word one arbitrary translation

Write $m_\eta^*$ for the least width for which **some translate** of $S_{m_\eta^*}(x)$ contains the reciprocals of at least $Y^\eta$ original nonzero endpoints. Put $g_2=n^{-1}\ln|S+S|$. On density-one primes along any eligible sequence with $g\to0$,
~~~math
               \liminf\frac{g_2 m_\eta^*}{\ln p}\ \ge\ 1.              \tag{4}
~~~
In particular, since $g_2\le2g$, a positive uniform gap is equivalent to the following assertion entirely in prime fields: **There exists a fixed $C$ such that, on a density-one set of primes, every eligible $x$ has a translate of $S_{\lceil Cn\rceil}(x)$ containing at least $\sqrt Y$ reciprocals of its distinct original nonzero endpoints.**

For (4), on the same dyads first discard the prime divisors of the nonzero norms of all $z_1-z_2-z_3+z_4$ on the short native sets. The cost is $X^{4\rho+o(1)}$. Complementing the binary digits reflects the support in either field, so at every retained mark $D'=|S'_n-S'_n|=|S-S|=|S+S|$. Here $S'_m$ denotes the native word set. For each label take
~~~math
        k=\left\lfloor\frac{\ln T-2\ln Y'}{\ln D'}\right\rfloor,
                     \qquad m=kn .
~~~
The differences of long words satisfy $|S'_m-S'_m|\le(D')^k$. Sieve all nonzero norms of $z_0-z-z_0 z u$ for $z_0,z\in S'_n$, $u\in S'_m-S'_m$. There are at most $T$ choices per label. Each log norm is polynomial in $n$, using the same conjugate bounds as for (3), and the total cost is again $o(X/\ln X)$.

Given any translate with an inverse hit, select one anchor $z_0^{-1}=b+w_0$ and for every further matching short endpoint write $z^{-1}=b+w$. Use the same names for any native representatives of the endpoints. Both short lifts are nonzero. The difference $u=w-w_0$ occurs in the sieve. The vanished norm test forces $1/z-1/z_0=w-w_0$ natively, so all pairs lie on the single native curve $z(w+1/z_0-w_0)=1$. The unit-coset argument applies independently of the translate. For small $g$ the number of matches is below $Y^\eta$. As $g\to0$, $m g_2\ge\ln T-2\ln Y-\ln D'=(1-o(1))\ln p$, proving (4).

For the converse in the stated equivalence, assume a positive lower bound on the measures of nontorsion units. The measured-rate inverse then gives $g\ge c>0$ on eligible inputs for all large primes. On density-one primes every eligible order $r$ has $\varphi(r)>2\ln p$. Indeed remove orders in $[n,4n\log_2(2n)]$ on each dyad by the shifted-prime divisor bound; above this interval $r/(1+\log_2 r)>2\ln p$ for large $n$. With the fixed positive measure bound, the joint-prefix Fourier estimate gives, for every fixed $\epsilon>0$, a $C$ such that the ordinary word at width $\lceil Cn\rceil$ has maximum endpoint probability at most $p^{-1+\epsilon}$. Its support therefore has size at least $p^{1-\epsilon}$. Averaging the translate gives a mean of at least $(Y-1)p^{-\epsilon}$ inverse hits. Choose $\epsilon>0$ small enough in terms of $c$ that this exceeds $\sqrt Y$. Conversely (4) rules out $g\to0$ on the intersection of the density-one sets under the asserted logarithmic-width bound. A uniform positive original rate there implies the measure gap: reductions of any fixed unit of smaller log measure at completely splitting primes have $Y_n\le\exp(n\ln M(\alpha)+O_\alpha(\ln n))$ and order at least $n$ away from a set of density zero, contradicting the uniform rate for measures arbitrarily close to one. [Joint-prefix bound at fixed positive measure](near-uniform-binary-words-from-one-joint-prefix-and-the-density-one-reaching-width.md#fourier-decay-from-the-joint-prefix) · [Order sieve on dyads](../2026-12-15/the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order) · [Fixed-unit reduction and support size](../2026-12-15/additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#selecting-the-source-before-the-prime)

The coefficient one in (4) has a conditional sharpness statement. If there are units with log measure tending to zero, there is a sequence of eligible marked primes on any preassigned density-one set with
~~~math
      g\longrightarrow0,\qquad \frac{g_2}{g}\longrightarrow1,
        \qquad \frac{g m_\eta^*}{\ln p}\longrightarrow1.             \tag{5}
~~~
To verify this, fix first a nontorsion unit $\alpha$ of log measure $0<H<\ln2$. Write $s=\lim_{j\to\infty} j^{-1}\ln Y_j(\alpha)$ for its native support exponent, which exists by subadditivity. The native bounds give $(1-e^{-2H})/2\le s\le H$. At every sufficiently large marked prime $g\to s$ since short-word differences have norm at most $n^d e^{(n-1)H}<p$. The native embedding box bound for digits in $[0,2]$ also gives $g\le g_2\le H+O_\alpha(\ln n/n)$.

Choose $0<\epsilon<(1-\eta)s/\ln2$ and set $m=\lceil(1-\epsilon)\ln(2X)/s\rceil$ on the dyad. There are at least $e^{sm}$ native endpoints. Prescribe $B=\lceil(2X)^{1-\epsilon}\rceil$ distinct representatives. Each nonzero pair difference has norm with logarithm $O_\alpha(n+\ln n)$, so the sum of the number of colliding pairs over dyadic primes and scalar roots is $O_\alpha(B^2 n)$, even with the crude divisor count. Outside $O_\alpha(Bn)=o(X/\ln X)$ primes there are at most $B$ such collisions at each marked root. Cauchy–Schwarz gives $Y_m(x)\ge B/3$ there. Averaging the translation yields at least $(Y-1)B/(3p)>Y^\eta$ hits eventually. Choose arbitrarily large completely split primes in the density-one sets for (4), this estimate, the order cutoff and the prescribed prime restriction. For each fixed source take them large enough to realize the limiting estimates before decreasing $H$. Then $g_2/g\to1$, the upper limit of $g m_\eta^*/\ln p$ is at most one, and (4) gives the matching lower limit. [Native measure bounds and subadditivity](../2026-12-15/additive-and-multiplicative-sidon-conditions-on-long-power-windows.md#selecting-the-source-before-the-prime)
