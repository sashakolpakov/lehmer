# How powers and squarefree twists amplify the count of weighted failures

In the consolidated manuscript *Weighted subset sums of powers in a prime cyclic group*, Section 17 counts the polynomials that fail a threshold for the actual weighted optimum. There is a logarithmic gain in the quantitative implication (W9). In what follows the count is the weighted one in (W8).

A source polynomial is monic, irreducible over the rationals, has constant term $\pm1$, and has a root of infinite multiplicative order. Call it primitive in its exponents when the positive exponents of its nonzero coefficients have greatest common divisor one. For a root $\alpha$ let $b(\alpha)$ be the limiting maximal density of selected positions in the finite prefixes of $1,\alpha,\alpha^2,\ldots$ under the nonempty-subset cap of one at every value, each subset having weight $2^{-|S|}$. This limit is the infimum, by restriction to successive blocks. Let $K(s)$ count the exponent-primitive source polynomials with $b(\alpha)<s$, for $0<s\le1$.

List the positive integers $k\varphi(j)$ with multiplicity, for $k\ge1$ and *squarefree* $j\ge1$, in nondecreasing order $t_1,t_2,\ldots$. Both $j=1$ and $j=2$ contribute. If $K(s)=K<\infty$, then **every** source polynomial has logarithmic Mahler measure at least

```math
 h_K=\frac{s\ln(3/2)}{t_{K+1}}.
```

Here $t_{K+1}\sim K/\ln K$ as $K\to\infty$. In particular the manuscript's contribution $s\log_2(3/2)/[8(K+1)]$ to the uniform retained fraction can be replaced by $s\log_2(3/2)/(8t_{K+1})$. The independent contribution $s/2^{\lceil K/2\rceil}$ in (W9) still applies. The results below give the size of the family a small-measure source would force. Finiteness at any fixed positive threshold remains open.

## A different failing polynomial for every pair of indices

Fix an arbitrary source unit $\alpha$ and put $H=\ln M(\alpha)>0$. Group its distinct conjugates if their quotient is a root of unity, and let $\beta$ be the product of the conjugates in its group. All groups have the same size $v$ and are permuted transitively. Their products are distinct even modulo roots of unity: each such product is a root of unity times the $`v`$th power of a representative. Thus these products are precisely the distinct conjugates of $\beta$. All conjugates in a group have the same absolute value, giving $\ln M(\beta)=H$. In particular, no power of $\beta$ identifies two of its conjugates.

For squarefree $j$, choose a primitive $`j`$th root of unity $\zeta_j$, and for $k\ge1$ put $\gamma_{j,k}=\zeta_j\beta^k$. Its conjugates belong to groups indexed by the conjugates $\beta_i$ of $\beta$. Inside the $`i`$th group each value is $\beta_i^k$ times a primitive $`j`$th root of unity. There are at most $\varphi(j)$ such values in each group, so

```math
                    \ln M(\gamma_{j,k})\le k\varphi(j)H .
```

Its minimal polynomial is primitive in its exponents. Otherwise all its roots would be invariant as a set under multiplication by a primitive $`\ell`$th root of unity for some prime $\ell$. Rotation must preserve each individual group because a root-of-unity ratio identifies its index $i$. The ratio of any two twists in one group is a $`j`$th root of unity, forcing $\ell\mid j$. For $j$ squarefree the orbit of a primitive $`j`$th root under such a rotation contains a nonprimitive one. Indeed the exponents in an orbit visit every residue modulo $\ell$ because $j/\ell$ is invertible there. This contradicts the description of the group. For $j=1$ the groups are singletons.

Different pairs $(j,k)$ yield different polynomials. A shared root would give $\zeta\beta_i^k=\zeta'\beta_{i'}^{k'}$. The absolute logarithmic Weil height, unchanged by conjugacy and torsion and multiplied by a positive power, first gives $k=k'$ since $\beta$ has positive height. Taking a power to remove both twists then gives $i=i'$. Equality of the twists gives $j=j'$.

For any source $\gamma$ of fixed degree $d$, the native support on $L$ sites has size at most $(6L)^d M(\gamma)^{L-1}$ by packing in the conjugate box. A passing $B$-site mask requires at least $(3/2)^B-1$ values by summing the cap. Consequently $b(\gamma)\le\ln M(\gamma)/\ln(3/2)$. Each pair for which $k\varphi(j)H<s\ln(3/2)$ therefore counts in $K(s)$. If $H<h_K$ at least $K+1$ distinct polynomials would count. Strict inequalities here accommodate ties in the sequence $t_i$. [Endpoint packing and the weighted-cap upper bound](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

One can keep the field degree in the count. For $E=\mathbb Q(\beta)$ put $e_j=[E(\zeta_j):E]$. The equality $\mathbb Q(\beta^{jk})=E$ implies $\mathbb Q(\gamma_{j,k})=E(\zeta_j)$, by taking the $`j`$th power and then recovering the twist. Thus $\ln M(\gamma_{j,k})=k e_j H$. The $\varphi(j)$ possible primitive twists give exactly $\varphi(j)/e_j$ distinct polynomials for this $j,k$. An automorphism taking one twisted root above $\beta^k$ to another must fix $E$, and its orbit over $E$ has size $e_j$. In particular, if $E$ contains a primitive $`\ell`$th root for an odd prime $\ell$, all $\ell-1$ such twists at $k=1$ cost exactly $H$ apiece.

## Counting the pairs and returning to the finite input

Write $`A(T)=\#\{(j,k):j\text{ squarefree},\ k\varphi(j)\le T\}`$. The estimate
```math
             \sum_{j\le X}\frac{\mu^2(j)}{\varphi(j)}=\ln X+O(1)
```
has a short proof. The Dirichlet series on the left, with factor $j^{-z}$, is $\zeta(1+z)G(z)$, where the prime factor of $G$ is $1+(p^{-z}-p^{-2z})/[p(p-1)]$. Its coefficients $g_l$ are absolutely summable with a logarithmic weight, as follows from absolute convergence at $z=-1/4$, and $\sum g_l=G(0)=1$. Convolving with the harmonic sum through $X/l$ gives the estimate.

In the count over $j\le T$ the integer parts lose at most $T$, giving $A(T)\ge T\ln T-O(T)$. For the remaining terms $j>T$ put $F(j)=j/\varphi(j)$. One has $\sum_{j\le X}F(j)^2\ll X$: expand into a sum over squarefree divisors with nonnegative local weights $c_p=(1-1/p)^{-2}-1$, and use $\prod_p(1+c_p/p)<\infty$. In a shell $2^vT<j\le2^{v+1}T$ with $v\ge0$, the contributing terms satisfy $F(j)>2^v$, and each is at most $2^{-v}F(j)$. Their sum is therefore at most $2^{-2v}\sum_{j\le2^{v+1}T}F(j)^2\ll2^{-v}T$. Summing gives $A(T)=T\ln T+O(T)$. Inversion proves the asserted asymptotic. For example, $A(21)=96$ and $A(22)=102$, so a finite count of 100 gives $t_{101}=22$. For an individual $K$ the sequence can be found by finite totient enumeration, since $j\le2\varphi(j)^2$.

For the retained fraction use the signed-digit inequality (4) of the consolidated manuscript on the lift of a colliding input: $D/a\ge\min(5,H/\ln2)/8$. If all subset sums are distinct the entire list works. Independently, the native dissociation inequality transfers to the original positions and gives $17/[40\lceil\ln(10)/(2h_K)\rceil]$ at the same lower measure bound. The infimum formula (W3) gives these estimates for the original worst fraction, including the short inputs. The exponent-primitive family defining $K(s)$ is essential to this argument: it includes ordinary positive powers even when their minimal polynomials become reducible after substitution. [Uniform dissociation bound at a given measure](decoding-a-binary-power-cube-from-its-real-relation-space.md) · [Native and finite prefix comparison](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

## A single observed concentration forces a count at every later row

Let $N=2\lfloor a/2\rfloor$ be a positive even short width at a sufficiently large eligible prime. Prescribe any word of $N/2$ signs and place those signs, in order, on a uniformly chosen subset of that size. Suppose one observed target has probability at least $\pi>0$, and put $u=-\ln(\pi)/(N-1)$. For any positive integer $r$ define
```math
 J_r(h)=\frac1r\ln\frac{\Theta(2\pi^2/r)}
                       {\Theta((2\pi^2/r)e^{2rh})},\qquad
 \Theta(w)=\sum_{j\in\mathbb Z} e^{-wj^2}.
```
For $L\ge1$ and $0<s\le1$, the two strict inequalities
```math
 u<\ln(16/15),\qquad
 u\lt J_r\!\left(s\ln(3/2)/t_L\right)
```
force **at least $L$ failures** at threshold $s$ in every sufficiently late weighted row $K_m(s)$ of the manuscript.

Indeed if all ordinary subset sums on the original list were distinct, the finite sign-placement bound would give $\pi\le(15/16)^{N-1}$. Otherwise the exact prime lift exists. The same sign-placement inequality bounds $u$ from below by $J_r(H)$ with no polynomial conditioning loss. Since $J_r$ is strictly increasing, $H<s\ln(3/2)/t_L$. The family constructed above now gives $L$ distinct polynomials with strict limiting failure at $s$. This finite list is eventually in every row's degree and coefficient budget. For each its optimum divided by the row width tends to a limit strictly below $s$. All $L$ therefore count eventually. [Finite comparison for every sign order](the-largest-atom-for-every-order-of-signs-on-random-power-positions.md)

There is an explicit row cutoff if the observed test passes with a margin. Choose $h_0<s\ln(3/2)/t_L$ with $u<J_r(h_0)$ and set $D_0=(a-1)t_L$ and $\Delta=s\ln(3/2)-t_Lh_0>0$. Every integer $m$ satisfying
```math
 m\ge 2^{D_0+1},\qquad A=(m!)^2,\qquad
 D_0\ln(6A)+\ln2\lt A\Delta
```
already has $K_m(s)\ge L$ for the **integer polynomial count**. Indeed each of the $L$ twists has degree at most $d\varphi(j)\le D_0$. Its coefficient one-norm is at most $2^{D_0}M(\gamma)<2^{D_0+1}$ by expanding its linear factors. Thus it is in the finite list of degree and coefficient budget $m$. Its binary support at width $A$ has size at most $(6A)^{D_0}\exp(At_Lh_0)$. Adding one costs at most a factor of two, so the second displayed inequality gives $B_\gamma(A)<sA$. Identifying the same integer count with the weighted root count at the manuscript's selected prime uses the separate prime-realization threshold in (W7).

Along any sequence of such observations with $u\to0$, taking $r=1$ first shows $H\to0$. Then taking $r$ nearest to $1/(2H)$ gives $u\ge H(1-O(e^{-c/H}))$ by Poisson summation. Thus, for fixed $s$, an observation of rate $u$ forces at least $(1-o(1))T\ln T$ distinct eventual failures, with $T=s\ln(3/2)/u$ and the row threshold allowed to depend on the observed input. This implication needs no degree-to-width hypothesis. It remains unknown whether the observed rates can actually tend to zero.
