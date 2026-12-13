# A linear mean bound for centers at orders below a fixed power of the prime

At a prime $p$, put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Mark the multipliers whose first $a$ powers have nonempty weighted rank below $\delta a$, for fixed $0<\delta<0.67$. Choose $\sqrt a\le Q=o(a)$ and a nonempty set of prime steps in $[Q,2Q]$, and put $t=a/Q$. At a divisor $R>\sqrt p$ of $p-1$ coprime to the steps, let $C_p(R)$ count marked multipliers of exact order $R$ having at least one incoming edge $z\mapsto z^q$ from another marked multiplier. This includes the centers having every possible incoming edge. The order can be even or have repeated prime factors. [Definition and structure of the prime-step graph](prime-power-steps-split-the-failing-multipliers-into-stars.md)

On prime dyads $X=2^{n-1}<p<2^n=2X$, the width $a$ is constant. Write $\mathbb E_p$ for the uniform prime mean and take an empty maximum as zero. For every fixed $1/2<\nu<1$,

```math
       \mathbb E_p\max_{\sqrt p\lt R\le p^\nu} C_p(R)
                  \ll_{\delta,\nu}t .                                    \tag{1}
```

More precisely, fix an integer $k\ge2$. If $\nu<k/(k+1)$, then outside one exceptional set of primes every such exact order has all its center labels in a multiplicative group of rank at most $k-1$ modulo roots of unity. The group may depend on $p,R$. The exceptional contribution to the mean maximum is $O_{k,\delta,\nu}(X^{-(1-\nu(k+1)/k)+o(1)})$. At the upper endpoint the same rank and mean bounds hold through $R\le p^{k/(k+1)}/(\ln p)^\theta$ for every fixed $\theta>0$, with exceptional contribution at most $(\ln X)^{-\theta(k+1)/k+o(1)}$. In particular the lifts at one order through $p^{2/3}/\ln p$ all lie on one rational multiplicative line at every nonexceptional prime.

## Simultaneous lifting of short multiplicative relations

A center with any incoming edge has a native monic irreducible unit polynomial of degree at most $B=\lfloor\delta t\rfloor$ and logarithmic Mahler measure bounded by a constant $U_\delta$. All possible polynomials together, including the possible root choices, number at most $N=\exp(O_\delta(t/\ln(2t)))$. We use this whole catalogue, so selecting steps, centers or an order after seeing $p$ costs nothing further. [Center degree and catalogue bound](prime-power-steps-split-the-failing-multipliers-into-stars.md#counting-centers-at-one-exact-order) · [Count at a fixed measure cap](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For each ordered tuple of $k$ catalogue polynomials and each nonzero integer vector $u$ of maximum norm at most $T$, take the product of $\alpha_1^{u_1}\cdots\alpha_k^{u_k}-1$ over all tuples of their conjugate roots for which this factor is nonzero. The product is a nonzero rational integer, taking the empty product as one. The units allow negative exponents, and the set of factors retained is invariant under Galois. Its log absolute value is at most

```math
             B^k\ln2 + kT U_\delta B^{k-1}.
```

Indeed each absolute difference is at most twice the product of $\max(1,|\alpha_i^{u_i}|)$, and a unit and its inverse have equal Mahler measure. The same majorants are at least one on the omitted tuples. Multiply the nonzero integers for the polynomial tuples and all exponent vectors. For $T\ge B$ the logarithm of the resulting positive absolute value is at most $O_{k,\delta}(N^k(1+B)^k T^{k+1})$. [Conjugate-product construction for two labels](which-fractional-powers-can-miss-a-determinant-at-one-exact-order.md)

Delete its prime divisors in the dyad. There are at most its logarithm divided by $\ln X$ of them. At every remaining prime fix one reduction place on $\overline{\mathbb Q}$ above $p$. Each scalar root in the catalogue has a conjugate above it at this place, by reducing the factorization of its monic polynomial. Now every multiplicative relation with exponents in the tested box holds for **any** chosen lifts at that common place. A nonzero conjugate difference reducing to zero would have made $p$ divide the deleted product.

For $R\le p^\nu$, use $T=\lceil(2X)^{\nu/k}\rceil$. In the logarithmically shortened endpoint range use $T=\lceil(2X)^{1/(k+1)}/(\ln X)^{\theta/k}\rceil$. At a single order $R$, any $k$ chosen residues lie in the same cyclic subgroup of size $R$. The integer box $[0,\lfloor R^{1/k}\rfloor]^k$ has more than $R$ elements. Two exponent vectors therefore give the same product. Their difference supplies a nonzero tested relation. As this holds for every $k$-tuple, the actual lifts of all centers of this order span rank at most $k-1$. For $k=2$, both coefficients are nonzero since their absolute values are less than the common exact order.

## Counting at the common place

The uniform exact-order theorem bounds the number of distinct reductions of degree-$`\le B`$, measure-$`\le e^{U_\delta}`$ units in a group of rank at most $k-1$ by $O_{k,\delta}(B)$. Its constant is uniform in the group, reduction place, prime, and order. Applying it separately at every $R$ on each nonexceptional prime bounds the maximum by $O_{k,\delta}(t)$. [Uniform exact-order theorem, (1)](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

On the exceptional primes the maximum is at most $N$. Dividing the deleted-prime count by the dyadic prime count $\asymp X/\ln X$, their contribution to the mean maximum is therefore

```math
             \ll_{k,\delta} N^{k+1}(1+B)^k\,T^{k+1}/X.
```

Here $t\le\sqrt a$ and $\ln\ln X\asymp a$, so $N^{k+1}(1+B)^k=(\ln X)^{o(1)}$. Substitution yields the two stated exceptional estimates. Choosing $k$ with $\nu<k/(k+1)$ proves (1). The same estimates apply on arbitrary intervals $(X,2X]$ when normalized by the local $t=t(p)$. Such an interval meets at most two consecutive power-of-two dyads. Each whole dyad has $O(X/\ln X)$ primes and its exceptional estimate is valid on the intersection. On each nonexceptional prime the bound is pointwise at the local $t$.

For a label $\alpha$ write $`d_*(\alpha)=\min_{j\ge1}[\mathbb Q(\alpha^j):\mathbb Q]`$. For $1\le D\le B$, count only centers with $`d_*(\alpha)\ge D`$. At each nonexceptional prime the resulting maximum is

```math
       \ll_{k,\delta}\frac{t}{D}
            \bigl(\ln(2D)\bigr)^{(k-1)^2 k^2+12}.
```

This follows from (2) of the same exact-order theorem. The exceptional mean is bounded as above for every choice of $D$. Consequently, along any $D\to\infty$, this part of the mean maximum is $o(t)$ in either order range. For $D>B$ it is empty. Centers with bounded minimum power degree remain in the linear bound. [Minimum-power-degree estimate](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

## A uniform saving as the failure threshold decreases

Fix $0<\delta_0<0.67$. On the same nonexceptional primes obtained from the catalogue at $\delta_0$, simultaneously for every $0<\delta\le\delta_0$ the maximum in either order range is

```math
 \ll_{k,\delta_0}\delta t
       \exp\!\left(-c_{\delta_0}\delta^{-1/3}\ln(2/\delta)\right).       \tag{2}
```

Indeed the degree bound for labels at this smaller threshold is $B\le\delta t$, while the signed-support estimate gives
```math
 H(\alpha)\lt U_\delta=\frac{(\ln23)\delta}{2(0.67-\delta)}
                      \le C_{\delta_0}\delta .
```
The measure cap in the uniform rank theorem may be fixed at $U_{\delta_0}$. Its class-product normalization supplies a nontorsion unit of degree exactly $`s=d_*(\alpha)`$ and unchanged logarithmic measure $H(\alpha)$. By Voutier's elementary corollary $H(\alpha)>2/\ln^3(3s)$, so $s$ tends to infinity uniformly as $\delta\downarrow0$. His main theorem gives $\ln s/\ln\ln s>(4C_{\delta_0}\delta)^{-1/3}=z$. For small enough $\delta$, $x=\ln s$ satisfies $\ln x>1$, whence $x>z$ and then $x>z\ln z$. This gives $s\ge\exp(c_{\delta_0}\delta^{-1/3}\ln(2/\delta))$ at small thresholds. Taking the integer part of this lower bound for $D$ in the minimum-power-degree estimate, and using $(\ln(2D))^{(k-1)^2 k^2+12}/D\ll_k D^{-1/2}$, proves (2) with a smaller positive constant $c_{\delta_0}$. The original linear estimate with $B\le\delta t$ covers the compact remaining range of $\delta$. [Signed-support covering estimate](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md) · [Measure-preserving normalization, (3)](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field) · [Voutier, main theorem and Corollary 2](https://arxiv.org/pdf/1211.3110)

The exceptional-prime contribution to the mean is $o(1)$ uniformly in $\delta$, by the catalogue at $\delta_0$. This also applies after normalizing the maximum by $\delta t$: a nonempty count requires $1\le B\le\delta t$. Consequently for any thresholds $0<\delta(p)\le\delta_0$ with $\delta(p)\to0$, the dyadic mean of $\max_R C_p(R)/(\delta(p)t)$ tends to zero, using the marking rule at $\delta(p)$. For a threshold constant within each dyad and tending to zero this gives $\mathbb E_p\max_R C_p(R)=o(\delta t)$.
