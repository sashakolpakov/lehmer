# How many multipliers without sparse returns can have small binary support?

At an odd prime $p$ put $n=\lceil\log_2p\rceil$. Write $Y_n(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. A signed return of weight $w$ is an equality between two different subset sums whose sets of positions have symmetric difference of size $w$.

There is an absolute $c>0$ with the following property. Fix any $0<\epsilon<1$ and any $s(p)\to\infty$. On a set of primes of relative natural density one, all but $o(n)$ multipliers in the entire range

~~~math
              n\le\operatorname{ord}_p(x)\le p^{1-\epsilon}
~~~

satisfy at least one of the following two conclusions on their original $n$ positions:

* $Y_n(x)\ge\exp(cn)$.
* There is a signed return of weight at most $s(p)$.

The exceptional count is a single total over the orders. The exponent $c$ is independent of $s$ and $\epsilon$. The density-one set and the rate of the little-oh may depend on both. More precisely, the normalized exceptional count tends to zero in probability when the prime is chosen uniformly on each dyad. With the sparse-return condition removed, the normalized count of all multipliers below the same growth exponent is tight. These conclusions leave the possibility of isolated slow multipliers and the orders approaching $p$ in logarithmic scale.

## A signed return at a bounded stable degree

Let $\alpha$ be a nontorsion algebraic unit of logarithmic Mahler measure at most a fixed $H_0<\ln 2$. Its stable degree $d$ is the minimum of $[\mathbb Q(\alpha^j):\mathbb Q]$ over $j\ge1$. On **every** finite list of its consecutive powers, either all binary sums differ or there is a signed return of weight

~~~math
                         \le C_{H_0}d\ln^5(2d).                          \tag{1}
~~~

To see this, let $K_0$ be the field of a sufficiently divisible power of $\alpha$, of degree $d$, and $A=K_0(\mu_\infty)$. If $e=[\mathbb Q(\alpha):K_0]$, all conjugates over $K_0$ differ by roots of unity, so $\alpha^e$ is a root of unity times its relative norm and belongs to $A$. Write $l=[A(\alpha):A]$. The Galois group over $A$ multiplies $\alpha$ by a subgroup of $\mu_e$ of order $l$, hence $\gamma=\alpha^l\in A$ and $[\mathbb Q(\alpha):\mathbb Q(\gamma)]=l$. The lower bound on this last degree follows by base change to $A$, and the upper bound follows from the binomial equation. Consequently $\ln M(\gamma)=\ln M(\alpha)$. Write $D=[\mathbb Q(\gamma):\mathbb Q]$. The degree over $\mathbb Q(\mu_\infty)$ is at most $d$. The relative height bound gives $D\ll_{H_0}d\ln^4(2d)$, by multiplying that relative degree by the bound for the cyclotomic intersection in (4) of the cited argument. [Kummer decomposition and relative degree estimate](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

Let $m_0$ be the least width of a collision at $\gamma$. The conjugate-box estimate gives $Y_m(\gamma)\le(6m)^D\exp(mH_0)$ for every $m$. For completeness, embed into the real Minkowski space, using real and imaginary parts at one root of each complex pair. The coordinate ranges at a root $z$ have length at most $2m\max(1,|z|)^{m-1}$. Partition into intervals of length $1/2$. Two distinct algebraic integer sums in a common box would have nonzero absolute norm strictly below one, since each real conjugate difference is at most $1/2$ in modulus and each complex one at most $1/\sqrt 2$. Counting boxes gives the bound. At $m=\lceil C_{H_0}D\ln(2D)\rceil$ the upper bound is less than $2^m$ for a sufficiently large constant, so $m_0$ exists and is at most this width.

Take a native word on $N$ sites with a collision, translated to start at zero. Group its nonzero signed difference by exponents modulo $l$. The elements $1,\alpha,\ldots,\alpha^{l-1}$ are linearly independent over $\mathbb Q(\gamma)$. Every occupied lane must therefore give a nonzero signed polynomial vanishing at $\gamma$ within $\lceil N/l\rceil$ positions. Thus $m_0\le\lceil N/l\rceil$. Substituting $T^l$ in a return of width $m_0$ gives one at $\alpha$ on the original positions, of weight at most $m_0$. This proves (1). In fact this substitution proves the exact identity $1+l(m_0-1)$ for the first collision width at $\alpha$.

## The rank of the lifts in a subgroup

Use $N=\lfloor\log_2p\rfloor=n-1$ for the prime count. Choose an absolute $u>0$ sufficiently small for the following individual census. On a density-one set, every $x$ of order greater than $p^{1/3}$ with $Y_N(x)\le e^{uN}$ has an algebraic unit lift of degree at most $N$ and log measure bounded by an absolute $H_0$ below the log of the plastic constant. Reduction preserves the full width-$N$ binary partition. Choose $0<c<u/2$. The inequality $Y_n(x)<e^{cn}$ implies $Y_N(x)\le e^{uN}$. On density-one primes no such $x$ of eligible order at most $p^{1/3}$ occurs: the subgroup-sum bound (1) of the cited note with $k=1$, both exponents one, $m=\operatorname{ord}_p x$ and the single summand $x$ already gives inverse collision probability $>\sqrt p/(\sqrt{\ln p}\ln\ln p)$. Decrease $c$ if necessary. [Individual census and the floor-width convention](../2026-12-11/how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md#reading-multiplicative-rank-from-one-prime) · [Small-order estimate](an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md)

For fixed $0<\rho<1$ choose $k\ge2$ with $(1-\rho)(1+1/k)<1$. Outside $o(X/\ln X)$ primes of the dyad $X<p\le2X$, the lifts of the small-support multipliers in **any** subgroup of size at most $p^{1-\rho}$ have multiplicative rank at most $k-1$ modulo torsion. Fix a place above $p$ on the algebraic closure to choose lifts of the scalar roots. All the candidate roots come from the catalogue of *all* monic irreducibles of degree $O(\ln X)$ and measure at most $e^{H_0}$. It contains $X^{o(1)}$ polynomials. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Indeed put $T=\lceil(2X)^{(1-\rho)/k}\rceil$. For each ordered $k$-tuple of catalogue polynomials and nonzero exponent vector $(a_i)$ with $|a_i|\le T$, multiply all the nonzero conjugate-choice values of $\prod_i\alpha_i^{a_i}-1$. This is a nonzero integer since the roots are units and the collection is Galois invariant. Its positive log modulus is at most $O_k((\ln X)^k(1+TH_0))$. Summing over all choices costs $X^{o(1)}T^{k+1}=o(X)$ in log prime weight. For any $k$ selected multipliers in the subgroup, the more than $p^{1-\rho}$ products with coordinate exponents in $[0,T]$ repeat. The sieve lifts the resulting relation to the actual chosen roots. Thus every $k$ lifts are dependent, which proves the rank bound simultaneously for all such subgroups. No subgroup enumeration enters this exceptional set.

We use the following exact earlier estimate. On the primes retaining the individual census, let $W_{s,D}(p,u)$ be $1/N$ times the maximum size of a family of lifts of rank at most $s$ whose stable degrees are at least $D$, whose reductions have order $>p^{1/3}$ and satisfy $Y_N\le e^{uN}$. Here $s$ is a fixed rank bound. The estimate gives, for each $a>0$,

~~~math
      \lim_{D\to\infty}\limsup_{X\to\infty}
          \Pr_{X<p\le2X}(W_{s,D}(p,u)>a)=0.                            \tag{2}
~~~

It also gives tightness of $W_{s,1}$. We can use the same $u$ for every fixed $s$. In the earlier proof the rank-dependent smallness condition $\max(3,s+1)u/\ln2<1$ ensures a power saving when sieving tuples at the polylogarithmic exponent cutoff using a catalogue of size $X^{u/\ln2+o(1)}$. The fixed absolute $u$ above suffices for the individual census. Replacing its tuple catalogue by the bounded-measure catalogue of size $X^{o(1)}$ bounds the discarded primes for the polylogarithmic tuple test by $X^{o(1)}$ at each fixed $s$. Alternatively, (2) for the already-lifted rank statistic uses just the degree-bin packing, index sieve and summation sections of that proof: their only height parameter is the common $H_0$. In its notation choose $0<r<1$ and $b$ with $(2^r-1)/r<b<1$. With the fixed source cutoff parameter $A=A_0$, the source exception in bins beyond $D/2$ is $O(e^{-c_s D})$ and the retained small-bin $r$th moment is $O_{s,r}(D^{2^r-1-r}(\ln(2D))^{C_s})$. The remaining terms tend to zero with the prime limit. This proves (2) for the chosen $u$ since $2^r-1<r$. All these arguments permit constants and onset depending on the fixed rank. [Bounded-rank estimates, especially the stable-degree tail](../2026-12-11/how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md#summing-the-degrees-and-removing-the-cutoffs)

## Counting all orders together

Fix $0<\eta<1/4$ for now and put $y=X^\eta$. The prime mean of the logarithm of the $y$-smooth part $S$ of $p-1$, including repeated prime factors, is $O(1+\ln y)$ with an absolute constant. Indeed sum $\ln\ell$ over $\ell\le y$ and powers $\ell^a\mid p-1$. For $\ell^a\le X^{1/3}$ the Brun–Titchmarsh bound for each progression gives prime probability $O(1/\varphi(\ell^a))$. Summing uses $\sum_{\ell\le y}(\ln\ell)/\ell\ll1+\ln y$. For larger powers through $2X$ the integer bound gives probability $O(\ln X/\ell^a)$. For each $\ell$ the sum of the reciprocal powers above $X^{1/3}$ is $O(X^{-1/3})$, so the large-power contribution is $o(1)$. [Brun–Titchmarsh bound used here](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

Consequently $S\le X^{\epsilon/3}$ except on relative dyadic probability $O(\eta/\epsilon)+o(1)$. Put $V=(p-1)/S$. It has at most $2^{2/\eta}$ divisors since it has at most $2/\eta$ prime factors with multiplicity. For an order $r\le p^{1-\epsilon}$ the index $(p-1)/r$ is at least $p^\epsilon/2$. Its factor supported on primes above $y$ divides $V$ and is at least $p^{\epsilon/2}$ for large $X$. Thus **all** these orders lie in a union of at most $2^{2/\eta}$ subgroups of orders at most $p^{1-\epsilon/2}$, by using the subgroups with the indicated large index divisors. Choose $k$ for $\rho=\epsilon/2$ once, independently of $\eta$.

Let $Z(p)$ be the normalized exceptional count in the theorem. At each fixed $D$, once $s(p)>C_{H_0}D\ln^5(2D)$, every counted mark has stable degree greater than $D$. Indeed its floor-width partition is the native partition, there must be a collision at that width since $u<\ln2$, and (1) would otherwise produce the forbidden short return already there. On the retained primes this proves $Z(p)\le 2^{2/\eta}W_{k-1,D}(p,u)$, with $N\le n$. Thus for every $a>0$ the limsup dyadic probability of $Z(p)>a$ is at most $O(\eta/\epsilon)$ upon first letting $D\to\infty$ in (2) at the fixed threshold $a2^{-2/\eta}$. Now let $\eta\downarrow0$. This proves convergence to zero in probability. Using $W_{k-1,1}$ and its tightness in the same order proves tightness for all slow marks. The two limits do not require a deterministic uniform bound on the number of covering subgroups at density-one primes.

Finally, on successive binary dyads one can choose a positive threshold tending to zero so slowly that the proportion with $Z$ above it tends to zero. Their union is a set of relative prime density zero by summing the dyads, giving the stated density-one formulation.

## A power saving when the sparsity cutoff grows

For any fixed $0<\theta<1$, taking $s(p)=n^\theta$ bounds the total number of exceptions on density-one primes by

~~~math
                             n^{1-\theta+o(1)}.                            \tag{3}
~~~

In fact the same argument gives $n^{1+o(1)}/s(p)$ whenever $1\le s(p)\le n$, as a quantitative bound complementary to $o(n)$ for slowly increasing cutoffs. To check this, the degree-bin packing and radical count at a retained prime give the pointwise inequality

~~~math
 W_{k-1,D}(p,u)\ll_k U_N(p)\frac{(\ln(2D))^{C_k}}{D},\qquad
 U_N(p)=\prod_{\ell\le N}(1+v_\ell(p-1)).
~~~

Indeed each bin $[d,2d)$ in a rank-$(k-1)$ family has at most $(\ln(2d))^{C_k}$ possible values of the power in (2) of the bounded-rank proof. Their unrestricted radical counts in that formula are each at most $(N/d)U_N$. Summing the dyadic tail gives the displayed estimate. The $r=1/2$ moment estimate (4) there gives $\mathbb E U_N^{1/2}\ll(\ln(2N))^{\sqrt2-1}$, so $U_N\le(\ln(2N))^2$ outside dyadic probability $o(1)$. [Bin packing and radical count](../2026-12-11/how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md#counting-all-the-source-units-that-can-occur) · [Divisor moments](../2026-12-11/how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md#fractional-moments-of-the-smooth-part-of-the-divisor-count)

Use $\eta=1/\sqrt{\ln N}$ evaluated at the maximum floor width of the dyad. The smooth-part estimate above still holds, since its constants are absolute and its large-power error is $o(1)$ uniformly for $\eta\le1/4$. The uncovered prime proportion is $o(1)$ and there are at most $\exp(O(\sqrt{\ln N}))$ covering subgroups. By (1), all counted marks have stable degree $\gg_{H_0}s(p)/\ln^5(2s(p))$. Applying the pointwise inequality proves the quantitative assertion and (3). The same prime set works for all the cutoffs in this last bound.

For **every** $s(p)\to\infty$, however slowly, the exceptional count on a density-one set is also

~~~math
                    O_{\epsilon,\kappa}(n/s(p)^\kappa)
                    \qquad(0<\kappa<1-\ln 2).                           \tag{4}
~~~

One can replace $s(p)$ by $\min(s(p),n)$ throughout: for $s(p)>n$ every slow word already has a return of weight at most $n$, so its exceptional count is zero. Here are the prime limits for (4). Write $L=\ln 2$, fix $\delta>0$ small enough that $\kappa<1-L-3\delta$, choose $0<r<1$ with $2^r-1<r(L+\delta/2)$, and choose $b<1$ sufficiently close to one that $(L+\delta/2)/b<L+\delta$. Put $N$ equal to the maximum floor width on the dyad. Let $D_0\to\infty$ be any lower cutoff there. Outside relative dyadic probability $o(1)$ the divisor factor in the count of each seed in **every** dyadic stable-degree bin $[d,2d)$ with $d\ge D_0$ is at most $d^{L+\delta}$.

For $d\le(\ln N)^b$ use the index-divisor sieve (3) in the bounded-rank proof with a fixed sufficiently large $A$. For every seed in the bin, all primes of its index up to $N$ are at most $Z=\min(N,e^{Ad})$, except on probability $O(e^{-c d})$ and on the single event that some prime in $(N/(\ln N)^{10},N]$ divides $p-1$. The latter event has probability $o(1)$ by Brun–Titchmarsh and summing reciprocal primes. The divisor factor in that bin is now at most $U_Z$. Its $r$th moment is $O_r(d^{2^r-1})$, so the probability that it exceeds $d^{L+\delta}$ is $O_r(d^{2^r-1-r(L+\delta)})$. Both probability bounds sum to $o(1)$ over dyadic $d\ge D_0$. For $d>(\ln N)^b$, the $r$th moment of $U_N$ gives $U_N\le(\ln N)^{L+\delta/2}\le d^{L+\delta}$ with probability tending to one. [Uniform index-divisor sieve](../2026-12-11/how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md#prime-divisors-of-the-index-for-moving-sources) · [Fractional moment bound](../2026-12-11/how-many-slow-multipliers-can-lie-in-a-subgroup-of-bounded-rank.md#fractional-moments-of-the-smooth-part-of-the-divisor-count)

The normalized bin contributions are therefore at most $d^{-1+L+\delta}(\ln(2d))^{C_k}$ simultaneously. Summing their dyadic tail from stable degree $D\ge2D_0$ gives $O_{k,\delta}(D^{-1+L+2\delta})$. For the degree cutoff at each prime take $D$ to be a sufficiently small constant times $s(p)/\ln^5(2s(p))$, by (1). Its minimum on the dyad tends to infinity, so we can take $D_0$ to be half that minimum. Finally use $\eta=1/\sqrt{\ln(2+\min_{X<p\le2X}s(p))}$ in the subgroup covering. Its prime loss tends to zero, while the number of covering subgroups is $s(p)^{o(1)}$ uniformly on the dyad. The choice of $\delta$ proves (4).
