# Multiplicative character cancellation on the original binary endpoints

Fix a nontorsion algebraic unit $\alpha$, put $H=\log M(\alpha)$, and write $b=\log 2$. Assume $H<b$. For a prime $p$ and a scalar reduction $x$ of $\alpha$, let $n=\lceil\log_2 p\rceil$. Take the nonzero subset sums of the first $n$ powers of $x$ as generators of the cyclic group $\mathbb F_p^\times$. Consider either of these probability measures $\mu$ on the generators:

* sample uniformly among distinct nonzero sums;
* choose all bits independently and fairly, conditioning the resulting sum to be nonzero.

Write $s$ for the native distinct-support rate in the first case and the native collision entropy rate of the unconditioned fair word in the second case. Rates are per position, measured in natural logarithms. Put $K=1/\sum_a\mu(a)^2$. At every sufficiently large reducing prime $\log K=sn+o(n)$. For distinct sums $K$ is exactly the generator-set size.

On a density-one set of rational primes the following hold at **every** scalar reduction of this fixed source.

1. If $0<H\le b/8$, every nontrivial multiplicative character satisfies $|\mathbb E_\mu\chi|\le K^{-1/5}$ for all sufficiently large retained primes. The exponent tends to $1/4$ in the bound proved here as $H\downarrow0$. These are eigenvalue bounds on the multiplicative Cayley walk, including characters of small order. The probability of a primitive root is $(1+o(1))\varphi(p-1)/(p-1)$.
2. For the same range of $H$, any integer $r>2b/s$ gives the product of $r$ independent samples probability $(1+O(p^{-c}))/(p-1)$ at **every** nonzero residue, for some $c=c_{\alpha,r}>0$. In contrast, for distinct sums and $rs<b$, all such products occupy $o(p)$ residues even at every sufficiently large reducing prime.
3. For the degree-ten Lehmer unit, **five** independent nonzero endpoints have product approaching uniform in total variation with a power saving. A product of **nine** is pointwise uniform with relative error $O(p^{-c})$. Both statements apply to fair words and to uniform distinct sums. With four factors only $o(p)$ residues can be reached. Thus five is the exact threshold in total variation at this unit.

The bounds in 1–3 also apply simultaneously after prescribing any $o(n)$ bit positions and their values, in the uniform sense specified below. A fixed source can have a source-dependent threshold on the primes. There is no positive lower bound for $s$ independent of the source in this argument.

## The centered multiplicative moments

Let $\widehat\mu(\chi)=\sum_y\mu(y)\chi(y)$, and for an integer $k\ge1$ set $D_{2k}=\sum_{\chi\ne1}|\widehat\mu(\chi)|^{2k}$. For every fixed $k$ the central estimate on density-one primes is

~~~math
 D_{2k}\ \le\
 p^{\,\max\{1-ks/b,\ k(H-s)/b-1\}+o(1)}.                 \tag{1}
~~~

In particular the right side can tend to zero. Counting all native and residual collisions together gives an upper bound of at least order one after normalization and cannot yield this cancellation.

To prove (1), work in the ring of integers of $F=\mathbb Q(\alpha)$ on a dyad $X=2^{n-1}<p<2X$. Every endpoint $u$ satisfies $|\sigma u|\le n\max(1,|\sigma\alpha|^{n-1})$ at each embedding $\sigma$. Nonzero differences of two endpoints have norm at most $(2n)^{[F:\mathbb Q]}e^{(n-1)H}<p$ eventually. Thus the native partition into distinct values agrees exactly with the partition at each root, including the zero fiber. The native support rate exists by submultiplicativity. The fair collision probabilities are supermultiplicative by requiring two separate blocks to collide, so their negative logarithms have a rate as well. For a nonzero native endpoint law $\lambda$ in either case its squared mass is at most $\exp(-sn+o(n))$. For the fair law this follows since the zero probability before conditioning is at most the square root of the unconditioned collision probability. The native peak bound gives $s\ge(1-e^{-2H})/2>0$ for both laws. The precise fair conditional rate is also $s$: separate the first bit; if its two translates give masses $a,b'$ at zero before averaging, then masses at $1,-1$ in the full word are at least $a/2,b'/2$ in some order. Hence the squared zero mass is at most twice the sum of the squared masses off zero. [Native peak bound](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md) · [Nonzero endpoint laws](../2026-12-15/three-sums-of-products-of-ordinary-endpoints-are-pointwise-uniform.md#product-collision-probabilities-under-reduction)

Let $\nu_k$ be the native product law of $k$ independent samples. It lies in a rectangular embedding box with product of side radii $V\le\exp(knH+O_{\alpha,k}(\log n))$, counting each complex radius twice. Each nonzero value in the box has at most $\exp(o_{\alpha,k}(n))$ ordered factorizations into $k$ endpoints. Indeed the norm of its ideal is $\exp(O_{\alpha,k}(n))$, giving $\exp(o(n))$ ideal divisors by the ordinary divisor bound raised to $[F:\mathbb Q]$. For each principal divisor ideal, any two admissible generators differ by a unit with all archimedean logarithms $O_{\alpha,k}(n)$, because a nonzero algebraic integer has absolute norm at least one. The logarithmic unit lattice permits only polynomially many such ratios. Cauchy–Schwarz on the fibers of multiplication therefore gives

~~~math
       \sum_z\nu_k(z)^2\le e^{o(n)}\left(\sum_u\lambda(u)^2\right)^k
                         \le\exp(-ksn+o(n)).
~~~

Apply the rectangular additive large sieve in $F$ to this **product** law. The sum over degree-one prime ideals above the dyad of the nonzero additive Fourier energies of its reductions is at most $O_F((X^2+V)\sum_z\nu_k(z)^2)$. The rectangular version follows from norm separation of the frequencies in the dual ideal lattice, allowing arbitrarily unequal embedding radii. Discard the finitely many ramification and order-index primes so the scalar roots correspond to distinct ideals. Markov's inequality, allowing a factor $\exp(o(n))$ tending to infinity faster than any fixed power of $n$, gives at every root outside $o(X/\log X)$ rational primes on the dyad

~~~math
 \sum_{\xi\ne0}|\widehat{\nu}_{k,p}(\xi)|^2
 \le \exp(o(n))\,(X+V/X)\exp(-ksn).
~~~

Here the hat uses additive characters. On the multiplicative side $\nu_{k,p}=\mu^{*_\times k}$, so character orthogonality gives $D_{2k}=(p-1)\sum_z\nu_{k,p}(z)^2-1$. This is at most $p\sum_z\nu_{k,p}(z)^2-1$, the additive quantity just estimated. Substitution proves (1). [Rectangular large sieve and its proof](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve) · [Huxley's number-field large sieve](https://doi.org/10.1112/S0025579300002540)

For the assertion on prescribed bits fix any integer bound $v(n)=o(n)$. There are $\exp(o(n))$ choices of at most $v(n)$ positions and their values. Prescribing bits shrinks the distinct native support by a factor of at most $2^{v(n)}$: all other assignments translate the same free support. For the fair law, coincidence on the free bits and matching bits on every prescribed position in two independent full words imply a full collision. Thus the conditional law before deleting zero has squared mass at most $2^{v(n)}$ times the full collision probability. Conditioning off zero preserves the upper bound $\exp(-sn+o(n))$. In fact the fair rates agree: adding independent bits cannot increase squared mass, and retaining one free bit gives the same zero-mass argument with translates by its nonzero power. The box and factorization bounds hold uniformly. Sum the large sieve estimates over the $\exp(o(n))$ prescriptions before Markov and take the loss sufficiently slowly subexponential to absorb their number. All assertions hold simultaneously for the fixed envelope $v(n)$, all its assignments and every root on a density-one set. One may also impose countably many fixed sources, powers and chosen envelopes by the usual density-one diagonal selection.

## From moments to generators and products

Take $k=\lfloor 2b/H\rfloor$. Then $kH\le2b$ and (1) gives

~~~math
 \max_{\chi\ne1}|\widehat\mu(\chi)|
     \le K^{-\beta+o(1)},\qquad
 \beta=\frac12\left(1-\frac{b}{ks}\right).
~~~

For $H\le b/8$ we have $s\ge H(1-H)$ by the elementary exponential bound. Also $b/k\le H/(2-H/b)$, so $\beta>1/5$ throughout this range and $\liminf_{H\downarrow0}\beta\ge1/4$. The embedding box gives $s\le H$, hence $\beta\le1/4$. The primitive-root indicator on $\mathbb F_p^\times$ is $\varphi(p-1)/(p-1)$ times the sum, over $d\mid p-1$, of the averages of the order-$d$ characters weighted by the Möbius function. This follows by inclusion and exclusion on prime divisors of the discrete logarithm. Its expectation has relative error at most $2^{\omega(p-1)}\max_{\chi\ne1}|\widehat\mu(\chi)|=o(1)$, since $2^{\omega(p-1)}=p^{o(1)}$ and $K=p^{s/b+o(1)}$.

For pointwise mixing take $r_0=\lfloor2b/s\rfloor+1$ and $j=\lfloor r_0/2\rfloor$, $k=\lceil r_0/2\rceil$. Under $H\le b/8$ both $jH,kH<2b$: indeed $k\le b/s+1$ and $H/s+H/b\le1/(1-H)+1/8<2$. By (1) and Cauchy–Schwarz,

~~~math
 \sum_{\chi\ne1}|\widehat\mu(\chi)|^{r_0}
      \le(D_{2j}D_{2k})^{1/2}
      \le p^{1-r_0s/(2b)+o(1)} .
~~~

This is a power saving and persists for $r\ge r_0$, since the moduli are at most one. Multiplicative Fourier inversion gives the asserted uniform relative error. The opposite support bound follows from at most $\exp(rsn+o(n))$ ordered choices for uniform distinct endpoints. More generally total variation is at most $\tfrac12\sqrt{D_{2k}}$ at step $k$ by Parseval and Cauchy–Schwarz.

At Lehmer's degree-ten unit $\tau$, $H=\log\tau$, $s=H$ for distinct endpoints, and $s\ge\frac14\log(625/328)$ for fair ones. The isolated root satisfies $7/6<\tau<11763/10000$. In particular $5H<2b$, $4H<b$ and $9s>2b$; for the last strict inequality it suffices that $625^9>256\cdot328^9$. Formula (1) at $k=5$ gives $D_{10}\le p^{1-5s/b+o(1)}$, a power saving. At $k=4,5$ it gives $\sum_{\chi\ne1}|\widehat\mu(\chi)|^9\le p^{1-9s/(2b)+o(1)}$. Four factors have support $\le\exp(4Hn+o(n))=o(p)$ under either law. This proves both mixing conclusions at $\tau$. More generally, for uniform distinct endpoints at $H\le b/8$, total variation tends to zero when $k>b/s$ and to one when $k<b/s$. Indeed the first integer above $b/s$ still satisfies $kH<2b$. For nonintegral $b/s$ this determines the exact first mixing step. [Fourth-power fair collision estimate](../2026-12-09/a-certified-collision-bound-at-the-fourth-power-of-lehmers-salem-number.md) · [Distinct-support rate and root enclosure](../2026-12-15/three-sums-of-products-of-ordinary-endpoints-are-pointwise-uniform.md)

## Primitive roots in sublogarithmic binary prefixes

Fix the source, take $m=\lfloor n^\theta\rfloor$ with $0<\theta<1$, and let $\mu_m$ be either nonzero law on just the first $m$ sites. If

~~~math
              \theta > \frac32-\frac{s}{H},
~~~

then on density-one primes every nontrivial multiplicative character satisfies

~~~math
 |\mathbb E_{\mu_m}\chi|
 \le \exp\left[-\frac{m}{2}\left(s-H\left(\frac32-\theta\right)-o(1)\right)\right].
~~~

The primitive-root frequency is again asymptotic to $\varphi(p-1)/(p-1)$. For every Salem number in $(1,2)$ this holds for uniform distinct endpoints for **every $1/2<\theta<1$**. At the degree-ten unit it holds for both laws at $\theta=3/4$. The entire sample set here has at most $2^{n^\theta}=p^{o(1)}$ elements.

For the proof take $k=\lfloor 2bn/(mH)\rfloor$, so $k=n^{1-\theta+o(1)}$. Each product has log norm at most $kmH+O_\alpha(k\log m)\le2bn+o(n)$, and the log of the enclosing box volume satisfies the same bound. Take $1-\theta<\eta<1$. The ordered ideal-allocation bound proved in the next section gives log cost at most $2\eta bn+o(n)$, since $k^{1/\eta}=o(n)$ and the field is fixed. For each factor ideal the number of possible unit ratios is polynomial in $m$ by log-lattice packing, with total log cost $O_\alpha(k\log m)=o(n)$. The squared native product mass is at most $\exp(-kms+2\eta bn+o(n))$. The centered sieve and character orthogonality bound the log of the largest character magnitude by $(bn-kms+2\eta bn+o(n))/(2k)$. Let $\eta\downarrow1-\theta$ by a countable density-one diagonal selection to obtain the stated bound. For primitive roots one may exclude primes with $2^{\omega(p-1)}>n^4$, as justified below. The Salem rate is $s=H$ for distinct endpoints; the fair lower rate at the degree-ten unit given above exceeds $5H/6$. This proves both examples.

## Primitive roots using only a doubly logarithmic width times one further logarithm

For the uniform distinct-endpoint law, assume $s=H>0$ and $H<b$. This includes all Salem numbers in $(1,2)$. There exists $C_\alpha$ such that on a density-one set of primes one already has the following at every scalar reduction. At width

~~~math
              m=\lceil C_\alpha\log n\log\log n\rceil,\qquad
              n=\lceil\log_2p\rceil ,
~~~

the proportion of nonzero distinct endpoints which are primitive roots is $(1+o(1))\varphi(p-1)/(p-1)$. This is a statement about endpoints on the specified first $m$ sites. The number of such sites has order $\log\log p\,\log\log\log p$.

For an integral ideal $I$ of $F$, write $\Omega(I)$ for its number of prime ideal factors with multiplicity. For $B\ge3$ one has

~~~math
   \sum_{N(I)\le B}(3/2)^{\Omega(I)}\ll_F B(\log B)^{O_F(1)}.
~~~

Indeed use the Euler product at $\sigma=1+1/\log B$. For each rational prime $q$ there are at most $[F:\mathbb Q]$ prime ideals over $q$, all of norm at least $q$. For $0\le z\le1/2$, $(1-3z/2)^{-1}\le(1-z)^{-4}$, for instance by concavity of $1-3z/2-(1-z)^4$ and evaluation at the two ends. The Euler product is at most $\zeta(\sigma)^{4[F:\mathbb Q]}$, giving the claim by the integral bound for $\zeta(\sigma)$.

At width $m$, each nonzero endpoint has absolute norm at most $B=m^{[F:\mathbb Q]}e^{Hm}$; each ideal is generated by at most $m^{O_F(1)}$ of these endpoints by the same unit packing as above, with constants allowed to depend on $\alpha$. Since the native support has at least $e^{sm}=e^{Hm}$ values, those nonzero endpoints $w$ for which $\Omega((w))>L$ constitute a fraction at most $m^{O_\alpha(1)}(3/2)^{-L}$. Take $L=\lceil C'_\alpha\log m\rceil$ large enough to discard at most $m^{-3}$ of the fraction. The full partition is preserved under reduction at this sublogarithmic width.

Give the retained endpoints equal mass and form $k=\lfloor2bn/(Hm)\rfloor$ independent factors. Their output ideal has at most $kL$ prime ideal factors, so the number of ways of distributing these among the $k$ endpoint ideals is at most $k^{kL}$. The additional log cost of generators is $O_\alpha(k\log m)=o(n)$. Since $\log k\le\log n+O_\alpha(1)$ and $\log m\sim\log\log n$, increasing $C_\alpha$ ensures $kL\log k\le bn/4$. The squared native product mass is then at most $\exp(-kHm+bn/4+o(n))$, and the enclosing box has log volume at most $2bn+o(n)$. The rectangular sieve gives $D_{2k}\le\exp(-3bn/4+o(n))$ for the retained uniform law on density-one primes. Thus all its nontrivial character biases are at most $\exp(-c_\alpha m)$.

Outside the density-zero exception where $2^{\omega(p-1)}>n^4$, the primitive-root inclusion-exclusion formula now gives the claimed relative asymptotic for the retained law. To restore the discarded endpoints, their fraction $O(m^{-3})$ is $o(\varphi(p-1)/(p-1))$: the elementary lower bound $\varphi(N)/N\gg1/\log\log(3N)$ follows from Mertens' product estimate, taking the product over the smallest primes first. Here $\log\log p\asymp\log n$. This proves the assertion for the full distinct-endpoint set. [Mertens' product theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf)

## An exponential lower bound at the original multiplier from one character

Here the source can vary with the prime. Fix any $A>30$ and put $D=\lfloor n/(\log n)^A\rfloor$. Suppose $x$ has order at least $n$ and admits a nonzero integral relation $Q(x)=0\bmod p$ of degree at most $D$ with every coefficient of magnitude at most $n$. In particular a collision between two different binary sums on the first $D+1$ sites suffices. On a single density-one set of primes, at every sufficiently large retained prime and **every** such $x$,

~~~math
 \exists\chi\ne1:\quad |\mathbb E_\mu\chi|>K^{-1/5}
 \qquad\Longrightarrow\qquad Y_n(x)>\exp(n/55).
~~~

This applies both to uniform distinct nonzero endpoints and to the fair word conditioned off zero. In the small-support alternative, the primitive-root frequency stated above holds uniformly and every residue in $\mathbb F_p^\times$ is a product of at most $\lceil3\log p/\log K\rceil$ nonzero ordinary endpoints. All quantities in this test are evaluated modulo the original prime. More generally one can take any $A>6$ if the exponent $1/5$ in the character test is replaced by any fixed $0<\gamma<\min(1/5,1/4-3/(2A))$. The primitive-root conclusion holds throughout this larger range. The three-times-logarithm covering budget below is asserted for $A>30$.

Suppose $Y_n(x)\le\exp(n/55)$. The all-prime inverse gives a nontorsion unit label $P$ with $P(x)=0\bmod p$, degree at most $n$ and $H=\log M(P)<0.019$. All degree-at-most-$n$ labels of measure at most $e$ comprise $\exp(o(n))$ polynomials. There are also only $\exp(o(n))$ choices of $Q$, since $(2n+1)^{D+1}=\exp(o(n))$. Remove on each dyad the prime divisors of all nonzero resultants of these pairs. Each log absolute resultant is $O(n\log n)$ by the norm bound. This removes $\exp(o(n))$ primes and forces $P\mid Q$ in characteristic zero, hence $d=\deg P\le D$. At every remaining root of such a label the endpoint partition is identical to its native partition: the log norm of a nonzero difference is at most $d\log(2n)+(n-1)H<\log p$. [All-prime inverse at the fixed exponent](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts) · [Subexponential catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For clarity, the following uniform cost estimate supplies the needed margin in the sieve. Put $u=\log K$ for the full word under either law. The native peak bound and conditioning give $u\ge nH(1-H)-O(1)$ uniformly, and Voutier's bound gives $H\gg1/\log^3(2n)$. For $k=\lfloor2b/H\rfloor$ we have $k\ll(\log n)^3$, $kH\le2b$. The log norm of a nonzero product of at most $k$ full endpoints is at most $knH+kd\log n\le2bn+o(n)$. For $1\le j\le k$ and any fixed $0<\eta<1$, the number of ordered ideal allocations of its principal ideal $I$ among $j$ factors satisfies

~~~math
       \log \tau_j(I)\le \eta\log N(I)+O_\eta(d k^{1/\eta}).
~~~

Indeed for a prime ideal of norm $q$ and multiplicity $e$ the number of allocations is $\binom{e+j-1}{e}$. At $q\ge k^{1/\eta}$ this is at most $k^e\le q^{\eta e}$. Below that threshold the generating function bounds $\binom{e+j-1}{e}q^{-\eta e}$ by $(1-q^{-\eta})^{-k}$. There are at most $d$ prime ideals of any given integer norm $q$, and $\sum_{2\le m\le T}m^{-\eta}\ll_\eta T^{1-\eta}$. Taking logs gives the displayed bound. Choose $3/A<\eta<1/10$ for the exponent $1/5$, so $dk^{1/\eta}=o(n)$. In the general statement choose $3/A<\eta<1/2-2\gamma$. The allocation cost is at most $(2\eta b+o(1))n$. On $H\ge H_0>0$ we can make its coefficient arbitrarily small because $k$ is bounded there and $d=o(n)$.

For each factor ideal, generators among the endpoints have all embedding log magnitudes $O(n+d\log n)$, by the nonzero norm bound. The log vectors of their ratios, apart from roots of unity, are separated in sup norm by $\gg 1/(d\log^3(2d))$: a nontorsion unit of degree at most $d$ has log Mahler measure $\gg1/\log^3(2d)$, so some embedding has log magnitude at least this large divided by $d$. There are $O(d^2)$ roots of unity in the field by the elementary totient lower bound. Packing gives $\exp(O(d\log n))$ choices per factor and $\exp(o(n))$ in total. These arguments are uniform over the catalogue. [Voutier's effective degree bound](https://arxiv.org/abs/1211.3110)

The discriminant-visible sieve has leading factor $C^d(V+|\Delta_F|X^2)$. Here $\log|\Delta_F|\le d\log d+2(d-1)H=o(n)$, and $\log V\le2bn+o(n)$ for all the tested products. Multiply each sieve inequality by $e^{ju}$ before summing over the catalogue and the polynomially many indices. The native value of $u$ is independent of the reducing prime on the dyad. Markov's inequality as above gives, simultaneously,

~~~math
                  D_{2j}\le \exp\big((1+2\eta)b n-ju+o(n)\big)
                       \qquad(1\le j\le k).
~~~

The same discriminant bound holds for the minimal polynomial, so every prime in a sufficiently large dyad exceeds its absolute discriminant. For $j=k$ we have $ku/n\ge (2b-H)(1-H)-o(1)$. As $H\downarrow0$, this lower bound tends to $2b$. For the stated character exponent $\gamma$ (including $1/5$ when $A>30$), the choice of $\eta$ gives $1+2\eta<2(1-2\gamma)$. Consequently $(1-2\gamma)ku>(1+2\eta)bn$ with uniform margin proportional to $n$ on $H<H_0$ for some sufficiently small fixed $H_0>0$. On $H_0\le H<0.019$ the ideal-allocation coefficient can be made sufficiently small since $0.6(2b-0.019)(1-0.019)>b$. Taking the $2k$-th root gives the character test. For coverage use $r=\lceil3\log p/u\rceil$. Both halves $\lfloor r/2\rfloor,\lceil r/2\rceil$ are at most $k$ for all large $n$, by $u/n\ge H(1-H)-o(H)$ and $H<0.019$. Cauchy–Schwarz as above gives relative pointwise error at most $\exp((1+2\eta-1.5)bn+o(n))$. Finally exclude primes with $2^{\omega(p-1)}>n^4$: their dyadic count is $O(X/n^3)$ by $\sum_{m\le2X}\tau(m)\ll X\log X$. This makes the primitive-root relative error $o(1)$ uniformly since $u\gg n/\log^3(2n)$. [Rectangular sieve with explicit field dependence](../../research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

## Which cyclic multipliers still have to be treated

It suffices to prove a uniform exponential ordinary-support lower bound only for eligible multipliers passing the following two tests, on a density-one set of primes. First, every nontrivial multiplicative character has average of magnitude at most $(Y-1)^{-1/5}$ on the $Y-1$ distinct nonzero ordinary endpoints. Second, their products of at most $\lfloor 2\log(p)/\log(Y-1)\rfloor+2$ factors cover $\mathbb F_p^\times$. The required positive rate on this restricted family remains open.

Indeed failure of the full positive-gap assertion supplies fixed nontorsion units of arbitrarily small positive $H$. For each fixed source, all large scalar reductions have $Y-1=\exp(sn+o(n))$ and eligible order, the latter by the norm bound on $\alpha^i-1$ for $1\le i<n$. A positive proportion of primes split in the normal closure and the two tests above hold after removing a density-zero set. For the second test the displayed factor budget eventually dominates $\lfloor2b/s\rfloor+1$, even if $2b/s$ is an integer. Taking $H$ below the proposed uniform rate contradicts that rate since $s\le H$. The short-relation hypothesis in the previous section can also be imposed here: a fixed source with $s<b$ already has a signed collision at some finite width, and that width eventually lies below $D$. [Finite cyclic reduction and fixed-source transfer](../2026-12-15/the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md#jointly-prescribing-exact-thresholds-at-powers-of-one-multiplier)
