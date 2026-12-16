# The sharp product degree for three sums at varying small-measure units

Let $p$ be an odd prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$, and let $S$ be the subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Write $Y=|S|$. Let $S^{(r)}$ be the set of products of $r$ members of $S$, and $JS^{(r)}$ the set of sums of $J$ such products. Both permit repetitions. Write $r_J$ for the first $r\ge1$ at which $JS^{(r)}=\mathbb F_p$.

Suppose $x$ is a scalar reduction of a nontorsion algebraic unit $\alpha$ of degree $d\le n$ with $H=\ln M(\alpha)$. Allow the polynomial and prime to vary together. If $H\to0$ and
~~~math
                \frac{\ln(n/d)}{\ln\ln n}\longrightarrow\infty,        \tag{1}
~~~
then, at **every** such sequence of reductions,
~~~math
     \ln Y\sim nH,\qquad
     r_3\sim \frac{Q}{\ln Y}\sim\frac{\ln2}{H}.                       \tag{2}
~~~
The same asymptotic holds for all integers $J\ge3$ satisfying $d\ln J=o(n)$, including every fixed $J\ge3$. Condition (1) includes $d\le n^{1-\epsilon}$ for every fixed $\epsilon>0$. This allows both the source degree and the number of factors to tend to infinity. The earlier estimate at fixed fields charged a field-dependent constant for divisors and units. [Fixed-source product degrees](../2026-12-15/the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md) · [Earlier varying-source upper bound](../2026-12-15/a-uniform-product-degree-from-the-observed-binary-growth-rate.md)

There is also a statement about uniformity of the sums over the **original** field. Draw each of the $r$ factors independently and uniformly from $S\setminus\{0\}$ and let $\nu_r$ be the law of the product. Put $R=Q/(nH)$. For each fixed $t>0$ and $r=\lfloor tR\rfloor$ the reciprocal collision probability satisfies
~~~math
       \frac{-\ln\sum_z\nu_r(z)^2}{Q}\longrightarrow\min(t,1).
                                                                          \tag{3}
~~~
For $t>1$, the sum of three independent products is pointwise asymptotic to uniform. Its largest relative error is $\le p^{-c(t)+o(1)}$ with $c(t)=\min((t-1)/2,1/2)$. Two independent products added together are within $p^{-c(t)+o(1)}$ of uniform in total variation. When $t<1$, even the support of the sum of $J$ products has size at most $p^{t+o(1)}$ for $d\ln J=o(n)$. The same distributional estimates hold if the factors are obtained from independent fair binary words conditioned on a nonzero sum. All assertions are sequential and uniform in the scalar root. There is no requirement on the density of primes in (1)–(3).

## Uniform factor counts in a varying field

Let $S'$ be the characteristic-zero binary set at $\alpha$ and $A=S'\setminus\{0\}$. For an embedding $\sigma$ write $R_\sigma=\max(1,|\sigma\alpha|)$. Then $|\sigma a|\le nR_\sigma^{n-1}$ for $a\in S'$, and $\prod_\sigma R_\sigma=e^H$, counting both complex embeddings. Put $L=nH+d\ln(2n)$. A nonzero integral difference of two words cannot vanish modulo $p$ if the absolute value of its norm is less than $p$. Thus $S'$ reduces injectively at width $n$ once $L+ d\ln 2<Q$. Under (1) the degree-height bound gives $H\gg (\ln(2n))^{-3}$, so $d\ln n=o(nH)$ and $L\sim nH=o(Q)$. The native binary bounds $n(1-e^{-2H})/2\le\ln|S'|\le nH+d\ln(6n)$ then prove $\ln |A|\sim\ln Y\sim nH$. In particular $R\to\infty$ and $R\ll(\ln n)^3$. [Native binary bounds and norm transfer](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths) · [Voutier's degree-height inequality](https://arxiv.org/pdf/1211.3110#page=4)

For $1\le k=O(R)$, fix a nonzero native product $z$ of $k$ factors from $A$. Its absolute ideal norm has logarithm at most $kL$. For any $B\ge2$, the number of ways to allocate its prime ideal exponents among the ordered factor ideals has logarithm at most
~~~math
          d B k\ln(1+kL/\ln2)+\frac{k L\ln k}{\ln B}.                 \tag{4}
~~~
Indeed each prime ideal of norm at most $B$ lies over a rational prime at most $B$, so there are at most $dB$ of them. Its exponent is at most $kL/\ln2$ and each of $k$ assigned exponents lies between zero and that exponent. Larger prime ideals occur with total multiplicity at most $kL/\ln B$. Giving each labeled copy to one of $k$ factors bounds all their allocations.

Take $B=\max(2,\sqrt{n/d})$. Under (1), $\ln k=O(\ln\ln n)=o(\ln B)$ and $kL=O(n)$. The first term divided by $knH$ is $O(\sqrt{d/n}\,\ln n/H)=o(1)$. The second is $o(knH)$ as well.

For each allocation, all possible endpoints generating one specified factor ideal lie in a coset of the unit group of $\mathbb Q(\alpha)$. This has rank at most $d-1$. The additive estimate for a multiplicative coset in a binary set gives, for every fixed $h\ge2$, at most
~~~math
 \exp\left(\frac{\lceil\log_2(h+1)\rceil}{h}\ln |S'|+O_h(d+1)\right)
~~~
choices per ideal. Since $d=o(\ln |S'|)$, take the limit for fixed $h$ and then send $h\to\infty$. Hence the maximum number of ordered native factorizations of any $z$ is $\exp(o(k nH))$. The bound is uniform in $k=O(R)$. In particular a uniform random tuple from $A^k$ has point probabilities at most $\exp(-(1-o(1))k nH)$ at its native products. For the fair-word law, the native maximum atom is at most $\exp[-n(1-e^{-2H})/2]$. Conditioning on a nonzero endpoint divides it by at most the reciprocal of one minus this upper bound. Thus the same native product estimate follows by multiplying the maximum tuple mass by the factorization count. [Binary coset estimate (2)](how-many-ordinary-endpoints-can-factor-a-power-after-two-translations.md#an-additive-bound-for-one-coset-of-units)

## From protected products to pointwise coverage

If $k/R\to t<1$, any difference of two native $k$-fold products has absolute norm at most $2^d\exp(kL)<p$. The product partition therefore transfers exactly to every scalar reduction. The preceding maximum-atom bound and the upper bound $|A|^k$ give (3) for $0<t<1$. On the multiplicative group convolution with another probability law contracts the squared $\ell^2$ norm. For $t\ge1$, apply the result at $(1-\epsilon)R$ first and send $\epsilon\downarrow0$, using that a law on the field has reciprocal collision probability at most $p$. This also proves (3) along any integer sequence $r/R\to t>0$.

Write $K_j=1/\sum_z\nu_j(z)^2$. The additive Fourier transform is unnormalized on the probability measure. Splitting $r=a+b$ as evenly as possible gives
~~~math
 \max_{\xi\ne0}|\widehat\nu_r(\xi)|\le\sqrt{p/(K_a K_b)},
          \qquad \sum_\xi|\widehat\nu_r(\xi)|^2=p/K_r .
~~~
For the first inequality use the matrix $(e^{2\pi i\xi uv/p})_{u,v}$, which has operator norm $\sqrt p$ at nonzero $\xi$. The second identity is Parseval. For $t>1$ equation (3) makes the nonzero maximum $p^{-c(t)+o(1)}$ and $p/K_r=p^{o(1)}$. Fourier inversion bounds the maximal relative error of the three-summand law by $\sum_{\xi\ne0}|\widehat\nu_r(\xi)|^3$, which proves its claimed rate. For two summands Cauchy–Schwarz bounds twice the total variation by $(\sum_{\xi\ne0}|\widehat\nu_r(\xi)|^4)^{1/2}$. The three-summand law assigns positive mass to every residue, so $r_3\le(t+o(1))R$. [Additive Fourier comparison for product laws](../2026-12-15/three-sums-of-products-of-ordinary-endpoints-are-pointwise-uniform.md#from-positive-collision-moments-to-additive-mixing)

For the lower bound, the conjugate moduli of every sum of $J$ native products are at most $J n^rR_\sigma^{r(n-1)}$. Partition each real coordinate and the two real coordinates of every complex place into intervals of length $1/2$. Two distinct algebraic integers in one cell would have nonzero norm of their difference with modulus less than one. Counting cells thus bounds the logarithm of the native support by $rL+d\ln(CJ)$ for an absolute $C$. Its image in the prime field has no more elements. For $r/R\to t<1$ this is $(t+o(1))Q$. Padding the additive and multiplicative operations by zero and one is permitted for supports. Taking $t$ up to one in this lower bound and down to one in the three-summand upper bound proves (2).

The same threshold is necessary even to represent the single residue $1/2$. For any native sum $z$ of $J$ products, $2z-1$ is a nonzero algebraic integer, since $1/2$ is not integral. Its log absolute norm is at most $rL+d\ln(3J)$. This excludes reduction to $1/2$ whenever $r/R\to t<1$ and $d\ln J=o(n)$. Consequently its first hitting degree, for $J\ge3$ in the theorem, is asymptotic to the full covering degree. With exactly two summands one has $1-o(1)\le r_2/R\le3/2+o(1)$. For the upper bound, take $a/R\to 3/4+\epsilon$ with $0<\epsilon<1/4$. The nonzero product support $V$ then has size greater than $p^{3/4}$ by (3). The lines $v_1 u_1+v_2 u_2=t$ for $(v_1,v_2)\in V^2$ are distinct at $t\ne0$. Their incidence count on $V^2$ is at least $|V|^4/p-\sqrt p |V|^2>0$, by the finite-plane point-line variance bound. Thus $2S^{(2a)}$ covers the field, including zero. Let $\epsilon\downarrow0$. [Incidence bound and two-product-sum coverage](../2026-12-15/a-uniform-product-degree-from-the-observed-binary-growth-rate.md#two-summands-from-a-short-relation-or-a-large-support)

## Recognizing a sufficient class in the finite cyclic group

Let $B(n)$ be any prescribed growing integer with $\ln(n/B)/\ln\ln n\to\infty$. On a single density-one set of primes for this choice of $B$, (2) and (3) apply to **every** sequence of multipliers of order at least $n$ with $\ln Y=o(n)$ and a binary collision on at most $B(n)$ consecutive positions. Only the finite-group hypotheses need to be checked. Indeed at a sufficiently slow mark the measured inverse theorem gives a nontorsion unit polynomial $P$ marked at $x$, of degree $d<n$ and $H\ll(\ln Y)/n$. The bounded-measure catalogue for an entire dyad $2^{n-1}<p<2^n$ has size $\exp(O(n/\ln n))$. There are at most $3^{B(n)}$ signed differences of the short words, each translated to start at exponent zero. A nonzero resultant of a candidate $P$ with such a difference $F$ has logarithmic absolute value $\le d\ln(2B)+BH=n^{O(1)}$. Excluding every prime dividing one such nonzero resultant costs $\exp(o(n))$ primes per dyad. At every remaining marked root any short collision forces $P\mid F$, hence $d<B(n)$. This proves the assertion. In fact the exceptional-prime count in each dyad is $X^{o(1)}$ for $X=2^{n-1}$. [Slow-mark inverse estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Catalogue bound](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

This class retains the positive-gap problem even with an arbitrarily slowly growing $B$. If there were no positive gap, fix a nontorsion unit with $0<H<\ln2$ as small as desired. It admits a finite binary collision, since the native support at width $m$ is at most $\exp(mH+O_\alpha(\ln m))<2^m$ for large $m$. On a positive density of splitting primes its scalar reductions have order at least $n$: to remove smaller orders on a dyad, discard the primes dividing any of the nonzero norms of $\alpha^j-1$ for $1\le j<n$, at most polynomially many in $n$. Eventually the fixed collision fits inside $B(n)$. At all these primes the single-target norm bound above excludes $1/2$ from $3S^{(r)}$ at any fixed $r$ with $rH<\ln2$. In particular, a bounded product degree hitting this one residue on the short-collision class on density-one primes would prove the gap. Neither the localization nor the factor-count estimate yet establishes that bound. [Splitting-prime argument and the published finite-field quantifiers, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## An unconditional five-factor family of growing degree

There is a fixed-height version which gives examples without assuming the existence of arbitrarily small measures. Suppose $H$ stays in a fixed compact subinterval of $(0,\ln2)$, $d\ln n=o(n)$, and the native binary count satisfies $\ln |S'|=nH+o(n)$. Then the modular word is injective on distinct native endpoints, since $nH+d\ln(2n)<Q$ eventually. For each fixed $k\ge1$ the uniform nonzero endpoint product law satisfies
~~~math
                      \ln K_k=\min(knH,Q)+o(n).                        \tag{5}
~~~
For (4) take $B=\sqrt{n/(d\ln(2n))}\to\infty$. The two terms in (4) are $o(n)$ at fixed $k$. The unit-coset bound still costs $o(n)$ per factor. Thus the native product has maximum atom $\exp(-knH+o(n))$. In a fixed modular product fiber let the archimedean radii be $U_\sigma=n^kR_\sigma^{k(n-1)}$ and $V=\prod_\sigma U_\sigma$. For each real coordinate of an embedding, partition its range into intervals of length at most $\frac12 U_\sigma\min(1,(p/V)^{1/d})$. Using one representative of each complex conjugate pair and both its real coordinates gives at most $C^d\max(1,V/p)$ cells. A nonzero difference within one cell would have norm strictly below $p$, whereas its reduction is zero. Hence even above the injection threshold the maximum modular mass is at most $\exp(-knH+o(n))\max(1,V/p)$. Since $\ln V=knH+o(n)$, this proves the lower bound for $\ln K_k$. The upper bound follows from the cardinality of the field and the number of tuples.

For example, write $P_0$ for the degree-ten Lehmer polynomial and $\tau$ for its real root greater than one. At every sufficiently large scalar prime for $P_0(X^D)$, uniformly along sequences $D\ln n=o(n)$, one has
~~~math
   |S|=p^{\log_2\tau+o(1)},\qquad r_3=5,
   \qquad \min\{r:1/2\in3S^{(r)}\}=5.
~~~
Here $D$ can grow without bound. The polynomial $P_0(X^D)$ is irreducible and has the same measure as $P_0$. For $\alpha=\tau^{1/D}$, the first $D$ powers are independent over $\mathbb Q(\tau)$. The native binary count is the product of the counts of the $D$ residue classes of positions modulo $D$, each taken at $\tau$. For $1<\tau<2$ the ordered binary sums at each length $m$ have largest gap at most one. Indeed the two translates in the recursion have interval hulls separated by at most one, since $\tau^{m-1}-(1+\cdots+\tau^{m-2})\le1$ for $m\ge2$. The native span is $(\tau^m-1)/(\tau-1)$, giving at least $\tau^m$ values. Multiplying over the residue classes proves $\ln |S'|\ge n\ln\tau$ and the conjugate box gives the matching $n\ln\tau+o(n)$ upper bound. [Irreducibility of the radicals and the rational-power norm argument](logarithmic-prime-widths-for-sparse-coefficient-scores.md#why-a-sublogarithmic-window-cannot-give-uniform-recovery)

Now $4\ln\tau<\ln2<5\ln\tau$. The nonintegrality norm bound excludes $1/2$ from the sum of any fixed number of four-factor products. At degree five, split the product into two and three factors in the Fourier bound. By (5) its nonzero Fourier coefficients are at most $p^{-(5\log_2\tau-1)/2+o(1)}$, and $p/K_5=p^{o(1)}$. The sum of three independent five-factor products is pointwise uniform to this same relative accuracy. This proves both exact hitting statements. The same argument gives $r_2\le7$ by taking three-factor coefficients and four-factor variables in the incidence bound, since $7\ln\tau>(3/2)\ln2$. The family has scalar primes with unbounded $D$ satisfying the size condition: for each successive fixed $D$, one may take arbitrarily large completely split primes.
