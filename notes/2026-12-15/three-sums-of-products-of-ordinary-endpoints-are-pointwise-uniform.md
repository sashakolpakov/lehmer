# Three sums of products of ordinary endpoints are pointwise uniform

Let $\alpha$ be a fixed nontorsion algebraic unit, $0<H=\log M(\alpha)<\log2$, and $p$ a prime with a root $x$ of its minimal polynomial. Put $n=\lceil\log_2p\rceil$. Choose an endpoint of the binary subset sums of $1,x,\ldots,x^{n-1}$ uniformly from the distinct nonzero values. Let $s=\lim_m m^{-1}\log |S_m(\alpha)|$ be the growth rate of the distinct native subset sums. An $r$-factor product uses independent samples from this law. All summands below are sampled independently.

* At **every** sufficiently large reducing prime, if $s=H$ and $rH>\log2$, three $r$-factor products have sum distribution $(1+O(p^{-c}))/p$ at **every** residue, for some $c=c_{\alpha,r}>0$. If $rH<\log2$, any fixed number of such products covers only $o(p)$ residues.
* On a density-one set of primes the same pointwise conclusion holds for **every fixed source** with $rs>\log2$, without requiring $s=H$. For each given source it also holds when starting from fair binary words conditional on a nonzero value and taking $s$ to be their collision entropy rate. The density-one qualification is relative to all primes, with the assertion imposed at each scalar reduction.
* For Lehmer's degree-ten unit $\tau$, **three five-factor products** suffice at every sufficiently large reducing prime. Two five-factor products already have sum distribution tending to uniform in total variation with a power saving. Five is the exact minimum product degree for the three-summand covering problem at this source. The same pointwise and total variation conclusions hold **at every sufficiently large reducing prime** with independent fair bits on every site, including the empty word.

## Product collision probabilities under reduction

Write $\mu_n$ for the nonzero native endpoint law. More generally the argument applies to any probabilities on those nonzero endpoints with $\|\mu_n\|_2^2=\exp(-sn+o(n))$, where norms use counting measure and $s>0$. For the distinct-endpoint law this follows by submultiplicativity of support. For fair unconditioned words the logarithms of inverse collision probabilities are subadditive in the length: independent prefix and suffix equalities imply equality of the concatenations. Conditioning on a nonzero endpoint preserves this exponent. Indeed flipping one bit with nonzero step injects the zero words into the words at the two values plus and minus that step, so the squared zero mass is at most twice the collision mass on nonzero endpoints. The zero mass is also at most $1/2$ by conditioning on the other bits. At $H<\log2$ native endpoints, including zero, inject under reduction for all sufficiently large reducing primes. [Native estimates and norm bounds](the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md#archimedean-size-reduction-and-product-multiplicities)

For the reduced law of $k$ independent factors let $K_k$ denote inverse collision probability. Write $b=\log2$. For every fixed $k$ and every sufficiently large reducing prime one has
~~~math
         \log K_k\ \ge\ [ks-(kH-b)_+]n-o(n).
                                                                    \tag{1}
~~~
The native probability of a product collision is at most $\exp(-ksn+o(n))$. Indeed each native nonzero product has at most $\exp(O_{\alpha,k}(n/\log(2n)))$ ordered representations by endpoints. The ideals of the factors divide the product ideal, and generators of the same ideal differ by units of bounded archimedean log size $O_{\alpha,k}(n)$. Apply Cauchy–Schwarz to the probabilities of the tuples on each product fiber. [Product multiplicity proof](the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md#archimedean-size-reduction-and-product-multiplicities)

It remains to bound the number of different native products in one residue fiber. At an embedding $\sigma$ their magnitudes are at most $R_\sigma=n^k\max(1,|\sigma\alpha|)^{k(n-1)}$. Put $V=\prod_\sigma R_\sigma$, counting complex places twice. In the scaled embedding coordinates with these radii every two different products in the same fiber have sup distance at least $(p/V)^{1/[\mathbb Q(\alpha):\mathbb Q]}$, since the nonzero difference has norm divisible by $p$. Packing disjoint balls in a fixed real box bounds the fiber by $O_\alpha(1+V/p)$. A second Cauchy–Schwarz gives (1).

For density-one primes the exact limiting exponent is
~~~math
             \log K_k=\min(ks,b)n+o(n).                              \tag{2}
~~~
To see this, keep $n$ fixed on a dyad $X<p<2X$ and draw two native products. An unequal pair can agree at any scalar reduction of at most $O_{\alpha,k}(1)$ primes on the dyad, since its nonzero difference has log norm $O_{\alpha,k}(n)$ and each such prime exceeds $X$. Hence the sum over the dyad of the probabilities of such additional collisions at any root is $O_{\alpha,k}(1)$. Outside $O_{\alpha,k}(X/n^2)$ primes the additional probability is at most $n^2/X$. The native bound proves the lower bound on $\log K_k$. It is at most $\log(p-1)$, and equal choices of all inputs give $\log K_k\le ksn+o(n)$. Dyadic summation gives density one. The countably many fixed sources, fixed indices and the two indicated laws can share a density-one set by imposing an increasing finite number of their conditions sufficiently slowly. This last assertion is for the indicated laws; a chosen further sequence of laws can also be included.

## From positive collision moments to additive mixing

Let $r\ge2$, choose a split $r=u+v$ with positive parts, and write $\nu$ for the product law. For every nonzero additive frequency $\xi$,
~~~math
      |\widehat\nu(\xi)|\le\sqrt{p/(K_u K_v)},\qquad
      \sum_{\xi\in\mathbb F_p}|\widehat\nu(\xi)|^2=p/K_r.
                                                                    \tag{3}
~~~
Indeed the Fourier transform at $\xi$ is the bilinear exponential sum of the two product laws, and the matrix $(e^{2\pi i\xi yz/p})_{y,z}$ has operator norm $\sqrt p$. The second identity is additive Parseval. Under (2) and $rs>b$, the nonzero maximum is $\le p^{-c_0+o(1)}$ where
~~~math
       c_0=\tfrac12\big(\min(us/b,1)+\min(vs/b,1)-1\big)>0 ,
       \qquad p/K_r=p^{o(1)}.
~~~
When $s=H$, (1) and the trivial upper bounds give (2) at every sufficiently large reducing prime, so the same conclusion holds throughout those primes.

Inverting the cube of the Fourier transform bounds the relative pointwise error of three additive summands by $\max_{\xi\ne0}|\widehat\nu(\xi)|\,(p/K_r)$. For two additive summands, Cauchy–Schwarz and Parseval bound twice the total variation distance from uniform by $(\sum_{\xi\ne0}|\widehat\nu(\xi)|^4)^{1/2}$. Both errors are $\le p^{-c_0+o(1)}$. The fraction of residues missed by the two-summand law is even $\le p^{-2c_0+o(1)}$ by its squared relative error.

For a Salem number $1<\alpha<2$, one has $s=H=\log\alpha$ for the uniform distinct-endpoint law by its bounded gaps in the real expanding embedding. At the degree-ten $\tau$, one has $4H<b<5H$, and in (3) one can take $u=2,v=3$, giving $c_0=(5\log_2\tau-1)/2$. For $rH<b$ a sum of a bounded number of products has all its embedding coordinates in a box containing at most $\exp(rnH+O_{\alpha,r}(\log n))=o(p)$ algebraic integers, by packing their fundamental cells. This proves the exact three-summand threshold.

For the fair-word conclusion the native collision estimate at $\tau^4$ gives $s\ge s_0=\frac14\log(625/328)$. To see this, keep the positions divisible by four. Independent addition of the other positions can only decrease the squared norm of the law by convexity. Apply the all-width collision bound to the retained positions and use the nonzero conditioning estimate above. The more general form of (3), with (1) at $k=2,3,5$, now yields at every reducing prime
~~~math
 \max_{\xi\ne0}|\widehat\nu(\xi)|\le
       \exp\big(-(5s-b)n/2+o(n)\big),\qquad
 p/K_5\le\exp\big(5(H-s)n+o(n)\big).
~~~
Thus the relative pointwise error exponent for three summands is at least $(15s_0-b-10H)/(2b)>0$. For two summands the same argument uses $(p/K_5)^{1/2}$, giving a total variation exponent at least $(10s_0-b-5H)/(2b)$. The strict signs can be checked without logarithms. Since $\tau<11763/10000$ and $(625/328)^{15}>2^4(11763/10000)^{40}$, already $15s_0>b+10H$. [Exact native collision estimate at the fourth power](../2026-12-09/a-certified-collision-bound-at-the-fourth-power-of-lehmers-salem-number.md) · [Isolating rational interval for the Salem root](../2026-12-09/the-largest-dissociated-mask-through-period-thirty-eight-at-lehmers-number.md)

At $\tau$ the fair-word law can include zero. All nonempty words evaluate positively in the real embedding, and all endpoints inject at every sufficiently large reducing prime. Thus the empty word accounts for mass exactly $2^{-n}\le 1/p$. A five-factor product has zero probability $z\le5/p$. Its law is $(1-z)\nu+z\delta_0$. In the sum of three such products, cases with at least two zero products have total mass $O(p^{-2})$. The term with one zero has pointwise mass $O(p^{-1}/K_5)$ since $\|\nu*\nu\|_\infty\le\|\nu\|_2^2=1/K_5$, where this convolution is additive. The preceding lower bound on $K_5$ is a positive power of $p$. These errors preserve pointwise relative equidistribution with a power saving. For two summands the total variation cost of restoring zero is $O(p^{-1})$ by coupling.

## The minimum product degree for a fixed unit of small log measure

Put $b=\log 2$, $\sigma=\pi^2b/4$, and $r_0=\lceil b/H\rceil$. There are absolute constants $C,H_0>0$ such that the following holds for every fixed nontorsion algebraic unit with $0<H<H_0$ and every sufficiently large prime affording a scalar reduction. Take either independent fair words conditioned separately on a nonzero endpoint, or independent uniform choices from the distinct nonzero endpoints.

* At degree $r_0+1$, three products mix pointwise with a power saving, and two products mix in total variation with a power saving.
* The same conclusions hold at degree $r_0$ whenever

  ~~~math
             r_0-b/H>C H^{-1}e^{-\sigma/H}.                           \tag{4}
  ~~~

* The least degree at which the sum of three products covers the field is either $r_0$ or $r_0+1$. It is $r_0$ under (4). These coverage statements hold both with and without zero available as an endpoint.

The cutoff on $p$ and the savings may depend on the fixed source. The collision estimate behind the proof applies to fair words. At widths $N$ divisible by the stride chosen for that source, the Gaussian power-row bound gives

~~~math
       -\log\Pr(S_N=S_N')\ \ge\ NH(1-C_1 e^{-\sigma/H})
~~~

for two independent fair words evaluated in the number field. This is the collision estimate immediately before taking the lower bound for the support. Subadditivity gives the collision entropy rate $s_{\rm fair}$, so the same bound for the rate follows along the divisible widths. The upper bound $s_{\rm fair}\le H$ follows from the embedding box bound on the size of the support. Conditioning each word on a nonzero endpoint preserves its rate as proved above. The distinct-nonzero law has rate at least $s_{\rm fair}$, since the full support size bounds the inverse fair collision probability. [Gaussian power-row estimate at all sufficiently small log measures](a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate)

For either rate $s$ and $r\in\{r_0,r_0+1\}$, take $u=\lfloor r/2\rfloor$ and $v=r-u$. For small enough $H$ one has $vH<b\le rH$. Equations (1) and (3) give

~~~math
       \max_{\xi\ne0}|\widehat\nu(\xi)|\le e^{-(rs-b)n/2+o(n)},
       \qquad p/K_r\le e^{r(H-s)n+o(n)} .
~~~

The three-summand relative pointwise error is at most $p^{-c_3+o(1)}$ and the two-summand total variation distance is at most $p^{-c_2+o(1)}$, where

~~~math
       c_3=\frac{r(3s-2H)-b}{2b},\qquad
       c_2=\frac{r(2s-H)-b}{2b}\ge c_3 .
~~~

Writing $r=b/H+\delta$, one has $r(3s-2H)-b\ge H\delta-3rHC_1 e^{-\sigma/H}$. Here $rH\le b+2H$, and at $r=r_0+1$ one has $\delta\ge1$. This proves both upper bounds with absolute $C,H_0$. For every integer $r<r_0$ the embedding box bound already gives $o(p)$ residues even if zero is allowed. Above the threshold the nonzero-endpoint laws alone cover the field.

For the original unconditioned fair bits, the two-summand total variation conclusion still holds. The probability $z$ that a product has a zero factor is at most $r\Pr(S_n=0)\le r\Pr(S_n=S_n')^{1/2}$, a negative power of $p$. Coupling removes this event at cost at most $2z$. The event that all three products vanish contributes mass $z^3$ at zero. If the source has a positive real conjugate, only the empty word vanishes and $z\le r/p$. The preceding argument for $\tau$ then restores zero with a power saving. For arbitrary sources the stated pointwise theorem conditions each fair word on a nonzero endpoint. Uniform sampling of all distinct endpoints illustrates the distinction. It gives each factor zero mass $1/|S_n(\alpha)|\ge e^{-Hn-o(n)}$. Three products then sum to zero with probability at least $e^{-3Hn-o(n)}$, which exceeds the uniform mass by a power of $p$ when $3H<b$.
