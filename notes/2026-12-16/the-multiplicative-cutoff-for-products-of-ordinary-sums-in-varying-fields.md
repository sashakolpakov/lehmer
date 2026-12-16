# The multiplicative cutoff for products of ordinary sums in varying fields

Let $n=\lceil\log_2p\rceil$, $Q=\ln p$, and let $S$ be the ordinary subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Give the nonzero endpoints either of two probability laws $\mu$: uniform on the distinct nonzero sums, or the law of independent fair bits conditional on a nonzero sum. Let $\nu_k$ be the law of a product of $k$ independent samples from $\mu$. Write $u_p^\times$ for uniform measure on $\mathbb F_p^\times$.

There is a set of primes of relative density one with the following simultaneous properties. Suppose $x$ reduces a nontorsion algebraic unit $\alpha$ of degree $d\le n$ and log Mahler measure $H\to0$, and assume

~~~math
       d\ln(2n)=o(nH),\qquad \ln(1/H)=o\big(\ln(n/d)\big).            \tag{1}
~~~

Put $R=Q/(nH)$, which is asymptotic to $Q/\ln |S|$. Along every such sequence, if $k/R\to t>0$, the following hold for both laws.

* For $t<1$ the total variation distance of $\nu_k$ from $u_p^\times$ tends to one. For $t>1$ it tends to zero, bounded by $p^{-(t-1)/2+o(1)}$ when $t\le2$ and by $p^{-t/4+o(1)}$ when $t\ge2$.
* For $t>2$ every nonzero residue receives probability $(1+O(p^{-c(t)+o(1)}))/(p-1)$, with $c(t)=t/2-1$ for $2<t\le4$ and $c(t)=t/4$ for $t\ge4$.
* If $r_2$ is the first $k$ for which the sum of **two** $k$-fold products from $S$ covers $\mathbb F_p$, then $r_2\sim R$. For a single product the current lower and upper covering thresholds are $(1-o(1))R$ and $(2+o(1))R$.
* Every nontrivial multiplicative character satisfies $|\mathbb E_\mu\chi|\le\exp(-(1/4-o(1))nH)$. The probability that a sample is a primitive root is $\varphi(p-1)/(p-1)$ with relative error at most $\exp(-(1/4-o(1))nH)$.

The hypotheses include the earlier class $\ln(n/d)/\ln\ln n\to\infty$ by the degree-height inequality. They also allow, for example, $d\asymp n/(\ln n)^3$ and $H\asymp1/\ln\ln n$ if such source sequences exist. Below we give unconditional, growing-degree examples with an exact five-factor cutoff at fixed positive height. [All-prime three-summand threshold and the ordinary binary inverse](the-sharp-product-degree-for-three-sums-at-varying-small-measure-units.md) · [Fixed-field multiplicative moments](multiplicative-character-cancellation-on-the-original-binary-endpoints.md)

## A rectangular sieve including nonmaximal orders

Let $\mathcal O$ be any order of degree $d$ and absolute discriminant $\Delta$ in a number field. Let $\lambda$ be a finite measure on $\mathcal O$ with support in a translate of a rectangular archimedean box of coordinate radii $R_i\ge1$. Use separate real and imaginary parts at each complex place, with equal radii in such a pair. Put $V=\prod_i R_i$. Write $\lambda_\varphi$ for reduction by a unital ring homomorphism $\varphi:\mathcal O\to\mathbb F_p$, and use the unnormalized Fourier transform of measures. Then for $X\ge2$,

~~~math
 \sum_{X<p\le2X}\ \sum_{\varphi}\ \sum_{a\in\mathbb F_p^\times}
       |\widehat{\lambda_\varphi}(a)|^2
 \le 32^d\left(\frac V{\sqrt\Delta}+\sqrt\Delta X^2\right)
                       \sum_{z\in\mathcal O}|\lambda(z)|^2.            \tag{2}
~~~

In particular all scalar roots of a monic irreducible $P$ are included on taking $\mathcal O=\mathbb Z[\alpha]$, even at an order-index prime. Here is the proof with the constants. A character of $\mathcal O$ arising from $a\ne0$ has a representative $\gamma$ in the number field through $e^{2\pi i\operatorname{Tr}(\gamma z)}$, unique modulo the trace dual $\mathcal O^\vee$. Two characters in the collection are distinct: the value at $1$ fixes $p$ and $a$, and then all the values recover $\varphi$. The intersection $I$ of the two reduction kernels has index at most $4X^2$. For every representative $\gamma$ of their difference, $\operatorname{Tr}(\gamma I)\subset\mathbb Z$. As $I$ is an ideal, this gives $\gamma I\subset\mathcal O^\vee$. For $\gamma\ne0$ the covolume comparison yields $|N\gamma|\ge1/(\Delta[\mathcal O:I])\ge1/(4\Delta X^2)$. The same lower bound applies to nonzero representatives of the zero character.

Let $\lambda$'s box have center $v_0$. In the dual large-sieve inequality weight the lattice points $v$ by

~~~math
 W(v)=\prod_{i=1}^{d}
 \operatorname{sinc}^{\,2}\!\left(\frac{\pi u(v_i-v_{0,i})}{2R_i}\right),
 \qquad u^d=\min\!\left(1,\frac{2^{d-3}V}{\Delta X^2}\right),
 \qquad \operatorname{sinc}(v)=\sin(v)/v .
~~~

It is at least $(2/\pi)^{2d}$ on the box. The Euclidean Fourier transform is supported on $|\xi_i|\le u/(2R_i)$ and has supremum at most $2^d V/u^d$, by the Fourier transform of squared sinc. In the trace pairing the two coordinates at a complex place are $2\Re\gamma$ and $-2\Im\gamma$. Thus every point in the Fourier support has $|N\gamma|\le u^d/(2^d V)\le1/(8\Delta X^2)$. Poisson summation kills every off-diagonal term and all nonzero dual translates on the diagonal. The zero term is at most $2^d V/(u^d\operatorname{covol}(\mathcal O))$ per diagonal coefficient. The covolume is $2^{-r_2}\sqrt\Delta$ with $r_2$ complex places. After restoring the box weight and taking the dual inequality this is bounded as in (2), using $r_2\le d/2$. This is the rectangular number-field sieve with the covolume retained; the common-kernel argument supplies the separation directly for any order. [Preceding discriminant-dependent sieve](../../research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible) · [Huxley, The large sieve inequality for algebraic number fields](https://doi.org/10.1112/S0025579300002540)

## Native product multiplicities

Let $A$ be the distinct nonzero native endpoints at width $n$ and let $\omega$ be the corresponding native law. Under (1), $L=nH+d\ln(2n)\sim nH$. In particular all distinct native endpoints remain distinct at each reduction for large $n$, since a nonzero difference has log absolute norm at most $L<Q$. The native binary upper bound and the lower bound on fair collision entropy give $\ln |A|\sim nH$ and $-\ln\sum_a\omega(a)^2\sim nH$ for both laws. Conditioning the fair law away from zero costs $o(1)$ since its mass at zero is at most the square root of the unconditioned collision probability. [Native binary bounds](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

Uniformly for $1\le k=O(1/H)$, every nonzero native product has at most $\exp(o(knH))$ ordered factorizations into $k$ elements of $A$. We refine the ideal count to see the dependence on (1). The norm of the product ideal has logarithm at most $kL=O(n)$. Put $U=n/d$, $B=\sqrt U$, and count primes of the **maximal order** whose norms are at most $B$ and which divide the product. Their number $m$ is at most $dB$ and their exponents $v_i$ have sum $O(n)$. The number of ways to distribute these exponents among ordered factors is at most $\prod_i(1+v_i)^k$. By concavity its logarithm is at most $km\ln(1+Cn/m)$ (zero if $m=0$). This expression increases with $m$, so dividing by $knH$ gives $O(\ln(2+\sqrt U)/(\sqrt U H))=o(1)$. The remaining prime factors have total multiplicity at most $kL/\ln B$. Assigning copies separately costs at most $kL\ln k/\ln B=o(knH)$. For a fixed factor ideal its generators form one unit coset; the binary coset bound gives $\exp(o(nH))$ choices since $d=o(nH)$ and $\ln|A|\sim nH$. [Unit coset bound and ordered ideal allocations](the-sharp-product-degree-for-three-sums-at-varying-small-measure-units.md#uniform-factor-counts-in-a-varying-field)

Let $\lambda_k=\omega^{*_\times k}$. By Cauchy–Schwarz on each native product fiber,

~~~math
      \sum_z\lambda_k(z)^2
      \ \le\ \exp(o(knH))\left(\sum_{a\in A}\omega(a)^2\right)^k
      \ \le\ \exp(-(1-o(1))knH).                                     \tag{3}
~~~

Its embedding volume parameter in (2) is at most $\exp(kL)$. Also the order discriminant obeys $\Delta\le d^d e^{2(d-1)H}$ by Hadamard on the conjugate Vandermonde matrix. In particular $\ln\Delta=o(n)$ under (1).

For a finite estimate with explicit input parameters, at any $B\ge2$ and integer $h\ge2$ put

~~~math
 C_{B,h}=dB\ln\!\left(1+\frac{kL}{dB\ln2}\right)
       +\frac{L\ln k}{\ln B}+\ln2
       +\frac{\lceil\log_2(h+1)\rceil}{h}\ln(|A|+1)
       +4h^3(hd+1)\ln(8h).
~~~

The same ideal count and the explicit coset inequality give native multiplicity at most $e^{k C_{B,h}}$. Thus the right side of (3) before taking its asymptotic is $e^{k C_{B,h}}(\sum_a\omega(a)^2)^k$. Under (1) one may take $h=\max(2,\lfloor(nH/d)^{1/8}\rfloor)$ to make the unit loss explicitly $o(nH)$ per factor. [Explicit unit-coset estimate, equation (2)](how-many-ordinary-endpoints-can-factor-a-power-after-two-translations.md#an-additive-bound-for-one-coset-of-units)

## Centered multiplicative moments and the two cutoffs

On $X=2^{n-1}<p<2X$ use the catalogue of all degree-at-most-$n$ monic irreducible unit polynomials of log measure at most one. It has $\exp(O(n/\ln n))$ members. For each source, each of the two native laws, and every $k\le n$, divide its left side in (2) by the right side in (2) calculated with $\lambda_k$. These normalizations are independent of the reducing prime. Each normalized dyadic sum is at most one. If there are $M_n$ such choices, discard primes at which any normalized quantity at any scalar root exceeds $M_n n^3/X$. By summation and Markov's inequality at most $X/n^3$ primes are discarded. Here $\ln(M_n n^3)=O(n/\ln n)$. This single selection handles every sequence in (1) without prespecifying the rates in its two limits. It also covers the fixed-height example below. [Uniform bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

At a root where the native partition is preserved, write

~~~math
  D_{2k}=\sum_{\chi\ne1}|\mathbb E_\mu\chi|^{2k}
        =(p-1)\sum_z\nu_k(z)^2-1 .
~~~

This is at most $p\sum_z\nu_k(z)^2-1$, the sum over nonzero **additive** frequencies in (2). Since $H\gg1/\ln^3(2n)$ by the degree-height inequality, $k=O(R)$ is eventually among the tested indices. Equations (2)–(3) therefore give, for $k/R\to t>0$,

~~~math
                     D_{2k}\le p^{\max(1-t,-1)+o(1)}.                 \tag{4}
~~~

At the retained primes the finite upper bound underlying (4) is

~~~math
 D_{2k}\le \frac{M_n n^3}{X}\,32^d
           \left(\frac{e^{kL}}{\sqrt\Delta}+\sqrt\Delta X^2\right)
           e^{k C_{B,h}}\left(\sum_{a\in A}\omega(a)^2\right)^k .
~~~

Here $M_n$ can be taken as twice $n$ times the size of the finite bounded-measure catalogue; this cardinality can also be calculated by enumerating the finite coefficient bounds. The permitted exceptional count $X/n^3$ is independent of this cardinality and of $\Delta$.

Indeed the sieve prefactor per retained prime is at most $p^{o(1)}(p+V/p)$, while $\ln V\le(t+o(1))Q$ and the log native squared mass is at most $(-t+o(1))Q$. The subtraction of the uniform term in $D_{2k}$ lets (4) decay below one.

With $k=\lfloor2R\rfloor$, taking the $2k$-th root of (4) gives the claimed character bound. For $k/R\to t>2$, factor out $D_{2\lfloor2R\rfloor}$ and bound the remaining powers by the largest character modulus. This improves (4) to $D_{2k}\le p^{-t/2+o(1)}$. Total variation is at most $\sqrt{D_{2k}}/2$ by orthogonality and Cauchy–Schwarz. Below $t=1$, even the support of the product has size at most $|A|^k=p^{t+o(1)}$, proving the opposite limit. For pointwise mixing, the relative error is at most $\sum_{\chi\ne1}|\mathbb E_\mu\chi|^k$. Cauchy–Schwarz bounds it by the geometric mean of the two centered moments for $\lfloor k/2\rfloor$ and $\lceil k/2\rceil$ factors, giving the exponents stated above.

When $t>1$ the support therefore has more than $p/2$ elements; the sum of two copies is all of $\mathbb F_p$ by pigeonhole. When $t<1$, a sum of two $k$-fold products has at most $\exp(kL+O(d))=p^{t+o(1)}$ values. Indeed its native conjugate box has log volume parameter at most $kL+d\ln2$, and cells of real side at most $1/2$ contain at most one algebraic integer by the norm of their difference. This proves the sharp asymptotic for $r_2$. To give the upper bound for a single product take any fixed $t>2$ in the pointwise result. The exact onset of pointwise mixing between these two bounds remains open.

Finally the primitive-root indicator on $\mathbb F_p^\times$ has the usual character expansion by inclusion–exclusion on prime factors of the exponent of a fixed generator. Its relative expectation error is at most $2^{\omega(p-1)}\max_{\chi\ne1}|\mathbb E_\mu\chi|$. On a further density-one set $2^{\omega(p-1)}\le n^4$, since the dyadic sum is at most $\sum_{m\le2X}\tau(m)\ll X\ln X$, where $\tau(m)$ is the number of divisors. This polynomial factor is $\exp(o(nH))$ by the degree-height bound. [Character expansion and the prime exception](multiplicative-character-cancellation-on-the-original-binary-endpoints.md#from-moments-to-generators-and-products)

## An exact five-factor example in growing degree

Let $\tau$ be Lehmer's degree-ten Salem number, $P_0$ its minimal polynomial, $H=\ln\tau$, and $b=\ln2$. Allow any $D\ge1$ with $D\ln n=o(n)$ and take any scalar reduction of $P_0(T^D)$. Along the same density-one set, **five factors** are the exact total-variation mixing threshold for either of the two laws. In particular $r_2=5$. Nine factors alone give pointwise uniformity with a power saving. These conclusions apply also with unbounded $D$.

The polynomial is irreducible, the degree is $d=10D$, and the native binary equality classes split into $D$ independent lanes for the radix $\tau$. Consequently the log distinct count is $nH+o(n)$, and the fair-word log reciprocal collision probability is at least $ns_0$ with $s_0=\frac14\ln(625/328)$. For the latter, retaining just the positions $0,4,8,\ldots$ in each lane bounds its collision probability above by the one at $\tau^4$, at most $(328/625)^h$ for $h$ retained positions. Convolution with the other positions can only decrease squared mass. Summing lane lengths gives at least $n/4$ retained positions. The partition is preserved at each scalar root since $H<b$ and $d\ln n=o(n)$. Conditioning off zero has an exponentially small cost. [Irreducibility, lane counts and distinct endpoints](the-sharp-product-degree-for-three-sums-at-varying-small-measure-units.md#an-unconditional-five-factor-family-of-growing-degree) · [Collision estimate at the fourth power](../2026-12-09/a-certified-collision-bound-at-the-fourth-power-of-lehmers-salem-number.md)

For fixed $k$, the native multiplicity estimate is $\exp(o(n))$ by the small-ideal bound above (or by cutting at $\sqrt{n/(d\ln(2n))}$). Formula (3) then uses $s=H$ for the distinct law and $s=s_0$ for the fair law as a lower bound for the native exponent. The normalized sieve gives

~~~math
           D_{2k}\le p^{\max(1-ks/b,\ k(H-s)/b-1)+o(1)} .
~~~

Here $4H<b$, $5H<2b$, and $9s_0>2b$, the last inequality following from $625^9>256\cdot328^9$. Also $9H>2b$ since $\tau>7/6$ and $(7/6)^9>4$. Thus at $k=5$ the first branch gives a strictly negative exponent for both laws. At $k=4,5$ their geometric-mean bound gives pointwise relative error at nine factors at most $p^{1-9s/(2b)+o(1)}$. Four factors have only $p^{4H/b+o(1)}$ possible values, and the same upper exponent holds for the sum of two four-factor products by the archimedean box argument. This proves the exact thresholds asserted for total variation and for $r_2$.

For an explicit growing-degree family on positive-density primes, choose $D_n$ to be the least prime at least $\sqrt n$. The proportion on a dyad of primes with $D_n\mid p-1$ is $O(1/\sqrt n)$ by Brun–Titchmarsh. Outside these exceptions every scalar root of $P_0$ has a unique $D_n$th root in $\mathbb F_p$, and completely split primes for the fixed $P_0$ have positive density. This gives unbounded degrees on the same prime set as the sieve. [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
