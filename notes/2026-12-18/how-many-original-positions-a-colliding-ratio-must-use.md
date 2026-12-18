# How many original positions a colliding ratio must use

Say that a nonzero number is a *signed-word root* if it is a root of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$. At a prime this means that two different binary words have the same sum of powers. Write $h$ for absolute logarithmic Weil height, $H(y)=[\mathbb Q(y):\mathbb Q]h(y)$ for logarithmic Mahler measure, and $\ell(d)=\ln(3d)$.

**Degree bound.** Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with $H(\alpha)\le1$. Let $f\in\mathbb Q(T)$ be nonconstant, defined and nonzero at $\alpha$, and different from every $\pm T^k$, $k\in\mathbb Z$. Its degree $b$ is the maximum of the numerator and denominator degrees after cancellation. If $f(\alpha)$ is a signed-word root, then, with an absolute constant $c>0$,

~~~math
                         b\ge c\,\frac d{\ell(d)^{37}}.                  \tag{1}
~~~

There is no bound on the coefficients of $f$ or on the length of the signed word. We use the rationality of $f$ in (1). Its coefficients are restricted to ratios of signed words only in the prime-field consequence below.

## The height of a factor of a signed word

Let $z$ be a signed-word root of degree $e$. Trim zero end coefficients from a witnessing polynomial $W$ and choose its sign so its leading coefficient is one. Its constant coefficient is then $\pm1$, so $z$ is a unit. For $0<r<1$, Jensen's formula and the mean-square bound on the coefficients give

~~~math
 \sum_{W(u)=0,\ |u|\lt r}\ln(r/|u|)
   =\int_0^1\ln|W(re^{2\pi i t})|\,dt
   \le \tfrac12\ln\!\left(\frac1{1-r^2}\right).
~~~

Roots are counted with multiplicity. Because $z$ is a unit, $H(z)$ is the sum of $\ln^+(1/|\sigma z|)$ over its conjugates. Bounding each of these terms by $\ln(1/r)+\ln^+(r/|\sigma z|)$ and using the preceding estimate with $r=e/(e+1)$ gives

~~~math
                   H(z)\le 1+\tfrac12\ln(e+1).                         \tag{2}
~~~

Set $K=\mathbb Q(\alpha)$ and $z=f(\alpha)$. Write $f=U/V$ in lowest terms. The nonzero polynomial $U(T)-zV(T)$ over $\mathbb Q(z)$ has degree at most $b$ and vanishes at $\alpha$. Therefore $d/b\le e\le d$ and

~~~math
                        d h(z)\ll b\ell(d).                               \tag{3}
~~~

## Independent and dependent units

For multiplicatively independent $\alpha,z$, the two-height inequality of Amoroso and Viada in $K$ gives

~~~math
         h(\alpha)h(z)\ge\frac{1}{d(33600\ell(d))^{36}}.
~~~

Inserting $h(\alpha)=H(\alpha)/d$ and (3) yields $b\gg d/(H(\alpha)\ell(d)^{37})$, proving (1) in this case. [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=5)

In the dependent case use the free abelian group $\mathcal O_K^\times/\mu(K)$. The intersection of this group with the rational line through the class of $\alpha$ is infinite cyclic. Lifting its generator to $\rho\in\mathcal O_K^\times$, write $\alpha=\xi\rho^v$ and $z=\zeta\rho^u$, with $v\ne0$, $u\in\mathbb Z$, and $\xi,\zeta\in\mu(K)$. This includes torsion $z$ by taking $u=0$.

Put $w=|\mu(K)|$ and $L=\mathbb Q(\mu_w)\subseteq K$. The relative height theorem of Amoroso and Delsinne, with base field $\mathbb Q$ and abelian extension $L$, gives $D h(\rho)\gg\ell(d)^{-4}$ for $D=[L(\rho):L]\le d/\varphi(w)$. Indeed the theorem uses $(\ln\ln(5D))^3/(\ln(2D))^4$, whose numerator has an absolute positive lower bound. Thus

~~~math
 |v|\varphi(w)\ll H(\alpha)\ell(d)^4,
 \qquad |u|\varphi(w)\ll b\ell(d)^5.                                   \tag{4}
~~~

Here $h(\alpha)=|v|h(\rho)$ and $h(z)=|u|h(\rho)$. The elementary inequalities $w\le2\varphi(w)^2\le2d^2$ and $w/\varphi(w)\le1+\omega(w)\ll\ell(d)$ suffice. For the first, $\varphi(q^a)^2/q^a\ge1$ at each prime power except $2$, which contributes $1/2$. For the second, bound $q/(q-1)$ at the $`i`$th smallest prime divisor by $(i+1)/i$ and multiply. [Amoroso and Delsinne, Theorem 1.3](https://iris.unito.it/retrieve/2342a197-c1ea-4cca-9494-25db736adef5/RelativoII16.pdf#page=3)

The equality $`f(\alpha)^{w|v|}=\alpha^{wu\mathop{\mathrm{sgn}}(v)}`$ makes $\alpha$ a root of the numerator of $`f(T)^{w|v|}-T^{wu\mathop{\mathrm{sgn}}(v)}`$. This rational function is nonzero. An identically vanishing difference would force all zeros and poles of $f$ to lie at zero or infinity and its rational constant factor to be a root of unity. Clearing the two denominators gives a nonzero polynomial of degree at most $bw|v|+w|u|$. By (4) this is $O(b\ell(d)^6)$, using $H(\alpha)\le1$. This proves the stronger $b\gg d/\ell(d)^6$ in the dependent case and completes (1).

## A single collision at the original prime

For $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$, let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$, and write $g=(\ln Y_n(x))/n$. A difference of two sums on the first $B$ positions is the value of a signed polynomial of degree $<B$. A ratio is specified by **two such polynomials**, with numerator and denominator both nonzero at $x$. The nonmonomial condition below is an identity test on this pair over $\mathbb Q(T)$.

There are absolute $c_0,c_1,C>0$ and a set of primes of relative density one with the following property. At every sufficiently large retained prime, if $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $g\le c_0$, one can choose a marked nontorsion unit $\alpha$ of degree $d\le n$ and $H(\alpha)\le 2g$, whose minimal polynomial vanishes at $x$ modulo $p$. For that same choice, whenever

~~~math
        B\le c_1d/\ell(d)^{37},\qquad m\ln3\le\ln p-Cn/\ln n,       \tag{5}
~~~

**every** ratio $y=U(x)/V(x)$ on the first $B$ positions with $U/V\ne\pm T^k$ as a rational function has all $2^m$ binary sums distinct at $y$. In particular, for every fixed integer $B\ge2$ there is $c_B>0$ such that **one** collision at any of these ratios, at any width satisfying the second inequality in (5), forces $Y_n(x)\ge e^{c_B n}$ at the original eligible multiplier. A collision by width $\lfloor\kappa n\rfloor$ qualifies for any fixed $\kappa<\ln2/\ln3$ at all sufficiently large retained primes.

Choose $c_0$ sufficiently small using the every-prime marked inverse; it gives the stated bounds on $d,H(\alpha)$ before discarding any primes. Choose $c_1$ smaller than the constant in (1) and at most one. On a dyad $X=2^{n-1}<p<2X$, list all possible monic irreducible polynomials of degree at most $n$ and $H\le1$. There are $\exp(O(n/\ln n))$ by the bounded-measure count. For each nontorsion unit on the list keep all pairs of signed polynomials on the allowed positions in (5) with nonzero native values and a nonmonomial quotient. There are at most $3^{2B}$ pairs through any one position cap. Uniformly for $d\le n$ the largest allowed cap is $O(n/\ln n)$ by splitting at $d=\sqrt n$. A pair nonzero at the specified modular reduction necessarily has nonzero native values. A constant quotient of signed polynomials with nonzero values must be $\pm1$, by their leading coefficients, so the retained quotients are nonconstant. [Every-prime marked inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Use all nonzero signed words $W$ on $`m_*=\lfloor(n\ln2-Cn/\ln n)/\ln3\rfloor`$ positions, padding shorter ones with zeros. By (1) each retained triple gives a nonzero algebraic integer

~~~math
                   V(\alpha)^{m_*-1}W\big(U(\alpha)/V(\alpha)\big).
~~~

Its norm has log absolute value at most $`d\ln m_*+d(m_*-1)\ln B+(m_*-1)(B-1)H(\alpha)`$, by bounding $|U(\sigma\alpha)|,|V(\sigma\alpha)|\le B\max(1,|\sigma\alpha|)^{B-1}$. It therefore costs only $n^{O(1)}$ prime divisors. A collision at $y$ makes $p$ one of those divisors. Indeed the algebraic integer is a polynomial in $\alpha$ with integral coefficients, whose resultant with the marked minimal polynomial vanishes modulo $p$. There are at most $`3^{m_*}`$ signed words. Taking $C$ larger than the absolute catalogue and pair-count constants gives $O(Xe^{-n/\ln n})$ excluded primes in each dyad, hence a relative-density-zero exception. The proof simultaneously covers all witnesses, with no condition on the order of $y$.

Finally, for a fixed $B$ there is $d_B$ such that the first inequality in (5) holds for every $d\ge d_B$. The finitely many nontorsion unit polynomials of degree below $d_B$ and measure at most $e$ have a positive minimum of $H$ if this list is nonempty. Thus choosing $c_B\le c_0$ sufficiently small forces $d\ge d_B$ whenever $g<c_B$. This proves the claimed lower bound. The sufficient combinatorial problem is to force one such collision at a fixed $B$ and a fixed $\kappa<\ln2/\ln3$ whenever the original multiplier is sufficiently slow. The theorem controls what that witness would imply and leaves its existence open. [Earlier fixed-degree and bounded-resultant maps](../2026-12-17/ordinary-subset-sums-in-the-modular-group-orbit-of-a-slow-multiplier.md#exponential-growth-at-the-original-multiplier-from-one-short-collision)

The position cap can also be stated using the observed count alone. Fix $0<\gamma<(9/4)^{1/3}/3$. For all sufficiently small $g$, condition (5) on $B$ is automatic when

~~~math
                       B\le \exp\big(\gamma g^{-1/3}\ln(1/g)\big).
~~~

Indeed the marked inverse gives $H(\alpha)\le (1+o(1))g$ and $d\to\infty$. Louboutin's degree-height estimate yields $\ln d\ge ((9/4)^{1/3}-o(1))g^{-1/3}\ln\ln d$. First this gives $\ln\ln d\ge \tfrac13\ln(1/g)-O(1)$, then substitution gives the stated leading constant. Since $\ln(c_1d/\ell(d)^{37})=(1-o(1))\ln d$, the strict choice of $\gamma$ absorbs the logarithmic denominator. [Louboutin's bound as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2) · [Marked inverse and measured-degree estimate](../2026-12-17/additive-doubling-of-large-subsets-at-every-prime-by-a-degree-preserving-stride.md#from-a-faithful-model-to-the-doubling-bound)
