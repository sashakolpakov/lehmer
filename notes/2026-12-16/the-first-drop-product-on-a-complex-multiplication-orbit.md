# The first-drop product on a complex multiplication orbit

Let $G_j=\min_P2^{\deg P}\|P^{[j]}\|_1$, where $P$ ranges over minimal polynomials of nontorsion algebraic units and $P^{[j]}$ raises the roots to the $j$th power with multiplicity. Put $c_m=(G_{64m^6}/1024)\bmod2$ and $S=\{m:c_m=1\}$. At $q=e^{2\pi i\tau}$, $\Im\tau>0$, use the normalization

~~~math
       U(\tau)=q^{-5}\prod_{m\in S}(1-q^m)^4 .
~~~

If the degree-ten benchmark always wins, $S$ consists of all positive integers prime to 31. If it loses at a dyadic width at least 64, $S$ is finite and nonempty. Each member is prime to 31 in either case. These are the arithmetic inputs. [Parity selector and product normalization](a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)

Fix **any** imaginary quadratic $\tau$ in the upper half-plane. At the benchmark every $U(k\tau)$, $k=1,2,\ldots$, is algebraic. After any first drop the classes of these same numbers in $\mathbb C^\times/\overline{\mathbb Q}^{\,\times}$ are freely multiplicatively independent. In particular, a single identity $\prod_k U(k\tau)^{e_k}\in\overline{\mathbb Q}^{\,\times}$ with finitely supported integers $e_k$, not all zero, would exclude every first drop.

There is a fixed norm test requiring no choice of exponents. Put

~~~math
   \mathcal N(\tau)=U(\tau)\prod_{a=0}^{30}U\!\left(-\frac1{\tau+a}\right).
~~~

At the benchmark $\mathcal N(\tau)=31^{62}$ on the upper half-plane. After a drop its value is transcendental at every imaginary quadratic $\tau$. A yet smaller test uses one fixed prime $p\ne31$ and the $p+1$ quotients in its Hecke correspondence, as below.

## Multiplicative independence at one nome

In the full case $U=(\eta(\tau)/\eta(31\tau))^4$ is a modular unit on $\Gamma_0(31)$ defined over $\mathbb Q$ by its rational Fourier expansion. The complex multiplication theorem gives algebraic values at imaginary quadratic points where the modular function is finite. This applies to every $k\tau$, and the product never vanishes in the upper half-plane. [Complex multiplication theorem for modular function values](https://www.math.mcgill.ca/darmon/courses/20-21/cm/09-09.pdf#page=2)

For imaginary quadratic $\tau$, the number $q=e^{2\pi i\tau}$ is transcendental: it is a value of $(-1)^{2\tau}$ with the logarithm $i\pi$. The base is algebraic, nonzero and different from one, and the exponent is algebraic irrational. These are the Gelfond–Schneider hypotheses. Every nonconstant rational function with algebraic coefficients takes a transcendental value at this $q$, by clearing its denominator. [Gelfond–Schneider theorem](https://mathworld.wolfram.com/GelfondsTheorem.html)

In the finite case write $R(T)=T^{-5}\prod_{m\in S}(1-T^m)^4$ and $D=\max S$. For a proposed relation let $k$ be its largest index with $e_k\ne0$. At a primitive $kD$th root of unity $R(T^k)$ has a zero of order four, contributed exactly by $m=D$. All $R(T^j)$ with $j<k$ are regular and nonzero there since $jm<kD$. Thus the rational function $\prod_j R(T^j)^{e_j}$ is nonconstant, also when $kD=1$, proving the claim. The two values $U(\tau),U(2\tau)$ nevertheless satisfy a polynomial relation in both cases. In fact their functions have bidegree $(15,15)$ at the benchmark and $(2d,d)$ after a drop, with $d=\max(5,4\sum_{m\in S}m)$. An arbitrary polynomial dependence is therefore weaker than a multiplicative one here. [Proof of the bidegree distinction](a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)

## The norm at the level prime

The representatives $I$ and $\tau\mapsto-1/(\tau+a)$ for $0\le a<31$ represent the cosets in $\Gamma_0(31)\backslash\mathrm{SL}_2(\mathbb Z)$, as seen from the bottom rows modulo 31. Their product on the modular unit is its norm down to the level-one modular curve. Eta inversion gives, in the full case,

~~~math
       U(-1/z)=31^2/U(z/31).
~~~

For **either** selector the exact identity $\prod_{a=0}^{30}U((\tau+a)/31)=U(\tau)$ follows because every $m\in S$ is prime to 31. The factors obtained from $m$ multiply to $(1-q^m)^4$ by the roots-of-unity product and the monomial contributes $q^{-5}$, with sign $+1$ since 31 is odd. Combining these identities yields $31^{62}$. The translate identity by itself holds after a drop as well. [Eta transformation](https://dlmf.nist.gov/23.18.E5)

For a finite selector and imaginary quadratic $\tau$, each of $\tau$ and $-1/(\tau+a)$ lies in the same imaginary quadratic field. Choose a squarefree positive integer $d$ for that field. These finitely many arguments have the form $b_j+i c_j\sqrt d$ with $b_j\in\mathbb Q$ and $c_j\in\mathbb Q_{>0}$. Clear the denominators of the $c_j$ by a common positive integer $L$ and put $t=e^{-2\pi\sqrt d/L}$. Their nomes have the form $\omega_j t^{L c_j}$ with $\omega_j$ roots of unity. Hence $\mathcal N(\tau)$ is the value at $t$ of $\prod_j R(\omega_j T^{L c_j})$. This rational function over $\overline{\mathbb Q}$ has a pole of order $5\sum_j L c_j>0$ at zero. The same Gelfond–Schneider argument makes $t$ transcendental and proves the norm test.

## The norm at a good prime

Fix a prime $p\ne31$. The normalized product over the full degree-$p$ Hecke correspondence is

~~~math
 \mathcal H_p(\tau)=
 \frac{U(p\tau)\displaystyle\prod_{a=0}^{p-1}U((\tau+a)/p)}
      {U(\tau)^{p+1}}.
~~~

At the benchmark $\mathcal H_p(\tau)=(-1)^{5(p-1)}$ identically. After any drop, for fixed imaginary quadratic $\tau$ the classes of **all** the $\mathcal H_p(\tau)$, as $p$ ranges over good primes, are freely multiplicatively independent modulo algebraic numbers. Thus algebraicity of the ratio at a single good prime and a single CM point suffices. At $p=2$ the benchmark ratio is $-1$.

Indeed, writing $c_n=\mathbf1_{n\in S}$, the product equals the indicated sign times an Euler product whose exponent on $1-q^n$ is

~~~math
  4\big(\mathbf1_{p\mid n}c_{n/p}
        +\mathbf1_{p\nmid n}c_n+p c_{pn}-(p+1)c_n\big),
~~~

where the first term is zero at nonmultiples of $p$. This uses $\prod_a(1-e^{2\pi i a m/p}q^{m/p})=1-q^m$ when $p\nmid m$, and $(1-q^{m/p})^p$ otherwise. The monomial exponents cancel. The full selector satisfies $c_{pn}=c_n$ at a good prime, so every exponent vanishes. For a finite selector the maximal factor index with nonzero exponent is exactly $pD$ and its exponent is four. In a product of powers of these ratios choose the largest occurring prime $p$. At a primitive $pD$th root the factor for this prime has nonzero order and the smaller primes contribute zero. The resulting rational function is nonconstant, and evaluation at the transcendental nome proves independence. The calculation applies to arbitrary nonempty finite selectors of indices prime to 31. [Multiplicative Hecke identity for the underlying Euler products](a-positive-hecke-norm-for-the-first-drop-and-ordinary-binary-growth.md)

## A fixed ordinary threshold

Fix $0<\lambda\le\ln2$ and replace $S$ by $\{m:3\nmid m,\ G_m\ge e^{\lambda m}\}$. Use

~~~math
       U_\lambda(\tau)=q^{-1}\prod_{m\in S}(1-q^m)^{12}.
~~~

If every source has $\ln M(P)\ge\lambda$, this is $(\eta(\tau)/\eta(3\tau))^{12}$. Otherwise one fixed smaller source keeps out every sufficiently large $m$ by the upper score bound $4^{\deg P}M(P)^m$. The selector still contains one. The preceding proofs apply with level 3, pole order one and product exponent 12. The level norm is $3^{18}$ identically in the full case and transcendental at every CM point in the finite case. The good-prime Hecke ratio is $(-1)^{p-1}$ in the full case and transcendental at every CM point after an omission. An algebraic value for one such norm at one positive threshold would prove a uniform gap. No such arithmetic value for the unrestricted scores has been established. [Level-three unit and score dichotomy](a-cubic-modular-equation-at-any-fixed-growth-threshold.md)
