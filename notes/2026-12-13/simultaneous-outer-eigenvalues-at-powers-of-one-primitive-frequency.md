# Simultaneous outer eigenvalues at powers of one primitive frequency

Put $n=\lceil\log_2p\rceil$, $f=F(n)=(\ln n/\ln\ln n)^3$, and let $x$ range over the elements of $\mathbb F_p^\times$ of order greater than $2n^2$. At $z\in\mathbb F_p$, write
```math
 R(z)=\left|\frac1n\sum_{j=0}^{n-1}e^{2\pi i z x^j/p}\right|,
 \qquad Q_s=\frac1p\sum_z R(z)^{2s}.
```
For $k\ge1$ consider the fraction $B$ of the full field occupied by primitive roots $h$ for which $R(h),R(h^2),\ldots,R(h^k)$ are all at least $1-\delta$. More generally the same estimates hold with $h^i$ replaced by $P_i(h)$, provided the polynomials $P_1,\ldots,P_k$ over $\mathbb F_p$ are linearly independent modulo the constants, have degrees at most $D_p<p$, and $\ln(2+D_p)=o(n)$. They can vary with the prime and the multiplier under a uniform degree bound.

If $1\le k=k(n)=o(f)$, $\delta=\delta_n\to0$ and $\ln(1/\delta)=O(\ln n)$, then
```math
  \liminf_{p\to\infty}\frac f{kn}\min_x[-\ln B]=\mathcal D,\qquad
  \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)
       \ge\frac94 .
  \tag{1}
```
The arithmetic liminf ranges over nontorsion algebraic units. We set $-\ln0=+\infty$. In particular the full factor $k$ is present even though a single primitive element determines all the tested frequencies. When $k/f\to u\in(0,\infty)$ the lower bound on $\liminf_p n^{-1}\min_x[-\ln B]$ is $\min(u\mathcal D,(\ln 2)/2)$. It is an equality when $u\mathcal D<(\ln2)/2$. The square-root character-sum error leaves the opposite inequality open at and beyond this boundary. [One-frequency count and fixed-time return estimates](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md)

## The primitive-root average

For $s\ge1$ an integer, $R(z)^{2s}=\mathbb E e_p(zV)$ where $e_p(v)=e^{2\pi i v/p}$ and $V$ is the difference of the endpoints of two independent $s$-step walks on the original powers. Thus the Fourier coefficients are nonnegative, sum to one, and have constant coefficient $Q_s$. Set $b_p=\varphi(p-1)/p$, and write $\omega$ for the number of distinct prime divisors. Uniformly in $s,p,k,x$ and the allowed polynomials,
```math
 \left|\frac1p\sum_{h\ {
m primitive}}\prod_{i=1}^k R(P_i(h))^{2s}
           -b_p Q_s^k\right|\le E_p,\qquad
 E_p=\frac{2^{\omega(p-1)}(D_p+1)}{\sqrt p}.
 \tag{2}
```
Take independent copies $V_1,\ldots,V_k$. When they all vanish, the integrand in the character expansion is one. Otherwise $G=\sum_i V_i P_i$ is nonconstant, of some degree $1\le j\le D_p$. By Möbius inversion in the cyclic multiplicative group,
```math
 \sum_{h\ {
m primitive}} e_p(G(h))
 =\sum_{d\mid p-1}\frac{\mu(d)}d\sum_{y\ne0} e_p(G(y^d)).
```
If $dj<\sqrt p$, the complete additive Weil estimate gives at most $(dj-1)\sqrt p+1$ in absolute value for the inner sum after omitting zero. The leading exponent is prime to $p$. For $dj\ge\sqrt p$ the trivial bound $p/d\le j\sqrt p$ suffices after division by $d$. Summing the errors proves (2). In particular no factor exponential in the number of tested coordinates appears in that error. We have $E_p\le\exp[-n(\ln2)/2+o(n)]$, since $\omega(p-1)=O(n/\ln n)$ by the factorial lower bound on a product of distinct primes. Also $-\ln b_p=O(\ln n)$, since the $`j`$th distinct prime is at least $j+1$. [Complete additive Weil bound, stated in the finite-field moment subset-sum paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10941333/)

The two directions needed for a hard annulus are
```math
 b_pQ_s^k-E_p-(1-\delta)^{2s}
 \ \le\ B\ \le\ (1-\delta)^{-2sk}(b_p Q_s^k+E_p).
 \tag{3}
```
On the qualifying event the product is at least $(1-\delta)^{2sk}$. Off that event at least one factor is at most $(1-\delta)^{2s}$.

For the upper bound on the fraction use $s=\lceil(n/f)\min(f,\delta^{-1/2})\rceil$. Then $sf/n\to\infty$, $s\delta=o(n/f)$ and $s\le n+1$. For every fixed $0<A<\mathcal D$, the scalar walk bound gives $Q_s\le\exp[-(A-o(1))n/f]$ at every eligible mark. In (3) the additive error gives a floor at $\exp[-n(\ln2)/2+o(n)]$ for this upper estimate, and the multiplier on the right contributes $o(kn/f)$ to its logarithm. This proves the claimed lower bounds on the deficits. If $\mathcal D=+\infty$, $A$ can be arbitrarily large.

When $\mathcal D$ is finite there are degree-$`d`$ units of positive log measure $H$ with $F(d)H\to\mathcal D$ and eligible reductions with $\ln p=d(\ln d)^4+O(1)$. For the reverse inequality take $s=\lceil n/\delta\rceil$, so $s$ grows at most polynomially in $n$. Along those primes the log support of the $s$-step endpoint is at most $nH+d\ln(2+4s)=(\mathcal D+o(1))n/f$. Thus $b_p Q_s^k\ge\exp[-(\mathcal D+o(1))kn/f]$. Both subtracted terms in (3) are negligible relative to this when $k=o(f)$ or $k/f\to u$ with $u\mathcal D<(\ln2)/2$. This proves (1) and the equality in the stated critical range. [Degree-scale support estimate](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#how-many-steps-suffice-for-the-arithmetic-lower-bound)

## A test for the uniform gap using any fixed number of frequencies

Fix $k\ge1$ and any $\delta_n\to0$ with $\ln(1/\delta_n)=o(n)$. Lehmer's conjecture is equivalent to $B\le e^{-cn}$ for some $c>0$ at every sufficiently large prime and every eligible $x$. The equivalence holds for any assigned polynomial systems satisfying the independence and degree conditions above. In particular the fixed system $P_i(T)=T^i$ suffices.

Under Lehmer, $Q_n\le e^{-c_0 n}$ uniformly by the scalar comparison and the dissociated-rank bound. Apply the upper half of (3) at $s=n$. In the converse direction, if the gap fails, fix a nontorsion unit of positive log measure $H$ as small as desired. It has arbitrarily large eligible reducing primes. Its fixed degree $d$ gives $d\ln(2+4s)=o(n)$ for $s=\lceil n/\delta\rceil$. Thus $b_p Q_s^k\ge\exp[-knH-o(n)]$. For $kH<(\ln2)/2$ it dominates both errors in (3). Choosing $kH<c$ disproves the proposed bound. [Scalar gap criterion and eligible reducing primes](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md#counting-the-eigenvalues-in-one-shrinking-outer-annulus)

## Restricting the sampling parameter to a short interval

Fix $0<\sigma<1$ and a positive integer $k$. Choose any fixed integer $D>1/\sigma$. On any cyclic interval $J$ of $M=\lfloor p^\sigma\rfloor$ successive residues, take the fraction $B_J$ of its elements $h$ with $R(h^D),\ldots,R(h^{D+k-1})\ge1-\delta$. Here all elements of $J$ are sampled. The center of $J$ may depend on $p,x$. For polynomially shrinking apertures as in (1), the same equality (1) holds with $B_J$ in place of $B$. For any subexponentially shrinking aperture as in the preceding section, the same equivalence to Lehmer holds. These statements are uniform in $J$.

Indeed, for a nonzero Fourier tuple, $G(T)=\sum_i v_i T^{D+i-1}$ has degree $j$ with $D\le j\le D+k-1$. Parametrizing $J$ by $h=h_0+l$, $1\le l\le M$, gives a real polynomial phase with leading coefficient a reduced rational of denominator $p$. Weyl's inequality gives
```math
 \left|\frac1M\sum_{h\in J}e_p(G(h))\right|
 \ll_{j,\epsilon}M^\epsilon
         (p^{-1}+M^{-1}+pM^{-j})^{1/2^{j-1}} .
```
Since $\sigma D>1$, all three terms in parentheses decay by a fixed power of $p$. Taking $\epsilon>0$ sufficiently small gives $O_{\sigma,D,k}(p^{-c_1})$ for some $c_1>0$, including for intervals wrapping past zero. The bounded list of possible degrees allows a single exponent. The proof of (2) and (3) now works with $b_p=1$ and error $O_{\sigma,D,k}(p^{-c_1})$. This gives (1) at fixed $k$, and in the gap equivalence the converse chooses $kH<c_1\ln2$ as well. For instance, every interval of $\lfloor p^{1/10}\rfloor$ parameters can be used for the single test $R(h^{11})\ge1-1/n$. A uniform positive saving for that test would prove the conjecture. [Vaughan, The Hardy–Littlewood Method, Weyl's inequality](https://assets.cambridge.org/97805216/05830/excerpt/9780521605830_excerpt.pdf)
