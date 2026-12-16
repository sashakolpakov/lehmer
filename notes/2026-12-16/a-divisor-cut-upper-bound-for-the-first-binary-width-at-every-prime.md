# A divisor-cut upper bound for the first binary width at every prime

Let $x\in\mathbb F_p^\times$ have order $r\ge2$, put $Q=\ln p$, and let $m_\delta$ be the first width at which the ordinary binary sums of consecutive powers $1,x,\ldots$ have at least $p^\delta$ distinct values. On the divisors of $r$ assign vertex weight $\varphi(v)$ to $v$. Join $v$ to $v\ell^j$ whenever both are divisors, $\ell$ is prime and $j\ge1$. Give this edge weight $\varphi(v)\ln\ell$. For a set $D$ of vertices let $w(D)$ be its total vertex weight and $c(D)$ the total weight of edges with exactly one endpoint in $D$. Define

~~~math
        W=\max_{D\ni r}\frac{Q-c(D)/2}{w(D)}.
~~~

For each fixed $0<\delta<\delta'<1$, at **every prime** one has

~~~math
      m_\delta\ll_{\delta,\delta'}
        r\left(e^W\sqrt{\ln(2+r/Q)}\right)^{\delta'} .
      \tag{1}
~~~

In particular $W\le Q/\varphi(r)$, since $w(D)\ge\varphi(r)$ and $c(D)\ge0$. If $r=O(Q)$ and $\varphi(r)\gg Q$, then $m_\delta=\Theta_\delta(Q)$ with constants also depending on the two order bounds. This holds for every fixed $\delta<1$.

At primorial $r$ and $2^{r-1}<p<2^r$, for every prime admitting order $r$,

~~~math
 \limsup\frac{\ln (m_\delta/r)}{\ln\ln r}
      \le \delta e^\gamma(\ln2-\mu_*) <0.735381\,\delta ,
       \qquad \mu_*=0.2802609550591\ldots .
      \tag{2}
~~~

In (2) the limsup is over the growing primorials and is uniform in the prime and the generator. On a relative proportion tending to one in the progressions modulo $2r$, the first-width exponent is exactly $\max(0,\delta e^\gamma\ln2-1/2)$. [Exact thresholds on the primorial family](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md)

## The largest quotient determinant

Let $L\subset\mathbb Z^r$ be the kernel of evaluation of one full cycle at $x$, in the Euclidean coefficient metric. For a nonzero orthogonal lattice quotient of $L$, take the logarithm of its determinant divided by its dimension. The largest such number is $W$.

Indeed, upon dualizing each orthogonal quotient, its normalized log determinant is the negative of the normalized log determinant of a saturated sublattice of $L^*$. There is a minimum for the latter statistic, since in each rank the integral exterior powers of a lattice are discrete. Choose a minimizer of largest rank. Its span is invariant under the cyclic coordinate shift, which preserves $L$ and $L^*$ isometrically. To see this, the determinant inequality for the intersection and saturated sum of two minimizing sublattices forces their saturated sum to minimize as well. The largest-rank choice then gives the same span after each shift. This span is rational and hence the direct sum of the Fourier components at a set $D$ of divisors of $r$: the shift has the multiplicity-one rational irreducible factors $\Phi_v$, $v\mid r$. [Invariant minimizers and the cyclotomic determinant](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md#reduction-to-a-cut-in-a-finite-graph)

The saturated integer lattice on the complementary components has log determinant $c(D)/2$ by the cyclotomic resultant formula for its Fourier Gram matrix. Its evaluation image has size one if $r\in D$, and size $p$ otherwise. Indeed the complementary space consists of the multiples of $\prod_{v\in D}\Phi_v$ in the window, and $T^r-1$ splits without repeated roots modulo $p$. Thus the log determinant of the orthogonal projection of $L$ onto the components at $D$ equals $Q\mathbf1_{r\in D}-c(D)/2$, by division of the full determinant by that of the kernel. This also applies to the full set $D$, with a zero-dimensional kernel of determinant one. The all-vertices choice gives $Q/r>0$, so maximizers include $r$ and the displayed formula for $W$ follows. In particular $(e^{-W}L)^*$ is weakly stable, meaning every sublattice has determinant at least one.

## Translating digit size into width

Choose $0<\eta<1$ with $\delta/(1-\eta)=\delta'$. The convex-body covering theorem for lattices with weakly stable dual gives, in every coset of $L$ in $\mathbb Z^r$, a representative $z$ satisfying

~~~math
      \sum_j |z_j|^s\le r(C e^W\sqrt s)^s,\qquad s\ge2 .
~~~

This is the covering bound by the Gaussian expectation of the $\ell^s$ norm after rescaling, using $\mathbb E\|G\|_s\le C\sqrt s\,r^{1/s}$. Put $s=C_\eta\ln(2+r/Q)$, $b=\lceil4Ce^W\sqrt s\rceil$, and write each coordinate as $(2b+1)v_j+u_j$ with $|u_j|\le b$. Then $\sum|v_j|\le r4^{-s}$ because $|z_j|\ge(b+1)|v_j|$ whenever $v_j\ne0$. For $a=4^{-s}$ the possible quotient vectors number at most $a^{-ra}((1+a)/(1-a))^r\le\exp(Cra\ln(2/a))\le e^{\eta Q}$ by choice of $C_\eta$. Since the remainders form a translate of the digit box with digits $0,\ldots,2b$, this box has at least $p^{1-\eta}$ values at $x$. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Write $A_j$ for the image of the one-period box with digits $0,\ldots,j$. The sharp alphabet comparison gives $\ln|A_j|\ge(\ln(j+1)/\ln(2b+1))\ln|A_{2b}|$ for $1\le j\le2b$. Choose $j=\lceil(2b+1)^{\delta'}\rceil-1$. Periodicity gives $A_j=S_{jr}(x)$ exactly, which proves (1). [Digit-alphabet comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

Finally, for every proper $D$ containing $r$, the integer lattice on its nonempty complement is a sublattice of the complex cyclotomic relations. Its log determinant is therefore at least $\mu_*(r-w(D))$ by the uniform cyclotomic determinant bound; the inequality holds for the full $D$ as well. If $Q\ge\mu_*r$, this gives

~~~math
        W\le \mu_*+\frac{Q-\mu_*r}{\varphi(r)}.
~~~

For primorials $r/\varphi(r)\sim e^\gamma\ln\ln r$, and in the given intervals $Q/r\to\ln2$. Now (1) gives (2) by taking $\delta'$ down to $\delta$. [Cyclotomic minimum determinant](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md) · [Certificate for $\mu_*$](../2026-12-15/the-prime-prefix-attaining-the-cyclotomic-cut-constant.md)
