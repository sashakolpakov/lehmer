# Equal sums on every prescribed disjoint sparse layer

For a list of $n$ labeled elements of a discrete abelian group, let $U=e^{-E}$ be the collision probability of two independent fair binary sums. Let $\pi_j$ be the probability that the sums of a uniformly chosen ordered pair of **disjoint** $j$-subsets agree. For every such list,
$$
 \pi_j\ \ge\ U-e^{-n/8}-4\sqrt j\,(128j/n)^j
 \qquad (1\le j\le n/512).                                                \tag{1}
$$
Thus one can prescribe the exact size on both sides. The estimate applies unchanged after any fixed signing of the input list, since reversing one element translates the fair binary law.

## The balanced angular projection

At an additive character $\chi$ write $z_i=\chi(a_i)$. The fair collision integrand is $F=\prod_i(1+\Re z_i)/2$, with each factor understood as $(1+\Re z_i)/2$. Put $k=2j$ and let $e_k$ denote the elementary symmetric polynomial. The disjoint-pair integrand is real and equals
$$
 B_j\int_0^{2\pi}\frac{e_k(x_1(t),\ldots,x_n(t))}{\binom nk}\,\frac{dt}{2\pi},
 \qquad x_i(t)=\Re(e^{it}z_i),\quad B_j=\frac{4^j}{\binom{2j}{j}}\le2\sqrt j.    \tag{2}
$$
Indeed the $k$ indices in each product are distinct, and integration keeps exactly $j$ factors $z_i$ and $j$ conjugate factors. The bound on $B_j$ follows by induction using $B_{j+1}/B_j=(2j+2)/(2j+1)$.

Let $\lambda_1,\ldots,\lambda_k$ be the real roots of the monic normalization of the $(n-k)$th derivative of $\prod_i(X-x_i)$. Their product is the normalized $e_k$ in (2). Write $a=n^{-1}\sum_i x_i$. Comparing the first two coefficients gives
$$
 \frac1k\sum_l\lambda_l=a,\qquad
 \frac1k\sum_l(\lambda_l-a)^2
 =\frac{k-1}{n-1}\frac1n\sum_i(x_i-a)^2 .
$$
The quantitative Gauss–Lucas theorem bounds their diameter by $4\sqrt{k/n}$ because the initial interval has length at most two and $k/n\le1/2$. In particular, when the product of the $\lambda_l$ is negative, the interval meets both signs as $k$ is even. Its product is then at least $-(16k/n)^{k/2}$. This controls cancellation in (2) at every character and angle. [Ravichandran, Corollary 6.2](https://arxiv.org/pdf/1609.04187#page=16)

Write $m=|n^{-1}\sum_i z_i|$. When $m\ge3/4$, change the angular origin in (2) so $a=m\cos t$. The variance of the $x_i$ is at most $1-m^2$, by taking real projections of the centered $z_i$. For $|\cos t|\ge8\sqrt{k/n}$ we have $|a|\ge6\sqrt{k/n}$ and all $\lambda_l$ have its sign and modulus at least $|a|/3$. Taylor's inequality for $\ln|y|$ on this interval gives
$$
 \ln\prod_l|\lambda_l|
 \ge k\ln|a|-\frac{9}{2a^2}\sum_l(\lambda_l-a)^2
 \ge k\ln|\cos t|-2k(1-m).
$$
For the second inequality use $a^2\ge36k/n$, $(k-1)/(n-1)\le k/n$, $1-m^2\le2(1-m)$, and $\ln m\ge-(4/3)(1-m)$. In particular the integrand inside (2) on those angles is at least $|\cos t|^k F$, since $F\le e^{-n(1-m)/2}$ and $2k\le n/2$. We have $B_j\int|\cos t|^{2j}\,dt/(2\pi)=1$. The omitted angles cost at most $B_j(64k/n)^{k/2}$ of this normalized integral, and their actual negative contribution is bounded below by $-B_j(16k/n)^{k/2}$. For $m<3/4$ the fair integrand is at most $e^{-n/8}$, and the same uniform negative bound still applies. Integrating over the compact character group and using $F\le1$ proves (1).

## Exact sizes at the original prime

Suppose $n=\lceil\log_2p\rceil$, the multiplicative order of $x$ exceeds $\sqrt p$, and $v=E/n\to0$ for its geometric list. Write $L=\ln(1/v)$. Uniformly at **every integer**
$$
 \left\lceil\frac{E}{L+\ln L-7}\right\rceil\le j\le n/512
 \quad\text{one has}\quad \pi_j\ge(1-o(1))e^{-E}.                        \tag{3}
$$
Indeed $E\gg n(\ln\ln n/\ln n)^3$, so the lower endpoint $j_0$ grows faster than $\ln n$ and $E/j_0=L+\ln L-7+o(1)$. At $j_0$,
$$
 j_0\ln(n/(128j_0))-E=(7-\ln128+o(1))j_0.
$$
The function $j\ln(n/(128j))$ increases through $n/512$, so both errors in (1) are $o(e^{-E})$ throughout this range. In particular, if $j/E\to\lambda\in(0,\infty)$ and $D_j=\binom{n-j}{j}\pi_j$, then
$$
 D_j^{1/j}\ge(1-o(1))\frac{e^{1-1/\lambda}}{\lambda}\frac nE.
$$
This applies at the prescribed $j$ itself, including $j=\lceil E\rceil$. At every eligible prime, equality may also be required at one marked nontorsion algebraic unit: apply (1) to the lifted native list with fair exponent $E'\in[E,E+o(j_0)]$. The same cutoff with the original $E$ then gives $(1-o(1))e^{-E'}$ for the native disjoint probability, so the displayed bound on $D_j^{1/j}$ is preserved at $j\asymp E$. [Original prime and native lifting estimates](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md#keeping-a-marked-nontorsion-factor-at-every-prime) · [Disjoint partner counts and the uniform growth question](how-many-disjoint-subsets-of-the-same-size-can-have-the-same-sum.md)

## Positive densities below one quarter

For every $0<\kappa<1/4$ and $\eta>0$, all lists with $E=o(n)$ satisfy
$$
 \pi_j\ge(1-o_{\kappa,\eta}(1))U
 \quad\text{uniformly for}\quad
 \kappa\le 2j/n\le1/2-\eta .                                              \tag{4}
$$
Together with (3), this compares every prescribed size from its lower cutoff through $(1/4-\epsilon)n$ at the original slow prime, for any fixed $\epsilon>0$. The same comparison holds relative to the native collision probability in the specified range.

Put $k=2j$, $c=k/n$, $u=c+\Delta$, and $a=1-2u$, with $0<\Delta\le\eta/2$. Let $K(d)$ be $e_k/\binom nk$ on a vertex of $\{-1,1\}^n$ with $d$ minus signs. We first prove the pointwise inequality
$$
 K(d)\ge a^d+a^{n-d}-C(n+1)e^{-\kappa\eta\Delta n}.                       \tag{5}
$$
Since $k$ is even, $K(d)=K(n-d)$. By choosing a uniform $d$-subset from a population with $k$ minus signs, its mean product is also $K(d)$: the intersection has the same hypergeometric distribution as in the definition. Summing over extensions of a $d$-subset by one coordinate gives
$$
 (n-d)K(d+1)=(n-2k)K(d)-dK(d-1),\qquad K(0)=1,\quad K(1)=1-2c .
$$
In fact multiplying the total population sum by the product of the chosen signs and removing the $d$ already chosen terms gives this recurrence. For $d\le\eta\Delta n$ we have $(d/n)(1/a-a)\le2\Delta$, since $a\ge\eta$. Starting with $K(1)\ge a$, induction gives $K(d+1)\ge aK(d)>0$ throughout this range.

In the middle use $q=k/(n-k)$. The numerator of $K(d)$ is the $z^k$ coefficient of $(1-z)^d(1+z)^{n-d}$. On $|z|=q$, pairing $\min(d,n-d)$ opposite factors bounds its modulus by $(1+q)^n[(1+q^2)/(1+q)^2]^{\min(d,n-d)}$. The $k$th term of $(1+q)^n$ is a largest term, so $\binom nk q^k\ge(1+q)^n/(n+1)$. Cauchy's coefficient bound now gives
$$
 |K(d)|\le(n+1)[1-2c(1-c)]^{\min(d,n-d)}
 \le(n+1)e^{-\kappa\min(d,n-d)} .
$$
If both $d,n-d\ge\eta\Delta n$, the two powers of $a\le1-2\kappa$ in (5) are also exponentially small. Near an endpoint use the ratio bound for the nearer power and bound the farther power exponentially. This proves (5) with an absolute $C$.

For real $x_i\in[-1,1]$, independently draw signs with means $x_i$. Multilinearity makes their expected normalized $e_k$ equal to the normalized $e_k$ at $x$. With $b=1-u$, the expectation of $a^d$ is $\prod_i(b+u x_i)$, while $a^{n-d}$ gives $\prod_i(b-u x_i)$. Thus (5) and (2) bound the disjoint integrand below by
$$
 2B_j\int_0^{2\pi}H(t)\,\frac{dt}{2\pi}
 -C B_j(n+1)e^{-\kappa\eta\Delta n},
 \qquad H(t)=\prod_i[b+u\Re(e^{it}z_i)] .
$$
The factors of $H$ are positive. There is a fixed $t_\eta>0$ such that, for $|t|\le t_\eta$,
$$
 \sqrt{H(t)H(-t)}\ge F(b+u\cos t)^n .
$$
For a single site put $x=\Re z_i$, $v=\cos t$. The difference between the squares of the proposed one-site bounds is
$$
 b^2-u^2(1-v^2)+2bu xv+u^2 x^2
 -\tfrac14(1+x)^2(b+uv)^2 .
$$
It vanishes at $x=1$. After division by $1-x$ it is affine in $x$, taking the values $(b-uv)^2/2$ at $-1$ and $b^2-u^2(1+\sin^2 t)$ at $1$. Both are nonnegative if $\sin^2 t\le(b/u)^2-1$. Since $u\le1/2-\eta/2$, this holds on a fixed interval around zero. Multiplication over the sites proves the comparison.

The arithmetic–geometric mean inequality and the local integral therefore give a lower contribution $(1-o_{\kappa,\eta}(1))\sqrt{c/u}\,F$ in the disjoint integrand. Indeed the integral of $(b+u\cos t)^n$ over $[-t_\eta,t_\eta]$ with measure $dt/(2\pi)$ is $(1+o(1))/\sqrt{2\pi n u}$ uniformly for $\kappa\le u\le1/2-\eta/2$. This follows by scaling $t$ by $1/\sqrt{nu}$ and using $1-\cos t\gg_\eta t^2$ on a fixed small interval. Since $B_j\sim\sqrt{\pi j}$, the factor $2B_j$ gives the stated square root. Take $\Delta=\sqrt{(E+\ln(2n))/n}$, eventually below $\eta/2$. Then $\sqrt{c/u}=1-o(1)$ and $B_j(n+1)e^{-\kappa\eta\Delta n}=o(e^{-E})$. Haar integration proves (4).

The boundary $j/n=1/4$ already fails for slow lists. Take $n$ divisible by four, $s=\lfloor n^{2/3}\rfloor$ independent basis elements and $n-s$ zero sites. Then $U=2^{-s}$. A disjoint pair has equal sums exactly when its $2j$ sites avoid all $s$ basis elements. At $j=n/4$,
$$
 \frac{\pi_j}{U}
 =2^s\frac{(n/2)_s}{(n)_s}
 =\prod_{i=0}^{s-1}\left(1-\frac{i}{n-i}\right)
 \le e^{-s(s-1)/(2n)}\longrightarrow0 .
$$
Here $(a)_s$ denotes a falling factorial. The disjoint probability decreases with $j$, so every fixed density above $1/4$ fails as well. This is an obstruction for unrestricted abelian lists; its sites can also be realized in one large prime cyclic group by taking distinct powers of $3$ and zeros with no wraparound. It makes no claim of such an obstruction for consecutive powers of a high-order multiplier.
