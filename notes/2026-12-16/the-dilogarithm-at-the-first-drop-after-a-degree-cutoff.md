# The dilogarithm at the first drop after a degree cutoff

Keep the degree-ten benchmark in the score minimum and allow all challengers of degree at least $D$. At the scale $m\asymp D^{1/6}$ the logarithmic difference of its parity product from the level-31 eta quotient has an explicit limit. The limit uses the true infimum of Mahler measure and holds whether or not the infimum is attained.

Let $P$ range over the monic minimal polynomials of nontorsion algebraic units. Write $H(P)=\ln M(P)$, $h=\inf_P H(P)$ and $H_0=H(P_0)$ for the degree-ten Lehmer polynomial $P_0$. Put $s_n(P)=2^{\deg P}\|P^{[n]}\|_1$, where the roots of $P^{[n]}$ are the $n$th powers of the roots of $P$, with multiplicity. The norm is the sum of absolute coefficients. For $D\ge1$ define the tail minimum $G_{D,n}$. For $D\ge21$ also form the parity and its Euler product, as follows.
~~~math
 G_{D,n}=\min_{\deg P\ge D}s_n(P),\qquad
 c_{D,m}=\left(\frac{\min(s_{64m^6}(P_0),G_{D,64m^6})}{1024}\right)\bmod 2,
 \qquad U_D(q)=q^{-5}\prod_{m\ge1}(1-q^m)^{4c_{D,m}} .
~~~
The bits are zero or one. Write $U_0(q)=q^{-5}\prod_{31\nmid m}(1-q^m)^4=(\eta(\tau)/\eta(31\tau))^4$ at $q=e^{2\pi i\tau}$. For fixed $u>0$, with $L=D^{1/6}$,
~~~math
 \lim_{D\to\infty}\frac{1}{L}\ln\frac{U_D(e^{-u/L})}{U_0(e^{-u/L})}
  =\frac{120}{31u}\operatorname{Li}_2(e^{-uc}),\qquad
 c=\left(\frac{\ln2}{64(H_0-h)}\right)^{1/6}.                         \tag{1}
~~~
Use $c=+\infty$ if $h=H_0$ and $\operatorname{Li}_2(v)=\sum_{j\ge1}v^j/j^2$. If $h<H_0$, both the first missing positive nonmultiple of 31 and the last retained one, divided by $L$, tend to $c$. Thus even individual exceptional indices cannot survive outside a relative $o(1)$ transition interval. If $h=H_0$, $U_D=U_0$ for every $D\ge21$.

## A uniform estimate for the scores in the degree tail

The tail scores actually satisfy a stronger uniform estimate, with the degree penalty removed exactly:
~~~math
 \lim_{n\to\infty}\ \sup_{D\ge1}
 \left(\frac{\ln G_{D,n}-D\ln2}{n}-h\right)=0 .                      \tag{2}
~~~
The expression is nonnegative since $M(P^{[n]})=M(P)^n\le\|P^{[n]}\|_1$. For the upper bound fix any one $P$ of degree $d$, let $H=H(P)$, and take a root $\alpha$. In $K=\mathbb Q(\alpha)$ there is a homomorphism $b:\mathcal O_K^\times\to\mathbb Z$ with $g=|b(\alpha)|>0$, since the units modulo torsion form a free abelian group. If $k$ is coprime to $g$, choose $\beta^k=\alpha$ and let $f=[K(\beta):K]$. The element $\beta$ is a unit and $k b(N_{K(\beta)/K}\beta)=f b(\alpha)$. Thus $k\mid f$, and $f\le k$ forces equality. Since $K\subseteq\mathbb Q(\beta)$ this proves irreducibility of $P(T^k)$. Its measure is $M(P)$. [Dirichlet’s unit theorem](https://wstein.org/books/ant/ant/Ch8.html)

Choose the first integer $k\ge D/d$ coprime to $gn$. Uniformly in $D$ it satisfies $dk\le D+n^{o(1)}$ as $n\to\infty$ with $P$ fixed. Indeed if $N=gn$ has $a$ distinct prime divisors, inclusion-exclusion counts the integers coprime to $N$ in any interval of $J$ consecutive integers as $J\varphi(N)/N+O(2^a)$, with absolute error at most $2^a$. The $j$th distinct prime is at least $j+1$, so $\varphi(N)/N\ge1/(a+1)$ and $N\ge(a+1)!$. Taking $J=(a+1)(2^a+1)$ suffices and gives $J=N^{o(1)}$. Bounded $a$ also satisfies the estimate.

As $k$ is coprime to $n$, powering permutes the $k$th roots of unity in each powered fiber, and
~~~math
                 (P(T^k))^{[n]}=P^{[n]}(T^k).
~~~
Thus the lifted polynomial keeps the coefficient norm of the fixed source. The bound $\|P^{[n]}\|_1\le2^d e^{nH}$ follows by multiplying the coefficient majorants of its linear factors. Uniformly over every $D$ we obtain
~~~math
      0\le\ln G_{D,n}-D\ln2-nh\le n(H-h)+n^{o_P(1)}.                 \tag{4}
~~~
The final term denotes a positive bound depending on $P$ and growing more slowly than every positive power of $n$. Taking $H$ arbitrarily close to $h$ proves (2). If $h$ is attained, the entire additive error after $D\ln2+nh$ is bounded by $n^{o(1)}$. These degree minima include irreducible polynomials with torsion quotients between distinct roots. The root extensions in the proof use this freedom.

## From the cutoff to the Euler product

The benchmark satisfies $nH_0+10\ln2\le\ln s_n(P_0)\le nH_0+20\ln2$. At $n=64m^6$ its score divided by 1024 is odd exactly when $31\nmid m$, because its two reciprocal irreducible quintics modulo two have roots of order 31. Every degree-$D$-or-higher challenger has score divisible by $2^{21}$. Thus at an eligible $m$ the bit is one exactly when the benchmark attains the comparison minimum. [Benchmark parity from the two quintics](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

If $h=H_0$, the score lower bound with $D\ge21$ strictly exceeds the benchmark upper bound for every $n$. Suppose $h<H_0$ and write $\kappa=\ln2/(H_0-h)$. For fixed $0<\epsilon<\kappa$, every width $n\le(\kappa-\epsilon)D$ favors the benchmark for large $D$. Indeed $D\ln2-n(H_0-h)\ge\epsilon D(H_0-h)$. Every width $n\ge(\kappa+\epsilon)D$ gives a strict win to a challenger. On this range $[n(H_0-h)-D\ln2]/(D+n)$ is bounded below by a positive constant, while (2) bounds the error by $o(D+n)$ uniformly. Substitution of $n=64m^6$ gives the asserted locations of the first and last indices. The gaps between consecutive eligible indices are at most two.

If $h<H_0$ is attained, the retained set has an additional exact property. For every sufficiently large $D$ it consists of a full initial segment of the positive nonmultiples of 31. In fact (4) and the two benchmark bounds decide every bit away from $|n-\kappa D|\le D^{o(1)}$, using the coarse localization first to restrict to $n\asymp D$. At $n=64m^6$ this uncertain interval has length $D^{-5/6+o(1)}$ in $m$, by the mean value theorem. It can contain at most one integer. Either choice for that bit gives an initial segment. Thus in this case the product is exactly the truncated level-31 Euler product even before taking its limit.

For real $q=e^{-u/L}$ the log ratio is $-4\sum_{m\ \mathrm{missing}}\log(1-e^{-um/L})$, summing only over eligible indices. For $c<\infty$ the missing set differs from the eligible tail $m\ge cL$ in $o(L)$ places, all in $m/L\to c>0$. Their total normalized contribution tends to zero. The Riemann sum on the 30 eligible classes modulo 31 tends to
~~~math
    -4\frac{30}{31}\int_c^\infty \log(1-e^{-ux})\,dx
           =\frac{120}{31u}\operatorname{Li}_2(e^{-uc}).
~~~
The exponential tail justifies the improper limit. Convergence is uniform on every compact subinterval of $u>0$. When the lower infimum is attained, the error before dividing the logarithm by $L$ is $O_u(1)$. Indeed the cutoff differs by at most a bounded number of indices from the sharp tail at $cL$, and the integrand has bounded variation on $[c,\infty)$.

For a primitive $k$th root $\xi$ use the analytic logarithm of the ratio with value zero at the origin and put $k'=k/\gcd(k,31)$. At $q=\xi e^{-u/L}$ the limit becomes
~~~math
 \frac4u\left(\frac{\operatorname{Li}_2(e^{-kuc})}{k^2}
      -\frac{\operatorname{Li}_2(e^{-k'uc})}{31(k')^2}\right).         \tag{3}
~~~
Indeed the mean of $\log(1-\xi^m v)$ over a full period is $k^{-1}\log(1-v^k)$ by the convergent power series. Subtract the contribution with $31\mid m$, where the period is $k'$, and integrate the two tails. The same argument gives zero when $c=+\infty$.

At $u=1$ the real limit (1) is zero exactly when the benchmark is optimal. It is strictly below $\tfrac{120}{31}\operatorname{Li}_2(\exp[-(\ln2/(64H_0))^{1/6}])$ exactly when $h>0$. The asymptotic proves the existence and form of the limit from the actual arithmetic minima. An independent strict upper bound at that threshold remains open.
