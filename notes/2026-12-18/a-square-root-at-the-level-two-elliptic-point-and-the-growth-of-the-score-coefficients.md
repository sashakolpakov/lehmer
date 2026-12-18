# A square root at the level-two elliptic point and the growth of the score coefficients

For a monic minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[m]}$ raise each root to its $`m`$th power, retaining multiplicities. Write

~~~math
       G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1, \qquad
       h=\inf_P\ln M(P).
~~~

At a fixed threshold $0<s\le\ln2$, retain the odd positive integers $m$ for which $G_m\ge e^{sm}$ in $S_s$. Define the following integer series with constant term one, taking the square root with that constant term.

~~~math
       A_s(q)=\prod_{m\in S_s}(1-q^m)^{24}, \qquad
       L_s(q)=\sqrt{A_s(q)+64q}=\sum_{k\ge0}a_k(s)q^k .
~~~

**Theorem.** If $h\ge s$, then $L_s$ is holomorphic throughout $|q|<1$, and $\limsup_{k\to\infty}|a_k(s)|^{1/k}\le1$. If $h<s$, there exists a unique $0<r_-<e^{-\pi}$ satisfying

~~~math
                 \prod_{m\in S_s}(1+r_-^m)^{24}=64r_- .
~~~

In this case the Taylor series has radius exactly $r_-$. Its coefficients satisfy, with $C_s(r)=A_s(-r)-64r$,

~~~math
 a_k(s)=(-1)^{k+1}\frac{\sqrt{-r_- C_s'(r_-)}}{2\sqrt\pi}\,
          r_-^{-k}k^{-3/2}\bigl(1+O_s(k^{-1})\bigr).
 \tag{1}
~~~

In particular the exponential rate on the second branch has a limit **strictly greater** than $e^\pi$. Thus even the sparse estimate

~~~math
           \liminf_{k\to\infty}|a_k(s)|^{1/k}\le e^\pi
           \tag{2}
~~~

would give $h\ge s$. Infinitely many coefficients of zero or the opposite sign to (1) also suffice. At $s=\ln M(P_0)$, where $P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, (2) would give sharp optimality of the degree-ten benchmark. At any smaller positive $s$ it gives a positive uniform gap. The proof supplies the growth dichotomy. Establishing (2) for the actual minima at one positive $s$ remains open.

The same level-two identity gives a test using only positive counts. With $24k$ distinguishable copies of every retained size, let $Z_k$ count selections of total size $k$. Its exponential growth rate is at most $64$, and it reaches $64$ exactly when $h\ge s$. The proof gives a uniform lower estimate and determines the loss caused by the first omitted size. [Positive count and bounds](#a-positive-count-with-sharp-exponential-benchmark-64)

## The square root for the full odd product

The inequalities $`M(P)^m\le\|P^{[m]}\|_1\le 2^{\deg P} M(P)^m`$ follow from Jensen's formula and expansion into linear factors. Thus $h\ge s$ retains all odd indices. If $h<s$, one fixed polynomial with $\ln M(P)<s$ excludes all sufficiently large odd indices. In either case $1$ survives, since $P$ is monic with unit constant term. [Ordinary odd score selector](../2026-12-17/the-first-missing-odd-score-from-the-value-at-one-cm-point.md)

Let $A$ denote the product over all positive odd indices, $q=e^{2\pi i\tau}$ and $U=A/q$. Write $\theta_j=\theta_j(0,e^{\pi i\tau})$ and $\lambda=\theta_2^4/\theta_3^4$. The Jacobi products, together with $\prod_{n\ge1}(1+q^n)^{-1}=\prod_{m\ {\rm odd}}(1-q^m)$, give

~~~math
       U=256\frac{\theta_3^4\theta_4^4}{\theta_2^8}
         =256\frac{1-\lambda}{\lambda^2},
       \qquad 1+\frac{64}{U}
         =\frac{(2-\lambda)^2}{4(1-\lambda)} .
~~~

Here $1-\lambda=\theta_4^4/\theta_3^4$ by Jacobi's quartic identity. Hence the square root at the full selector is

~~~math
      \prod_{m\ {\rm odd}}(1-q^m)^{12}\,
           \frac{\theta_3^4+\theta_4^4}{2\theta_3^2\theta_4^2}.
~~~

The denominator is nonzero in the upper half-plane by the Jacobi products. Replacing $e^{\pi i\tau}$ with its negative interchanges $\theta_3$ and $\theta_4$, so the expression is a single-valued function of $q$. It extends to $q=0$ with value one. This proves the unit-disk assertion. [Jacobi products](https://dlmf.nist.gov/20.5.i) · [Jacobi quartic identity](https://dlmf.nist.gov/20.7.E1) · [Lambda in theta constants](https://dlmf.nist.gov/23.15.E6)

Equivalently, with $q^{1/2}=e^{\pi i\tau}$, the full series has the modular expression

~~~math
                  q^{-1/2}L_s(q)=16/\lambda(\tau)-8 .
~~~

Indeed $U+64=64(2-\lambda)^2/\lambda^2$, and the leading term at infinity fixes the sign. The right side is a modular function on $\Gamma(2)$.

Under $\tau\mapsto-1/\tau$ the value of $\lambda$ changes to $1-\lambda$, and under $\tau\mapsto\tau-1$ it changes to $\lambda/(\lambda-1)$. Thus $\lambda(i)=1/2$, $\lambda(i-1)=-1$ and $\lambda((1+i)/2)=2$. The last nome is $`q_*=-e^{-\pi}`$, where $U=-64$ and $`A(q_*)=64e^{-\pi}`$. [Lambda transformation law](https://dlmf.nist.gov/23.18.E1)

## Coefficient growth of the full product

On the full branch the coefficients satisfy the sharp estimate

~~~math
        \limsup_{k\to\infty}\frac{\ln(1+|a_k(s)|)}{\sqrt{k}}=\pi\sqrt2 .
~~~

Indeed, let $r=e^{-t}$. The Riemann sum on the odd indices gives $`t\ln A(-r)\to12\int_0^\infty\ln(1+e^{-x})\,dx=\pi^2`$. The integral follows by integrating the alternating logarithm series. On $|q|=r$, the triangle inequality gives $|L_s(q)|\le\sqrt{A(-r)+64r}$, while $|L_s(-r)|=\sqrt{A(-r)-64r}$. Thus $t\ln\max_{|q|=r}|L_s(q)|\to\pi^2/2$. Cauchy's estimate with $t=\pi/\sqrt{2k}$ gives the upper coefficient bound.

For the converse, a smaller limsup would give $|a_k(s)|\le C\exp(b\sqrt{k})$ for some $0<b<\pi\sqrt2$. Choose $0<\delta<1$ with $b^2/(4(1-\delta))<\pi^2/2$. Since $b\sqrt{k}-(1-\delta)tk\le b^2/(4(1-\delta)t)$, summing the remaining geometric factor $e^{-\delta tk}$ contradicts the lower bound at $-r$. In particular the Taylor radius on this branch is exactly one.

## A single nearest zero after any omission

Write $r_0=e^{-\pi}$. At $q=-r_0$ every odd factor in $A$ equals $(1+r_0^m)^{24}>1$. Any omission therefore gives $C_s(r_0)<0$. Since the failed selector is finite and contains $1$, the polynomial $A_s(-r)=\prod_{m\in S_s}(1+r^m)^{24}$ has nonnegative coefficients with a positive quadratic coefficient. Consequently $C_s$ is strictly convex on $[0,1]$, with $C_s(0)=1$ and $C_s(1)\ge2^{24}-64>0$. It has exactly two zeros in this interval, both simple, one on either side of $r_0$. Write them as $r_-<r_+$.

For every $r\in(r_-,r_+)$ and $|q|=r$ one has

~~~math
              |A_s(q)|\le A_s(-r)<64r .
~~~

By Rouché's theorem $F_s(q)=A_s(q)+64q$ has precisely one zero counted with multiplicity in $|q|<r$, namely $-r_-$. On this disk $F_s(q)/(1+q/r_-)$ is holomorphic and nowhere zero, so it has a holomorphic square root $H_s$, normalized at zero. On the real segment $[-r_-,0]$ this branch is positive and $H_s(-r_-)=\sqrt{-r_-C_s'(r_-)}$. The sole dominant singularity of $L_s=(1+q/r_-)^{1/2}H_s(q)$ is therefore the square-root branch point at $-r_-$. Expanding $H_s$ there and using $[z^k](1-z)^{1/2}=-(2\sqrt\pi)^{-1}k^{-3/2}(1+O(k^{-1}))$ gives (1). The next half-integer exponent contributes $O_s(r_-^{-k}k^{-5/2})$ since the remaining factor is analytic on a larger disk. [Flajolet and Odlyzko, singularity analysis](https://doi.org/10.1137/0403019)

Finally $a_k(s)$ is an integer determined by retained indices through $k$. Indeed $B_s=\prod_{m\in S_s}(1-q^m)^{12}$ and its inverse have integer coefficients, and $L_s=B_s\sqrt{1+64q/B_s^2}$. The formal solution $D=1+zD^2$ has integral coefficients by recursion and $\sqrt{1-4z}=1-2zD$. Substitution of $z=-16q/B_s^2$ proves the assertion. Thus (2) is an estimate on explicitly defined integers from the ordinary score minima.

## How far the double zero splits

Let $M$ be the first omitted odd index and put $r_0=e^{-\pi}$. Define

~~~math
 C(r)=A(-r)-64r,\qquad \kappa=\tfrac12 C''(r_0),\qquad
 J_M=\sum_{m\ {\rm odd},\ m\notin S_s} r_0^{m-M}.
~~~

The full square root is real on the real diameter of the disk, so $C(r)\ge0$ for $0\le r<1$ and $C'(r_0)=0$. The positive quadratic coefficient of $A(-r)$ gives $\kappa>0$. Its zero at $r_0$ is therefore exactly double. Uniformly over all selectors with first omission $M$, as $M$ tends to infinity,

~~~math
 r_\pm=r_0\ \pm\ K\sqrt{J_M}\,r_0^{M/2}+O(Mr_0^M),
 \qquad
 K=\sqrt{24 A(-r_0)/\kappa},\qquad
 1\le J_M\le(1-r_0^2)^{-1}.
 \tag{3}
~~~

Indeed, write $D(r)=A(-r)-A_s(-r)$. The quotient of the products gives $D(r)=A(-r)(1-\exp[-24\sum_{m\notin S_s,\ m\ {\rm odd}}\ln(1+r^m)])$. Expansion at $r_0$ yields $D(r_0)=24A(-r_0)J_M r_0^M+O(r_0^{2M})$. On $|r-r_0|\le B r_0^{M/2}$ for fixed $B$, geometric tails bound $D'(r)=O_B(Mr_0^M)$. Indeed $\sum_{m\ge M}m r^{m-1}=O(Mr^{M-1})$ there and $(r/r_0)^M$ stays bounded. Meanwhile $C(r_0+v)=\kappa v^2+O(|v|^3)$. Taking $B$ sufficiently large gives $C_s(r_0\pm B r_0^{M/2})>0$ and traps both zeros. Substituting either zero back into $C=D$ gives $\kappa v^2=D(r_0)+O(Mr_0^{3M/2})$. Taking square roots proves (3).

Consequently the coefficient growth rate $\gamma_s=\lim_k |a_k(s)|^{1/k}=1/r_-$ determines the first omitted width. For every sufficiently late first omission, $M$ is the nearest integer to

~~~math
        \frac{2}{\ln r_0}\ln\!\left(\frac{r_0-1/\gamma_s}{K}\right).
~~~

This expression equals $M+\ln J_M/\ln r_0+O(Mr_0^{M/2})$. The displacement from $J_M$ is at most $-\ln(1-r_0^2)/\pi<1/2$ in absolute value. Formula (3) also gives upper and lower bounds for $\gamma_s-e^\pi$ by positive absolute multiples of $e^{-\pi M/2}$.

## Unconditional accuracy at small positive thresholds

Put $\Gamma(s)=\limsup_k |a_k(s)|^{1/k}$. For every fixed $b>0$ the actual minima satisfy

~~~math
             (\Gamma(s)-e^\pi)_+=o(e^{-b/s})\qquad(s\downarrow0),
             \qquad u_+=\max(u,0).
 \tag{4}
~~~

First observe that $G_m\to\infty$. If $G_m\le B$ along an unbounded sequence of widths, every chosen winner there has bounded degree and $M(P)^m\le B$. Bounded degree and bounded measure bound each integral coefficient, so some polynomial recurs. Its measure would be one, contradicting Kronecker's theorem for a nontorsion unit. Also $G_m\ge4$ at every width, since the leading and constant coefficients each have magnitude one. On the omission branch $M>(\ln4)/s$, and $sM>\ln G_M\to\infty$ as $s\downarrow0$. Formula (3) now implies (4). On the full branch the left side is zero.

Thus arbitrarily accurate estimates as the threshold decreases follow from elementary finiteness. To prove a positive gap using (2), the coefficient bound must hold at one fixed positive threshold.

## A positive count with sharp exponential benchmark 64

Let $S$ be any set of positive odd integers containing $1$. For positive $k$, form the integer

~~~math
       P_S(z)=\prod_{m\in S}(1+z^m)^{24},\qquad
       Z_k(S)=[z^k]P_S(z)^k .
~~~

It counts choices of parts summing to $k$, with $24k$ distinguishable copies available at each allowed size and each copy usable once. Only sizes through $k$ can contribute. Write $S_0$ for all positive odd integers and $r_0=e^{-\pi}$. Then $Z_k(S)\le 64^k$ for every $S,k$. Moreover there is a unique $t_S\in[r_0,1/23]$ with

~~~math
     24\sum_{m\in S}\frac{m t_S^m}{1+t_S^m}=1 .
~~~

Put $K_S=P_S(t_S)/t_S$ and $\sigma_S^2=24\sum_{m\in S}m^2t_S^m/(1+t_S^m)^2$. One has

~~~math
         Z_k(S)=\frac{K_S^k}{\sqrt{2\pi k\sigma_S^2}}(1+o(1)),
         \qquad K_{S_0}=64,\qquad K_S<64\quad(S\ne S_0).
         \tag{5}
~~~

The error as $k\to\infty$ is uniform in $S$. In particular the following is a sufficient and necessary **positive lower bound** at any fixed threshold $s$:

~~~math
     Z_k(S_s)\ \ge\ 64^k\exp(-o(k))
        \quad\text{along an unbounded sequence of integers }k .
     \tag{6}
~~~

At the benchmark threshold (6) gives sharp optimality. At a smaller positive threshold it proves the corresponding uniform gap.

To prove (5), note that $P_{S_0}(r)-64r=L_{\rm full}(-r)^2\ge0$ for real $0<r<1$, with equality at $r_0$. Thus $P_{S_0}(r_0)=64r_0$ and $P_{S_0}'(r_0)=64$. Nonnegative coefficients give $Z_k(S)\le (P_S(r_0)/r_0)^k\le64^k$. The logarithmic derivative $r P_S'(r)/P_S(r)$ has the strictly increasing sum displayed above. At $r_0$ it is at most the full value one. At $1/23$ the size-one term alone equals one. This proves existence and uniqueness of $t_S$, as well as the minimality of $P_S(t_S)/t_S$ on $0<r<1$. For a proper subset, $P_S(r_0)<P_{S_0}(r_0)$ yields $K_S<64$.

At tilt $t=t_S$, independently mark each of the $24$ copies of size $m\in S$ with probability $t^m/(1+t^m)$. The marked total $V$ is finite almost surely. Its mean is one and its variance is $\sigma_S^2$. For $k$ independent blocks the probability of total $k$ equals $Z_k(S)/K_S^k$. Here $t$ belongs to a fixed compact subinterval of $(0,1)$, the third absolute centered moment is bounded uniformly by the convergent exponential moment for the full set at $1/23$, and the size-one terms bound the variance below. For the characteristic function $\phi$ of $V-1$, its size-one Bernoulli factors give $|\phi(\theta)|\le\exp(-c\sin^2(\theta/2))$ on $[-\pi,\pi]$ with an absolute $c>0$. This explicitly supplies span one. At zero $\log\phi(\theta)=-\sigma_S^2\theta^2/2+O(|\theta|^3)$ uniformly. Fourier inversion with $\theta=u/\sqrt k$, using this Gaussian majorant on the whole integration interval, gives $(2\pi k\sigma_S^2)^{-1/2}(1+o(1))$ uniformly. This proves (5).

For a proper subset let $M$ be the least missing odd index, and write

~~~math
       J_M=\sum_{m\in S_0\setminus S}r_0^{m-M},
       \qquad 1\le J_M\le (1-r_0^2)^{-1}.
~~~

As $M\to\infty$, uniformly in the later choices of parts,

~~~math
           \frac{K_S}{64}
              =1-24J_M r_0^M+O(M^2 r_0^{2M}).
           \tag{7}
~~~

Indeed $f_S(u)=\ln P_S(e^u)-u$ has second derivative $24\sum_{m\in S}m^2 e^{mu}/(1+e^{mu})^2$ bounded above and bounded away from zero on $[\ln r_0,\ln(1/23)]$, by the complete majorant and the size-one term. Its derivative at $\ln r_0$ is the negative omitted sum of $24 m r_0^m/(1+r_0^m)$, hence $O(Mr_0^M)$. Its minimizing point $\ln t_S$ differs from $\ln r_0$ by $O(Mr_0^M)$, and minimization changes the value there by $O(M^2r_0^{2M})$. Finally $`f_S(\ln r_0)=\ln64-24\sum_{m\notin S,\,m\ {\rm odd}}\ln(1+r_0^m)=\ln64-24J_Mr_0^M+O(r_0^{2M})`$. Exponentiation proves (7).

These formulas specify how long the positive counts remain close. If $k,M\to\infty$ with $k r_0^M$ bounded, then

~~~math
       \frac{Z_k(S)}{Z_k(S_0)}
             =\exp(-24kJ_M r_0^M)(1+o(1)).
~~~

Here $\sigma_S^2/\sigma_{S_0}^2\to1$, since $t_S\to r_0$, the omitted tail starts at $M$, and the variance sums have a common geometric majorant. The error in (7) multiplied by $k$ tends to zero. If $k r_0^M\to\infty$, (5) and $K_S/64\le (1+r_0^M)^{-24}$ give $Z_k(S)/Z_k(S_0)\to0$. In particular the relative count changes at $k$ of order $e^{\pi M}$. The upper bound $64^k$ holds without an arithmetic assumption on the missing parts. The matching lower estimate (6) is where information about the minimizing polynomials is needed.

There is an unconditional lower estimate at every fixed threshold. For a first missing odd size $M$, the interval for $t_S$ gives the explicit bounds

~~~math
   24\ln(1+r_0^M)\ \le\ \ln(64/K_S)
   \le\frac{24t_S^M}{1-t_S^2}\ \le\ 25\cdot 23^{-M}.
   \tag{8}
~~~

The left inequality follows by evaluating at $r_0$ and removing the factor of size $M$. For the right inequality use $P_{S_0}(t_S)/t_S\ge64$ and sum $\ln(1+t_S^m)\le t_S^m$ over the omitted odd sizes. For the actual scores, every eligible degree is at least two. A powered polynomial of coefficient norm two would be $T^d\pm1$, whose roots are all torsion. Hence $G_m\ge12$ and a first omission requires $M>(\ln12)/s$. On both branches, for every fixed $0<s\le\ln2$,

~~~math
    64\exp\!\left(-25\cdot23^{-(\ln 12)/s}\right)
          \ \le\ \lim_{k\to\infty} Z_k(S_s)^{1/k}\ \le\ 64 .
~~~

At the sharp threshold $s=\ln M(P_0)$, a winner at an omitted width must have measure below the benchmark since $2^{\deg P}M(P)^m\le G_m$. The known degree census then gives $\deg P\ge56$, so one can replace $\ln 12$ by $56\ln2+\ln3$ at this threshold. The lower estimate still falls strictly short of the base needed in (6). [Degree comparison used in the first-drop theorem](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)
