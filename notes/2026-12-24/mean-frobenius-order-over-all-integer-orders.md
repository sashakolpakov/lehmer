# Mean Frobenius order over all integer orders

## The bounds

Let $\alpha$ be any nontorsion algebraic unit, $P$ its minimal
polynomial of degree $d$ and $H=\ln M(P)$. For a sufficiently large
absolute $C$ take

~~~math
                   N\ge16,\qquad N\ge C d\ln N\,(1+H^{-1}).           \tag{1}
~~~

Use **every** integer $`N/2<m\le N`$. For primes $p\nmid m$ put

~~~math
 R_m=|\mathop{\mathrm{Res}}(P,\Phi_m)|,\quad
 w_{m,p}=v_p(R_m)\ln p,\quad f_{m,p}=\mathop{\mathrm{ord}}_m(p),
       \quad W=\sum_{m,p} w_{m,p}.
~~~

Thus $`f_{m,p}`$ is the length of the Frobenius orbit of a primitive
$m$-th root in characteristic $p$. Use weights $`w_{m,p}/W`$ for
expectation and probability.

**Theorem.** We have

~~~math
              \boxed{\displaystyle W\asymp N^2 H,\qquad
                             \mathbb E_w f_{m,p}\ll\sqrt d.}          \tag{2}
~~~

In particular the square root here depends only on the degree. At
the [retained dyadic minima](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands)
under failure of uniform growth, $N=n=2^j$ satisfies (1) because
$dj=o(nH)$ by (4) there. For any $A>0$ the fraction of the log mass
on orbits of length greater than $A\sqrt d$ is $O(1/A)$.

There is a quantitative estimate for the total weight at each order.
With $G=NH/(d(1+H)\ln N)$,

~~~math
     \sum_{N/2\lt m\le N}
       \left|\sum_{p\nmid m} w_{m,p}-\varphi(m)H\right|
                \ll N^2H\,\frac{\ln(2G)}{G}.                       \tag{2a}
~~~

In particular when $G\to\infty$, as at the retained dyadic minima,
$W\sim 9N^2H/(4\pi^2)$ and the individual weights are asymptotic
to $\varphi(m)H$ outside $o(N)$ orders.

Suppose **in addition** that $P$ is reciprocal and no quotient of
distinct roots is a root of unity. Then

~~~math
    \boxed{\displaystyle
        \Pr_w(p\not\equiv\pm1\bmod m)
              \ll \frac{d}{\sqrt N}+\frac{d\ln(2d)}{NH}.}            \tag{3}
~~~

For example if $N/d^2\to\infty$ and $NH/(d\ln N)\to\infty$, the
log mass on these primes is negligible. Over composite orders the
event in (3) includes involutions other than $-1$.

## The total log mass before removing ramified primes

For $1\le t\le N$ put
$`\Delta_t=|\mathop{\mathrm{Res}}(P,T^t-1)|`$. We first show

~~~math
       \sum_{t\le N}\ln\Delta_t
           \ge H\sum_{t\le N}t-O\big(Nd(H+\ln N)\big).               \tag{4}
~~~

For every conjugate of $\alpha$ replace it by its inverse if its
modulus exceeds one, retaining repetitions in the list
$`\beta_1,\ldots,\beta_d`$. Thus

~~~math
            \ln\Delta_t=tH+\sum_i\ln|1-\beta_i^t|.
~~~

For one $`\beta=\beta_i`$ consider the indices with
$`|1-\beta^t|<N^{-5}`$. If there is any such index, $\beta$ lies within
$O(N^{-5})$ of a $t$-th root of unity. Indeed take the branch of log
near one for $\beta^t$ and remove $\exp(\log(\beta^t)/t)$ from
$\beta$. Distinct roots of unity of orders up to $N$ are separated
by $\gg N^{-2}$ by the spacing of rational angles. So for this
$\beta$ the same root of unity works at every such index. Write $r$
for its exact order. Then $r\mid t$ throughout this exceptional set
and $`|1-\beta^r|\ll N^{-4}`$.

For $1\le l\le N/r$ the geometric sum in $\beta^r$ of length $l$
has modulus at least $l/2$ for large $N$, since each term differs
from one by $O(N^{-3})$. Thus $`|1-\beta^{rl}|\ge |1-\beta^r|/2`$.
For a fixed occurring $r$ the total negative log cost on these
exceptional indices over all $`\beta_i`$ assigned to $r$ is at most

~~~math
    \frac Nr\sum_{i=1}^d \ln\frac{2}{|1-\beta_i^r|}
         =\frac Nr\big(d\ln 2+rH-\ln\Delta_r\big)
         \le\frac Nr(d\ln 2+rH).
~~~

Every summand is nonnegative and $`\Delta_r`$ is a nonzero integer.
At most $d$ different $r$ occur, and their reciprocal sum is
$O(\ln N)$. All other indices cost at most $5\ln N$ per conjugate.
This proves (4).

Now $`\Delta_t=\prod_{m\mid t}R_m`$, where $`R_m`$ is defined by the
same resultant at all positive indices. In particular
$`0\le\ln R_m\le mH+d\ln2`$. Put $`g(t)=\ln\Delta_t-tH`$. For every
$M\ge1$ the proof of (4) with $M$ in place of $N$ gives

~~~math
          \sum_{t\le M}|g(t)|\ll Md\big(\ln(2M)+H\big).
~~~

Indeed the positive part is bounded by $d\ln2$ pointwise, and bounded
$M$ are covered by $`|g(t)|\le tH+d\ln2`$. Möbius inversion gives
$`\ln R_m-\varphi(m)H=\sum_{l\mid m}\mu(l)g(m/l)`$. Split the sum
at $G$, which lies in $[1,N]$ by (1). The resulting total error is

~~~math
 \begin{aligned}
  \sum_{m\le N}|\ln R_m-\varphi(m)H|
     &\le \sum_{l\le G}\sum_{t\le N/l}|g(t)|
                   +\sum_{G\lt l\le N}\sum_{t\le N/l}(tH+d\ln2)
     \\ &\ll Nd(\ln N+H)\ln(2G)+N^2H/G+Nd\ln N
     \\ &\ll N^2 H\,\ln(2G)/G .
 \end{aligned}
~~~

## Removing the primes dividing the order

We show

~~~math
       \sum_{N/2\lt m\le N}\sum_{p\mid m} v_p(R_m)\ln p
                            \ll Nd\ln N\,(1+H).                     \tag{5}
~~~

For fixed $p$ use the $d$ embeddings of $\mathbb Q(\alpha)$ into
$`\overline{\mathbb Q}_p`$, with valuation $v(p)=1$. Write $m=p^a r$,
$a\ge1$ and $p\nmid r$. A conjugate $z$ is a local unit. It contributes
positive valuation to $`R_m`$ only if its reduction has exact order $r$,
by $`\Phi_{p^a r}\equiv\Phi_r^{p^{a-1}(p-1)}\bmod p`$.
For that $r$,

~~~math
   v(\Phi_{p^a r}(z))
       = v(z^{p^a r}-1)-v(z^{p^{a-1}r}-1).
~~~

Indeed in the quotient of the two binomials the other factors
$`\Phi_{p^a r'}`$ with $r'$ a proper divisor of $r$ are local units.
Put $b=v(z^{p^{a-1}r}-1)>0$. The binomial expansion of
$(1+u)^p-1$ with $v(u)=b$ has unique lowest order term of valuation
$\min(pb,1+b)$ unless $b=1/(p-1)$. Hence the contribution is at
most one except in this equality case.

For each embedding at fixed $p$ there is only one possible $r$ and
at most one $a$ in our half-open interval of orders. The contributions
outside the equality case therefore sum to at most
$`d\sum_{p\le N}\ln p\le dN\ln N`$. In the equality case the local field
generated by $z$ has ramification index divisible by $p-1$, because
its value group contains $1/(p-1)$. Thus $p\le d+1$. For this $p$,
each exceptional order uses a local factor of degree at least $p-1$.
In detail, factor $P$ over $`\mathbb Q_p`$. All roots of any one
irreducible factor have the same reduced order $r$ by invariance
of the valuation under local conjugacy, so the factor can serve
only one $m$ here. The number of exceptional pairs $(m,p)$ is at most

~~~math
                     \sum_{p\le d+1}d/(p-1)\ll d\ln(2d).
~~~

Each pair costs at most $`\ln R_m\le NH+d\ln2`$. This proves (5) since
$d\le N$. Its right side is $N^2H/G$, so the preceding total error
estimate proves (2a). Summing
$`\varphi(m)=\sum_{l\mid m}\mu(l)m/l`$ and using
$`\sum_{l\ge1}\mu(l)/l^2=6/\pi^2`$ gives

~~~math
        \sum_{N/2\lt m\le N}\varphi(m)
                      =\frac{9N^2}{4\pi^2}+O(N\ln N).
~~~

This proves the asserted asymptotic for $W$ as $G\to\infty$ and its
two-sided bound in (2) for $C$ sufficiently large.

## Averaging over the densities of units

Put $`\rho_m=m/\varphi(m)`$. We use

~~~math
       \rho_m\ll \ln(2m),\qquad \sum_{m\le N}\rho_m^3\ll N.          \tag{6}
~~~

For the first, write $`\rho_m`$ as the product over primes $p\mid m$
of $(1+1/p)/(1-1/p^2)$. The numerator product is bounded by the
harmonic sum through $m$. For the second, expand the product with
factors $1+((1-1/p)^{-3}-1)$ over $p\mid m$ and sum by divisors.
The bound divided by $N$ is at most the convergent product with
factors $1+((1-1/p)^{-3}-1)/p$ over all primes.

This also handles small values of $\varphi(m)/m$ in (2a). Put
$\eta=(\ln(2G)/G)^{1/3}$. When $G\to\infty$, at most $O(N\eta^3)$
orders have $`\rho_m>1/\eta`$ by (6). For the others
$\varphi(m)\ge N\eta/2$, so a relative error above $\eta$ costs
at least $N H\eta^2/2$ in (2a). This happens at most $O(N\eta)$
times, proving the individual asymptotic outside $o(N)$ orders.

Group the orders by $`L\le\rho_m<2L`$ for dyadic $L\ge1$ and put

~~~math
                       T=\left\lceil\frac{N}{\sqrt d L^2}\right\rceil .
~~~

Among $1,\ldots,T$ the count $A$ of integers prime to $m$ is
$`T/\rho_m+O(\tau(m))`$ by inclusion-exclusion, where $\tau$ counts
divisors. Uniformly $`A\ge T/(2\rho_m)`$ for large $N$. In fact
$`T/\rho_m\gg\sqrt N/\ln^3 N`$ by (6) and $d\le N$, whereas
$\tau(m)\ll m^{1/4}$ by multiplying $a+1\le p^{a/4}$ for
$p\ge16$ and using a constant for each smaller prime.

For $p\nmid m$, group these $A$ integers by cosets of
$\langle p\rangle$ in $(\mathbb Z/m\mathbb Z)^\times$. There are
$`\varphi(m)/f_{m,p}`$ cosets. Cauchy–Schwarz bounds the number of
pairs $`1\le a<b\le T`$ in a common coset below by

~~~math
  \tfrac12 A^2\big(f_{m,p}/\varphi(m)-1/A\big)_+
      \ge \frac{T^2}{16NL}\big(f_{m,p}-2N/T\big)_+ .
~~~

The [single norm bound (4)](frobenius-orbits-after-summing-over-the-prime-orders.md#charging-all-orders-to-one-norm)
applies to each pair simultaneously over all these orders. Hence

~~~math
 \sum_{L\le\rho_m<2L}\sum_{p\nmid m}w_{m,p}(f_{m,p}-2N/T)_+
                \ll N L d\big(\ln(2d)+TH\big).
~~~

The total weight of this group is $O(N^2H/L^3)$ by (6),
$`\ln R_m\le NH+d\ln2`$ and (1). Restoring $2N/T$ and substituting
for $T$ bounds the weighted sum of $`f_{m,p}`$ in the group by

~~~math
        O\left(\frac{N^2H\sqrt d}{L}
                     +N L d\big(\ln(2d)+H\big)\right).
~~~

Summing over dyadic $L\ll\ln N$ and dividing by $W$ gives

~~~math
        \mathbb E_w f_{m,p}\ll
            \sqrt d+\frac{d\ln N}{NH}\big(\ln(2d)+H\big)
            \ll\sqrt d
~~~

by (1). This proves (2).

## A short pair with equal absolute values

For (3) impose the two additional assumptions. Set
$T=\lceil\sqrt N\rceil$. For $p\not\equiv\pm1\bmod m$, two of the
$T+1$ residues $0,p,\ldots,Tp$ on the circle of length $m$ lie
within $m/(T+1)$ of each other. Since $`T<m`$ and $p\nmid m$ they are
distinct. Thus $ap\equiv\varepsilon b\bmod m$ for
$1\le a,b\le T$ and $`\varepsilon\in\{1,-1\}`$. For unequal $a,b$
the total weight over all such pairs is at most

~~~math
                  O\big(dT^2(\ln(2d)+TH)\big)                        \tag{7}
~~~

by the same single norm bound. For composite $m$ the possibility
$a=b$ requires a different norm.

Fix $a,\varepsilon$ with $ap\equiv\varepsilon a\bmod m$ and put

~~~math
                 y=\prod_{\xi^a=1,\ \xi\ne1}
                                      P(\xi\alpha^\varepsilon).
~~~

This is in $\mathbb Z[\alpha]$ by integrality and Galois invariance
of the polynomial product and the unit property. It is nonzero by
reciprocity and the hypothesis on root quotients. For the $p$-primary
quotient at order $m$ use the same local factors of
$`\mathbb Z_p[U]/(\Phi_m)`$ as in (4) of the cited proof.
In each factor $U$ has exact order $m$ even after reduction. Thus
$U^{p-\varepsilon}$ is a nonidentity $a$-th root of unity.
In the product polynomial evaluated at $U^\varepsilon$ one factor
is $P(U^p)$, which vanishes modulo $(P(U))$ by Frobenius.
The divisibility holds in the local integer ring itself. Indeed
one can extend to include all $a$-th roots of unity, where the
remaining factors are integral, and compare valuations upon descent.
The same Chinese remainder argument charges the full weight for this
$a,\varepsilon$ to $`\ln|\mathop{\mathrm{Norm}} y|`$.

Let $`P_a`$ have as roots the $a$-th powers of the $d$ conjugates,
distinct by assumption. The inverse conjugates permute the list.
Multiplying the geometric differences over ordered pairs of conjugates
and the $a-1$ nonidentity rotations on the diagonal gives

~~~math
       |\mathop{\mathrm{Norm}} y|
            =a^d\frac{|\mathop{\mathrm{disc}}P_a|}
                        {|\mathop{\mathrm{disc}}P|}.
~~~

Indeed for distinct conjugates $z,w$ the factor is
$`|(z^a-w^a)/(z-w)|`$, and for $z=w$ it is $`a|z|^{a-1}`$.
Hadamard on the powered Vandermonde bounds the resulting log norm by
$d\ln(ad)+2(d-1)aH$. Summing over the two signs and $a\le T$ fits
within (7). Dividing by the total weight proves (3).

A distribution supported on $p\equiv1\bmod m$ remains consistent
with these upper bounds. They do not by themselves force a lower
bound independent of the degree on $H$.
