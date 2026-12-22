# Early angular energy of the powered polynomials

## The estimate at the next term

Let $P$ be the minimal polynomial of a nontorsion algebraic unit with conjugates $`z_1,\ldots,z_d`$, and suppose no quotient of distinct conjugates is torsion. This holds at [strict degree records](../2026-12-19/coefficient-relations-beyond-one-expanding-pair.md#why-these-cases-suffice-at-strict-degree-records) and at the [compact annulus minimum](the-squared-gaps-of-the-radial-tree.md#two-restrictions-on-the-conjugates). Let $H=\ln M(P)\to0$. Use the parameters

~~~math
 \begin{aligned}
  Z&=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad Y=Z^2L,
  \\ D&=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|,\qquad
  D_0=Z\left[L+\tfrac12\ln L+\tfrac12\ln(4/3)-25/36\right],
       \qquad \Delta=(D-D_0)_+/Z.
 \end{aligned}
~~~

The [moving prime weights](the-cost-of-close-pairs-in-the-degree-bound.md#the-cost-at-the-next-term) give $`D\ge D_0-o(Z)`$. Here we derive consequences of a small excess. Fold each root to $`w_i=z_i/\max(1,|z_i|)^2`$ and put

~~~math
 s_n=\sum_i w_i^n,\qquad e_n=\frac{|s_n|^2}{dn},\qquad
 E_q(T)=\frac1d\sum_{1\le k\le T}\frac{|s_{qk}|^2}{k}
          =q\sum_{\substack{n\le qT\\q\mid n}}e_n .
~~~

Thus $`E_q`$ is the angular energy of the minimal polynomial $`P_q`$ of $`z_1^q`$. Use $`\mathcal P=\{p\text{ prime}:Y/3\le p\le Y/2\}`$ and $`N=|\mathcal P|\asymp Z^2`$.

**Theorem.** For $\Delta\le1$ and any fixed $A\ge1$ we have

~~~math
 \boxed{\displaystyle
 \frac1N\sum_{p\in\mathcal P}
    \left|\frac{E_p(Ad/p)}{ZL}-1\right|
       \ll A^{-1/2}+\sqrt\Delta+o_A(1).}                             \tag{1}
~~~

The implied constant is absolute. In particular when $`D=D_0+o(Z)`$ and $A\to\infty$ arbitrarily slowly with $A\le Z$, we have $`E_p(Ad/p)=(1+o(1))ZL`$ outside $o(N)$ primes. The cutoff is much shorter than the degree. For each fixed $\eta>0$, all but at most $\eta N$ of these primes satisfy

~~~math
                    D_2(P_p)\gg_\eta Z^{3/2}L                        \tag{2}
~~~

at next-term equality. Here $`D_2`$ is the [centered root mean square discrepancy](forcing-mean-square-displacement-of-the-actual-angles.md#two-bounds-in-turns) of the actual angles, in counts.

A further consequence involves periodic patterns of the original arguments. Use turns and write $`\mu=\sum_i\delta_{\arg z_i/(2\pi)}`$. For two measures of mass $d$ let $`D_2(\mu,\nu)`$ be the $L^2$ norm of the centered cumulative difference, subtracting the mean of $(\mu-\nu)([0,x])$ over $`0\le x<1`$. This norm is independent of the cut.

**Rotational patterns.** Suppose $\ln d\le 2 ZL$. There are absolute constants $c,c'>0$ such that if $`D\le D_0+c Z`$, then

~~~math
               \boxed{D_2(\mu,\nu)\ge c'\sqrt Z}                    \tag{3}
~~~

for every convex combination $\nu$ of at most $c Z$ positive measures of mass $d$, each invariant by rotation through $1/b$ for some integer $d/Z^2\le b\le d$. The periods may differ. There is no density bound on the individual measures inside their periods. Thus an approximation by such patterns with $o(\sqrt Z)$ error forces $`D>D_0+c Z`$ eventually. The result leaves open the general possibility of an excess $o(Z)$.

## Keeping the individual diagonal errors

All the $`P_q`$ have degree $d$ by the quotient hypothesis. They are pairwise coprime because the largest root moduli differ. The power orders are contained in the original order, so $`|\mathop{\mathrm{disc}}P_q|\ge|\mathop{\mathrm{disc}}P|`$. For a prime $p$ the congruence $`P_p\equiv P\bmod p`$ gives $`|\mathop{\mathrm{Res}}(P,P_p)|\ge p^d`$ by evaluation at $`z_1`$ and the field norm.

Use the [real weights in (7)](the-cost-of-close-pairs-in-the-degree-bound.md#the-cost-at-the-next-term), indexed by $1$ and primes $q$, with $`u_1=1`$, $`u_q\ge0`$. Putting $`W=\sum u_q`$, $`U=\sum q u_q`$ and $`S=\sum u_q^2`$, their properties are

~~~math
 W\sim Z/2,\qquad S\to3/2,\qquad
        2\sum_{q\ \mathrm{prime}}u_q\ln q-2HWU= S D_0+o(Z).
~~~

In addition $`u_p\asymp 1/Z`$ for $p\in\mathcal P$. Indeed the [weight profile (3) and sums (7)](the-next-term-in-the-prime-cycle-growth-bound.md#from-prime-weights-to-the-implicit-bound) use prime scale asymptotic to $4Y/3$ and profile tending to $\sqrt{3/2}(1-x)$ on compact subintervals of $(0,1)$.

For each integer $q\ge1$ and real $t>0$ put

~~~math
 F_q(t)=\frac1d\sum_{k\ge1}e^{-kt/d}\frac{|s_{qk}|^2}{k},\qquad
 B_q(t)=D-\ln t+2qH+t/2-F_q(t).
~~~

The diagonal errors $`B_q(t)`$ are nonnegative. Moreover for independent choices of $`t_q>0`$,

~~~math
 \sum_q u_q^2 B_q(t_q)
     \le S(D-D_0)-\sum_q u_q^2\ln t_q
                    +\frac W2\sum_q u_q t_q+o(Z).                    \tag{4}
~~~

To check this, use the [damped logarithmic kernel](the-cost-of-close-pairs-in-the-degree-bound.md#a-separate-damping-at-every-root) on the vectors with entries $`e^{-kt_q/(2d)}s_{qk}/\sqrt{dk}`$. For two roots $z,y$ of lists $q,l$, respectively, put $`v=(t_q+t_l)/(2d)`$. Their contribution before division by $d$ to the real inner product is at most

~~~math
        -\ln|z-y|+\ln^+|z|+\ln^+|y|+v/2
~~~

when $z\ne y$. This follows by expanding $`-\ln|1-e^{-v}\bar w_z w_y|`$ in powers of the folded roots and using $`|1-e^{-v}\bar w_z w_y|\ge e^{-v/2}|1-\bar w_z w_y|`$. For $z=y$ the bound is $`\ln d-\ln t_q+t_q/(2d)`$ from $1-e^{-x}\ge x e^{-x/2}$. Summing within one list proves $`B_q\ge0`$ by the discriminant estimate. The mixed upper bound for $q\ne l$ is

~~~math
   (q+l)H+(t_q+t_l)/4-\frac1d\ln|\mathop{\mathrm{Res}}(P_q,P_l)|.
~~~

Expand the nonnegative squared norm of the weighted sum, keeping the exact $`F_q(t_q)`$ and bounding the mixed terms. Use only the resultant divisibilities against list one and integrality for the others. This gives (4).

First take every $`t_q=Z^{-2}`$. Since the linear error is $O(1)$ and the logarithmic error is $O(L)$, we obtain

~~~math
   \frac1N\sum_{p\in\mathcal P} B_p(Z^{-2})\ll Z\Delta+o(Z).          \tag{5}
~~~

Next change $`t_1`$ to $1/A$. The extra linear cost is $O(Z/A)$. We get $`F_1(1/A)\ge D-O(Z(\Delta+1/A))-o_A(Z)`$. Since $`F_1(Z^{-6})\le D+O(L)`$, subtraction gives

~~~math
     \sum_{Ad\lt n\le d Z^6} e_n\ll Z(\Delta+1/A)+o_A(Z).               \tag{6}
~~~

Indeed the difference of the exponential weights is nonnegative everywhere for large $Z$, and bounded below by a positive absolute constant in the stated range. Split at $2Ad$ to see this.

## How often one frequency can occur

For a finite set $I$ of positive integers write $`E(I)=\sum_{n\in I}e_n`$ and let $r(n)$ count the prime divisors in $\mathcal P$. For **every** $I\subseteq[1,dZ^6]$,

~~~math
       \sum_{n\in I} r(n)(r(n)-1)e_n\ll Z.                           \tag{7}
~~~

Indeed for distinct $p,q\in\mathcal P$ the terms divisible by $pq$ sum to at most

~~~math
     \frac{E_{pq}(dZ^6)}{pq}
       \le \frac{e F_{pq}(Z^{-6})}{pq}
       \ll \frac{D+L+2pqH}{pq}.
~~~

Summing over the ordered pairs costs $O((N/Y)^2(D+L)+N^2 H)=O(Z)$ by $\Delta\le1$. Thus

~~~math
 \sum_{n\in I}r(n)e_n\le E(I)+O\left(\sqrt{Z E(I)}\right)             \tag{8}
~~~

by separating $r=1$ and using Cauchy–Schwarz with $r^2\le2r(r-1)$ on the rest.

Apply (8) to $I=(Ad,d Z^6]\cap\mathbb Z$. In the damped sum $`F_p(Z^{-2})`$ the part with $k>d Z^3$ is at most $`e^{-Z/2}F_p(Z^{-2}/2)=o(1)`$, uniformly in the selected primes. For smaller $k$ we have $pk\le d Z^6$. Hence

~~~math
 \begin{aligned}
 \frac1N\sum_{p\in\mathcal P}
       \left(F_p(Z^{-2})-E_p(Ad/p)\right)
   &\le \frac YN\sum_{n\in I}r(n)e_n+o(1)
   \\ &\ll ZL\left(\sqrt\Delta+A^{-1/2}+o_A(1)\right)
 \end{aligned}
~~~

by (6). Conversely $`E_p(Ad/p)\le e^{A/(pZ^2)}F_p(Z^{-2})\le D+O(L)`$ uniformly for $1\le A\le Z$. Together with (5) and $D=(1+o(1))ZL$ this proves (1). For growing $A$ in the stated range, first compare from below at any fixed large $A$ and then use this uniform upper bound.

For (2) take $A$ large enough in terms of $\eta$ that $`E_p(Ad/p)\ge ZL/2`$ outside at most $\eta N$ primes. The [transport bound (4)](forcing-mean-square-displacement-of-the-actual-angles.md#comparing-angular-energy-to-displacement) gives

~~~math
           \sqrt{E_p(Ad/p)}\le\sqrt{pH}
                                +C\sqrt{A/p}\,D_2(P_p).
~~~

Since $pH\ll L/Z$, this proves (2).

## Frequencies outside rotational patterns

Fix $\eta>0$. There are $`c_\eta>0`$ and a fixed $A=A(\eta)$ such that if $`\Delta\le c_\eta`$, then for **every** $\mathcal S\subseteq\mathcal P$ of size at least $\eta N$, one has

~~~math
 I=\{1\le n\le Ad:p\mid n\text{ for some }p\in\mathcal S\},
          \qquad E(I)\gg_\eta Z.                                    \tag{9}
~~~

Here $n$ is integral. By (1), choosing $A$ large enough and $`c_\eta`$ small enough gives

~~~math
        \eta N ZL/2\le\sum_{p\in\mathcal S}E_p(Ad/p)
                       \le Y\sum_{n\in I} r(n)e_n .
~~~

Since $NZL/Y\asymp Z$, (8) proves (9).

Let $\nu$ be a positive measure of mass $d$ whose Fourier coefficients vanish on $I$. Assume that for every trigonometric polynomial $g$ supported on the integers $1,\ldots,\lfloor Ad\rfloor$ we have

~~~math
                         \int|g|^2\,d\nu\le d B\int_0^1|g|^2 .       \tag{10}
~~~

We claim

~~~math
        \sqrt{E(I)}\le \sqrt{BH}+C\sqrt A\, D_2(\mu,\nu).             \tag{11}
~~~

Take $`f(x)=\sum_{n\in I}c_n e^{2\pi\mathrm i nx}/\sqrt n`$, $`\sum|c_n|^2=1`$. Use Poisson averages $`\mathcal T_t`$ with multiplier $`e^{-t|n|}`$. For $\lambda>0$ set

~~~math
       G(x)=\sup_{t\ge0}
            \left(|\mathcal T_t f(x)-f(x)|-\lambda t\right).
~~~

This nonnegative function is Lipschitz. Its derivative in absolute value is bounded almost everywhere by $`|f'|+\sup_t|\mathcal T_t f'|`$, by integrating those bounds on any interval before taking the supremum. The [maximal inequality in the transport proof](forcing-mean-square-displacement-of-the-actual-angles.md#comparing-angular-energy-to-displacement) gives $`\|G'\|_2+\|f'\|_2\ll\sqrt{Ad}`$. Also, by integrating the time derivative and optimizing the Cauchy–Schwarz bound in $t$,

~~~math
        G(x)\le\frac1{4\lambda}\int_0^\infty
                              |\partial_s\mathcal T_s f(x)|^2\,ds .
~~~

The total integral of the squared derivative in $s$ and normalized Lebesgue measure is $1/2$. By (10) we get $`\int G\,d\nu\le dB/(8\lambda)`$. Writing $`\theta_i=\arg z_i/(2\pi)`$ and $`v_i=|\ln|z_i||`$, we obtain

~~~math
 \begin{aligned}
 \left|\sum_i\mathcal T_{v_i} f(\theta_i)\right|
   &\le \left|\int f\,d(\mu-\nu)\right|
         +2\lambda H+\int G\,d\nu+\left|\int G\,d(\mu-\nu)\right|
   \\ &\le C\sqrt{Ad}\,D_2(\mu,\nu)+2\lambda H+\frac{dB}{8\lambda}.
 \end{aligned}
~~~

Here $`\int f\,d\nu=0`$, and integration by parts bounds the two difference terms. Minimize over $\lambda$ and take the supremum over the coefficients to get (11).

Finally let $\nu$ be a mixture as in (3). Each period $b$ is divisible by $O(Z)$ primes in $\mathcal P$, using $\ln d\le2ZL$. By choosing $c$ sufficiently small we can take $\mathcal S$ to be the primes dividing none of the periods and use (9) with $\eta=1/2$. Each component has Fourier support on multiples of its own $b$. No $n$ in $I$ can be such a multiple, since $pb\ge dL/3>Ad$ eventually and $p\nmid b$. For a single component, group the frequencies of $g$ by residue modulo $b$. Different classes are orthogonal in that component, and each contains at most $1+Ad/b$ frequencies. Cauchy–Schwarz within each class gives (10) with $B=1+A Z^2$, also valid for the mixture. Now $`BH\ll_A 1/Z`$, so (9) and (11) imply (3).
