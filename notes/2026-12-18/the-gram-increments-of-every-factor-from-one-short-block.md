# The Gram increments of every factor from one short block

For a polynomial $F\ne0$ of degree $d$ let $T_F(k)$ be the volume of the coefficient vectors of its first $k$ shifts, with $T_F(0)=1$. Write
~~~math
 H_F=\ln M(F),\qquad E_F(k)=\ln T_F(k)-kH_F,\qquad
 r_F(j)=\ln\frac{T_F(j)}{T_F(j-1)} .
~~~
Here $M$ is multiplicative Mahler measure. All statements about these volumes allow complex coefficients and repeated roots.

**Theorem.** For every nonzero factor $P$ of $F$ and every pair of positive integers $k\ge4d$ and $j\ge4k$,
~~~math
          0\le r_P(j)-H_P\ll\frac{E_F(k)+d}{j}.                        \tag{1}
~~~
The constant is absolute. In particular,
~~~math
 E_P(v)-E_P(u)\ll (E_F(k)+d)\ln(v/u)\qquad(v\ge u\ge4k).               \tag{2}
~~~
For $P=F$ this gives $E_F(v)\ll (E_F(k)+d)(1+\ln(v/k))$ for $v\ge k$. The point of (1) is that a short block for **one multiple** controls the later increments for **all its factors**. We need no bound for the initial value $E_P(k)$.

The ratios decrease to the Mahler limit in logarithmic coordinates. Indeed $\exp r_P(j)$ is the minimum coefficient two-norm of $PB$ for $B$ monic of degree $j-1$. Multiplication by $T$ shows monotonicity and Jensen gives the lower bound. We will prove the quantitative upper estimate directly.

## A circle potential

Use the [finite Toeplitz argument, equations (5)–(8) and the lower estimate following them](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-circle-potential-and-a-density-of-prescribed-mass). Write $V(x)=-\ln|1-e^{2\pi i x}|$ on the circle of length one and $|D|$ for the Fourier multiplier $|a|$ at frequency $a$. Replace each root outside the disk by its reflection $1/\bar z$ and contract all the resulting points by the same factor $s\in(0,1)$. Let $\mu$ be the sum of their Poisson probability densities. With the convention that a root at zero contributes the constant one, the smoothed log modulus is $`f=H_F-V*\mu`$. The density $\mu$ is nonnegative and of mass $d$. We use the same smoothing for all factors, so a factor has a smaller or equal density. At the end let $s\uparrow1$. The squared moduli converge uniformly by the product formula on the circle, and all the finite Gram determinants converge.

For the moment use this smoothed symbol for $F$. At width $k$ the cited argument gives a density $\rho$ of mass $k$, a constant $a\le0$ and a nonnegative function $h$ with
~~~math
 \begin{gathered}
     b=k+d,\quad 0\le\rho\le b,\quad h=V*(\rho+\mu)-a,\quad h\rho=0,
     \qquad \int h=-a,
     \\ 2|D|h=\mu-\nu,\qquad \nu=b-\rho\ge0,\qquad \int\nu=d .
 \end{gathered}                                                        \tag{3}
~~~
In particular $h\in H^1$ and has a continuous representative. With $\mathcal E(\rho)=\sum_{a'>0}|\widehat\rho(a')|^2/a'$ the two determinant estimates are
~~~math
 k\int h+\tfrac12\mathcal E(\rho)-d/2
       \le E_F(k)\le k\int h+\tfrac12\mathcal E(\rho).
                                                                         \tag{4}
~~~
The very same majorant for $f$ gives at any positive integer $v$
~~~math
                    E_F(v)\le v\int h+\tfrac12\mathcal E(\rho).          \tag{5}
~~~
Indeed $`f\le H_F+\int h+V*\rho`$, so apply the finite strong Szegő upper bound to the last term as in the cited proof. These formulas apply with the corresponding parameters for any other polynomial and width.

## Controlling the intervals where the density vanishes

Let $I$ run through the open components of $`\{h>0\}`$ and put $\ell_I=|I|$. On their union $\nu=b$ almost everywhere, so the total length is at most $d/b\le1/5$. For any zero $y$ of $h$,
~~~math
              \int\frac{h(x)}{\mathop{\mathrm{dist}}(x,y)^2}\,dx\ll b,       \tag{6}
~~~
where the distance is on the circle. Indeed let $\mathcal P_t$ denote the Poisson semigroup with multipliers $e^{-t|a'|}$. By (3), $|D|h\ge-b/2$, so
~~~math
       \mathcal P_t h-h=-\int_0^t\mathcal P_v|D|h\,dv\le tb/2 .
~~~
The inequality extends everywhere by continuity. Evaluate it at $y$, divide by $t$ and apply Fatou's lemma using the explicit Poisson kernel. This proves (6), including at endpoints of the components. Consequently $\int_I h\ll b\ell_I^2$.

We also have
~~~math
                      k^2\sum_I\ell_I^2\ll\mathcal E(\rho).              \tag{7}
~~~
Choose a smooth nonnegative nonzero bump supported inside $(0,1)$ and put a rescaled copy of height $\ell_I$ inside each $I$. Sum these functions over any finite subcollection to form $g$. Then
~~~math
   \int g(k-\rho)=c_0 k\sum_I\ell_I^2,\qquad
                  \langle g,|D|g\rangle\ll\sum_I\ell_I^2
~~~
with the sums over the subcollection and $c_0>0$ fixed. The second inequality uses Cauchy–Schwarz between the $L^2$ norms of each bump and its derivative. The cross terms are nonpositive, since the supports are disjoint and $|D|$ is the limit of $(1-\mathcal P_t)/t$ with positive Poisson kernel. Apply Fourier Cauchy–Schwarz to the first integral, using the second inequality and $\sum_{a'\ne0}|\widehat\rho(a')|^2/|a'|=2\mathcal E(\rho)$. This proves (7) on taking the supremum over finite subcollections.

## Passing to a factor at a larger width

Use primes on the quantities in (3) for $P$ at a width $t\ge2k$. Then $\mu'\le\mu$ and $b'=t+\deg P\ge b$. We claim that
~~~math
                h'\le h,\qquad \int_I\nu'\ll b\ell_I                    \tag{8}
~~~
for every old component. For the first assertion test the difference of the two equations in (3) with $g=(h'-h)_+$. The left side is nonnegative by the positive Poisson kernel and symmetrization. On the set where $g>0$ we have $\rho'=0$ and
~~~math
             2|D|(h'-h)=\mu'-\mu-(b'-b)-\rho\le-(b'-b)<0.
~~~
This proves comparison. For the second assertion take a smooth function $\phi$ equal to one on $I$, between zero and one, supported on the concentric interval of length $2\ell_I$. A fixed scaled bump gives $`\|\,|D|\phi\,\|_\infty\ll1/\ell_I`$ by summing the Fourier series, since $|\widehat\phi(a')|\ll\ell_I(1+|a'|\ell_I)^{-3}$. Outside its support $|D|\phi\le0$ by Poisson positivity. Thus
~~~math
 \begin{aligned}
  \int_I\nu'&\le\int\phi\nu'
        \le\int\phi\nu+2\int (h-h')|D|\phi
        \\ &\ll b\ell_I+\ell_I^{-1}\int_{\mathop{\mathrm{supp}}\phi} h
        \ll b\ell_I .
 \end{aligned}
~~~
The last step uses (6) at an endpoint of $I$.

Each component $J$ of $`\{h'>0\}`$ lies in some $I$, and $\nu'=b'$ on $J$ almost everywhere. Therefore
~~~math
       b'\sum_{J\subset I}|J|\le\int_I\nu'\ll b\ell_I .
~~~
Using (6) for the new problem at each endpoint and then (7) and (4) for the original problem gives
~~~math
   t\int h'\ll (b')^2\sum_J |J|^2
       \ll b^2\sum_I\ell_I^2\ll\mathcal E(\rho)\le2E_F(k)+d .           \tag{9}
~~~
The same statements hold if there are no components, in which case $h'=0$.

Use (4) at width $t$ and (5) at width $j$ with the same majorant from $P$ at $t=\lfloor j/2\rfloor$. The energy of the new density cancels, giving
~~~math
        E_P(j)-E_P(t)\le(j-t)\int h'+\tfrac12\deg P
                                 \ll E_F(k)+d .
~~~
Remove smoothing. Monotonicity of the increments proves (1), and summing gives (2). For $P=F$ and the first four widths in units of $k$, concavity gives $E_F(4k)\le4E_F(k)$.

## An application at every prime

Take $n=\lceil\log_2p\rceil$, a multiplier $x$ of order at least $n$ modulo $p$ and
~~~math
       A=-\ln\max_y\Pr\bigg(\sum_{i=0}^{n-1}B_i x^i=y\bigg)
~~~
for independent fair bits. Suppose $p$ is sufficiently large and $A\le c n$ for a sufficiently small absolute $c>0$. The [largest-atom argument (9)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#consequences-for-ordinary-powers) gives a monic polynomial $F$ with constant term $\pm1$ such that
~~~math
     F(x)=0\bmod p,\qquad d+\ln T_F(\lfloor n/3\rfloor)\ll A ,
~~~
and at least one irreducible factor vanishing at $x$ is noncyclotomic. Apply (1) at $k=\lfloor n/3\rfloor$ to **every** irreducible factor $P$ of $F$. For $j\ge2n$ we have the uniform estimate
~~~math
      0\le\frac12\ln\frac{\Delta_j(P)}{\Delta_{j-1}(P)}-\ln M(P)
                 \ll A/j,\qquad \Delta_j(P)=T_P(j)^2 .                 \tag{10}
~~~
All the determinants here are positive integers. In particular the error at $j=Ln$ is $O((A/n)/L)$, without a term involving $\ln n$. The estimate does not give a lower bound independent of $n$ on the ratios.

For the full polynomial, (2) gives an upper bound for the number $Y_v(x)$ of distinct ordinary subset sums at every integer width $v\ge2n$,
~~~math
          \ln Y_v(x)\le (v-d)H_F+O\big(A(1+\ln(v/A))\big).              \tag{11}
~~~
Indeed the first $v-d$ shifts form a primitive sublattice of $\mathbb Z^v$ by monicity, and their relations preserve the modular sum. Project the binary cube off their span. In the [projected cube argument](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) retain the Cauchy–Schwarz bound $\sqrt{\binom vd}$ for the projected volume, since the sum of the squares of the maximal minors is one. Thus $`Y_v(x)\le2^d\sqrt{\binom vd}\,T_F(v-d)`$. Use (2) with $P=F$ and $\ln\binom vd\le d\ln(\mathrm ev/d)$ to get (11). The leading term here includes all the factors of $F$.
