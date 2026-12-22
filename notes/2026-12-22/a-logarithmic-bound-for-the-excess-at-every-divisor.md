# A logarithmic bound for the excess at every divisor

Let $p$ be an $n$-bit prime and $x$ have order at least $n$. Suppose the
[mean unmatched fraction](matching-at-half-the-positions-and-the-entropy-of-210-roots.md#a-single-test-with-no-sampling-parameter)
$\delta$ at step one on a uniform $\lfloor n/2\rfloor$-subset of the
other $n-1$ sites tends to zero. Take the whole polynomial $G$ from the
[endpoint determinant theorem (1)–(2)](the-endpoint-leverage-and-angular-clusters-at-half-density.md#the-finite-determinant),
of degree $d$. Write $`H_R=\ln M(R)`$ and use the
[width convention](the-support-cost-in-the-half-mask-bound.md#a-polynomial-at-a-fixed-threshold).
Thus for $e=\deg R$ and $m\ge e$, $`F_R(m)`$ is the log volume of the
coefficient vectors of the first $m-e$ shifts of $R$, with $`F_R(e)=0`$.

Uniformly over every monic divisor $R$ of $G$, including repeated factors,
and every integer $m\ge2n$, we have

~~~math
 \boxed{\displaystyle
 0\le F_R(m)-F_R(2n)-(m-2n)H_R
       \ll n\delta^2\ln(m/(2n)).}                                      \tag{1}
~~~

In particular this controls the subsequent growth even when the initial
determinant has large excess. In the proof we only need the degree and
one late increment of the original determinant.

## A bound from one increment

More generally let $G$ be any monic complex polynomial of degree
$1\le d\le n/2$, and put

~~~math
  \eta=F_G(2n)-F_G(2n-1)-H_G,\qquad B=d+n\eta .
~~~

For every monic divisor $R$ of $G$ we prove

~~~math
   0\le F_R(m)-F_R(m-1)-H_R\ll B/m\qquad(m\ge2n).                    \tag{2}
~~~

For $G$ from the endpoint theorem, $d\ll n\delta^2$ and
$\eta\ll\delta^2$ by monotonicity from its width $(1+o(1))n$.
Hence (2) gives (1) by summation. It even gives $B=o(n\delta^2)$
when $d=o(n\delta^2)$ and the increment at that earlier width exceeds
$`H_G`$ by $o(\delta^2)$.

Write $`E_R(k)=F_R(k+e)-kH_R`$. By orthogonalizing the shifts, the
increment of $`F_R`$ at $m>e$ is the log of the minimum coefficient
two-norm of a monic multiple of $R$ of degree $m-1$. These increments
are nonincreasing by multiplication by $X$, and at least $`H_R`$ by
Jensen. For the short range $2n\le m\le32n$ we have the stronger bound

~~~math
                  F_R(m)-F_R(m-1)-H_R\le\eta .                       \tag{3}
~~~

Indeed let $G=RS$. In a minimizing monic multiple of $G$, replace the
factor $S$ by the monic polynomial obtained by reflecting each of its
exterior roots to the inverse conjugate. This leaves a monic multiple
of $R$ of the same degree and multiplies its circle modulus everywhere
by $`\exp(-H_S)`$. Parseval and $`H_G=H_R+H_S`$ give (3). This reasoning
works for all $m\ge2n$.

## Comparing the sets where the density reaches its cap

We use the [circle estimates (3)–(6)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential).
As there, fold exterior roots to the inverse conjugates and contract
the resulting points by a common factor $s\in(0,1)$, also for every
divisor. We use the monic polynomials with these contracted roots in
the remainder of the argument, retaining the symbols $`E_R,\eta,B`$ for
their smoothed values. Their excesses converge to the original ones
as $s\uparrow1$, since folding changes the entire circle modulus by
the inverse Mahler measure and the finite Gram determinants are
continuous and positive.

For $G$ let $\mu$ be the sum of the Poisson densities of the smoothed
roots on the circle of length one. At shift count $k=3n$ and cap
$b=k+d$, the cited estimates give continuous $h\ge0$ and a density
$\nu$ satisfying

~~~math
       2|D|h=\mu-\nu,\qquad 0\le\nu\le b,\qquad
           \nu=b\ \text{a.e. on }\{h>0\},\qquad \int\nu=d ,
~~~

where $`|D|`$ is the Fourier multiplier $`|j|`$ at frequency $j$.
For a common constant $A$ depending on this cap they also give

~~~math
         E_G(k)\ge k\int h+A-d/2,\qquad
         E_G(v)\le v\int h+A\quad(v\ge1).
~~~

Take $v=2n$. The constant cancels, and monotonicity of the increments
gives

~~~math
            n\int h\le E_G(3n)-E_G(2n)+d/2\le B.                     \tag{4}
~~~

Now double the cap to $2b$, using shift count $k'=2b-d=6n+d$.
Write $h',\nu'$ for this second solution at the same $\mu$.
By [comparison (8)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#passing-to-a-factor-at-a-larger-width),
$w=h-h'\ge0$. We will show that the open components $I$ of
$`\{h'>0\}`$ satisfy

~~~math
                     (2b)^2\sum_I |I|^2\ll B .                      \tag{5}
~~~

The equation for $w$ gives
$`2|D|w=\nu'-\nu\ge 2b\,\mathbf 1_{\{h'>0\}}-b`$. Let $`\mathcal P_t`$
be the Poisson semigroup with multipliers $`\exp(-t|j|)`$. For an interval
$I$ of length $\ell$ as above and any $y$ in its middle half,

~~~math
         \mathcal P_t\mathbf 1_I(y)\ge3/4\qquad(0\lt t\le c\ell)
~~~

for an absolute $c>0$. Indeed the kernel is
$`O(t/(t^2+\mathop{\mathrm{dist}}(x,0)^2))`$ for $t\le1$, so its mass
at distances at least $\ell/4$ is $O(t/\ell)$. Consequently

~~~math
 w(y)\ge w(y)-\mathcal P_{c\ell}w(y)
      =\int_0^{c\ell}\mathcal P_t |D|w(y)\,dt
      \ge cb\ell/4 .
~~~

The identity follows by differentiating at positive times and using
continuity at zero. Since $h\ge w$, integration over all these disjoint
middle halves and (4) give (5).

## Passing to later widths and all factors

At shift count $t\ge2k'$ for $R$, let $\widetilde h,\widetilde\nu$
be its solution with cap $\widetilde b=t+e$. Its Poisson density is
at most $\mu$. The [factor comparison (8) and the first two bounds in (9)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#passing-to-a-factor-at-a-larger-width)
give

~~~math
             t\int\widetilde h\ll (2b)^2\sum_I |I|^2\ll B .           \tag{6}
~~~

Indeed $\widetilde h\le h'$, and the components $J$ of
$`\{\widetilde h>0\}`$ inside $I$ satisfy
$`\widetilde b\sum_{J\subseteq I}|J|\le\int_I\widetilde\nu\ll2b|I|`$.
The endpoint estimate (6) in the cited circle proof yields
$`\int_J\widetilde h\ll\widetilde b|J|^2`$. Squaring the length bound
and summing proves our (6).

For $m>32n$ set $j=m-e$ and $t=\lfloor j/2\rfloor\ge2k'$.
The same cancellation as in (4), now at the solution for $R$ at $t$,
gives

~~~math
      E_R(j)-E_R(t)\le(j-t)\int\widetilde h+e/2\ll B .
~~~

Remove the smoothing and bound the last increment by the average over
these $j-t$ increments. This gives (2), completing the proof.
