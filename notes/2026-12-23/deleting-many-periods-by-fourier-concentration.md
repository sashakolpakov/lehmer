# Deleting many periods by Fourier concentration

The [bound after periodic corrections](a-trace-gap-after-arbitrary-periodic-corrections.md) has an exponential loss in the number of periods. Here the full squared lower bound of order $1/H$ survives for up to $c/H$ periods if they are sufficiently long. A second test has no limit on their number. It examines repeated differences in the deleted frequencies. Both tests allow arbitrary cyclotomic corrections.

## The estimates

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, $`H=\ln M(P)`$, and $r$ the number of roots off the unit circle. Let $G$ be either the centered logarithm of $`|P|`$ on the circle or the centered discrepancy of the actual arguments in turns. Use probability measure. For any quotient of cyclotomic products let $`G_0`$ be the corresponding centered function, counting poles negatively. No condition on quotients of distinct conjugates is necessary.

Fix either choice of $G$. For all sufficiently small $H$ there is a finite $N$ depending only on $P$ and this choice, specified below. Take $`E\subseteq[1,N]\cap\mathbb Z`$ closed under taking multiples through $N$. Let $V$ be any square-integrable function whose positive Fourier frequencies through $N$ lie in $E$. There are absolute constants $c,C>0$ such that

~~~math
       \boxed{\displaystyle
                   \|G-G_0-V\|_2^2\gg 1/H}                         \tag{1}
~~~

whenever **any one** of the following tests holds.

1. **Many periods.** The set $E$ is covered by multiples of integers $`b_1,\ldots,b_t\ge2`$ with
   $`tH+r\sum_i 1/b_i\le c`$.
   In particular $V$ may be a sum of arbitrary functions of periods $`1/b_i`$. Taking $`t\le c/(2H)`$ and all $`b_i\ge 2rt/c`$ suffices. The [sharper version (5)](#periods-on-the-scale-of-the-degree) covers periods on the scale of the degree.
2. **Repeated differences.** Put $`K=\lfloor c/H\rfloor`$. Starting with $A=E$, one can empty $A$ by repeatedly discarding a point $`a\in A`$ with at most $K$ neighbors $`b\in A\setminus\{a\}`$ for which
   $`\#\{(x,y)\in A^2:x-y=a-b\}>K`$.
   In particular it suffices that every nonzero difference occurs at most $K$ times in $E$.
3. **Fourier norms.** Write $`e(x)=\exp(2\pi\mathrm i x)`$. For some $`2<p\le\infty`$, every polynomial $`F=\sum_{n\in E} a_n e(nx)`$ satisfies
   $`\|F\|_p\le L\|F\|_2`$ with $`L^2(CH)^{1-2/p}\le c`$.
   This includes $`p=2+\delta`$ and allows $`\delta`$ to vary. At $p=4$ the test is
   $`H\sum_h|\sum_n a_{n+h}\overline{a_n}|^2\le (c^2/C)\|a\|_2^4`$ for all coefficient lists supported on $E$.
4. **Concentration in short arcs.** For every such $F$ and every union $`\Omega`$ of at most $Cr$ arcs of combined length at most $CH$,
   $`\int_\Omega |F|^2\le c_*\|F\|_2^2`$, for a sufficiently small absolute $`c_*>0`$.

The constants $`C,c_*`$ may be fixed first, then $c$ chosen small enough. In the fourth test it is the total length of the arcs which matters. Their individual lengths need not agree. In the first three tests one may also split $E$ into pieces satisfying different tests, one piece per test, by decreasing $c$. Only $E$ itself needs to be closed under multiples.

## An exact recurrence for the actual arguments

For each conjugate $z$ put $`\eta=z/|z|`$ and $`u=|\ln|z||`$. Use $`v_n=\sum_z e^{-nu}\eta^n`$ for the logarithm and $`v_n=\sum_z\eta^n`$ for the discrepancy. Put

~~~math
       t_n=\sum_z z^n,\quad R_n=(t_n-v_n)/n,
       \quad B(T)=\prod_{|z|>1}
                     \frac{1-zT}{1-\overline z^{-1}T}.
~~~

For the logarithm put $D=1$. For the discrepancy put

~~~math
                 D(T)=\prod_{u>0}\frac{1-\eta T}{1-e^{-u}\eta T}.
~~~

Both $B,D$ are analytic near the closed disk with constant term one and supremum norm at most $e^H$. Indeed $`|B|=e^H`$ on the circle. A factor of $D$ has maximum $`2/(1+e^{-u})\le e^{u/2}`$, and $`\sum u=2H`$. We have the formal identity

~~~math
             \exp\left(-\sum_{n\ge1}R_n T^n\right)=B(T)/D(T).
~~~

In particular $`R_n`$ is unbounded, since otherwise the identity after multiplying by $D$ would hold throughout the disk, where $B$ has a zero and $D$ has none. Set

~~~math
       g=BD-1,\qquad J'=BD'-DB',\qquad J(0)=0,\qquad
       (\mathcal T_g W)'=g W',\qquad (\mathcal T_g W)(0)=0.
~~~

Differentiation and comparison through any $N$ give, for $`W(T)=\sum_{n\le N}R_n T^n`$ and Taylor truncation $`\Pi_N`$,

~~~math
              W=\Pi_N(J-\mathcal T_g W),\qquad
              \|g\|_2+\|J\|_2\ll\sqrt H,\quad
              \|g\|_\infty\le3.                                    \tag{2}
~~~

Indeed Parseval bounds $`\|B-1\|_2`$, $`\|D-1\|_2`$, and $`\|BD-1\|_2`$ by $`O(\sqrt H)`$. For functions analytic near the closed disk and vanishing at zero the boundary inner product is

~~~math
      \langle U,F\rangle
       = 2\int_{|T|<1} U'(T)\overline{F'(T)}
                            \ln(1/|T|)\,\frac{dA(T)}\pi ,            \tag{3}
~~~

as follows on monomials, with $dA$ planar area. Thus the primitive of $BD'$ with zero constant term has norm at most $`\|B\|_\infty\|D-1\|_2`$, and similarly for $DB'$. Using $D$ gives the exact recurrence even when many roots have very small nonzero radial logarithms.

## The common stopping point

Take $N$ to be the first index with $`\sum_{n\le N}|R_n|^2\ge c_0^2/H`$ for a sufficiently small absolute $`c_0`$. Since $g(0)=0$, (2) gives $`|R_N|\ll\sqrt H+c_0`$ by Cauchy–Schwarz. Hence $`\|W\|_2\le2c_0/\sqrt H`$ for sufficiently small $H$. The [estimate on multiples](../2026-12-22/applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index) applied to (2) gives

~~~math
                \sup_q\sum_{a\le N/q}|R_{aq}|/a
                      \le C_1(\|J\|_2+\|g\|_2\|W\|_2)\le 1/4.
~~~

Write $`I=[1,N]\cap\mathbb Z\setminus E`$, let $`u_n`$ be the signed power sums of the cyclotomic quotient, and put $`f_n=(t_n-u_n)/n`$. The [integer trace inequality](../2026-12-22/applying-integer-trace-constraints-before-estimating-the-recurrence.md#an-integer-trace-inequality) gives $`|f_n|\le\sum_{a\mid n}|f_{n/a}|^2/a`$ by the integer Euler factorizations. Since $I$ is divisor closed, $`\sum_{n\in I}|f_nR_n|\le\tfrac14\sum_{n\in I}|f_n|^2`$. Thus

~~~math
             \sum_{n\in I}\frac{|v_n-u_n|^2}{n^2}
                \ge \sum_{n\in I} (|R_n|^2+|f_n|^2/2).               \tag{4}
~~~

On $I$ the left side is a constant times the squared norm of the positive Fourier coefficients of $`G-G_0-V`$ by the [Fourier identities](../2026-12-22/integer-traces-and-displacement-of-the-angles.md#the-two-trace-sequences). We need only show that the omitted part of $W$ has norm at most $`\|W\|_2/2`$.

## The concentration test

For $`0<s<1`$ let $`\Omega_s=\{x:|g(se(x))|>1/8\}`$. This has measure $O(H)$ by (2) and Parseval. It is a union of $O(r)$ arcs. Indeed $g$ is a quotient of polynomials of degrees at most $2r$ whose denominator does not vanish on the closed disk. Clearing its squared modulus gives a real trigonometric polynomial of degree at most $2r$ defining the strict inequality. Unless identically zero it has at most $4r$ zeros, and the identically zero case gives the empty set.

Let $F$ be an analytic polynomial supported on $E$ of norm one. For each $s$ the absolute value of $F'(se(x))$ is the absolute value of a polynomial supported on $E$, since multiplication by $e(x)$ restores the indices. The fourth test gives

~~~math
        \int |g(se(x))F'(se(x))|^2\,dx
          \le (1/64+9c_*)\int |F'(se(x))|^2\,dx.
~~~

Choose $`c_*`$ so that the coefficient is at most $1/16$. Integrating radially with the weight in (3), and using (2) and Cauchy–Schwarz in (3), gives

~~~math
          |\langle W,F\rangle|\le\|J\|_2+\tfrac14\|W\|_2
                                   \le\tfrac12\|W\|_2 .
~~~

Taking the supremum proves the required projection estimate and hence (1). In particular failure of this estimate forces concentration for a polynomial on the deleted frequencies. One can take $F$ proportional to the projection of $W$ onto them and use the coefficients $`nR_n s^{n-1}`$ on $E$ at some radius $s$.

## Testing concentration

The Fourier norm test implies the fourth test directly by Hölder. For the period test partition $E$ into disjoint pieces supported on multiples of the respective $`b_i`$ and decompose $`F=\sum F_i`$ accordingly. For any union $`\Omega`$ in the fourth test,

~~~math
    \frac1{b_i}\sum_{j=0}^{b_i-1}\mathbf1_\Omega(x+j/b_i)
                            \le CH+O(Cr/b_i)
~~~

by counting the grid points on each disjoint arc. Since $`|F_i|^2`$ has period $`1/b_i`$, integration gives
$`\|\mathbf1_\Omega F_i\|_2^2\ll C(H+r/b_i)\|F_i\|_2^2`$.
The triangle inequality followed by Cauchy–Schwarz gives the claimed test since the squared norms of the pieces sum to $`\|F\|_2^2`$. The same argument combines different tests on disjoint pieces, with a factor of at most three in the final bound.

For the repeated difference test let $`\delta=|\Omega|`$ and $`w_h=|\widehat{\mathbf1_\Omega}(h)|`$. For $`F=\sum_{a\in E} f_a e(ax)`$ we have

~~~math
        \int_\Omega |F|^2
          \le \delta\|f\|_2^2+
                2\sum_{a\to b} w_{a-b}|f_a f_b|,
~~~

where each pair is directed from the earlier to the later point in the deletion order. Call a directed pair rare if its difference has at most $K$ representations in the set still present when $a$ is discarded. For each signed difference $h$ there are at most $K$ rare pairs because they all lie among the representations present at its first rare pair. By Parseval $`\sum_h w_h^2=\delta`$, so on rare pairs the matrix of weights has Hilbert–Schmidt norm at most $`\sqrt{K\delta}`$. On all other pairs the number of outgoing edges at every point is at most $K$. Thus their contribution before the factor two is at most

~~~math
       \left(\sum_{a\to b}|f_a|^2\right)^{1/2}
       \left(\sum_{a\to b}w_{a-b}^2|f_b|^2\right)^{1/2}
                \le \sqrt{K\delta}\,\|f\|_2^2 ,
~~~

since for each fixed $b$ the differences are distinct. The total bound is $`(\delta+4\sqrt{K\delta})\|f\|_2^2`$, proving the test.

In particular, if the corrected squared norm is $o(1/H)$ along a sequence, the deleted frequencies must contain a nonempty subset in which every point has more than $K$ neighbors with differences represented more than $K$ times inside that subset. The argument does not exclude such subsets. Obtaining a decomposition with bounded residual and a controlled deleted set along every sequence of measures tending to zero remains open.

## Periods on the scale of the degree

Write $`d=\deg P`$. Suppose now that no quotient of distinct roots is a root of unity. We can replace the first test by

~~~math
   \boxed{\displaystyle
       \sum_i\left(H+
         \min\left\{\frac r{b_i},\,
           \frac{\sqrt{d\ln(2d)}}{b_i}+\sqrt{\frac{dH}{b_i}}
                   \right\}\right)\le c.}                           \tag{5}
~~~

For example, if all periods are at least $d$ this permits
$`\gg\min(1/\sqrt H,\sqrt{d/\ln(2d)})`$ periods, whatever the number of roots off the circle. As $`H\to0`$ the minimum equals $`1/\sqrt H`$ eventually by the [degree bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md).

It suffices to prove the improved grid bound for the particular sets $`\Omega_s`$ in the proof of the concentration test. Fix $`b\ge2`$, $x$ in turns and use the grid $`x_j=x+j/b`$ for $`0\le j<b`$. The claim is

~~~math
     \frac{\#\{j:x_j\in\Omega_s\}}b
            \ll H+\frac{\sqrt{d\ln(2d)}}b+\sqrt{\frac{dH}b}.          \tag{6}
~~~

Here is a count for the powered roots. Write $`\eta_i=e(\theta_i)`$, $`u_i=|\ln |z_i||`$, and let $`\|\cdot\|`$ denote distance to the nearest integer. Uniformly for $`1/d\le\lambda\le1`$ and any $y$,

~~~math
        \#\{i: b u_i\le\lambda,\ \|b\theta_i-y\|\le\lambda\}
                \ll d\lambda+\sqrt{d(\ln(2d)+bH)}.                  \tag{7}
~~~

Indeed put $`s_n=\sum_i e^{-nu_i}e(n\theta_i)`$ throughout this calculation. The [diagonal bound for the powered polynomial](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#keeping-the-individual-diagonal-errors) at damping parameter one gives

~~~math
              \sum_{1\le k\le d}|s_{bk}|^2/k
                           \ll d(\ln(2d)+bH).
~~~

The polynomial formed by powering the roots by $b$ has nonzero integer discriminant by the new hypothesis. For $`\lambda\ge1/20`$ use the trivial count. Otherwise take $`M=\lfloor 1/(10\lambda)\rfloor\le d`$. Evaluate the Fejér polynomial
$`\sum_{|k|<M}(1-|k|/M)e(kx)`$ at $`b\theta_i-y`$, damping its terms by $`e^{-|k|bu_i}`$. The value is nonnegative by Poisson averaging and at least a constant times $M$ for every root in (7), by taking real parts. Summing gives an upper bound $`d+2\sum_{1\le k<M}|s_{bk}|`$, which is $`O(d+M\sqrt{d(\ln(2d)+bH)})`$ by Cauchy–Schwarz. This proves (7).

Set $`s_0=1-1/b`$. For $`s\le s_0`$ we have

~~~math
         \frac1b\sum_j|g(se(x_j))|^2\ll\|g\|_2^2\ll H .
~~~

In fact group the Taylor coefficients by residue modulo $b$. Cauchy–Schwarz in each class costs at most $`1/(1-s_0^{2b})\ll1`$ after squaring, and the classes are orthogonal on the grid.

For $`s>s_0`$ compare to $`s_0`$ along each radius. Put $`\delta_{ij}=\|x_j+\theta_i\|`$. Differentiating the factors of $BD$ gives

~~~math
  \left|\frac{d}{dv}g(ve(x_j))\right|
           \ll\sum_{i:u_i>0}\frac{u_i}{(u_i+1-v+\delta_{ij})^2}
                              \qquad (s_0\le v\le s).
~~~

The differentiated numerator after the quotient rule is $`O(u_i)`$ in absolute value, and the undifferentiated factors have product of supremum norms at most $`e^{2H}`$. For $`1/d\le\lambda\le1`$ the total integrated contribution over all grid points with $`\delta_{ij}\ge\lambda/b`$, for a given $i$, is $`O(bu_i/\lambda)`$. Indeed integration up to $1$ costs $`O(bu_i/\lambda)`$ on the bounded number of points within $1/b$. On each subsequent shell $`k/b\le\delta_{ij}<(k+1)/b`$ with $`k\ge1`$ use the length $1/b$ of the radial interval, giving $`O(bu_i/k^2)`$ per shell.

For omitted pairs with $`\delta_{ij}<\lambda/b`$, each root accounts for at most three grid points. There are at most $`2bH/\lambda`$ roots with $`bu_i>\lambda`$. All remaining roots in omitted pairs satisfy (7) with $y=-bx$. By the bound at $`s_0`$, the integrated estimate and $`\sum_i u_i=2H`$ this gives

~~~math
        \#\{j:x_j\in\Omega_s\}
                 \ll bH/\lambda+d\lambda+\sqrt{d(\ln(2d)+bH)}.
~~~

For $`bH\le d`$ take $`\lambda=\max(1/d,\sqrt{bH/d})`$. If $bH>d$, the earlier arc count $O(bH+r)$ suffices. This proves (6). For each period take the better of (6) and that arc count divided by $b$, and sum the bounds exactly as in the period test to obtain (5).
