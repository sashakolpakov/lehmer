# A shorter list of orders at the last whole block

Use an $n$-bit prime $p$, a multiplier $x$ of order $r\ge n$ and
the ordinary subset sums on $1,x,\ldots,x^{m-1}$. Let $`S_m`$ be the
log of their number. Put
$P=\ln p$, $`S=S_n`$, $s=S/n$, $J=\lfloor P/S\rfloor$. Suppose

~~~math
               D=1-(S_{Jn}-S)/P\longrightarrow0 .
~~~

This is the boundary in the [finite Abel test](a-finite-abel-test-at-the-last-whole-block.md).
No minimizing assumption is needed. We give a shorter list of possible
orders than the one in [the general frequency test](a-short-list-of-frequencies-for-the-cyclotomic-resultant.md#the-necessary-inequality),
using the Fourier coefficients of a bounded density defined below.

## The list

Write $\phi=\varphi(r)$ and $L=\ln\ln r$. For now assume
$\phi\le Cn$ with $C$ fixed. Fix any $\eta>0$ and put

~~~math
       K=\lfloor ns\rfloor,\qquad
       B=\exp\left((1+\eta)\frac{L\ln L}{\ln\ln L}\right).
~~~

Use the whole monic polynomial $G$ in
[the last-block proof (3)](a-finite-abel-test-at-the-last-whole-block.md#a-slope-forced-by-the-last-block).
There is a density $\nu$ on the circle of length one, constructed from
its roots and the cap $3n+\deg G$, with
$0\le\nu\le3n+\deg G$ and $\int\nu=\deg G$. For this density

~~~math
 \boxed{\displaystyle
 -\frac{\phi}{r}
   \sum_{\substack{a\mid\mathop{\mathrm{rad}}(r)\\r/K\le a\le B}}
        \frac{\mu(a)a}{\varphi(a)}
   \sum_{\substack{1\le k\le aK/r\\(k,a)=1}}
           \frac{\mathop{\mathrm{Re}}\widehat\nu(kr/a)}{k}
                         \ \ge\ 2P-o(n) .}                          \tag{1}
~~~

Here $\mu(a)$ is the Möbius function. Every frequency $j=kr/a$
in (1) gives a power $x^j$ of exact order $a$. In particular

~~~math
    \max_{j\ {\rm in}\ (1)}|\widehat\nu(j)|
                    \ge \frac{(2-o(1))P}{B(1+\ln B)} .
~~~

Indeed $\phi a/(r\varphi(a))\le1$ and the inner harmonic sum is at
most $1+\ln B$. There are at most $B^2$ terms. The proof also allows
$K=\lfloor ns\rfloor$ to be decreased as specified below.

## The density from the determinant excess

Let $d=\deg G$, $H=\ln M(G)$ and $X=S-nH$. Write $`E_G(l)`$ for the
log volume of the coefficient vectors of the first $l$ shifts of $G$
minus $lH$. By [the slope argument](a-finite-abel-test-at-the-last-whole-block.md#a-slope-forced-by-the-last-block),

~~~math
           s\to0,\quad H\sim s,\quad
           E_G(n)+d\ln(1/s)\ll X=o(ns).
~~~

The increments of $`E_G`$ are nonincreasing, so $`E_G(3n)\ll X`$.
Furthermore

~~~math
                 2P\le\ln|\mathop{\mathrm{Res}}(G,\Phi_r)| .            \tag{2}
~~~

To see nonvanishing, recall that $G$ is the gcd of the rows of
the minimizing lattice at threshold $\lambda=\ln\sqrt2$ at width $n$.
The fitting multiples of $G$ are admissible since $G(x)=0$ modulo $p$.
They have cost at most $`nH+E_G(n)+\lambda d=O(S)=o(n)`$. Thus the
minimizer has rank $n-o(n)$ and log determinant $o(n)$. If $`\Phi_r`$
divided $G$ these rows would annihilate a list of $n$ distinct roots
of unity, contrary to the [cycle estimate (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle).
Since $H\to0$, each irreducible factor of $G$ is reciprocal up to
sign by [the small-measure criterion](a-lower-bound-for-every-small-endpoint-deficit.md#a-contracting-observation).
Hence both $x$ and $x^{-1}$ are roots modulo $p$, and they are
distinct eventually. The resultant is divisible by $p^2$ by the
rank loss in the Sylvester matrix, proving (2).

Let $`V(u)=-\ln|1-e^{2\pi i u}|`$ and
$`\widehat\nu(j)=\int_0^1\nu(u)e^{-2\pi i ju}\,du`$.
Use the [circle argument (3)–(5)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential)
at shift count $3n$. It gives the density in the statement with

~~~math
 \begin{aligned}
    \ln|G(e^{2\pi i u})|
        &\le H+O(X/n)-V*\nu(u),
    \\ \sum_{j\ge1}\frac{|\widehat\nu(j)|^2}{j}
        &\ll X,\qquad
    \sum_{j\ge1}|\widehat\nu(j)|^2\ll nd .
 \end{aligned}                                                       \tag{3}
~~~

For clarity, fold each exterior root to the inverse conjugate and
contract the resulting list by a common factor tending to one from
below. At every contraction the cited estimate gives a density
$\rho$ of mass $3n$ between zero and $3n+d$. Take $\nu=3n+d-\rho$
at this stage. In the notation there the contracted log modulus
including the exterior constant $H$ is
$`H+\int h-h-V*\nu`$, with $h\ge0$. The quantity
$`3n\int h+\tfrac12\sum_{j\ge1}|\widehat\nu(j)|^2/j`$
is at most the corresponding excess plus $d/2$. This upper bound tends
to $`E_G(3n)+d/2`$. Take any weak limit of the bounded
densities for each fixed input. The same cap and mass bounds hold,
the energy bound passes to the limit by finite partial sums, and
$`V*\nu`$ converges pointwise since $V$ is integrable and the densities
are uniformly bounded. This proves the first two estimates of (3).
The last follows by Parseval and the cap. Any such limiting density
works for (1).

## A bound with a free cutoff

We give the error estimates also for arbitrary $r$ and $1\le K\le n$.
Sum (3) on primitive $`r`$th roots. The potential has an absolutely
convergent Fourier series by Cauchy–Schwarz and the last bound in (3).
Since $`\widehat V(j)=1/(2|j|)`$ for $j\ne0$, (2) gives

~~~math
 2P\le \phi(H+O(X/n))-
               \sum_{j\ge1} c_r(j)\frac{\mathop{\mathrm{Re}}\widehat\nu(j)}j ,
~~~

where $`c_r(j)`$ is the Ramanujan sum. By the [elementary divisor
estimate (3)](a-short-list-of-frequencies-for-the-cyclotomic-resultant.md#a-finite-cutoff-by-the-angular-counts)
we have $`\sum_{j\le t}|c_r(j)|^2\le e t\phi`$. Summing over dyadic
intervals above $K$ gives $`\sum_{j>K}|c_r(j)|^2/j^2\ll\phi/K`$.
Thus the absolute contribution of the tail is

~~~math
                              O\left(\sqrt{nd\phi/K}\right).        \tag{4}
~~~

At $\phi\le Cn$ the mean term is $o(n)$, and (4) is $o(n)$ for
any $K$ with $d=o(K)$. This includes the stated choice, since
$d\ln(1/s)\ll X=o(ns)$.

### A tail estimate on the prime divisors

Write $a=r/(r,j)$, so $`c_r(j)=\mu(a)\phi/\varphi(a)`$. For any $v\ge3$
with $\ln v\le L/2$ we claim

~~~math
 \sum_{\substack{j\le K\\a>\exp(vL)}}\frac{|c_r(j)|^2}{j}
                \ll \phi L \exp(-v\ln v+O(v)).                       \tag{5}
~~~

As $j=kr/a$ with $(k,a)=1$ and $K\le r$, the left side is at most

~~~math
     \frac{\phi^2}{r}
     \sum_{\substack{a\mid\mathop{\mathrm{rad}}(r)\\a>\exp(vL)}}
                      \frac{a(1+\ln a)}{\varphi(a)^2}.
~~~

Set $\sigma=(\ln v)/L$. The Euler product satisfies

~~~math
 \sum_{a\mid\mathop{\mathrm{rad}}(r)}\frac{a^{1+\sigma}}{\varphi(a)^2}
      \ll \frac r\phi\exp(O(v)).
~~~

Indeed its value at $\sigma=0$ is at most $er/\phi$ by the same
product as in the divisor estimate. The log of the ratio is at most
$`4\sum_{\ell\mid r}(\ell^\sigma-1)/\ell`$, summing over prime factors.
For $\ell\le\ln r$ use convexity on the interval $[0,L]$ to get
$\ell^\sigma-1\le(v-1)(\ln\ell)/L$. Also
$`\sum_{\ell\le y,\ \ell\ {\rm prime}}(\ln\ell)/\ell\ll\ln y`$
by counting multiples of each prime in $\lfloor y\rfloor!$.
For the at most $(\ln r)/L$ larger prime divisors, each term is
at most $v/\ln r$. This proves the product bound. Finally,
$1+\ln a\ll L a^{1/L}$ and on the specified tail
$a^{1/L-\sigma}\le\exp(-v\ln v+v)$. This proves (5).

By (3) and Cauchy–Schwarz, deleting the terms of (5) from the
frequency sum loses at most

~~~math
                 O\left(\sqrt{X\phi L\exp(-v\ln v+O(v))}\right).     \tag{6}
~~~

Take $v=(1+\eta)\ln L/\ln\ln L$. Then
$\exp(-v\ln v+O(v))=L^{-1-\eta+o(1)}$. Under $\phi\le Cn$,
(6) is $o(n)$. Together with (4) and the grouping $j=kr/a$, this
proves (1).

More generally, whenever $\phi H=O(n)$, the mean term is
$\phi H+o(n)$ and (6) is still $o(n)$ for this $v$, since
$X=o(ns)$ and $H\sim s$. One may take $K=n$ in (4), giving
$O(\sqrt{d\phi})=o(n)$. In particular if $\phi H\le(2-\epsilon)P$,
the same signed expression with $K=n$ must be at least
$\epsilon P-o(n)$. The argument provides no uniform cancellation
among the retained terms.

## The excess forced by a shortfall in the resultant

Still assume $D\to0$. Put

~~~math
    T=\ln(1/s),\qquad y=\frac{\phi s}{n},\qquad Z=\frac{\phi L}{n},
    \qquad L=\ln\ln r .
~~~

For any fixed $`0<\epsilon<2`$, if $\phi H\le(2-\epsilon)P$, then

~~~math
 \boxed{\displaystyle
 X\gg_\epsilon \frac{n^2}{\phi L}
       \frac{T}{s^{4/3}}\left(1+\ln^+(1/y)\right).}                 \tag{7}
~~~

Here $\ln^+ u=\max(0,\ln u)$. The margin on $\phi H$ is necessary
for this argument. It holds eventually whenever $\phi=O(n)$.
The point is to charge the restriction on the order to the excess
$X=S-nH$, which is $o(S)$ at this boundary.

### A direct Fourier bound

There is a shorter estimate retaining the actual prime divisors.
Put $`A_r=1+\sum_{\ell\mid r,\ \ell\ {\rm prime}}\ln(\ell)/\ell`$.
Then under the same margin,

~~~math
                 X\gg_\epsilon \frac{n^2}{\phi A_r},
                           \qquad A_r\ll L .                        \tag{8}
~~~

Indeed use $K=n$ and retain the whole sum up to $K$. The grouping
in (5) bounds its second moment by

~~~math
 \sum_{j\le n}\frac{|c_r(j)|^2}{j}
 \le \frac{\phi^2}{r}
       \sum_{a\mid\mathop{\mathrm{rad}}(r)}
                 \frac{a(1+\ln a)}{\varphi(a)^2}
 \ll \phi A_r .
~~~

The weights factor, with total mass at most $er/\phi$. After
normalization the probability of including $\ell$ is at most
$\ell/(\ell-1)^2\le4/\ell$, proving the log moment bound.
The estimates on small and large prime divisors used in (5) give
$`A_r\ll L`$, using also $`\sum_{\ell\mid r,\ \ell\ {\rm prime}}\ln\ell\le\ln r`$ for
the primes above $\ln r$. Since $\phi H=O(n)$, the errors from
the mean and the tail are $o(n)$ as above. The retained sum
must therefore have absolute value at least $\epsilon P-o(n)$.
Cauchy–Schwarz with (3) gives (8).

### Keeping the actual degree in the divisor estimate

To prove (7), choose the nontorsion unit $\alpha$ through $x$ from
the [full-width lift (1)](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement)
with its block parameter $\lfloor(\ln2)/(2s)\rfloor$. This is
the same initial gcd $G$ as in (2). With $`d_0=\deg\alpha`$ and
$`H_0=\ln M(\alpha)`$, that theorem gives

~~~math
             d_0\ll Xs^{1/3}/T,\qquad H_0\le H\sim s.               \tag{9}
~~~

We have $n\le r\le n^2$ eventually. In fact
$s\gg(\ln\ln n/\ln n)^3$ by the [bounds after (1) of the finite Abel test](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average),
so $\phi=O(n/s)$, and $r/\phi\ll L\ll\ln n$ by the usual
totient estimate and $`r<p`$. In particular $L\sim\ln\ln n$.

We first have $`d_0 L\gg_\epsilon n`$. Otherwise take a subsequence
on which $`d_0 L=o(n)`$. The [whole-resultant estimate (4)](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#a-bound-for-the-whole-resultant)
applies to the minimal polynomial of $\alpha$ since
$\phi s=O(n)$ and $`H_0\le(1+o(1))s`$. It yields
$`2P\le\phi H_0+o(n)`$, contrary to the fixed margin.
We strengthen this degree lower bound for small $y$.

Use the [resolvent on the prime divisors](../2026-12-21/a-resolvent-on-the-divisors-of-the-order-for-ordinary-binary-sums.md#a-bound-using-the-actual-prime-divisors)
with a parameter depending on $`d_0`$. In its notation,

~~~math
 B_r(u)=\sum_{a\mid\mathop{\mathrm{rad}}(r)}
          \frac1{\varphi(a)}\frac{u}{u+\lambda_a},\qquad
 \lambda_a=\sum_{\ell\mid a,\ \ell\ {\rm prime}}
                          \frac{\ell\ln\ell}{\ell-1}.
~~~

We claim that for $`u=c n/d_0`$ with a sufficiently small absolute
$c>0$,

~~~math
                        \frac{rs}{n}\gg B_r(u).                      \tag{10}
~~~

Here $u\to\infty$ by (9). We spell out the transfer so that a
possible degree drop at the $`r`$th power does not change the
degree in $u$.

Let $d'=\deg(\alpha^r)$ and $`e_0=d_0/d'`$. The log measure of
$\alpha^r$ is $`rH_0/e_0`$ by counting conjugates. Its reduction
is one, so the nonzero norm of $\alpha^r-1$ gives
$`P\le d'\ln2+rH_0/e_0`$. Hence $`e_0\ll r/\phi\ll L`$, since
$`d'\le d_0=o(n)`$ and $`\phi H_0=O(n)`$. Thus
$`d'\gg_\epsilon n/L^2`$.

Take $k=\lfloor n^{1/8}\rfloor$. By the [short polynomial
construction (6)](../2026-12-21/a-resolvent-on-the-divisors-of-the-order-for-ordinary-binary-sums.md#a-short-polynomial-with-these-multiplicities)
there is a nonzero integral polynomial $F$ with

~~~math
   \Phi_r^k\mid F,\qquad \deg F\le 3kr/B_r(u),\qquad
                            \ln\|F\|_1\ll ku .
~~~

Here $`\|\cdot\|_1`$ is the coefficient one-norm. Use the
[twists from the whole-resultant argument](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#a-bound-for-the-whole-resultant),
all $`b`$th roots of unity $\xi$ for

~~~math
            b=r\Big/\prod_{\substack{\ell\mid r,\ \ell\ {\rm prime}
                                  \\ \ell\le\ln r/L}}\ell .
~~~

Then $b=r n^{-o(1)}$, and for any primitive $`r`$th root $\tau$
all but $o(b)$ twists keep $\tau\xi$ primitive. Indeed the product
removed has logarithm $O((\ln r)/L)$ by the prime number theorem.
The excluded primes in the product retain their full prime-power
orders, and the sum of reciprocal primes dividing $r$ above the
cutoff is $o(1)$ by Mertens' theorem through $\ln r$ and the count
of larger prime factors.

For each conjugate $`\alpha_i`$, at most $\deg F/d'=o(b)$ twists
give zero. The number is independent of $i$ by Galois symmetry,
and using one conjugate for each distinct $`r`$th power gives
disjoint sets of twisted values. Take the product of all nonzero
$`F(\alpha_i\xi)`$ over conjugates and twists, a nonzero rational
integer. Its log absolute value is at most
$`b(d_0\ln\|F\|_1+H_0\deg F)`$. On the other hand choose the
$`r`$th root $\tau$ in $`\mathbb Z_p`$ reducing to $x$, which exists
since $r\mid p-1$. In an algebraic closure of $`\mathbb Q_p`$,
normalize $`v_p(p)=1`$. The minimal polynomial evaluated at $\tau$
is nonzero and divisible by $p$, so
$`\sum_i v_p(\alpha_i-\tau)\ge1`$. For each $i$, at least
$(1-o(1))b$ twists both survive and keep $\tau\xi$ primitive,
giving $`v_p(F(\alpha_i\xi))\ge k v_p(\alpha_i-\tau)`$.
Consequently

~~~math
            (1-o(1))P\ll d_0 u+\frac{H_0 r}{B_r(u)} .
~~~

The implied constant is absolute. Choose $c$ small enough to absorb
the first term. Since $`H_0\le(1+o(1))s`$, this proves (10).

The [lower bound (8) for the resolvent](../2026-12-21/a-resolvent-on-the-divisors-of-the-order-for-ordinary-binary-sums.md#extracting-the-logarithmic-gain)
now gives

~~~math
          y\gg
           \begin{cases}
               1,&u\ge L,
               \\ (u/L)(1+\ln(L/u)),&1\le u\lt L .
           \end{cases}
~~~

The replacement of $\ln\ln(3r)$ by $L$ changes only absolute
constants. For sufficiently small $y$ we have $u/L\ll y$ and
then $u/L\ll y/(1+\ln(1/y))$. For larger $y$ use
$`d_0L\gg_\epsilon n`$ as above. Together,

~~~math
              d_0\gg_\epsilon
                    \frac{n}{yL}(1+\ln^+(1/y)).
~~~

Combine this with (9) to obtain (7).

## A lower bound on the last whole block deficit

Here is the implication for the original two counts. Uniformly
for all sufficiently large eligible inputs, with $Z=\phi L/n$,

~~~math
 \boxed{\displaystyle
          D\gg \min\left\{\frac n\phi,
                 \left(\frac{\ln(2+Z)}{1+Z}\right)^{3/10}\right\}.}    \tag{11}
~~~

For any fixed $`0<\gamma<10/7`$ we have the stronger bound

~~~math
 \boxed{\displaystyle
     Z\le L^{10/7-\gamma}
         \quad\Longrightarrow\quad
     D\gg_\gamma \left(\frac{\ln^2(2+Z)}{1+Z}\right)^{3/10}.}           \tag{12}
~~~

In particular for $\phi\le Cn$ this gives
$`D\gg_C ((\ln L)^2/L)^{3/10}`$.
The [earlier bound (1) for the initial rate](../2026-12-21/a-resolvent-on-the-divisors-of-the-order-for-ordinary-binary-sums.md)
gives the power $3/7$ through $D\ge S/P$. Here the later count
charges the excess as well. By (1) of the [finite Abel test](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average)
the same lower bounds hold for the distance of its average above $1/e$.

To prove these uniform bounds it suffices to consider sequences with
$D\to0$, since the right sides are bounded. On such sequences we have

~~~math
          D\ge (1-o(1))\left(\frac SP+\frac XS\right).                \tag{13}
~~~

Indeed the [last-block projection estimate](a-finite-abel-test-at-the-last-whole-block.md#a-slope-forced-by-the-last-block)
gives
$`S_{Jn}\le JnH+O(X(1+\ln J)+d\ln(eJn/d))`$.
Write $d\ln(eJn/d)=d\ln(eJn/(S s))+d\ln(S s/d)$.
The first term is $O(X)$ by $dT\ll X$ and $J\asymp1/s$, and
the second is at most $S s/e$. Thus
$`S_{Jn}\le J(S-X)+O(XT+S s)`$.
Now $JS\le P$, $JS/P\to1$ and $T=o(J)$, which prove (13).

If $\phi H>P$, then $D\gg s\gg n/\phi$. Otherwise (7) with
$\epsilon=1$ and (13) give

~~~math
      D\gg s+\frac{T(1+\ln^+(1/y))}{Z s^{7/3}}.                      \tag{14}
~~~

These alternatives both force $Z\to\infty$ when $D\to0$.
In (14), if $s>Z^{-1/4}$ then $D\gg s$ suffices for (11).
For smaller $s$ we have $T\ge\tfrac14\ln Z$, and minimizing
$s+(\ln Z)/(Zs^{7/3})$ gives (11).

Finally let $Z\le L^{10/7-\gamma}$ and choose
$`0<\tau<3/10`$ with $`1-1/(10/7-\gamma)<\tau`$.
If $s>Z^{-\tau}$ the bound $D\gg s$ suffices for (12).
Otherwise

~~~math
                 y=\frac{s Z}L
                        \le Z^{1-\tau-1/(10/7-\gamma)} .
~~~

Thus $y\to0$, so $\phi H\le P$ eventually. Both logarithmic
factors in (14) are $`\gg_\gamma\ln Z`$, choosing $\tau$ in
terms of $\gamma$ alone. Minimizing again yields (12).
The bound can still tend to zero and does not give a uniform
positive lower bound for the deficit.
