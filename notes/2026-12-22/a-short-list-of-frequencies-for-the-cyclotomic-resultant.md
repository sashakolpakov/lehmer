# A short list of frequencies for the cyclotomic resultant

Let $p$ be an $n$-bit prime and let $x$ have order $r\ge n$ in
$`\mathbb F_p^\times`$. Take the [mean unmatched fraction at half the
positions](matching-at-half-the-positions-and-the-entropy-of-210-roots.md#a-single-test-with-no-sampling-parameter)
$`\delta=d_{\lfloor n/2\rfloor}`$. Suppose that, along a sequence with
$n\to\infty$,

~~~math
                  \delta\to0,\qquad \varphi(r)\le C n
~~~

for fixed $C$. The order then satisfies $r/n\to\infty$.

Take a nontorsion irreducible factor $P$ through $x$ of the polynomial
in [the endpoint leverage bound (1)–(3)](the-endpoint-leverage-and-angular-clusters-at-half-density.md#the-finite-determinant).
Write $d=\deg P$, $H=\ln M(P)$, and for the roots $`\alpha_i`$ of $P$ put

~~~math
     z_i=e^{-|\ln|\alpha_i||}\frac{\alpha_i}{|\alpha_i|},\qquad
     b_j=\sum_{i=1}^d z_i^j .
~~~

The $`b_j`$ are real, and include the radial damping on both sides of
the circle. Let $L=\ln\ln r$. Fix any $\eta>0$ and set

~~~math
                    B=\exp\left((1+\eta)\frac{L^2}{\ln L}\right).
~~~

## The necessary inequality

Uniformly for all integers $1\le K\le n$ we have

~~~math
 \boxed{\begin{aligned}
 2\ln p
 &\le \ln|\mathop{\mathrm{Res}}(P,\Phi_r)|
 \\ &\le -\frac{\varphi(r)}r
    \sum_{\substack{a\mid\mathop{\mathrm{rad}}(r)\\r/K\le a\le B}}
       \frac{\mu(a)a}{\varphi(a)}
       \sum_{\substack{1\le k\le aK/r\\(k,a)=1}}\frac{b_{kr/a}}k
 \\ &\qquad + O_C\left(n\delta\sqrt{n/K}+n\delta^2\right)
                   + O_{C,\eta}\left(n(\ln r)^{-\eta/3}\right) .
 \end{aligned}}                                                     \tag{1}
~~~

In particular for any fixed $\epsilon>0$ one may take
$K=\lceil A n\delta^2\rceil$ with $A$ sufficiently large in terms of
$C,\epsilon$. The signed expression on the right must then be at least
$(2-\epsilon)\ln p$ for large inputs. All its frequencies have the
form $kr/a$ with the exact order of $x^{kr/a}$ equal to $a$, where

~~~math
                  \frac{r}{2A n\delta^2}\le a\le B .
~~~

There are at most $B^2=n^{o(1)}$ terms. Indeed
$\varphi(r)\ge\sqrt{r/2}$ gives $\ln r\asymp\ln n$, and
$n\delta^2\to\infty$ by the [half-density estimate](matching-at-half-the-positions-and-the-entropy-of-210-roots.md#a-single-test-with-no-sampling-parameter).
For $`0<\epsilon<1`$ it follows that at least one of those powers
has a large signed sum over the conjugates,

~~~math
             |b_{kr/a}|\ge \frac{\ln p}{B(1+\ln B)}
                                  =n^{1-o(1)} .
~~~

Indeed $(\varphi(r)/r)(a/\varphi(a))\le1$ for $a\mid r$, and for
each $a$ the inner harmonic sum is at most $1+\ln B$. Thus even when
the original order is large, the necessary contribution comes from
a short list of powers with much smaller orders. Bounding that
signed sum remains open.

## A finite cutoff by the angular counts

For the moment let $P$ be any monic polynomial with nonzero roots and
no common root with $`\Phi_r`$. Retain the notation above, and let $T$
be the sum of squared counts of root arguments in $n$ equal half-open
arcs. Put $\phi=\varphi(r)$ and let $`c_r(j)`$ be the Ramanujan sum over
the primitive $`r`$th roots of unity. We prove for $1\le K\le n$ that

~~~math
 \ln|\mathop{\mathrm{Res}}(P,\Phi_r)|
 \le \phi H-\mathop{\mathrm{Re}}\sum_{1\le j\le K}\frac{c_r(j)b_j}j
             +\frac{d\phi}{2n}+O\left(\sqrt{\frac{nT\phi}{K}}\right). \tag{2}
~~~

For $`|z|\le1`$ and $`0<\lambda<1`$,

~~~math
       |1-\lambda z|^2-\lambda |1-z|^2
                   =(1-\lambda)(1-\lambda |z|^2)\ge0.
~~~

For a unit complex number $\xi$,
$`|\alpha_i-\xi|=\max(1,|\alpha_i|)|1-z_i\bar\xi|`$.
Take $\lambda=e^{-1/n}$ and sum the logarithms over all primitive
$\xi$ and all $i$. The absolutely convergent log series gives

~~~math
 \ln|\mathop{\mathrm{Res}}(P,\Phi_r)|
 \le \phi H+\frac{d\phi}{2n}
        -\mathop{\mathrm{Re}}\sum_{j\ge1}e^{-j/n}\frac{c_r(j)b_j}j .
~~~

Two mean squares control the cutoff. First, for every $J\ge1$,

~~~math
 \sum_{1\le j\le J}|c_r(j)|^2
 \le \frac{J\phi^2}r\sum_{a\mid\mathop{\mathrm{rad}}(r)}
                                      \frac{a}{\varphi(a)^2}
 = J\phi\prod_{\ell\mid r,\ \ell\ {\rm prime}}
                  \left(1+\frac1{\ell(\ell-1)}\right)\le eJ\phi .    \tag{3}
~~~

Indeed $a=r/(r,j)$ gives $`c_r(j)=\mu(a)\phi/\varphi(a)`$ by
inclusion-exclusion, and there are at most $Ja/r$ possible $j$ for
that $a$. The last bound follows by summing $1/(l(l-1))$ over all
integers $l\ge2$.

Second, for integers $N\ge n$,

~~~math
                         \sum_{j=1}^N |b_j|^2\ll NT .                \tag{4}
~~~

To see this, subdivide each of the $n$ arcs into $\lceil N/n\rceil$
equal arcs $I$. Their lengths are comparable to $1/N$ and the squared
counts can only decrease in sum. For a polynomial
$`F(z)=\sum_{j=1}^N f_j z^j`$ we have

~~~math
                   \sum_I \sup_{\arg z\in I,\ 0<|z|\le1}|F(z)|^2
                                    \ll N\sum_j|f_j|^2 .             \tag{5}
~~~

Here is a proof including the variable radii. Set
$`g(t)=\sup_{|s|\le2\pi/N}|F(e^{i(t+s)})|`$. The fundamental theorem of
calculus bounds $g$ by $`|F(e^{it})|`$ plus the integral of the absolute
angular derivative over the centered arc of radius $2\pi/N$.
By the triangle inequality in $L^2$ and Parseval,
$`\|g\|_2\ll\|F\|_2`$, since that derivative has norm at most
$`N\|F\|_2`$. For every $t\in I$ and every $\arg z\in I$, Poisson
integration after translating by $\arg z-t$ bounds $`|F(z)|`$ by
$`P_{|z|}g(t)`$ in the open disk and by $g(t)$ on the boundary.
The former is at most the centered maximal function of $g$ by radial
monotonicity of the kernel in angular distance. Integrating over
$I$, summing and using the [circle maximal estimate in the cluster
proof](the-endpoint-leverage-and-angular-clusters-at-half-density.md#counting-roots-near-a-short-arc)
proves (5). Cauchy–Schwarz over the arcs now bounds
$`|\sum_i F(z_i)|`$ by $`O(\sqrt{NT}\,\|F\|_2)`$. Duality gives (4).

On $j\le K$ the correction to remove the exponential weight is at most

~~~math
             n^{-1}\sum_{j\le K}|c_r(j)b_j|
                         \ll n^{-1}\sqrt{K\phi\, nT}
~~~

by (3) and (4). On each remaining block $`J<j\le 2J`$ with $J=2^l K$,
the contribution in absolute value is at most

~~~math
       O\left(e^{-J/n}\sqrt{\phi T\max(n,2J)/J}\right).
~~~

Summing the geometric bound up to $n$ and the exponential tail
thereafter proves (2).

## Removing large denominators

Return to the irreducible $P$ in the statement. Now $d\le n$ and
$H=o(1)$. The discriminant gives

~~~math
                    \sum_{j\le n}\frac{|b_j|^2}j\ll n\ln n .        \tag{6}
~~~

Indeed the same sum over all positive $j$ with an additional weight
$e^{-j/n}$ is

~~~math
                  -\sum_{i,l}\ln|1-e^{-1/n}z_i\bar z_l| .
~~~

The diagonal contributes at most $d\ln(2n)$. For $i\ne l$,

~~~math
    |1-z_i\bar z_l|\ge
        \frac{|\alpha_i-\alpha_l|}
        {\max(1,|\alpha_i|)\max(1,|\alpha_l|)} .
~~~

When the radii straddle one this is equality. For two points inside
the disk use $`|1-z\bar w|^2-|z-w|^2=(1-|z|^2)(1-|w|^2)`$, and for
two outside reflect both into it. The damping inequality used in (2)
therefore bounds the off-diagonal contribution by
$`2(d-1)H+d(d-1)/(2n)-\ln|\mathop{\mathrm{disc}}P|`$. The last term is
nonpositive since $P$ is integral and separable. The weight for
$j\le n$ is at least $1/e$, giving (6).

For $a=r/(r,j)$ we have $j=kr/a$ with $(k,a)=1$. Since $K\le n\le r$,
the harmonic sum over these $k$ up to $aK/r$ is $O(\ln(2a))$.
Consequently

~~~math
 \sum_{\substack{j\le K\\r/(r,j)>B}}\frac{|c_r(j)|^2}j
   \ll\frac{\phi^2}r
           \sum_{\substack{a\mid\mathop{\mathrm{rad}}(r)\\a>B}}
                       \frac{a\ln(2a)}{\varphi(a)^2}
   \le \phi\exp\big(-(1+\eta)L+o_\eta(L)\big).                      \tag{7}
~~~

For the last estimate put
$\sigma=(\ln L-2\ln\ln L)/L$, eventually between $1/L$ and $1/2$.
The Euler product satisfies

~~~math
       \sum_{a\mid\mathop{\mathrm{rad}}(r)}
                  \frac{a^{1+\sigma}}{\varphi(a)^2}
       \le \exp\left(4\sum_{\ell\mid r,\ \ell\ {\rm prime}}
                                       \ell^{-1+\sigma}\right)
       = \exp(o(L)).
~~~

For primes through $\ln r$, the sum in the exponential is
$O(e^{\sigma L}\ln L)=o(L)$ since
$`\sum_{\ell\le\ln r,\ \ell\ {\rm prime}}1/\ell \le e\ln\zeta(1+1/L)\le e\ln(1+L)`$ by the Euler product.
There are at most $(\ln r)/L$ larger prime divisors, giving a further
$O(e^{\sigma L}/L)$. Use $\ln(2a)\ll L a^{1/L}$ and multiply the
Euler product by $O(L)B^{-\sigma+1/L}$ to prove (7).
By Cauchy–Schwarz, (6) and (7) bound the part removed from (2) by

~~~math
             O_C\left(n\exp(-\eta L/2+o_\eta(L))\right)
                    \ll_{C,\eta} n(\ln r)^{-\eta/3}.
~~~

Finally the [endpoint bounds](the-endpoint-leverage-and-angular-clusters-at-half-density.md#the-finite-determinant)
give $T,d\ll n\delta^2$ and $H\ll\delta^2$ since we retained a factor.
Equation (2) now gives the upper bound of (1) after grouping by $a$.
The lower bound uses [reciprocity at small log measure](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#an-all-prime-bound-using-divisors-of-the-order).
Both $x$ and $x^{-1}$ are common roots modulo $p$, distinct for
$r>2$. The Sylvester matrix loses at least two ranks modulo $p$,
so its nonzero determinant is divisible by $p^2$. This proves (1).
