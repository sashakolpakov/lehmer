# The lattice cost of a binary subset sum average

## A two-sided variational estimate

Use the [binary average at a prime](a-quadratic-gain-for-a-binary-subset-sum-average-at-every-prime.md#two-counts-with-ordinary-binary-digits), now with any $r\le n$ tending to infinity. Thus $p$ is an $n$-bit prime, $x\in\mathbb F_p^\times$, $s=1/4$, and $`\phi(y)=1-4\|y\|`$ in turns. Set

~~~math
 \begin{aligned}
 S(u)&=\sum_{i\lt n}\phi(ux^i/p),\qquad
 f_\epsilon(x)=\sum_{j\lt r}\epsilon_j x^j,\quad \epsilon\in\{0,1\}^r,

 \\ \mathcal W&=\left\{u:2^{-r}\sum_\epsilon S(uf_\epsilon(x))\ge sn\right\},
 \qquad Z=\ln(p/|\mathcal W|).
 \end{aligned}
~~~

All positions start at zero. The estimate holds without any restriction on the order of $x$. For a finite set of positions $I$ take the integer kernel $\Lambda_I$ of evaluation at $x$ modulo $p$ and the cost

~~~math
 C_v(I)=\min_{M\subseteq\Lambda_I}
       \{\ln\det M+v(|I|-\mathop{\mathrm{rank}}M)\}\qquad(v\ge0)
~~~

over sublattices, using Euclidean covolumes in their spans and $\det 0=1$. For a set $A$ of starting positions define

~~~math
       I(A)=A+\{0,\ldots,r-1\},\qquad
       F_v=\min_{\substack{A\subseteq\{0,\ldots,n-1\}
                               \\ |A|=\lceil sn\rceil}} C_v(I(A)).
~~~

Thus a start in the last $r-1$ positions still uses its full window, and $I(A)$ can extend past position $n-1$.

Put $t=\tfrac12\ln r$ and $L=\ln(8r)$. For every fixed $K>0$, uniformly for $n\ge r$ as $r\to\infty$,

~~~math
 \boxed{\quad
 F_{t-(K/2+1)\ln L}-O_K(n/L^K)
       \ \le\ Z\ \le
 \ F_{t+(K+1)\ln L}+O_K(n/L^K).
 \quad}                                                              \tag{1}
~~~

In particular

~~~math
             |Z-F_t|\ll_K \frac{\ln L}{L}F_t+\frac n{L^K}.            \tag{2}
~~~

Indeed $F_v$ is an infimum of affine functions with nonnegative slopes, and $F_0=0$, so $F_v/v$ is nonincreasing on the positive axis. At $r=\lceil n^{2/3}\rceil$ the central parameter is $(\ln n)/3+o(1)$. The factor $1/2$ in $t$ comes from squared distances on one side of the comparison and the Euclidean length of a binary word on the other.

We prove the following more flexible bounds with absolute constants, for $0\le v\le t$ and $w\ge t$.

~~~math
 \begin{aligned}
 F_v-Z &\ll \frac{nL}{r}
     + \frac{n e^{2v}}r\ln^2\!\left(8r(1+v)e^{-2v}\right),

 \\ Z-F_w &\ll (1+w)(1+n\sqrt r\,e^{-w}).
 \end{aligned}                                                       \tag{3}
~~~

At the lower parameter of (1) the squared logarithm in (3) is $O_K((\ln L)^2)$. At the upper parameter $`\sqrt r\,e^{-w}=L^{-K-1}`$. These substitutions give (1).

## The cost of an enlarged set of starts

If a nonempty set $A$ has fewer than $n$ starts it can be enlarged by one adjacent start within $[0,n)$. This adds at most one position to $I(A)$. Adding one position increases the cost by at most $v$, by padding the original minimizing lattice with a zero column. In particular adding $q$ starts successively this way costs at most $qv$.

For $T>1$ use the [periodized Gaussian and its mass](a-quadratic-gain-for-a-binary-subset-sum-average-at-every-prime.md#gaussian-mass-at-two-widths)

~~~math
 g_T(y)=\sum_{l\in\mathbb Z} e^{-\pi T^2(y-l)^2},\qquad
 R_T(I)=\mathbb E_{u\bmod p}\prod_{i\in I}g_T(ux^i/p).
~~~

Write $\rho_T(M)=\sum_{a\in M}e^{-\pi|a|^2/T^2}$. For $m=|I|\le2n$ the same Fourier expansion and Poisson summation give

~~~math
                 R_T(I)=T^{-m}\rho_T(\Lambda_I)\ge e^{-C_{\ln T}(I)} .
                                                                         \tag{4}
~~~

For the other direction fix $0<\eta\le1/2$, let $\ell=\ln(8/\eta)$ and take $T=C e^v\sqrt\ell$ for a sufficiently large absolute constant $C$. Then

~~~math
                      R_T(I)\le\exp(-C_v(I)+O(n\eta)).                \tag{5}
~~~

Here are the details of the change of scale. Choose a minimizing sublattice $M$ at $\ln a$ with $a=T/(4\sqrt\ell)$, let $k$ be its codimension and let $J$ be the projection of $\Lambda_I$ onto the orthogonal complement of the span of $M$. The [minimizer property and stable Gaussian bound (4)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) apply to $aM^\vee$ and $J/a$, with the dual in the span. Bounding the masses of the fibers by the centered one and using Poisson summation gives

~~~math
 \begin{aligned}
 R_T(I)&\le (T^{-k}/\det M)\rho_{1/T}(M^\vee)\rho_T(J),

 \\ \rho_{1/T}(M^\vee)&\le(1-e^{-8\ell/\mathrm e})^{-m}
                                  \le \exp(O(n\eta)),

 \\ \rho_T(J)&\le(T/a)^k\rho_a(J)
                 \le (T/a)^k(1-e^{-1/(2\mathrm e)})^{-k}.
 \end{aligned}
~~~

For the last line $J$ has rank $k$ since $\Lambda_I$ has full rank. Poisson summation makes $\rho_T(J)/T^k$ nonincreasing in $T$. Take $C$ large enough that $a(1-e^{-1/(2\mathrm e)})\ge e^v$. Testing $M$ at $v$ now gives (5).

## Keeping the union of all good windows

Let $0\le v\le t$ and use

~~~math
                 \eta=\frac{e^{2v}}{r(1+v)},\qquad \ell=\ln(8/\eta).
~~~

Here $1/r\le\eta\le1/(1+t)=o(1)$. The [odd Fourier expansion](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count) of $\phi$ has positive weights $8/(\pi^2 k^2)$ of sum one. For each $u\in\mathcal W$ discard the harmonics beyond $1/\eta$ at cost $O(n\eta)$ in the sum. Averaging a harmonic over the binary digits factors its complex exponential. Taking absolute values, some $1\le k\le1/\eta$ has

~~~math
         \sum_{i\lt n}\prod_{j\lt r}|\cos(\pi k u x^{i+j}/p)|
                                             \ge sn-O(n\eta).
~~~

Let $A$ consist of the starts where the product is at least $\eta$, retaining any $\lceil sn\rceil$ if there are more. Thus $sn-O(n\eta)\le |A|\le\lceil sn\rceil$. At every retained start,

~~~math
             \sum_{j\lt r}\|k u x^{i+j}/p\|^2\ll\ell
~~~

by $`|\cos(\pi y)|\le e^{-2\|y\|^2}`$. A minimal subcover of $I=I(A)$ by the retained windows has multiplicity at most two. If three windows cover one site, the two extreme ones already cover the middle one. The subcover therefore has at most $2|I|/r\le4n/r$ members, so

~~~math
                        \sum_{i\in I}\|k u x^i/p\|^2\ll n\ell/r .      \tag{6}
~~~

There are at most $\exp(O(nL/r))$ choices for $I$ and $k$ together. Indeed a subcover is determined by a subset of at most $4n/r$ of the $n$ starts, and $k\le r$. Use the binomial sum bound and $n\ge r$. Fix a pair accounting for at least the reciprocal fraction of $\mathcal W$. Multiplication by $k$ permutes the residues. Retaining the nearest term at each site of the Gaussian product and using (6) gives

~~~math
           R_T(I)\ge \exp(-Z-O(nL/r+T^2n\ell/r)).
~~~

Apply (5) with $T=C e^v\sqrt\ell$. The set $A$ associated with any one of these witnesses for $I$ can be enlarged to $\lceil sn\rceil$ starts at cost $O(vn\eta)$. Consequently

~~~math
 F_v\le C_v(I)+O(vn\eta)
      \le Z+O\left(nL/r+n(1+v)\eta+n e^{2v}\ell^2/r\right),
~~~

which proves the first bound in (3).

## Controlling entire binary readings with one Gaussian

Fix a nonempty $I$ and weight the residues by $\prod_{i\in I}g_U(ux^i/p)$, normalized to a probability measure, for $U>1$. Under these weights, for every $b\in\mathbb Z^I$,

~~~math
        \mathbb E_{\rm wt}
        \left\|\sum_{i\in I} b_i ux^i/p\right\|
                           \le\frac{|b|_2}{\sqrt{2\pi}\,U}.            \tag{7}
~~~

Indeed expand the product by choosing integer translates in each coordinate. The resulting lifted vector $Y$ has mass proportional to $e^{-\pi U^2 |Y|_2^2}$ on the lattice

~~~math
         \mathbb Z^I+\mathbb Z(x^i/p)_{i\in I}=\Lambda_I^\vee .
~~~

There are exactly $p$ distinct cosets of $\mathbb Z^I$ since $x\ne0$. The dual of the displayed lattice is the evaluation kernel, proving the identification. Completing the square and bounding the mass of a translate by the centered mass gives, for every real $z$,

~~~math
          \mathbb E e^{z\langle b,Y\rangle}
                      \le e^{z^2 |b|_2^2/(4\pi U^2)}.
~~~

The second moment bound at zero, followed by Cauchy–Schwarz and reduction modulo one, gives (7).

Take $U=e^w$. We may assume $U\ge64\sqrt r$, since otherwise $Z\le\ln p\le n\ln2$ suffices for (3). Choose a minimizing $A$ for $F_w$ and adjoin

~~~math
                         q=\lceil 8n\sqrt r/U\rceil
~~~

adjacent starts successively. There is room since $q\le n/8+1$. For the resulting $A'$ use $I=I(A')$, so $C_w(I)\le F_w+qw$. Every reading at a start in $A'$ uses a binary coefficient vector supported in $I$ of Euclidean norm at most $\sqrt r$. By (7) its expected $\phi$ is at least $`1-4\sqrt r/(\sqrt{2\pi}\,U)`$. Every reading at a remaining start has nonnegative expectation since the Gaussian weight and that reading both have nonnegative Fourier coefficients as functions of $u$.

Thus the weighted expectation of the binary average exceeds $sn$ by at least $n\sqrt r/U$. The score is at most $n$, so the weighted probability of $\mathcal W$ is at least $\sqrt r/U$. Finally $g_U(y)\le g_U(0)=1+O(e^{-\pi U^2})$ by Fourier positivity. Using (4) to return to uniform measure gives

~~~math
         Z\le F_w+qw+\ln(U/\sqrt r)+O(n e^{-\pi U^2}),
~~~

which proves the second bound in (3).
