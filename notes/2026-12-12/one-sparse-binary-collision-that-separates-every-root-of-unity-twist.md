# One sparse binary collision that separates every root-of-unity twist

Let $\alpha$ be a nontorsion algebraic unit, $d=[\mathbb Q(\alpha):\mathbb Q]$, and $H=\ln M(\alpha)$. Assume $0<H\le(\ln2)/2$ and $\mathbb Q(\alpha^j)=\mathbb Q(\alpha)$ for every positive integer $j$. There is one polynomial $G$ with coefficients in $`\{-1,0,1\}`$ such that

```math
 G(1)=G(\alpha)=0,\quad G'(\alpha)\ne0,\qquad
 G(\zeta\alpha)\ne0\quad\text{for every root of unity }\zeta\ne1.       \tag{1}
```

Its number of nonzero coefficients is $O(d\ln(2d))$ and its degree is $O(d\ln(2d)/H)$, with absolute constants. In particular $G$ is the difference of two equal-size subsets of positions. The weight bound also holds as $H$ tends to zero.

At reductions of $\alpha$ this one word supplies a certificate for all strides simultaneously. On a positive proportion of primes in every sufficiently large dyadic interval there is a reduction $x$ of order greater than $2n^2$, $n=\lceil\log_2 p\rceil$, such that

```math
  \gcd_{\mathbb F_p[Z]}(G(xZ),Z^q-1)=Z-1
       \quad\text{for all }2\le q\le\sqrt p/\ln p,\qquad
  |S_n(x)|\le p^{H/\ln2+o(1)}.                                          \tag{2}
```

The gcd is taken monic. For $q\le n-\deg G$ all $q$ shifts of $G$ fit in the binary word, and their vectors of contributions on residue classes modulo $q$ span the full $(q-1)$-dimensional space of vectors whose coordinates sum to zero.

## A pair of words at measures bounded away from one

First suppose $(\ln2)/16\le H\le(\ln2)/2$. Use words of width $N=\lceil C d\ln(2d)\rceil$ for an absolute $C$ chosen below. The number of ordinary binary endpoints at $\alpha$ is at most $(9N)^d e^{NH}$. Indeed each real or complex archimedean coordinate lies in an interval or disk of radius $N\max(1,|\sigma\alpha|)^{N-1}$. Subdivide the real coordinates, including both parts of each complex place, into cells of side $1/2$. Two distinct algebraic integers cannot occupy the same product cell, since the magnitude of every conjugate of their difference would be less than one. Counting these cells proves the bound. Hence two independent words agree at $\alpha$ with probability at least $e^{-NH}(9N)^{-d}$. For large enough $C$ this exceeds the probability $2^{-N}$ of identical words. Fix a nonzero signed difference $A$ vanishing at $\alpha$.

Among the roots of $A$ there are at most $N$ numbers $\beta=\zeta\alpha$ with $\zeta\ne1$ torsion. None is conjugate to $\alpha$: if $\zeta^q=1$, such an embedding would fix $\alpha^q$, which generates $\mathbb Q(\alpha)$. Also $\mathbb Q(\beta)$ contains $\mathbb Q(\alpha^q)$, whence $\ln M(\beta)\ge H$, since a torsion twist preserves absolute logarithmic height. Thus for each of these numbers, the product of its minimal polynomial with that of $\alpha$ is a monic unit polynomial of log measure at least $2H$. The square of the minimal polynomial of $\alpha$ has log measure $2H$ as well.

For a monic integral unit polynomial of log measure $t$ the probability that an independent fair word difference vanishes modulo it is at most $e^{-NI(t)}$, where $I(t)=v\mathop{\mathrm{arctanh}}v-t$ and $v=\sqrt{1-e^{-2t}}$. This also holds for products and repeated factors. From $I'(t)\ge e^{-2t}$ one obtains $I(2H)\ge (1-e^{-4H})/2>H$ on the indicated compact interval. The strict gap has an absolute positive minimum there, by concavity of $(1-e^{-4H})/2-H$ and its endpoint values. Increase $C$ so that $(N+1)e^{-NI(2H)}<e^{-NH}(9N)^{-d}$ throughout. Removing all the listed simultaneous collisions and the double-root collisions leaves a signed word $B$ with a simple zero at $\alpha$ and a nonzero value at each of the listed $\beta$. Thus $A,B$ have only $\alpha$ as a common root among all $\alpha\zeta$. [Finite binary fiber estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Combining the pair without introducing another torsion twist

For nonzero integer polynomials $A,B$ write $D=\max(\deg A,\deg B)$ and $`L=\max(\|A\|_1,\|B\|_1)`$. If $A(z)B(z)\ne0$ and $A(z)+z^\ell B(z)=0$ at an algebraic number $z$, its absolute logarithmic Weil height $h(z)$ satisfies

```math
                       (\ell-D)h(z)\le\ln L .                            \tag{3}
```

Indeed the projective height of $[A(z):B(z)]$ equals $h(z^\ell)$. At each place bound the maximum of the two evaluations by $\max(1,|z|)^D$, with the extra factor $L$ at archimedean places. Summing normalized logarithms proves (3). Height bounds of this kind underlie gap theorems for lacunary polynomials. [Avendaño, Krick and Sombra, section 2](https://www.maia.ub.edu/~sombra/publications/factorizacion/AvKrSo06.pdf)

All points $z=\zeta\alpha$ have the same height $h(z)=H/d$. Choose an integer $\ell>D+(d/H)\ln L$. Then every zero of $A(T)+T^\ell B(T)$ on this entire torsion orbit is a common zero of $A,B$. The supports of its two terms are disjoint, so it is still a signed word. At $\alpha$ its derivative equals $A'(\alpha)+\alpha^\ell B'(\alpha)$. When $B'(\alpha)\ne0$, at most one $\ell$ is forbidden by simplicity, since $\alpha$ is nontorsion. Use one of the first two allowed integers. With the pair above, this gives a word of degree and weight $O(d\ln(2d))$ in the bounded-measure interval.

## Two consecutive strides for smaller measures

For $0<H<(\ln2)/16$, let $a=\lfloor(\ln2)/(8H)\rfloor$. Both $\alpha^a$ and $\alpha^{a+1}$ have degree $d$, generate the same field as each of their positive powers, and have log measures $aH,(a+1)H$ in the compact interval above. Apply the preceding construction at these two numbers, obtaining words $U,V$ of degree $O(d\ln(2d))$.

The polynomials $A(T)=U(T^a)$ and $B(T)=V(T^{a+1})$ both have simple zeros at $\alpha$. On its torsion orbit, $A(\zeta\alpha)=0$ exactly when $\zeta^a=1$, and $B(\zeta\alpha)=0$ exactly when $\zeta^{a+1}=1$. Their only common zero there is $\alpha$. Their weights are $O(d\ln(2d))$ and their degrees are $O(d\ln(2d)/H)$. A second application of (3) packs them into one signed word of these same orders of weight and degree: the additional gap length is at most $O((d/H)\ln(2d))$. At either measure range, multiply the finished word by $1-T^b$ for $b$ one larger than its degree. This makes the word balanced, doubles its weight, and leaves all zeros and their multiplicities on $\alpha\mu_\infty$ unchanged. This proves (1).

## What the certificate implies in a prime cycle

Fix this word, remove an initial monomial if necessary, and split primes completely in the normal closure containing $\alpha$ and all its roots. The nonzero roots of a signed word are algebraic units. For each root $\beta\ne\alpha$, (1) makes $v=\beta/\alpha$ a nontorsion unit. The absolute norm of $v^j-1$ is a nonzero integer of logarithm at most $O_v(j+1)$. On $[X,2X]$, primes where any such ratio has a reduction of order at most $2\sqrt X/\ln X$ divide the product of these norms through that index. Their number is $O_G(X/(\ln X)^3)$. Apply the same argument to $\alpha$ through $2\lceil\log_2(2X)\rceil^2$ to ensure the order of $x$ is large, and discard the finitely many primes dividing the norm of $G'(\alpha)$. These exclusions preserve the positive dyadic proportion of split primes. Then (2) holds, since every reduced root of $G$ other than $x$ has ratio to $x$ of order greater than the cutoff. The lattice bound above gives the support bound. Finally cyclic shift is diagonalized over $\overline{\mathbb F}_p$ by the $`q`$th roots of unity, and multiplication of a word by $T$ acts as $x$ times this shift on its residue-class vector. This proves the rank assertion. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

In particular Lehmer is equivalent to a uniform positive exponent for ordinary subset sums even if the test is restricted to marks admitting one such certificate. More precisely, use $n=\lceil\log_2 p\rceil$, order greater than $2n^2$, and require that there exist a balanced signed word $G$ of degree at most $n/2$ satisfying $G(x)=0$, $G'(x)\ne0$, and all the gcd tests in (2). Ask for some $\eta>0$ such that $|S_n(x)|\ge p^\eta$ for every such mark outside a density-zero set of primes. A Mahler gap gives this ordinary bound on all eligible marks by the all-prime lifting theorem. Conversely under gap failure, select a nontorsion unit of least degree among those with log measure below any prescribed $0<H_0<\min(\eta\ln2,(\ln2)/2)$. Every positive power of this unit generates its field. Otherwise the norm to the proper power subfield is a nontorsion unit of smaller degree with no larger log measure: its power equals the corresponding power of the original unit raised to the relative degree, so the absolute height scales by that relative degree. Apply (1) and (2). Its fixed word eventually meets the degree cutoff, and its ordinary supports violate the proposed bound on a positive proportion of primes. [All-prime lifting theorem](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

## How often an ordinary collision has the same full ranks

Fix the unit $\alpha$ of (1), and now let $W$ be the difference of two fresh independent fair words of width $n$. On all but a relative-density-zero set of primes splitting in a normal closure of $\mathbb Q(\alpha)$, **conditional on the ordinary collision $W(x)=0$**, the following simultaneous event has probability $1-o(1)$, uniformly in the choice of reduction $x$:

```math
      W'(x)\ne0,\qquad
      \gcd(W(xZ),Z^q-1)=Z-1
                \quad(2\le q\le\sqrt p/\ln p).                         \tag{4}
```

At the fixed positive log-measure $H$, almost every such pair therefore individually realizes all $q-1$ independent directions by its formal cyclic shifts. For a typical long word those shifts need extra positions if realized by ordinary zero-padding. The bounded-width fixed word in (1) realizes all its shifts inside $n$ positions when $q\le n-\deg G$.

First work in characteristic zero at a fixed width. If $W\ne0$ vanishes at $\alpha\zeta$ for a primitive $`j`$th root $\zeta$, then $\varphi(j)\le d n$: the compositum of the fields of $\alpha$ and $\alpha\zeta$ contains $\zeta$. Hence $j\le2(dn)^2$. There are $O((dn)^4)$ candidate roots of unity in total, independently of $W$. For each nontrivial candidate, joint vanishing at $\alpha$ and $\alpha\zeta$ has probability at most $e^{-nI(2H)}$, as in the pair construction. Vanishing to order two at $\alpha$ obeys that bound as well and includes the identically zero word. Divide the union bound by $\Pr[W(\alpha)=0]\ge e^{-nH}(9n)^{-d}$. Since $I(2H)>H$ for $0<H\le(\ln2)/2$, the conditional fraction of collisions failing simplicity or admitting *any* other native torsion twist is $\exp[-n(I(2H)-H)+O_\alpha(\ln(2n))]$.

On $[X,2X]$ there are at most two possible widths $n$. At each reducing prime large enough, $W(x)=0$ is exactly $W(\alpha)=0$ for every such word: a nonzero native value has absolute norm at most $n^d e^{(n-1)H}<p$. Thus the conditional law at a given width is independent of the prime. For each good native $W$ divide $W(\alpha Z)$ by $Z-1$ to obtain $B_W(Z)\in\mathbb Z[\alpha][Z]$ having no root of unity, including $1$. For each $j\ge1$ the resultant with $Z^j-1$ is a nonzero algebraic integer. At every embedding $\sigma$ and on the unit circle the quotient polynomial has magnitude at most $n^2\max(1,|\sigma\alpha|)^{n-1}$, by summing the coefficients from synthetic division. Consequently

```math
  \ln\left|N_{\mathbb Q(\alpha)/\mathbb Q}
       \mathop{\mathrm{Res}}(B_W,Z^j-1)\right|
      \le j(2d\ln n+(n-1)H).
```

If the reduction loses simplicity or acquires an extra twist of some order through $T$, then $p$ divides at least one of these norms with $1\le j\le T$. For any one good word, at most $O_\alpha(T^2)$ primes on the dyad do so, uniformly in the word. Average this count in the native conditional law and sum over the possible widths. The fraction of split primes for which the conditional mass of these good words spoiled by reduction exceeds $u$ is $O_\alpha(T^2\ln X/(uX))$; the estimate uses the fixed positive density of split primes. With $T=\lceil2\sqrt X/\ln X\rceil$ and $u=(\ln X)^{-1/2}$ this proves (4), including uniformity in $x$. In particular the exceptional fraction and the conditional failure probability at the other primes are both $O_\alpha((\ln X)^{-1/2})$. For any fixed $0<\theta<1/2$, using $T=\lceil(2X)^\theta\rceil$ gives a power saving in both fractions. For $p\nmid q$ the gcd statement has its usual cyclic-rank interpretation; in (4) every $q$ is less than $p$.

## Counting distinct signed relations with all the ranks

There are at least

```math
                 3^n\exp[-2nH-O_\alpha(\ln(2n))]                        \tag{5}
```

distinct signed words of width $n$ satisfying the ordinary return, simplicity and all the gcd tests in (4), at a positive proportion of primes in each sufficiently large dyad. This counts each signed coefficient vector once, regardless of the number of binary pairs realizing it.

To see this, take the fixed word $G$ of (1), and reserve $O_\alpha(\ln(2n))$ sites at the end. For every signed word $W$ on the remaining $m=n-O_\alpha(\ln(2n))$ positions that vanishes at $\alpha$, form $W(T)+T^\ell G(T)$. Choose the first of two consecutive exponents $`\ell>m+(d/H)\ln(n+\|G\|_1)`$ giving a simple root at $\alpha$. The reserved width can be chosen large enough uniformly in $W$ to fit both options and $G$. For $W\ne0$, (3) rules out all other roots $\alpha\zeta$, and the zero input word gives the same conclusion directly. Reading its initial $m$ coefficients recovers $W$, so all outputs are distinct. The number of input words is at least $3^m/|S_m(\alpha)|^2$ by the signed-word counting inequality, yielding (5) before reduction. [Two-point counting inequality for distinct signed words](../../solved-conjectures/research/lehmer-mahler-measure/when-almost-all-signed-words-return-to-zero.md#counting-distinct-signed-words)

Apply the same resultant average as above to the *uniform* measure on these constructed outputs at each width. They all satisfy the tests natively. Consequently all but $o(1)$ of them retain all the tests at all but a relative-density-zero set of split primes, which preserves (5). In particular Lehmer's degree-ten Salem unit gives at these primes at least $p^{\log_2 3-2\log_2\tau-o(1)}$ distinct signed relations having all these ranks; this exponent exceeds $1.11$. Under a failure of Lehmer's conjecture the exponent in base $3^n$ can be arbitrarily close to one.

In the other direction an exponential ordinary support bound $|S_n(x)|\ge e^{c n}$ gives an exponential deficit in the count of all signed zeros, hence in the count satisfying these extra conditions. For completeness, if a maximal set of positions with distinct binary subset sums has size $b$, then $|S_n(x)|\le\sum_{i\le b}\binom{n}{i}$ by Sauer–Shelah. To see this, choose the lexicographically least word representing each endpoint. If these representatives shatter a set of positions then that set has distinct subset sums. Otherwise choose two different local words with equal sum, take a representative realizing the lexicographically larger one there, and replace it by the smaller word keeping all other bits fixed. This contradicts the choice of representative. The estimate forces $b\gg_c n$. On these independent positions a uniform ternary digit can be sampled as a fair choice of $-1,0$ with probability $2/3$ and as $+1$ otherwise. Conditioning on all other choices gives a bound $(2/3)^b$ on any ternary atom. Thus a uniform exponential saving in the count of the fully separating signed relations is itself equivalent to the Mahler gap in the density-one prime formulation. [Dissociated positions and the signed-word converse](../../solved-conjectures/research/lehmer-mahler-measure/when-almost-all-signed-words-return-to-zero.md#counting-distinct-signed-words)
