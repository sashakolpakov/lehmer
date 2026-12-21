# The largest subset of a band with slowly growing doubling

## A restricted test involving only addition

Let $p$ be an $n$-bit prime, $x\ne0$ in the prime field and

~~~math
       T(u)=\sum_{i=0}^{n-1}\exp(2\pi\mathrm i ux^i/p),\qquad
       A=\{u:n/4\le |T(u)|\le n/3\},\qquad \alpha=|A|/p .
~~~

When $A$ is nonempty and $K\ge1$ define

~~~math
       Z_K=\max\{|D|:\varnothing\ne D\subseteq A,\ |D+D|\le K|D|\}.
~~~

Fix **any** function $1\le K(n)\le n$ tending to infinity, however slowly. Uniform exponential growth of ordinary binary subset sums is equivalent to the following estimate. Find absolute $\delta,\eta>0$ such that for all sufficiently large primes and all $x$ of order greater than $p^{1/3}$,

~~~math
              \boxed{\qquad
           \alpha\ge e^{-\delta n}\ \Longrightarrow\quad Z_{K(n)}\le |A|\alpha^\eta .\qquad}                  \tag{1}
~~~

One can even require the estimate for each **fixed integer** $K\ge2$, with $\eta,\delta$ independent of $K$ and the lower cutoff on $p$ allowed to depend on $K$.

The [subset energy bound](energy-at-a-prescribed-band-at-every-prime.md#retaining-a-smaller-part-of-the-band) already gives, at every sufficiently large prime when $\mathrm{ord}_p(x)\ge n$ and $g=-n^{-1}\ln\alpha$ is sufficiently small,

~~~math
                 \ln(|A|/Z_n)\gg ng^2 .                               \tag{2}
~~~

Indeed $\mathcal E(D)\ge |D|^4/|D+D|$ by Cauchy–Schwarz, and the error $\ln n\ln(2n)$ is negligible since $g\gg(\ln\ln n/\ln n)^3$. The open strengthening asks for $ng$ even with the much smaller allowance on doubling in (1).

## What the maximum measures

Suppose a fixed nontorsion algebraic unit $\theta$ of sufficiently small positive log Mahler measure $H$ reduces to $x$ at $p$. Write $s=1/4$. As $p$ tends to infinity through such primes,

~~~math
 \boxed{\begin{aligned}
            \frac1n\ln(p/Z_{K(n)})&\longrightarrow sH,
            \\ \frac1n\ln(|A|/Z_{K(n)})&\longrightarrow sH-I(s).
 \end{aligned}}                                                       \tag{3}
~~~

There is no condition on the order for (3). Here $I(s)$ is the [band rate](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#the-finite-sets-and-their-limiting-rates) and $I(s)\sim sH$ in the subsequent limit $H\to0$. The maximum measures the straight line $sH$ even though the entire band has a strictly smaller rate. For a real conjugate of modulus $e^H$, the [expansion at the transition](the-overlap-law-for-shifted-band-moments.md#the-transition-at-a-real-conjugate) gives

~~~math
                      sH-I(s)=3H^2/16+O_\epsilon(H^{3-\epsilon})
                                 \qquad (0<\epsilon<1/4).
~~~

At an arbitrary unit the difference is at least the limiting log saving per position in the [single Abel value](one-abel-value-for-the-lengths-of-runs-in-a-band.md#the-parameter-read-off-from-the-size-of-the-band), by (6) there and $f\le H$.

## An upper bound for every subset

Let $D\subseteq A$ be nonempty with $|D+D|\le n|D|$. We show

~~~math
           \ln(p/|D|)\ge snH-O(n^{2/3}\ln^3(2n)) .                   \tag{4}
~~~

Take $\tau=n^{-1/3}$. Retain a most populated one of $n$ equal sectors of $T$ on $D$, writing $D'$ for the remaining set. For $Y$ uniform on $D'$, let $I_0$ be the set of sites $i$ where $a_i=\mathbb E\exp(2\pi\mathrm i Yx^i/p)$ has modulus at least $\tau$. Projecting along the middle of the sector gives

~~~math
              |I_0|\ge (s-O(\tau))n
~~~

since $\sum_i |a_i|\ge sn\cos(\pi/n)$. Put $Q=\lceil256\ln(8n)\rceil$ and let $V$ be the set of sums on $I_0$ with digits $0,\ldots,Q-1$. Then

~~~math
                           \ln|V|\ge |I_0|H .                         \tag{5}
~~~

Indeed on the unit, the relation lattice on these sites has determinant at least $e^{rH}$ on every rank $r$ sublattice. Take an integral echelon basis with increasing orders of vanishing at zero, and orthogonalize from last to first. Each residual polynomial is divisible by the minimal polynomial over the reals and retains a nonzero integer lowest coefficient. Since the minimal polynomial has constant term of absolute value one, Jensen's formula and Parseval bound the residual norm below by $e^H$. Apply the [logarithmic alphabet bound](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) with scale $e^H<2$. The resulting sums remain distinct after reduction whenever distinct at the unit. A nonzero difference vanishing after reduction would have absolute integer norm at least $p$, while the product over all embeddings is at most $(nQ)^d e^{nH}<p$ for large $n$, where $d=\deg\theta$.

We give the noisy observation argument with its dependence on $\tau$. For each $j=0,\ldots,\lceil4\log_2 n\rceil$ observe $2^jY+X$ independently $r=\lceil C\tau^{-2}\ln(2n)\rceil$ times given $Y$, always using fresh uniform noise $X$ on $D'$. For the full observation $W$,

~~~math
             \mathsf I(Y;W)\ll r\ln^2(2n).
~~~

Indeed process each of the $r$ lists by subtracting twice the preceding observation from each entry after the first, working backwards. This is invertible. The first entries are in $D+D$ and the other entries in $D-D-D$. The latter has size at most $n^3|D|$ by the [Plünnecke–Ruzsa inequalities](https://arxiv.org/abs/1101.3507). Given $Y$ every original observation supplies $\ln|D'|$ of independent entropy. Since $|D'|\ge |D|/n$, the excess entropy is at most $O(\ln(2n))$ per observation.

At every $j$ and $i\in I_0$, average the corresponding $r$ characters of the observations evaluated at $x^i$. The mean given $Y$ is $a_i\exp(2\pi\mathrm i 2^jYx^i/p)$. By the bounded-variable exponential bound on real and imaginary parts, taking $C$ sufficiently large gives error at most $\tau/100$ simultaneously except with probability at most $n^{-3}$. For fixed $W$ any two successful candidates $y,y'$ for $Y$ therefore satisfy

~~~math
                 \|2^j(y-y')x^i/p\|_{\mathbb R/\mathbb Z}<1/16
~~~

throughout the lists. There is no wrap at successive doublings, so at $j=0$ the distance is at most $n^{-4}$.

Some fixed $W$ has a set $S$ of successful candidates of log size at least $\ln|D'|-O(r\ln^2(2n))$. Indeed the conditional entropy of $Y$ given $W$ is at least this large. Specifying the success flag costs at most $\ln 2$, and the failure contribution is at most $n^{-3}\ln p$. Subtract a fixed member of $S$ from all its elements. On every resulting frequency, the phases in turns at all elements of $V$ are within $nQn^{-4}$ of zero. Thus each corresponding character sum over $V$ has modulus at least $|V|/2$. Parseval gives $|S||V|\le4p$. Combining with (5) proves (4).

## A single set surviving every shift and many dilations

There is a stronger lower bound in (3). Write $d=\deg\theta$ and put

~~~math
         l=\lfloor3n/4\rfloor,\qquad h=\lceil n^{3/4}\rceil,\qquad
         m=n-l+2h .
~~~

The following set of starting points will suffice.

~~~math
 A^\circ=\big\{u:
   \Re T(bx^j u)\ge n/4,\quad |T(bx^j u)-n/4|\le4h
   \quad(0\le j\le l,\ 1\le b\le\lfloor n^{1/8}\rfloor)\big\}.
~~~

The indices $j,b$ are integers. Thus $A^\circ\subseteq A$ for sufficiently large $n$. All $l$ shifts survive at **every** indicated dilation, in a band of relative width tending to zero.

For all large reducing primes there is a set $D\subseteq A^\circ$ with

~~~math
 \boxed{\displaystyle
          \ln(p/|D|)\le mH+O_\theta(\ln n),\qquad
                   |D+D|\le(2^d+o_\theta(1))|D| .}                   \tag{6}
~~~

In particular (3) holds also for **each fixed** $K>2^d$ and even with the maximum restricted to subsets of $A^\circ$. We continue to compute $\alpha$ on the original band.

Use the character torus of the additive group $\mathbb Z[\theta]$ in real embedding coordinates modulo its trace dual. Write $X_i(Y)$ for the unit complex character at $\theta^i$ of the point $Y$. Since $\theta$ is a unit the negative powers are allowed. Work in the time interval $[-l+h,n+h)$, with a central piece $[0,m)$. The $l+1$ windows of length $n$ start from $-l+h$ through $h$. Their intersection is $[h,m-h)$. We have extended it by $h$ sites on **both** sides, so each window uses between $m-h$ and $m$ sites of the central piece.

For each real coordinate at an embedding $\sigma$ take the centered interval of half-width

~~~math
                 \frac{1}{100nd\max(1,|\sigma\theta|^m)} .
~~~

Use both real coordinates for a complex pair. Write $Q_0$ for their box and $\mu$ for normalized torus volume. For large $n$ even $3Q_0$ projects injectively into the torus, since the lattice is fixed and these boxes shrink to zero. Thus $\ln\mu(Q_0)=-mH+O_\theta(\ln n)$. On the central $m$ powers the trace phases are $O(1/n)$ in turns. After dilation by $b$, the complex sum over any part of this piece differs from its length by $O(b)$ throughout the box.

For $Y$ uniform on $Q_0$, each partial sum of $X_i(Y)^b$ on the right outer piece starting at $m$ has mean square $O_\theta(n)$ uniformly for integer $b\ge1$. Indeed take an expanding embedding with $|z|=|\sigma\theta|>1$. For $i>j\ge m$,

~~~math
           |z^i-z^j|\ge (1-1/|z|)|z|^i.
~~~

Integrate $(X_i\overline{X_j})^b$ over this coordinate, or the complex plane of the pair. The integral in absolute value under normalized box measure is at most $C_\theta\min(1,n|z|^{-(i-m)})$, since at least one real trace coefficient has size comparable with $b|z^i-z^j|$. Summing this bound over the pairs costs $O_\theta(\ln^2(2n))$ by the geometric tail. The diagonal costs at most $n$. For partial sums starting at $-1$ and proceeding to the left use an embedding of modulus below one, which exists by the unit norm. Its inverse expands, giving the same bound for the negative powers with the box half-width $1/(100nd)$.

With probability $1-o_\theta(1)$ every partial sum on both sides has modulus at most $n^{3/4}/4$ simultaneously at all the indicated dilations. Test lengths at multiples of $\lfloor n^{3/4}/16\rfloor$ with threshold $n^{3/4}/8$. Including dilations there are $O(n^{3/8})$ tests, each failing with probability $O_\theta(n^{-1/2})$ by the second moment. Between tests use the bound one per term. Each window includes at most one partial sum from each side. Its total differs from an integer in $[m-h,m]$ by at most $n^{3/4}/2+O(n^{1/8})$. This gives both inequalities in the definition of $A^\circ$ with a margin of order $h$.

Round to the prime grid in the metric scaling each embedding by

~~~math
                \max(|\sigma\theta|^{-l+h},|\sigma\theta|^{n+h}).
~~~

In this metric the Euclidean dual minimum is at least $(p e^{-(n+l)H})^{1/d}$ by the integer norm on the reduction ideal, as in the [prime-grid estimate](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error). It grows exponentially in $n$ for fixed $\theta$ since $2H<\ln2$. The scaled covering radius therefore decreases exponentially. Even after the indicated dilations all the complex sums change by $o(1)$ and every Voronoi cell of the grid lies within a translate of $\epsilon_n Q_0$ about its center with $\epsilon_n=o_\theta(1)$. Each cell has volume $1/p$.

Take the grid points obtained by rounding the good part of the box. If the grid point reads the character $v$ at time zero, the start at time $-l+h$ reads $x^{-l+h}v$. Apply this common scaling to obtain $D\subseteq A^\circ$. Before scaling there are at least $(1-o_\theta(1))p\mu(Q_0)$ grid points and they lie in $(1+\epsilon_n)Q_0$. The cells of all pair sums lie in $(2+3\epsilon_n)Q_0$. Their total volume is at most $(2+3\epsilon_n)^d\mu(Q_0)$. Scaling the residues preserves cardinality and addition. This proves (6).

## Why the restricted test suffices

In (1) it suffices to test only sets $D\subseteq A^\circ$, with either quantifier on $K$. Uniform growth implies the claimed bound by the [dissociated positions argument](how-long-a-frequency-stays-in-the-band.md#comparing-the-losses), since the hypothesis on $\alpha$ is then empty for small $\delta$. In the opposite direction, failure of growth gives [units and reducing primes](one-return-probability-determines-the-scale-of-every-band-energy.md#a-finite-statement) with $H\to0$ and arbitrarily large primes satisfying $\mathrm{ord}_p(x)>p^{1/3}$ for each fixed unit. Choose a unit so small that

~~~math
           I(s)<\delta,\qquad sH-I(s)<\eta I(s).
~~~

This is possible since $I(s)\sim sH$. Choose an integer $K>2^d$ after choosing the unit, or use $K(n)>2^d$ eventually. By (6) and $-\ln\alpha=nI(s)+o(n)$, all sufficiently large reducing primes of that order then violate (1), even with the extra persistence condition.

There is a direct comparison at the original prime. Put $B=\mathbb E_{u\in A}\alpha^{(3/4-J(u)/n)/16}$ as in the [Abel test](one-abel-value-for-the-lengths-of-runs-in-a-band.md#a-test-on-the-first-exit-time). Since $J\ge l$ on every $D\subseteq A^\circ$,

~~~math
          \frac{|D|}{|A|}\le B\exp\left(\frac{g(3n/4-l)}{16}\right).
~~~

This estimate uses positivity alone. The exponent on the right is at most $g/16$. The restriction to small doubling and to surviving starts is therefore available simultaneously. The required positive exponent independent of $K$ remains open.
