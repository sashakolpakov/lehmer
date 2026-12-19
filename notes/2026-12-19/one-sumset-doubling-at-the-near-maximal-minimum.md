# One sumset doubling at the near-maximal minimum

This test uses a subset of a prime cycle and its sum with itself. It measures the loss between successive widths by an operation at a single multiplier, with a summable error. No determinant or polynomial is needed to specify the experiment.

## Finite experiment

For integers $j\ge1$ let $n=2^j$, $q=\lceil\sqrt n\rceil$. Use primes $p$ with exactly $2^n$ bits and elements $x$ of multiplicative order at least $2^n$ modulo $p$. Put

~~~math
      A=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                         \epsilon_i\in\{0,1\}\right\},\qquad
      B=\underbrace{A+\cdots+A}_{q-1\ \mathrm{copies}} .
~~~

Minimize $|B|$ over these pairs. At **any** minimizing pair set

~~~math
             r_j=\frac{j}{\ln |B|}\ln\frac{|B+B|}{|B|}.
~~~

**Theorem.** Uniform exponential growth of the ordinary binary support at every sufficiently large prime, using its own bit length and every multiplier of order at least that length, is equivalent to

~~~math
                       \boxed{\displaystyle\sum_j r_j<\infty .}       \tag{1}
~~~

The same criterion works if one selects the pair by maximizing the fraction of frequencies with absolute exponential sum at least $n-1$, or by any of the [four finite experiments](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#four-finite-experiments), including arbitrary switching and the wider prime range there.

More precisely put $g_j$ equal to the selected minimum per position and $G_j=g_j+2^{-j/100}$ as in that note. Write $D_j=\ln(G_j/G_{j+1})$. For some absolute $\eta>0$ we have eventually

~~~math
        \boxed{\displaystyle
              D_{j-1}\ll r_j+2^{-\eta j},\qquad
              r_j\ll D_j+2^{-\eta j}.}                                \tag{2}
~~~

The boundedness in (1) is open. The useful estimate is that a single doubling has log cost comparable to the degree of the lifted multiplier, without a factor $\ln n$.

## The dimension at the selected pair

Use the [lattice notation and transfer](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) at width $n$. Write $v=\frac12\ln n$, $k=k_{v/2}(n)$, $Z=B_v(n)$ for the lattice cost and $f_j$ for its minimum per site. Every selected pair has $Z<0.21n$ eventually. Take the lifted nontorsion algebraic unit $\alpha$ there, with degree $d$ and log measure $H$. Since $M_v(n)$ vanishes at $\alpha$, the same is true at $v/2$. Jensen on its pivots, then the Vandermonde upper bound on all fitting shifts of the minimal polynomial, give

~~~math
    nH+(v/2-H)k\le B_{v/2}(n)\le Z\le nH+2vd,\qquad d\le k .
~~~

In particular $k\le 5d$ eventually. The upper bound uses $d$ as the trial codimension and $\tfrac d2\ln n+(n-1)H$ as an upper bound on the log volume. At the preceding width the same trial applies since $d\le k\le 2Z/v<n/2$ eventually. Thus

~~~math
                     f_{j-1}\le H+C j d/n .                            \tag{3}
~~~

Reduction preserves the entire partition for digits $0,\ldots,3(q-1)$. Indeed an integer polynomial difference on these digits nonzero at $\alpha$ has nonzero norm bounded in absolute value by $(3nq)^d e^{nH}<p$. In particular the following doubling calculation can be done at either reading.

## Log doubling and the degree

We claim that for all these choices

~~~math
        \boxed{\displaystyle
             \frac{\ln 2}{3}\,d\le\ln\frac{|B+B|}{|B|}
                                    \le k\ln 17 .}                    \tag{4}
~~~

For the lower bound, double each digit word for $B$ and add arbitrary bits in the first $d$ positions. This fits in $B+B+B$ since $2q-1\le 3(q-1)$. In $\mathbb Z[\alpha]$ the first $d$ powers form an integral basis of this order. Reduction modulo twice the order recovers the inserted bits. Subtraction and division by two recover the original value. Thus $|B+B+B|\ge 2^d|B|$.

For completeness let $K=|B+B|/|B|$ and choose nonempty $X\subseteq B$ minimizing $K_0=|X+B|/|X|$. Then $|X+B+C|\le K_0|X+C|$ for every finite nonempty $C$. Add the translates $X+c$ one after another. For a given $c$, if $Y\subset X$ consists of the points with $Y+c$ already covered, then $Y+B+c$ is also already covered on the sum side. The new contribution on that side is at most $|X+B|-|Y+B|\le K_0(|X|-|Y|)$ by minimality, including the empty case. Sum these inequalities. Induction now gives $|B+B+B|\le |X+B+B+B|\le K^3|B|$, proving the lower bound.

### Rounding inside the relation space

Set $M=M_{v/2}(n)$, $`V=\mathrm{span}\,M`$. Every point of $V$ has a lattice point of $M$ within coordinatewise distance

~~~math
                         O(n^{1/4}\ln n)=o(q).                         \tag{5}
~~~

Here is a proof, including the dependence on dimension. Write $`\rho_s(D)=\sum_{y\in D}e^{-\pi\|y\|^2/s^2}`$. Every sublattice of $e^{v/2}M^\vee$ has determinant at least one by the orthogonal quotient bound for $M$. Take $\sigma=C_0 e^{v/2}\sqrt{\ln n}$. The [stable lattice Gaussian bound (9)](../2026-12-18/a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md#a-gaussian-estimate-using-the-intermediate-codimension) gives $\rho_{1/\sigma}(M^\vee)\le1+o(1)$ for $C_0$ sufficiently large. By Poisson summation, uniformly over $z\in V$,

~~~math
          \rho_\sigma(M-z)
             =(1+o(1))\sigma^{\dim V}/\det M .
~~~

Give $Y\in M-z$ probability proportional to its summand. For each coordinate $i$, completing the square with the projection of $e_i$ onto $V$ gives

~~~math
               \mathbb E e^{tY_i}\le 2e^{t^2\sigma^2/(4\pi)}
                                     \qquad(t\in\mathbb R).
~~~

This uses the same uniform mass estimate at the new center. The two tails beyond $a$ therefore have total probability at most $4e^{-\pi a^2/\sigma^2}$. Take $a=2\sigma\sqrt{\ln n}$ and sum over the coordinates to prove (5).

### Covering the sum by translates of its original set

Project onto $V^\perp$ by $\pi$ and put $Z_0=\pi[-1,1]^n$. Subtracting the word with all digits $q-1$ translates $B+B$ to the reading of the integer box $[-(q-1),q-1]^n$. Its projection lies in $qZ_0$. Cover $qZ_0$ by at most $17^k$ translates of $(q/8)Z_0$. Indeed a maximal family of centers in $qZ_0$ at mutual distance greater than $q/8$ in the norm of $Z_0$ has disjoint open balls of radius $q/16$ inside the ball of radius $17q/16$.

In each occupied translate take one coefficient vector $a_0$. For any other vector $a$ there, $\pi(a-a_0)\in(q/4)Z_0$. Hence $a-a_0=w+z$ with $`\|w\|_\infty\le q/4`$ and $z\in V$. By (5) choose $m\in M$ with $`\|z-m\|_\infty=o(q)`$. Then $a-a_0-m$ is integral and has every coordinate bounded by $(q-2)/2$ in absolute value eventually. Such vectors lie in a fixed translate of the digit box of $B$. Since $m$ is a relation, all the outputs in this translate of $(q/8)Z_0$ lie in one translate of $B$. This proves (4).

## Comparing adjacent decreases

The [pointwise bound (10)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#keeping-the-intermediate-dimension-in-four-estimates) applied with $l=10\ln j$ and $k\le2Z/v$ shows $\ln|B|\asymp nG_j\asymp Z$ even when a different statistic selected the pair. Here $G_j\gg j^{-3}$ by (8) and (1) of the same note. Thus (4) gives

~~~math
                     r_j\asymp \frac{jd}{nG_j}
                         \asymp\frac{jk}{nG_j}.                        \tag{6}
~~~

The [last doubling calculation in that proof](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#summing-through-changes-of-minimizer) in fact gives $G_j-G_{j+1}\gg jk/n$. Indeed the coefficient of $k\ln n$ there tends to $-7/160$, and the remaining error is absorbed by the correction alone. Hence

~~~math
              r_j\ll 1-G_{j+1}/G_j\le D_j .
~~~

For the preceding decrease we may use the same unit at the preceding width. The trial proving (3) gives a pair of cost at most $(n/2)H+O(jd)$ there. At this pair the previous intermediate codimension is $O(d)$. To see this, reduce the same $\alpha$ at a prime of $2^{n/2}$ bits. In the native reading the pivot lower bound and the trial upper bound at width $n/2$ give the dimension bound exactly as above. Isometric inclusion of the native minimizer in the modular minimizer preserves this upper bound. Thus the pointwise upper estimate (10) with $l=\ln(n/2)/80$ gives

~~~math
                    G_{j-1}\le H+C j d/n+O(n^{-1/100}).
~~~

The same estimate from below at the current pair with $l=\ln n/80$, $Z\ge nH$ and $k\le5d$ gives $G_j\ge H-C j d/n-O(n^{-1/100})$. Consequently

~~~math
        D_{j-1}\le (G_{j-1}-G_j)/G_j
               \ll r_j+j^3 2^{-j/100}.
~~~

This proves (2), for instance with $\eta=1/200$. Every pair used as a trial is available for either prime range at the respective width. The comparison therefore also holds through arbitrary changes of statistic.

The nonnegative $D_j$ telescope on summation and $\lim G_j=h$ by the [summable-error theorem](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#the-tail-and-the-sign). This proves (1). Equivalently one must bound the Abel sums $\sum_j r_j z^j$ uniformly for $0<z<1$. As an unconditional estimate we have $\sum_{j\le J}r_j\ll 1+\ln J$ by $r_j\ll D_j$ and $G_J\gg J^{-3}$. Removing the growth with $J$ would settle the problem.

## A third difference of an absolutely convergent series

A weaker sufficient estimate allows an infinite third moment. Define

~~~math
     c_j=\frac{j}{2^j}\ln\frac{|B+B|}{|B|},\qquad
       T(J)=\sum_{j\ge J}c_j,\qquad
       C(z)=\sum_{j\ge1} c_j z^j .
~~~

The series converges absolutely on the closed unit disk, unconditionally. In fact the two adjacent comparisons above, **before** taking logarithms of the rates, give

~~~math
  c_j\ll G_j-G_{j+1},\qquad
        G_{j-1}-G_j\ll c_j+2^{-j/100}.
~~~

Sum on each side to obtain

~~~math
           T(J)\ll G_J-h\ll T(J+1)+2^{-J/100}.                       \tag{7}
~~~

Consequently it would suffice to prove

~~~math
  \boxed{\displaystyle
    \liminf_{t\downarrow0}
      \frac{C(1)-3C(e^{-t})+3C(e^{-2t})-C(e^{-3t})}
            {t^3(\ln(1/t))^4}=0 .}                                   \tag{8}
~~~

Only a sequence of scales is required in (8). To prove sufficiency suppose $h=0$. Then $T(J)\gg(\ln J/J)^3$ for all sufficiently large $J$ by (7) and [the rate bound (8)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range). The numerator of (8) is a sum of nonnegative terms $c_j(1-e^{-tj})^3$. For $N=\lfloor1/t\rfloor$ it is at least an absolute positive constant times

~~~math
  t^3\sum_j c_j\min(j,N)^3
     =t^3\sum_{i=1}^N (i^3-(i-1)^3)T(i)
     \gg t^3\sum_{i_0\le i\le N}\frac{(\ln i)^3}{i}
     \gg t^3(\ln(1/t))^4 .
~~~

This contradicts (8). For example the pointwise bound $\ln(|B+B|/|B|)=o(2^j(\ln j)^3/j^5)$ would imply (8) by splitting the sum at $N$. The terms up to $N$ give $o(t^3(\ln N)^4)$ and the remaining tail is $o(N^{-3}(\ln N)^3)$. The unconditional finiteness of $C(1)$ alone does not give (8).
