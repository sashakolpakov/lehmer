# Finite intervals of winning degrees and the growth at one prime

For a monic minimal polynomial $P$ of a nontorsion algebraic unit, put $H_P=\ln M(P)$ and $a=\ln 2$. Let $G_k$ be the minimum of $`2^{\deg P}\|P^{[k]}\|_1`$, with roots raised to the $`k`$th power counting multiplicities, and let $d_k$ be the least degree of a minimizer. Define

~~~math
 r(t)=\min_P\left(H_P+\frac{a\deg P}{t}\right),\qquad
 h=\inf_P H_P,\qquad e(t)=t^{-1/5}\ln^{2/5}(2t).
~~~

For every $2\le X\le N$, the degree mass in the indicated finite interval satisfies

~~~math
 a\sum_{X< k\le N}\frac{d_k}{k^2}=r(X)-r(N)+O(e(X)).                 \tag{1}
~~~

The implied constant is absolute and independent of the upper endpoint. Consequently a shortfall in the number of ordinary binary sums at a single prime forces large winning degrees in a specified interval. The same arithmetic estimate gives exact lower limits for two modular averages.

## The interval identity

Let $d(t)$ be the least degree achieving $r(t)$. It is nondecreasing and $d(t)\ll t$ for $t\ge1$. On compact intervals only finitely many lines can minimize $t r(t)$ since a fixed competitor bounds the degree and Mahler measure. Away from their crossings, $-r'(t)=a d(t)/t^2$. The arithmetic input is the mean comparison

~~~math
 \sum_{Y\le k<2Y}|d_k-d(k)|\ll Y^{9/5}\ln^{2/5}(2Y).
~~~

It uses the distribution of the conjugates of individual competitors to control their powered coefficient norms while the minimizing polynomial changes. [Mean comparison and monotonicity, equations (2) and (3)](../2026-12-17/the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md#the-mean-difference-between-the-actual-degree-and-the-degree-of-the-affine-minimum)

Weight the last inequality by $Y^{-2}$ and sum over consecutive dyadic blocks starting at $X$, ending with any partial block. This changes the left side of (1) by $O(e(X))$. Replacing the sum with $d(k)$ by the integral with $d(t)$ costs $O(1/X)$. Indeed on $[Y,2Y]$ the total variation of $d(t)t^{-2}$ is $O(1/Y)$ by the product variation bound, and its supremum is also $O(1/Y)$. Unit-mesh quadrature on a partial block has error bounded by a constant times the sum of these two quantities. The integral now evaluates to $[r(X)-r(N)]/a$. This proves (1), and letting $N\to\infty$ gives

~~~math
 S(X):=\sum_{k>X}\frac{d_k}{k^2}=\frac{r(X)-h}{a}+O(e(X)).           \tag{2}
~~~

The endpoint $r(X)$ itself can be read to the same accuracy from ordinary score widths near $X$. Take $L=\lceil X^{4/5}\ln^{2/5}(2X)\rceil$ and put $b(X)=\min_{X\le k\le X+L}(\ln G_k)/k$. Then

~~~math
                    b(X)=r(X)+O(e(X)).
~~~

Indeed $|r(k)-r(X)|\ll L/X$ across the interval because $-r'(t)\ll 1/t$. Every individual log score is at least $kr(k)$. For the reverse bound the arithmetic mean estimate used in the degree comparison gives $\sum_{X\le k<2X}(\ln G_k-kr(k))\ll X^{8/5}\ln^{4/5}(2X)$ with nonnegative summands. At some $k$ in the shorter interval the normalized excess is therefore $O(X^{3/5}\ln^{4/5}(2X)/L)$. Both errors are $O(e(X))$, increasing the constant at bounded $X$. In particular both endpoints of (1) can be replaced by these finite minima with the same order of error. [Mean estimate for the powered scores](../2026-12-17/a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

## What a small ordinary support at one prime forces

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$, and $g=n^{-1}\ln Y_n(x)$. There are absolute constants $c,C>0$ such that for sufficiently large $p$ and sufficiently small $g$,

~~~math
                       r(n)\le g+Ce^{-c/g}.                          \tag{3}
~~~

Indeed the full-width transfer and prefix entropy estimate give a unit of degree $d$ and log measure $H$ with $H+c_1(d/n)B(\ln(1/g))\le g+C_1e^{-c_2/g}$, where $B(v)=v^{3/2}/\sqrt{\ln v}$ tends to infinity. Once $c_1 B\ge a$, this candidate gives (3). The transfer applies at every such prime. [All-prime transfer and prefix entropy, equation (3)](../2026-12-17/how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md#the-entropy-of-an-initial-segment-of-the-same-word)

Thus a finite degree total certifies an ordinary growth rate at the given prime. If for integer $2\le X\le n$ and a sufficiently small fixed $\lambda>0$ one has

~~~math
 \frac{\ln G_{2X}}{2X}-a\sum_{X\lt k\le n}\frac{d_k}{k^2}
              -C_0 e(X)\ \ge\ \lambda ,                             \tag{4}
~~~

then $Y_n(x)\ge\exp(n(\lambda-Ce^{-c/\lambda}))$ for every eligible $x$. Here $C_0$ is a sufficiently large absolute constant from (1). Testing the minimizer of $r(X)$ at width $2X$ gives $(\ln G_{2X})/(2X)\le r(X)$ by $`\|P^{[2X]}\|_1\le 2^d e^{2XH_P}`$. Inserting (4) into (1) gives $r(n)\ge\lambda$. If $g<\lambda$, estimate (3) gives the assertion, and $g\ge\lambda$ already suffices.

For a converse consequence put $\ell(t)=(\ln\ln t/\ln t)^3$ for large $t$. Fix $C_2>0$ and $0<\theta<\min(1,(9/(4C_2))^{1/3})$. Along any sequence of eligible primes and multipliers with $n\to\infty$ and $g\le C_2\ell(n)$, one has

~~~math
 \liminf_{n\to\infty}
 \frac1{\ell(n)}\sum_{n^\theta\lt k\le n}\frac{d_k}{k^2}
 \ \ge\ \frac{9/(4\theta^3)-C_2}{\ln2}.                             \tag{5}
~~~

In particular at some integer $n^\theta<k\le n$ one must have

~~~math
 \frac{d_k}{k}\ge
 \left(\frac{9/(4\theta^3)-C_2}{(1-\theta)\ln2}-o(1)\right)
             \frac{(\ln\ln n)^3}{(\ln n)^4}.
~~~

For the proof, Louboutin's bound applied to the degree-$`O(t)`$ affine minimizer gives $r(t)\ge(9/4-o(1))\ell(t)$. This uses eventual monotonicity of $\ell$ and the positive height minimum at bounded degree. In (1) take $X=n^\theta$, $N=n$ and apply (3). Both $e(X)$ and the exponential error in (3) are $o(\ell(n))$, while $\ell(n^\theta)/\ell(n)\to\theta^{-3}$. For the last bound divide by the sum of $1/k$ on the same interval, which is $(1-\theta)\ln n+o(1)$. [Degree-height estimate and application to the affine minimum](../2026-12-17/two-heights-recover-the-minimizing-degree-from-the-actual-theta-averages.md#the-mellin-multiplier-and-the-converse) · [Louboutin's constant in Smyth, section 4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

The upper endpoint in (5) can be reduced by a factor tending to infinity. Fix $C_2,\theta$ as there. For a sufficiently large absolute $K$, put

~~~math
       t_n=\left\lceil\frac{Kn}{B(\ln(1/(C_2\ell(n))))}\right\rceil .
~~~

If $g\le C_2\ell(n)$, the stronger inverse inequality used in (3) gives $r(t_n)\le g+Ce^{-c/g}$. Indeed its coefficient $c_1 B(\ln(1/g))/n$ of the degree dominates $a/t_n$ since $B$ is eventually increasing. Now use (1) between $n^\theta$ and $t_n$ in the proof above. This preserves the lower constant in (5) and the subsequent bound on at least one $d_k/k$. The forced width lies below $O(n/B(\ln\ln n))$ because $\ln(1/\ell(n))\sim3\ln\ln n$, and $\ln t_n/\ln n\to1$.

## The arithmetic lower limit of the horocycle errors

Use the disk count and the Fourier cutoff from the modular lattice construction. Write $A$ for the disk count's global mean, $H(T)$ for its mean on the closed horocycle at height $T^{-2}$, and $B(T)$ for the centered two-height average with Fourier cutoff. The needed identities are

~~~math
 A-H(T)=\sum_{k\ge1}\frac{d_k}{k^2}D(T/k),\qquad
 B(T)=\sum_{k>T}\frac{d_k}{k^2}L(T/k).
~~~

Here $0\le D(u)\le\pi/2$, $D(u)=\pi/2$ for $u\le1$, and $D(u)\ll1/u$ for $u\ge1$. The kernel $L$ is bounded between zero and two, vanishes for $u\ge1$, and tends to one at zero. [Disk kernel](what-a-closed-horocycle-measures-about-the-winning-degrees.md#the-lattice-count) · [Fourier cutoff](what-a-closed-horocycle-measures-about-the-winning-degrees.md#two-horocycles-that-remove-every-degree-up-to-the-chosen-width)

The following three lower limits agree, including when they are infinite:

~~~math
 \liminf_{T\to\infty}\frac{2(A-H(T))}{\pi\ell(T)}
  =\liminf_{T\to\infty}\frac{B(T)}{\ell(T)}
  =\liminf_{T\to\infty}\frac{r(T)-h}{(\ln2)\ell(T)}.                 \tag{6}
~~~

Equation (6) also holds with all three limits restricted to powers of two. In fact the lower limit for $S(T)/\ell(T)$ is the same over real and dyadic heights, by monotonicity of $S$ and $\ell(2T)/\ell(T)\to1$.

Call that common lower limit $s$. Equation (2) identifies it with the right side of (6). The disk error is at least $(\pi/2) S(T)$. For any $\varepsilon>0$, take a fixed $C>1$ large enough that $1-\varepsilon\le L(u)\le1+\varepsilon$ for $u\le1/C$. Then $B(T)\ge(1-\varepsilon)S(CT)$, giving the matching lower bound for its lower limit after $\varepsilon\downarrow0$. This proves the infinite case too.

Suppose $s<\infty$ and take dyadic $T$ with $S(T)/\ell(T)\to s$. At every fixed multiple $CT$ one then has $S(CT)/\ell(T)\to s$, by monotonicity and the definition of the lower limit. Thus the part on $T<k\le CT$ contributes $o(\ell(T))$ and $B(T)\le o(\ell(T))+(1+\varepsilon)S(CT)$. For the disk put $V$ equal to the smallest power of two at least $T(\ln T)^4$. Since $\ell(V)/\ell(T)\to1$, the same squeeze gives $S(T)-S(V)=o(\ell(T))$. At height $V^{-2}$ the part with $k\le T$ contributes at most $O((T/V)\sum d_k/k^2)=o(\ell(T))$. For $T<k\le V$ the total is $o(\ell(T))$ by boundedness of $D$. The remainder is exactly $(\pi/2)S(V)$. These dyadic sequences prove both upper bounds.

Under $h=0$, the height bound used in (5) now gives

~~~math
 \liminf_{T\to\infty}\frac{A-H(T)}{\ell(T)}\ge\frac{9\pi}{8\ln2},
 \qquad
 \liminf_{T\to\infty}\frac{B(T)}{\ell(T)}\ge\frac9{4\ln2}.
~~~

The disk constant improves the previous $3\pi/(224\ln2)$ by a factor of 84. The nonnegative three-horocycle difference $P(T)=B(T)-B(2T)$ satisfies $B(2^j)=\sum_{i\ge j}P(2^i)$ since $B(T)\to0$. As $\sum_{i\ge j}(\ln i)^3/i^4\sim(\ln j)^3/(3j^3)$, the new bound gives

~~~math
 h=0\quad\Longrightarrow\quad
 \limsup_{j\to\infty}\frac{j^4}{(\ln j)^3}P(2^j)
                  \ge\frac{27}{4(\ln 2)^4}.                          \tag{7}
~~~

The same telescoping for the finite disk increment $J(T)=H(2T)-H(T)$ gives $\limsup_{j\to\infty} j^4J(2^j)/(\ln j)^3\ge27\pi/[8(\ln2)^4]$ under $h=0$. Each such $J(2^j)$ uses only the finitely many degrees through $2^{j+1}$.

A strict upper estimate below (7) would therefore prove a positive gap. Obtaining such an upper estimate for the actual minima or uniform ordinary exponential growth for all required primes remains open. [Three-horocycle difference and positivity](what-a-closed-horocycle-measures-about-the-winning-degrees.md#three-horocycles-isolate-the-tail-without-a-global-mean)
