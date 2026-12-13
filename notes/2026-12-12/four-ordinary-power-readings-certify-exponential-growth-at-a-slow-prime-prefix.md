# Four ordinary power readings certify exponential growth at a slow prime prefix

At any prime $p$ put $n=\lfloor\log_2 p\rfloor$, $u=\lfloor\sqrt{\log n}\rfloor$ and let $S_a(x)$ be the subset sums of $1,x,\ldots,x^{a-1}$ in the prime field. Write $K_a(x)=|S_a(x)|$. The input can be any $x\in\mathbb F_p^\times$ satisfying
```math
                 \mathop{\mathrm{ord}}(x)>2u^2,\qquad
                 K_u(x)\le\exp(7u/20).                                    \tag{1}
```
Fix $1<\lambda\le2$. Put $j=u$, $M=\lceil\exp(100u\log(2u))\rceil$ and $w=4j+1$. For $t=j,2j,3j,4j$, put $k_t=\lceil\lambda^t\rceil$. At each of these four strides ask whether there is an integer $M\le m\le2M$ such that
```math
       \big((1+x^t)(1+x^{mt})\big)^{k_t}
                            \in S_{2w(m+1)k_t}(x).                         \tag{2}
```
If all four answers are yes, then
```math
           \frac{\log K_n(x)}n\ge I(\log\lambda)
               -O_\lambda(1/j),
       \quad I(h)=v\mathop{\mathrm{arctanh}}(v)-h,\quad
                        v=\sqrt{1-e^{-2h}} .                              \tag{3}
```
In particular the limiting lower constant is at least $(1-\lambda^{-2})/2>0$. The four successes are verifiable by exhibiting four integers in the menu and four ordinary output words. All their widths are $\exp(O(u\log(2u)))=n^{o(1)}$. If (1) holds and the full-width growth is below (3), one of the four strides necessarily fails throughout the menu. The estimate does not assert that (2) has a solution at every eligible input.

## The short prime reading supplies a faithful lift

By (1) some nonzero ternary difference of degree less than $u$ vanishes at $x$. Since $x\ne0$, divide out its lowest power and change the overall sign to obtain a monic polynomial with constant coefficient $\pm1$. Factor it into monic integer irreducibles and choose a factor $P$ vanishing at $x$. Its complex root $\alpha$ is an algebraic unit of degree $d<u$. It cannot be a root of unity: a cyclotomic factor $\Phi_a$ would give $`\mathop{\mathrm{ord}}(x)\mid a`$ and $a\le2\varphi(a)^2\le2u^2$. The elementary bound on $a$ follows by factoring $\varphi(a)^2/a$ over prime powers; all the factors are at least one except for $2^1$, where it is $1/2$.

Initially $H=\log M(\alpha)\le(\log u)/2$ by the coefficient $\ell^2$ Mahler bound on the original ternary polynomial. For width-$`u`$ binary differences every nonzero native norm is at most $u^d e^{uH}<p$. Therefore the native and modular word partitions agree at width $u$, by the norm test at the maximal ideal given by the root. The native fair-word maximum atom is at most $\exp[-u I(H)]$. Differentiating gives $e^{-2h}\le I'(h)\le1$, so $I(H)\ge(1-e^{-2H})/2$. Consequently (1) gives
```math
                    H\le\tfrac12\log(10/3)<\log2.                         \tag{4}
```
Now $nH+d\log n<\log p$ for all sufficiently large $n$. The norm test promotes the agreement of all binary word partitions to the full width $n$, independently of the particular lift chosen. [Native binary-fiber estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The polynomials compared in (2) have degree at most $N=2w(m+1)k_t$, and the absolute sum of coefficients of their difference is at most $4^{k_t}+N$. Its native norm, if nonzero, has logarithm at most $HN+d\log(4^{k_t}+N)=\exp(O(u\log(2u)))=o(\log p)$, uniformly over the menu. Thus every successful prime reading in (2) gives a genuine native equality with ordinary digits.

## Four positive strides cover every contracting angle

Let $\gamma$ be any conjugate of modulus $r<1$. At least one exists by Kronecker's theorem and the unit norm. Let $Q$ be $P$ if it is reciprocal and the monic form of $`PP^*`$ otherwise, with $`P^*`$ its reciprocal polynomial. This integral polynomial has distinct roots, degree $D\le2d$ and Mahler measure at most $e^{2H}<4$. Both $\gamma$ and $1/\overline\gamma$ are roots, and $r^{-1}\le e^H<2$. In their Vandermonde matrix subtract one of these two columns from the other. The new column has Euclidean norm at most $D^{3/2}2^D|\gamma-1/\overline\gamma|$ by factorization of differences of powers. The product of all other column lengths is at most $D^{(D-1)/2}4^D$. The determinant has modulus $`\sqrt{|\mathop{\mathrm{disc}}(Q)|}\ge1`$. Using $|\gamma-1/\overline\gamma|=(1-r)(1+1/r)$ gives
```math
                  1-r\ge (3D^{D/2+1}8^D)^{-1}
                        \ge \exp(-20d\log(2d)).
```
It follows that $(M-1)j(1-r)\to\infty$ uniformly at every strictly contracting embedding.

Among $0,j\arg\gamma,\ldots,4j\arg\gamma$ two lie within one fifth of a turn by circle packing. At the stride $t$ given by their positive difference, $\cos(t\arg\gamma)\ge c_0=\cos(2\pi/5)>0$. For $a=r^t\le1$, $\log|1+\gamma^t|\ge\log(1+c_0 a)\ge c_0 a/2$ by its real part. Uniformly for $m\ge M$, $r^{mt}/r^t\le e^{-(M-1)j(1-r)}=o(1)$, so $\log|1+\gamma^{mt}|\ge-2r^{mt}$. At this stride every $m$ therefore gives
```math
     \log\left|\big((1+\gamma^t)(1+\gamma^{mt})\big)^{k_t}\right|
                                   \ge(c_0/4)(\lambda r)^t .
```
Every ordinary sum at $\gamma$ has absolute value at most $1/(1-r)$. Hence a success at this stride forces
```math
         \log\lambda-H\le \log(\lambda r)
          \le t^{-1}\log\left[(4/c_0)\log(1/(1-r))\right].               \tag{5}
```
The lower bound for $1-r$ in terms of $d$ first gives $-\log r\ge \log\lambda-O(\log(2d)/j)$. Thus $r\le\lambda^{-1/2}$ at every contracting embedding of any successful input for all sufficiently large $n$. Substituting this constant upper bound back into (5) yields
```math
             -\log|\gamma|\ge\log\lambda-O_\lambda(1/j)
                \qquad\text{at every strictly contracting embedding}.       \tag{6}
```
If there are $a$ contracting embeddings, then $H=\sum_{|\gamma|<1}-\log|\gamma|\ge a(\log\lambda-O_\lambda(1/j))$. Bound (4) now makes $a=O_\lambda(1)$. The full-width native atom estimate and $I'\le1$ give the stronger growth estimate $\log K_n(x)/n\ge I(a\log\lambda)-O_\lambda(1/j)$ and in particular (3). For a reciprocal source the roots are paired by inversion, so the same test excludes an annulus around the unit circle on both sides, with unit-modulus roots allowed. For a general source one may also test the four readings at $x^{-1}$; its short-prefix cardinality equals that at $x$ by reversing all the positions. Applying (6) to the reciprocal lift then gives the exterior bound as well.

## Fixed Salem reductions attain all four successes

For every fixed Salem number $1<\beta<\sqrt2$ and fixed $1<\lambda\le\beta$, each of the four native power tests succeeds at all sufficiently large primes having a root of the minimal polynomial. For these $t=\ell j$, one can choose $M\le m\le2M$ putting the conjugates $\gamma_i^{mt}$ simultaneously inside the fixed open arcs $|1+\gamma_i^{mt}|<1/2$. Indeed the finite Fourier minorant for this box gives a positive average: the norm estimate in the fixed splitting field bounds any of its nonconstant character sums over $m$ by $O_\beta(e^{C_\beta t}/M)=o(1)$ since $\log M/j\to\infty$. The two-term product then has all neutral readings of modulus below one. Its contracting reading after the power is at most $e+o(1)<(1-\beta^{-1})^{-1}$, and the fixed-source interior theorem represents the power in the width in (2). The source norm bound transfers this to every reducing root. Further, $K_u(x)\le K_u(\beta)\le O_\beta(\beta^u u^{d-2})<\exp(7u/20)$ for large $u$. The order condition in (1) holds as well since a short modular order $a\le2u^2$ would force $p\mid N(\beta^a-1)$ while $\log|N(\beta^a-1)|\le d\log2+a\log\beta=o(\log p)$. [Fixed-source interior criterion and the four-term construction](which-ordinary-salem-sums-have-ordinary-binary-powers.md#four-terms-recover-the-full-limiting-fraction)

For the deterministically selected prime inputs that realize the least growth exponent, a hypothetical zero exponent gives (1) eventually when $u$ is replaced by the actual short minimizing prefix. More precisely, the proof of (3) works unchanged at any $u'=u'(n)\le\sqrt{\log n}$; take $u'\to\infty$ and use it in (1) and in the definitions of $j,M,w$. The four widths then depend only on this prefix length. The selector's degree cap is at most $\sqrt{\log n}$ when the block length is at most $\log n$, and its minimizing short rate tends to zero if the least exponent vanishes. Infinitely many instances of four simultaneous successes at that selector would therefore exclude zero exponent. [Short-prefix selector and full-width transfer](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)
