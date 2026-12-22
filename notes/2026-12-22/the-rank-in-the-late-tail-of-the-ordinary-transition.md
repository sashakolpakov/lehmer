# The rank in the late tail of the ordinary transition

The [finite Abel comparison](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#two-finite-polynomials-at-the-same-argument) uses repeated positions to give a lower bound on the early part of a variance. There is a second contribution on the other side of the transition. It comes from real linear observations that can still be estimated from the sum. Integrating their contribution recovers a logarithm of the ratio of the two lengths.

## Parameters and conclusions

Let $p$ be an $n$-bit prime and take the powers $1,x,\ldots,x^{n-1}$ with $x$ of order at least $n$. Let $`H_j`$ be the mean entropy in bits of the sum of $j$ independent fair bits on independent uniform positions, given those positions. Write $`J_j=H_{j+1}-H_j`$. As in the Abel comparison let

~~~math
 \Pr(Y>j)=J_j\quad(0\le j\lt n),\qquad 1\le Y\le n,\qquad
 \mathbb E e^{-Y/b}=\tfrac12,\qquad W=\mathop{\mathrm{Var}}(e^{-Y/b}).
~~~

Put $u=\ln\sqrt2$. At width $a$ use the cost

~~~math
 B_v(a)=\min_{M\subseteq\Lambda_a}
     \{\ln\det M+v(a-\mathop{\mathrm{rank}}M)\},\qquad B=B_u(n),
~~~

where $`\Lambda_a`$ is the lattice of integral relations on the first $a$ powers, and determinants are covolumes in the real span. Write $`K_a`$ for the codimension of a largest-rank minimizer at threshold $v$. Take $v=4B/n$ initially.

Suppose $b=o(n)$. There is a last $`w<n`$ with $`K_w=K_{w+1}`$ and nonzero minimizer. Put $`R=K_w`$. Then $`1\le K_n\le R`$, $n-w\le R$ and $R=o(n)$. Uniformly for $j\to\infty$, $j=o(n)$,

~~~math
 \boxed{\displaystyle
 J_j\ge (1-o(1))\,\frac{R}{2j\ln2}(1-e^{-j/R}).}                    \tag{1}
~~~

In particular $R\ll b W$. If $W\to0$, the two sides of the transition give the additive lower bound

~~~math
 \boxed{\displaystyle
 W\ge \left(\frac{2\ln2-1}{16}-o(1)\right)\frac bn
    +\left(\frac1{2\ln2}\int_{\ln2}^{\infty}
           \frac{e^{-t}-2e^{-2t}}{t}\,dt-o(1)\right)\frac Rb .}       \tag{2}
~~~

There is also the following cost estimate, assuming only $b=o(n)$,

~~~math
 \boxed{\displaystyle
 B\ \ge\ b(\ln2)^2+4(\ln2)(1-\ln2)bW
                         +\frac R2\ln(n/b)-O(R).}                    \tag{3}
~~~

All three statements hold at any $`0<v=o(1)`$ for which the minimizer is nonzero by width $\lfloor n/3\rfloor$. More generally it suffices that $`K_a=o(n)`$ at some $a\le (1-\epsilon)n$ with nonzero minimizer and fixed $\epsilon>0$. In particular $v=C b/n$ works if $B/b\le C/4$. The constants in the information estimates do not depend on $B/b$. The existence of a suitable nonzero minimizer is a hypothesis when using a different threshold.

### Existence of the tied prefix

By the [scale bound (3) and its averaging](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#the-prime-cycle), applied to the capped variable as in (7) there, the maximum size of a dissociated set of positions is at most $4b$. In particular $b\to\infty$ since this size tends to infinity by the [all-prime bound (2)](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime). The [shattering estimate](a-common-erasure-experiment-at-the-critical-sample-size.md#what-uniform-exponential-growth-would-imply) and [binary cost comparison](the-active-codimension-during-thinning-of-ordinary-powers.md#sampling-down-to-the-scale-of-the-rate) give $B\ll b\ln(en/b)=o(n)$.

Use the [minimizing span lemma](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Costs increase weakly with width and with threshold. At $v=4B/n$ the zero lattice costs more than $B$ at width $\lfloor n/3\rfloor$, proving activation there. Once the minimizer is nonzero, its span uses both endpoints and all fitting translates belong to the minimizing span at any larger width. Thus activation by $\lfloor n/3\rfloor$ ensures every position is active at $a=\lceil 3n/4\rceil$. The [active coordinate bound (3)](the-active-codimension-during-thinning-of-ordinary-powers.md#a-deletion-inequality-with-the-active-codimension) gives $`K_a\le 2av=o(n)`$.

Starting from any $a$ in the more general hypothesis, the codimensions decrease weakly. They remain positive since $`B_v(n)\le B<\ln p`$ and the kernel has index $p$. Hence the stated last tie exists, with $R=o(n)$, and $`n-w-1\le R-K_n`$ by counting strict drops.

## Sampling the projected columns

Let $\pi$ be orthogonal projection in $\mathbb R^w$ off the span of the minimizer at $w$. At a tie its kernel is the real span of fitting shifts of a polynomial of degree $R$ with nonzero constant coefficient, by the same minimizing span lemma. Thus every $R$ consecutive columns of $\pi$ are independent. Indeed a nonzero polynomial supported on that many consecutive positions cannot be a multiple, since after removing the initial power of the variable the degree is too small.

Draw $m$ positions from the $n$ sites. Let $L$ be their ordered list and $A$ the matrix of the corresponding columns of $\pi$, putting zero columns at positions outside the prefix. Then

~~~math
 \mathbb E\mathop{\mathrm{rank}} A\ge
       R\left(1-\exp\left[-\frac mR\left(1-\frac{2R}{n}\right)\right]\right),
 \qquad
 \mathbb E\mathop{\mathrm{tr}}(AA^{\mathsf T})=\frac{mR}{n}.            \tag{4}
~~~

Indeed after attaining rank $l$, each of $\lfloor w/R\rfloor$ disjoint consecutive bases has at least $R-l$ columns that would increase the rank. Thus the expected deficiency from $R$ contracts by a factor at most $1-\lfloor w/R\rfloor/n$ per draw. The trace identity follows from $`\sum_i\|\pi e_i\|^2=R`$.

Write $X$ for the vector of $m$ fair bits and $Z$ for their sum with the sampled weights modulo $p$. For $g=\max(m,R)/n\le1/2$ we claim

~~~math
    \mathsf H(AX\mid Z,L)\ll
                      \min(m,R)\,g\ln(2/g).                          \tag{5}
~~~

First reveal all bits in the omitted suffix, at cost at most $mR/n$ bits in mean. In the resulting conditional law draw an independent copy $X'$ of $X$. Then $A(X-X')$ lies in $`\Gamma=\pi\Lambda_w`$, since the counts of differences at the prefix positions form an integral relation. The conditional entropy of $AX$ is at most that of $A(X-X')$ since further conditioning the latter on $X'$ recovers the former. Also

~~~math
          \mathbb E\|A(X-X')\|^2
              \le 2\mathbb E\mathop{\mathrm{tr}}\mathop{\mathrm{Cov}}(AX\mid L)
              =mR/(2n)
~~~

by total variance. Here the two draws are independent given the sum, labels and disclosed suffix bits.

The rank-$`R`$ lattice $\Gamma$ is weakly stable. Indeed every sublattice of positive rank $l$ has determinant at least $e^{vl}$ by lifting it and adjoining the minimizer. By [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19),

~~~math
             \sum_{z\in\Gamma}\exp(-T\|z\|^2)
                        \le(1-e^{-T/(2\pi e)})^{-R}
                     \qquad (T>0).
~~~

Compare the entropy of the difference with these normalized weights by nonnegativity of relative entropy. With $T=2\pi e\ln(2n/m)$ the bound in nats is $O((mR/n)\ln(2n/m))$. When $`m<R`$ one can sharpen this by using, at each fixed $L$, the intersection of $\Gamma$ with the image of $A$. This is a lattice of rank at most $m$ in its own span and is still weakly stable. With $T=2\pi e\ln(2/g)$ in either case the bound is $O((mR/n)\ln(2/g))$. This proves (5).

## Revealing a fraction of the draws

Conditional on $L$, knowing $AX$ determines the projection of $2X-\mathbf1$ onto the row space of $A$. Its mean squared norm is $`\mathop{\mathrm{rank}}A`$, since the signs have identity covariance. Thus the sum of the mean squared posterior sign means given $AX,L$ is at least $`\mathbb E\mathop{\mathrm{rank}}A`$. Information in bits about one fair bit is at least its mean squared posterior bias divided by $2\ln2$, by the power series of binary entropy.

For $1\le l\le m$, take an independent uniform $l$-set $U$ of the draws. The bits are independent before observation, so the information about $`X_U`$ in any observation is at least the sum of its separate bit informations. Consequently

~~~math
 \begin{aligned}
 H_m-H_{m-l}
    &=\mathsf I(X_U;Z\mid U,L)
    \\ &\ge\mathsf I(X_U;AX\mid U,L)-\mathsf H(AX\mid Z,L)
    \\ &\ge \frac l{2m\ln2}\mathbb E\mathop{\mathrm{rank}} A
            -O\big(\min(m,R)\,g\ln(2/g)\big).
 \end{aligned}                                                      \tag{6}
~~~

For the identity, revealing $`X_U`$ leaves $m-l$ ordinary bits and a known translation. The inequality follows by adjoining $AX$ to the observation and then discarding $Z$.

Set $z=\max(j,R)/n$, $\delta=\sqrt{z\ln(2/z)}$, $l=\lceil j\delta\rceil$ and $m=j+l$. Since $`J_j\ge(H_m-H_j)/l`$, equations (4) and (6) give, for $z$ sufficiently small and $j$ large,

~~~math
     J_j\ge\left(1-O(\delta+1/j)\right)
                  \frac{R}{2j\ln2}(1-e^{-j/R}).                     \tag{7}
~~~

Indeed $m/j\le1+\delta+1/j$, the sampling estimate loses a relative $O(R/n)$ by concavity of $1-e^{-t}$, and the error divided by $l$ is $O(\delta\min(1,R/j))$. This proves (1).

## Early and late contributions to the variance

At $j=\lceil 2b\rceil$, the identity $\mathbb E e^{-Y/b}=1/2$ gives
$`J_j\le 1/(2(1-e^{-2}))`$. Since this constant is strictly less than $1/(2\ln2)$, (1) forces $R=O(b)$. Therefore $`J_j\gg R/b`$ there. The event $Y>j$ pays at least $(1/2-e^{-2})^2$ in the variance per occurrence, so $R\ll bW$.

Let $a=\ln2$ and $\phi(t)=(e^{-t}-1/2)^2$. The two contributions to $W$ are exactly

~~~math
 W_-=\int_0^a(-\phi'(t))\Pr(Y\le bt)\,dt,\qquad
 W_+=\int_a^\infty\phi'(t)\Pr(Y>bt)\,dt .
~~~

For $0\le t\le a$ the [repeated-position bound (3)](the-abel-gain-of-signed-pairs-and-the-variance-of-the-ordinary-transition.md#the-prime-cycle) gives

~~~math
 \Pr(Y\le bt)\ge \tfrac12(1-(1-1/n)^{\lfloor bt\rfloor})
            \ge \frac{bt}{2n}-O(1/n+b^2/n^2).
~~~

Integration by parts gives
$`W_-\ge (b/(2n))\int_0^a\phi(t)\,dt-o(b/n)`$, which yields the first term in (2). If $W\to0$ then $R=o(b)$. At each fixed $t>a$, (1) gives
$\liminf(b/R)\Pr(Y>bt)\ge1/(2t\ln2)$. Apply Fatou to the second integral to get (2). In particular the late contribution comes from information still present beyond every fixed multiple of $b$ greater than $\ln2$.

## Accumulating the information to the full length

For integers $j\ge\max(R,1)$ with $j/n$ sufficiently small and $j$ large, (7) gives

~~~math
 J_j\ge\frac R{2j\ln2}
       \left(1-O\left(e^{-j/R}+
           \sqrt{(j/n)\ln(2n/j)}+1/j\right)\right).
~~~

Summing from $\max(R,\lceil 2b\rceil)$ through a sufficiently small fixed fraction of $n$, and using $R=O(b)$, gives

~~~math
       H_n-H_{\lceil 2b\rceil}
            \ge \frac R{2\ln2}\ln(n/b)-O(R).                        \tag{8}
~~~

The errors have bounded sums against $1/j$. For the square root term use dyadic intervals with $j/n$ of order $2^{-i}$, each contributing $`O(\sqrt{1+i}\,2^{-i/2})`$.

The centering condition also gives an exact lower bound at the starting count. For $`0<z\le1`$,

~~~math
    \min(-\ln z,2)\ge\ln2+1-2z+4(1-\ln2)(z-1/2)^2.
~~~

Indeed the second derivative of $-\ln z$ decreases. By Taylor's integral formula its excess over the tangent at $1/2$, divided by $(z-1/2)^2$, is smallest at $z=1$ and equals $4(1-\ln2)$ there. The quadratic on the right is convex and at most two at both endpoints of $[0,1]$. Apply the inequality to $z=e^{-Y/b}$ and use $`H_j=\mathbb E\min(j,Y)`$ for $j\le n$. This gives

~~~math
        H_{\lceil 2b\rceil}\ge b\ln2+4(1-\ln2)bW .                   \tag{9}
~~~

Finally $`H_n\ln2\le B+O(R)`$ also for draws with replacement. To see this let $M$ minimize at $u$ on the whole list with largest rank, let $`M_0`$ be its saturation in $\mathbb Z^n$, and let $P$ project off its span. The rank $d$ of $P$ is at most $`K_n\le R`$ by nesting since $v\le u$ eventually. The projection of the integer lattice has covolume $`1/\det M_0`$ by completing a basis. At a given projection the number of readings is at most $`[M_0:M]`$.

Apply the [projected entropy argument](the-active-codimension-during-thinning-of-ordinary-powers.md#the-rank-term-at-the-remaining-scale) to the vector of integer bit totals at the $n$ sites. Given the list of $n$ draws the expected trace of the projected conditional covariance, averaged over lists, is $d/4$ as in (4). Add uniform noise on a centered Voronoi cell of the projected lattice. Its squared radius is at most $d/4$ by reverse orthogonal rounding with $d$ independent projected coordinate vectors of lengths at most one. The cell translates have disjoint interiors. Hence the projected discrete entropy in nats is at most $`\ln\det M_0+O(d)`$ by the Gaussian upper bound on differential entropy and Jensen over the lists. Adding $`\ln[M_0:M]`$ gives at most $\ln\det M+O(d)\le B+O(R)$. Combining with (8) and (9) proves (3).

These bounds force a fixed margin when the rank is a fixed fraction of $b$. They leave open inputs with both $b/n$ and $R/b$ tending to zero.

## A direct upper bound at every sample size

One can obtain (3) from (9) and $R=O(b)$ without integrating (7). In fact for $0\le j\le n$,

~~~math
      H_j\ln2\le B_v(w)-\frac R2\ln\frac n{j+R}+O(R).              \tag{10}
~~~

Work at the tied prefix and disclose the suffix bits at mean cost at most $jR/n$. Of the $\lfloor w/R\rfloor$ disjoint consecutive bases in (4), one has sum of squared column lengths at most $R/\lfloor w/R\rfloor=O(R^2/n)$. Reverse orthogonal rounding with these columns gives squared covering radius $O(R^2/n)$ for the lattice $\pi\mathbb Z^w$. The rounding is valid even if the columns generate only a sublattice, since distance to the full lattice can only be smaller.

After adding the corresponding Voronoi noise, the mean trace of the conditional covariance is now at most $jR/(4n)+O(R^2/n)$. The same Gaussian entropy bound in dimension $R$ therefore gives an upper bound of $(R/2)\ln((j+R)/n)+O(R)$ in nats on the mean differential entropy. Accounting for cell volume and possible multiplicity as above costs at most the log determinant of the minimizing lattice at $w$, which is at most $`B_v(w)`$. This proves (10). In particular the lower bound (3) holds even with $`B_v(w)`$ in place of $B$.

## The cost and the full digit range

Use $v=4B/n$ again and suppose $W$ is sufficiently small. The [tail estimate for independent draws](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#every-position-has-a-long-side) gives a matching upper estimate on the scale of (3). Put $L=\ln(n/b)$ and let $`S_D`$ be the log number of values with digits $0$ through $D$. With absolute constants,

~~~math
 \begin{aligned}
     B&\le b(\ln2)^2+C bWL,
     \\ S_D&\le b(\ln2)^2+C bWL+R\ln(D+1) \qquad(D\ge1).
 \end{aligned}                                                       \tag{11}
~~~

Thus when $b/n\to0$ and $WL\to0$, we have $`S_D\sim b(\ln2)^2`$ for all choices with $\ln D=o(b/R)$, using also the [lower bound for ordinary support](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-bound). This allows a longer range of alphabets if $R=o(bW)$.

To prove the first line let $`Z_a`$ be the sum of $a$ independent full binary words. For sufficiently large integer $a$ the [full-copy Fourier bound](the-active-codimension-during-thinning-of-ordinary-powers.md#the-rank-term-at-the-remaining-scale) gives its entropy in nats at least $(1-Ce^{-ca})B$. Indeed each absolute Fourier factor to the power $a$ is dominated by the characteristic function of a discrete Gaussian of parameter $\sqrt{a}/2$. Apply the [lattice estimate (5)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) at $\tau=e^4$ and compare the resulting cost with $B$. For the other direction, add $`Z_a`$ bit by bit to an independent list of $n$ uniform draws. Each extra bit costs at most its information against the original list, so

~~~math
 (1-Ce^{-ca}) B\le (\ln2)(H_n+anJ_n)
                         \le b(\ln2)^2+O(bW(L+a)).
~~~

Take $a$ a sufficiently large constant times $\ln(2/W)$ rounded up. Since $W\gg b/n$, this is $O(L)$ and the first line follows.

For the second line, use the same full-list projection of rank $d$ as in the proof of (3). The zonotope of the projected unit cube has volume at most $\sqrt{\binom nd}$ by Cauchy–Binet and Cauchy–Schwarz on its maximal minors. As in [counting the projected cube](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube), one fundamental cell of the projected integer lattice fits inside this zonotope. Indeed any $d$ independent columns give a parallelepiped for a sublattice, from which one can choose representatives for the full lattice. The cells added to projected digit vectors fit in $D+1$ times the zonotope. Accounting for the volume of a cell and the possible multiplicity above a projection gives

~~~math
        S_D\le\ln\det M+d\ln(D+1)+\tfrac12 d\ln(en/d).
~~~

Now $\ln\det M\le B$ and $d\le R\ll bW$, while $\ln(n/(bW))\ll L$. Monotonicity of $u\ln(en/u)$ on $[0,n]$ proves (11).
