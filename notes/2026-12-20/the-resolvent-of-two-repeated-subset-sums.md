# A resolvent from intersections of repeated subset sums

There is an exact Abelian limit of finite polynomials formed at the original bit length. It is smooth up to the unit circle, with a positive discrete measure giving every derivative at one. A single ratio of adjacent derivatives at growing orders detects the bottom of the support.

## The finite counts

Let $p$ range over odd primes of bit length $n$, with uniform average $\mathbb E_p$. Write $S=S_n(x)$ for the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in the prime field, $s=|S|$ and $jS$ for $j$ copies added together. Retain the multipliers satisfying

~~~math
       \mathop{\rm ord}_p(x)\ge n,\qquad s^{68}\le2^n,\qquad
                          |2S|\le n^{1/32}s .                        \tag{1}
~~~

Put $B=nS$ and use

~~~math
        w_x=\left(\frac{|B|}{|B+B|}\right)^2,\qquad
        c_m(x)=\frac{|B\cap x^m B|}{|B|},\qquad 0\le m\le N=\lfloor n/2\rfloor .
~~~

Put $u=(\ln 2)/68$. Include one known geometric progression so all ratios are defined even when (1) is empty. Form the polynomial

~~~math
      F_n(z)=\sum_{m=0}^N b_{n,m}z^m,\qquad
      b_{n,m}=e^{-um}+\mathbb E_p\sum_{x\ {\rm retained}}w_x c_m(x).
                                                                    \tag{2}
~~~

Write $H(P)=\ln M(P)$ and $d(P)=\deg P$. Below $P$ runs through monic irreducible integer polynomials of nontorsion units with $H(P)<u$. Put $h$ equal to the infimum of log Mahler measures of all nontorsion units and $h_0=\min(h,u)$.

**Abelian limit.** On the closed unit disk, uniformly together with each fixed order of differentiation,

~~~math
    \boxed{\displaystyle
      F_n(z)\longrightarrow F(z)=
          \frac1{1-e^{-u}z}+
                 \sum_P\frac{4^{-d(P)}}{1-e^{-H(P)}z}.}              \tag{3}
~~~

The exact weight is $4^{-d}$ per polynomial. It has no factor depending on the discriminant, signature, index of the order or density of ordinary binary sums in a body.

**A converse using two finite counts.** Write $D_{n,k}=F_n^{(k)}(1)/k!$. For every integer sequence $k=k(n)\to\infty$ with $k=o(n)$,

~~~math
 \boxed{\displaystyle
    D_{n,k}^{1/k}\ \longrightarrow\ \frac1{e^{h_0}-1},
     \qquad
    \frac{D_{n,k+1}}{D_{n,k}}
                  \ \longrightarrow\ \frac1{e^{h_0}-1}.}            \tag{4}
~~~

Zero in the denominator means positive infinity. For example take $k=\lfloor\sqrt n\rfloor$. Giving each $m$ probability proportional to $\binom mk b_{n,m}$ makes the second expression the expectation of $(m-k)/(k+1)$. In fact $m/k$ concentrates at $1/(1-e^{-h_0})$ for $h_0>0$ and escapes every bounded interval for $h_0=0$.

Consequently even a finite lower limit of that expectation, or positive probability bounded away from zero of $m\le Ck$ along a subsequence for some fixed $C$, would prove a uniform positive gap. We give an unconditional growing bound below. A fixed bound remains open.

## Reading the degree by doubling

The [degree estimate (1)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#uniform-bound-at-a-single-prime) supplies for each retained $x$ a unit $\beta$ reducing to $x$, of degree $d$ and log measure $H<u$. Indeed the normalized additive energy is at least $s/|2S|$ by Cauchy–Schwarz, so

~~~math
                       d\le16\ln(|2S|/s)\le\tfrac12\ln n .            \tag{5}
~~~

For all sufficiently large $n$ all sets and equalities in (2) lift exactly to $\beta$. A nonzero difference of words of length at most $2n$ with digits in $[0,2n]$ has absolute norm at most $(4n^2)^d e^{2nH}<p$. Reduction to zero would make this norm divisible by $p$.

Use the lattice $\mathcal R=\mathbb Z[\beta]$ with covolume one in the real embedding space $V$ in power basis coordinates. Let $L$ denote multiplication by $\beta$, and put

~~~math
    K_n=\sum_{i=0}^{n-1}[-\beta^i/2,\beta^i/2],\qquad
    v_n=|K_n|,\qquad a_n=\tfrac12\sum_{i=0}^{n-1}\beta^i .
~~~

Here the brackets denote segments and bars on bodies denote volume. For the minimal polynomial $P$ let $`A=\|P\|_1\le 2^d e^H`$, by multiplying the linear factors. For every integer $j>A+1$, in particular $j=n,2n$ for sufficiently large $n$ under (5), we have in the lattice

~~~math
   \mathcal R\cap(ja_n+(j-A)K_n)\ \subseteq\ jS
                            \ \subseteq ja_n+jK_n .                     \tag{6}
~~~

Choose a real word for a target in the first set with every digit in $[A/2,j-A/2]$ and an integral representative of degree below $d$. The difference of the polynomials is a real multiple of $P$ by polynomial division and real linear independence of the power basis in $V$. Round the quotient coefficients to nearest integers. Adding the resulting multiple of $P$ to the integral representative changes each real digit by at most $A/2$ and preserves the target. Splitting each integral digit into $j$ bits proves (6).

The centered fundamental cell spanned by the first $d$ powers is contained in $K_n$. Attaching cells to lattice points therefore gives

~~~math
   (j-A-1)^d v_n\le |jS|\le (j+1)^d v_n .
~~~

For the lower estimate the cells centered at points of the inner body in (6) cover the body with its scale decreased by one. By (5), $d(A+1)/n=O(n^{-1/2})$, so uniformly

~~~math
       \frac{|2nS|}{|nS|}=2^d(1+O(n^{-1/2})),\qquad
                       w_x=4^{-d}(1+O(n^{-1/2})).                    \tag{7}
~~~

In particular rounding the base-two logarithm of this doubling constant recovers $d$ at every retained input for large $n$.

## Intersecting the two windows

Write $V=V_+\oplus W$ with $V_+$ the expanding coordinates and $W$ all others, including any unit-circle places. Use product measure giving our volume on $V$. Put $r=\dim V_+$ and let $\pi$ be projection to $V_+$. Define

~~~math
          J(K)=\frac{|\pi K|\ \sup_y |K\cap\pi^{-1}(y)|}{|K|}
~~~

for a convex body $K$ with fiber volume calculated in $W$. Then

~~~math
      1\le J(K)\le\binom dr\le 2^d,\qquad
      \frac{|K\cap L^m K|}{|K|}\le J(K)e^{-mH}.                      \tag{8}
~~~

Indeed the fiber volume at a point a fraction $t$ of the way from a maximizing base point to any projected point is at least $(1-t)^{d-r}$ times its maximum, by convexity. Integrating gives the reciprocal binomial factor since the homothetic projections have volumes $t^r|\pi K|$. For the intersection take the projection from $K$ and bound each fiber using $L^m K$. The absolute determinant of $L^m$ on $W$ is $e^{-mH}$ by the unit condition.

Apply the same fiber bound to the intersection of any translates of $(n+1)K_n$ and $(n+1)L^m K_n$. Both enlargements accommodate the **same** fundamental cell centered at each common lattice point, using the basis $\beta^m,\ldots,\beta^{m+d-1}$. These columns are common to the windows because $m\le N$ and $d\le n/2$. They form a basis because $\beta$ is a unit. By (6) and (8),

~~~math
         c_m(x)\le (1+O(n^{-1/2}))J(K_n)e^{-mH}
                    \le (1+O(n^{-1/2}))2^d e^{-mH}.                 \tag{9}
~~~

For each **fixed** $\beta$, writing $b$ for the number of unit-circle conjugates with multiplicity, we have

~~~math
       v_n\sim C_\beta e^{nH} n^b,\qquad J(K_n)\longrightarrow1 .
                                                                    \tag{10}
~~~

Scale the expanding coordinates by $\beta_+^{1-n}$, the contracting ones by one and the neutral ones by $1/n$. These block diagonal changes preserve $J$. In the Hausdorff metric the scaled $K_n$ converge to the product of three bodies. The nonneutral factors are the sums of centered segments generated by the nonnegative powers of $\beta_+^{-1}$ and of the contracting vector $\beta_-$, respectively. For the neutral factor with generator vectors $v_i^0=\beta_0^i$ the limiting support function in direction $\xi$ is

~~~math
       \lim_n \frac1{2n}\sum_{i=0}^{n-1}
                                   |\langle \xi,v_i^0\rangle| .
~~~

The limit exists by geometric summation on characters and uniform approximation on the compact closure of the powers. Convergence is uniform on the sphere by the common Lipschitz bound. The limit is positive in every nonzero direction since the powers span by Vandermonde and the limiting Haar measure has full support. The nonneutral factors also have interior by Vandermonde. A zero-dimensional factor is omitted. To see the product, keep a fixed number of generators at each end for the corresponding nonneutral factor. Their neutral contributions tend to zero. The remaining nonneutral tails are uniformly small as this fixed number increases, by geometric summation. The limiting centered product has interior, so for each $\epsilon>0$ its dilates by $1\pm\epsilon$ sandwich the scaled bodies eventually. This gives (10) for both the volumes and the quotient defining $J$.

For a lower bound the common positions give $L^m(nS_{n-m}(\beta))\subset B\cap L^m B$. Equations (6) and (10) therefore imply, uniformly for this fixed unit and $0\le m\le N$,

~~~math
        (1-o(1))(1-m/n)^b e^{-mH}\le c_m(x)
                                    \le(1+o(1)) e^{-mH}.             \tag{11}
~~~

In particular the leading constant is one for $m=o(n)$ in every signature.

## Passing to the prime average

For fixed $P$ in (3) all reductions of a root are retained eventually. The order test follows by taking norms of $\beta^i-1$ for $1\le i<n$, bounded by $2^d e^{nH}<p$. The [fixed-unit count (3)](a-power-saving-for-the-exceptional-geometric-lists.md#the-size-at-a-prescribed-count) and the embedding box bound there give $s\asymp_P e^{nH}n^b$ and $|2S|\ll_P e^{nH}n^b$. They apply since $u<\frac12\ln(49/48)$. Reduction preserves these counts by the norm argument. As $H<u$ this proves (1) for large $n$.

The mean number of roots of each fixed $P$ in this prime interval tends to one by the prime ideal theorem, as in [the passage to the degree sum](the-total-contribution-of-large-degrees-to-binary-collisions.md#passing-to-the-degree-sum). Distinct polynomials in any fixed finite list have disjoint sets of reductions eventually by the resultant. Each root contributes the same finite counts. By (7) and (11) their averaged contribution to $b_{n,m}$ thus tends to $4^{-d}e^{-mH}$ for fixed $m$.

To justify truncating to a finite list, the [polynomial count (4)](the-total-contribution-of-large-degrees-to-binary-collisions.md#counting-the-candidate-degrees) bounds the number of retained inputs with a degree $d$ witness by $C e^{0.0052d}$ at every prime. Combining (7) and (9), their total contribution for $m\le N$ is at most

~~~math
                C' e^{-0.68d} e^{-m h_d},                            \tag{12}
~~~

where $h_d$ is the least log measure in the list at degree $d$, omitting empty degrees. This bound also holds for the degree sum in (3). To truncate, first include every reduction from degrees below the chosen cutoff, then use (12) for all other retained inputs. This avoids a uniqueness assumption on the witness in (5).

The [Dobrowolski–Louboutin estimate](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1) bounds $1/h_d$ by a power of $\ln(2d)$ up to an absolute factor. Thus (12) is summable in $d,m$ even after multiplication by any fixed power of $m$. This proves (3) by dominated convergence, taking $b_{n,m}=0$ above $N$. Splitting at $d=m$ also gives, as $m\to\infty$, uniformly in $n$,

~~~math
        b_{n,m}\le
        \exp\left[-(9/4-o(1))m
                   \left(\frac{\ln\ln m}{\ln m}\right)^3\right].      \tag{13}
~~~

For $d\le m$ use eventual monotonicity of the lower bound and positivity in fixed degree. For larger degrees use the exponential tail. Before averaging, the bound holds with the same proof at every prime.

## The derivative ratio at growing order

Here is a useful general argument. Let $N\asymp n$, $b_{n,m}\ge0$ for $0\le m\le N$ and suppose

~~~math
 \begin{aligned}
     b_{n,m}&\le C e^{-m h_0},
     \\ b_{n,m}&\ge c_v e^{-mv}
            \quad\text{for every fixed }v>h_0
            \text{ and all sufficiently large }n\text{ depending on }v .
 \end{aligned}                                                       \tag{14}
~~~

The bounds are uniform in $m$ through $N$. Equation (12) gives the upper bound here. The reference term or any one fixed polynomial with $H(P)<v$ gives the lower bound by (7), (11) and the prime ideal theorem, since $1-m/n\ge1/2$. No uniformity in the degree is needed for that lower bound.

For $a>0$ write $L(a)=1/(e^a-1)$. The identity

~~~math
      \sum_{m\ge k}\binom mk e^{-am}
                    =\frac{L(a)^k}{1-e^{-a}}                         \tag{15}
~~~

bounds $D_{n,k}=\sum_{m=k}^N\binom mk b_{n,m}$ from above up to a constant at $a=h_0>0$. At each fixed $a=v>h_0$ the same expression bounds it from below up to a positive constant for large $n$. Indeed deleting $m>N$ loses a vanishing fraction of (15), by comparison with (15) at $a/2$ and the factor $e^{-aN/2}$ since $k=o(n)$. Let $v$ decrease to $h_0$. This proves the first limit in (4), including the infinite case.

Let $M$ have the normalized weights $\binom mk b_{n,m}$. For $h_0>0$ and $t$ near zero, (14), (15) and the first limit imply

~~~math
    \limsup_n k^{-1}\ln\mathbb E e^{tM}
                   \le\ln L(h_0-t)-\ln L(h_0) .
~~~

The right side has derivative $1/(1-e^{-h_0})$ at zero. Exponential Markov bounds with small fixed $t$ of either sign now give exponentially small probability of any fixed deviation of $M/k$ from this value. A fixed positive $t$ gives $\Pr(M/k>y)\le e^{-kty/2}$ for all large $y$ and $n$, so the means converge too. If $h_0=0$, the total unnormalized weight at $m\le C_1 k$ is at most $C(1+C_1k)2^{C_1k}$ for every fixed $C_1$, while $D_{n,k}^{1/k}\to\infty$. Thus $M/k$ escapes and its mean diverges. The identity $\binom m{k+1}/\binom mk=(m-k)/(k+1)$ proves (4).

The sharp growth criterion can equally be applied to the limiting analytic function. Indeed (3) gives

~~~math
   \frac{F^{(k)}(1)}{k!}=
      \frac{L(u)^k}{1-e^{-u}}
           +\sum_P4^{-d(P)}\frac{L(H(P))^k}{1-e^{-H(P)}} .           \tag{16}
~~~

These are moments of a finite positive measure. Their successive ratios increase weakly by Cauchy–Schwarz and converge to $L(h_0)$, by taking roots and retaining one term at a time. The radius of the Taylor series at one is exactly $e^{h_0}-1$. If this is positive then (3) converges locally uniformly in $|z|<e^{h_0}$ by the exponential degree bound. Thus analyticity across one is equivalent to the gap. Smoothness at one, proved above, allows radius zero.

### What the finite bound supplies

For $k\to\infty$ put $g_k=(\ln k/\ln\ln k)^3$. Uniformly for $k\le N$,

~~~math
         D_{n,k}^{1/k}\le (4/9+o(1))g_k,\qquad
         \frac{D_{n,k+1}}{D_{n,k}}=O(g_k\ln g_k).                    \tag{17}
~~~

For the first assertion split at $m=k(\ln k)^5$. Below this cutoff (13) permits $a=(9/4-o(1))/g_k$ in (15). Above it, $\binom mk\le (em/k)^k$ costs at most half the exponent in (13) for large $k$. Indeed $(1+\ln(m/k))/m$ divided by $(\ln\ln m/\ln m)^3$ decreases there and is small already at the cutoff. This remaining sum tends to zero. For the second assertion the same comparison works above $m=C_2 k g_k\ln g_k$ with an absolute sufficiently large $C_2$. The sum with the additional factor $m$ above that point is $o(e^{-uk})$, since half the exponent in (13) is there at least a constant times $C_2 k\ln g_k$, and a further quarter makes the series summable. Use $D_{n,k}\ge e^{-uk}$ and bound $M$ by the cutoff on the remaining range. This proves (17). A bound independent of $k$ for either quantity along even one sequence $k\to\infty$, $k=o(n)$ would settle the remaining question.

## A sharper estimate at the square root order

At $k=\lfloor\sqrt n\rfloor$ we can also evaluate the ratio at each single multiplier in (1), before averaging. In this section define

~~~math
       Q(x)=\frac{\sum_{m=0}^N\binom m{k+1} c_m(x)}
                       {\sum_{m=0}^N\binom mk c_m(x)} .
~~~

Then uniformly on (1),

~~~math
    \boxed{\displaystyle
        Q(x)=\frac{1+O(n^{-1/4}\ln n)}{s^{1/n}-1},
        \qquad
        \frac{D_{n,k+1}}{D_{n,k}}\le
          (4/9+o(1))\left(\frac{\ln\ln n}{\ln\ln\ln n}\right)^3 .}    \tag{18}
~~~

The second bound concerns (2), including its doubling condition. It does not require any estimate of how many primes realize a particular polynomial.

Indeed the norm packing bound for words with digits up to $n$ gives $|B|\le (3n^2)^d e^{nH}$. To see it, use radii $n^2\max(1,|\sigma\beta|)^n$ in the embeddings. After dividing by those radii the points have maximum-norm separation at least $(n^{2d}e^{nH})^{-1/d}$ by the integral norm of a difference, so pack disjoint balls of half this radius. Likewise $s\le(3n)^d e^{nH}$. The [binary volume bound](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $s\ge e^{nH}$ and at least $e^{(n-m)H}$ ordinary sums in the common window. Thus by (5) and (9), with an absolute constant $C$,

~~~math
     e^{-C(\ln n)^2}\le c_m(x)e^{mH}\le e^{C(\ln n)^2},
         \qquad 0\le (\ln s)/n-H\le C(\ln n)^2/n .
~~~

Under the normalized infinite weights in (15) with $a=H$, the variable $M-k$ has the law of a sum of $k+1$ independent geometric variables on the nonnegative integers with mean $L=L(H)$, by multiplying generating functions. Here $1<L\ll(\ln\ln n)^3$ by (5) and the degree lower bound on $H$. For one such variable $G$,

~~~math
        \mathbb E e^{t(G/L-1)}
          =\frac{e^{-t}}{1-L(e^{t/L}-1)}
          \le e^{C_1t^2}\qquad(|t|\le1/4)
~~~

uniformly in $L\ge1$ by Taylor expansion with bounded second derivative of the logarithm. Hence for $0<r\le1$ the probability that $(M-k)/((k+1)L)$ differs from one by more than $r$ is at most $2e^{-c_1kr^2}$ by exponential Markov bounds. Choose $r=C_2\ln n/\sqrt k$ with $C_2$ a sufficiently large absolute constant. The entire central interval is below $N$. Truncation at $N$ and reweighting by $c_m(x)e^{mH}$ leave exceptional probability $O(n^{-3})$, since the relative weight changes by at most $\exp(2C(\ln n)^2)$. The normalized variable is at most $n$ after truncation. Taking means yields $Q(x)=L(H)(1+O(r))$. Replacing $H$ by $(\ln s)/n$ costs relative error $O((\ln n)^2(1+L)/n)=o(r)$.

Finally the aggregate ratio is a convex combination of these ratios and the analogous ratio for the reference term. The latter is at most $L(u)$ by truncation. The [Dobrowolski–Louboutin bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1) through $d\le(\ln n)/2$ gives the second assertion of (18). The improvement over (17) still grows with the bit length.
