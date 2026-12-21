# The neutral gain in an overlap of two ordinary binary sums

## The Abel deficit

Let $\beta$ be a nontorsion algebraic unit of degree $d$, with log Mahler measure $H$ sufficiently small. Write $\nu$ for the number of its conjugates of modulus one, counting both members of a complex pair. Put

~~~math
 \begin{gathered}
        B_n=\sum_{i=0}^{n-1}\{0,\beta^i\},\quad S_n=\ln|B_n|,\quad
        f_j=\ln|B_m+\beta^j B_m|-S_m,\quad r_m=1-1/m,
        \\ D_m= m\frac{\sum_{j=1}^m r_m^{j-1} f_j}
                     {\sum_{j=1}^m j r_m^{j-1}}-f_m .
 \end{gathered}
~~~

This is the [deficit at double length](an-integer-denominator-for-a-small-abel-average-at-double-length.md#the-remaining-divergence-question) at the original multiplier. The symmetry of $`B_m`$ up to translation and Ruzsa's triangle inequality give subadditivity of the $`f_j`$, so $`D_m\ge0`$ by the [finite Tauberian inequality (3)](an-integer-denominator-for-a-small-abel-average-at-double-length.md#a-finite-tauberian-inequality-for-subadditive-sequences).

**Theorem.** With absolute constants, taking the length limit separately for each unit,

~~~math
       \boxed{\displaystyle
          \limsup_{m\to\infty}
           \left|D_m-\frac{\nu\ln2}{e-2}\right|
                         \ll \nu H^{2/3}.}                           \tag{1}
~~~

In particular $`D_m\to0`$ when $\nu=0$. When $\nu>0$, the overlap itself gives the following lower bound, uniformly in $1\le j\le m$ at fixed $\beta$,

~~~math
       \boxed{\displaystyle
          f_j\ge S_{m+j}-S_m+
                       \nu\ln\frac{2m}{m+j}-o_\beta(1).}             \tag{2}
~~~

There is also a finite estimate independent of any starting length for (1) or (2). For integers $N\ge 4$ let $M=\lceil\sqrt N\rceil$ and $`W_N=\sum_{m=M}^N 1/m`$. Then

~~~math
        \boxed{\displaystyle
          \frac1{W_N}\sum_{m=M}^N\frac{D_m}{m}
              \ge\frac{\nu\ln2}{e-2}
                 -O\left(\frac{d\ln(2d)}{\ln N}+H\right).}           \tag{3}
~~~

For instance, for a Salem number of sufficiently small log measure the lower bound is a positive constant times $d$ once $N\ge (2d)^C$ with a large enough absolute $C$.

All counts at length $m$ transfer to any reduction $`\beta\mapsto y\in\mathbb F_p`$ with

~~~math
                    2mH+d\ln(4m)<\ln p .
~~~

Indeed a nonzero difference of words in any one count has log absolute norm at most the left side. A difference vanishing in the reduction has norm divisible by $p$. In particular (1) applies to reductions at $m$-bit primes for all sufficiently large $m$ depending on the unit. For (3) one can take a different reduction at each length subject to the displayed inequality. These conclusions do not assert that every sparse word at a prime has a lift preserving all its counts.

## Growth from a projected net

Let $A,D$ be nonempty finite subsets of an abelian group, and $\pi$ an additive map into $\mathbb R^b$, $b\ge1$. We may translate the projected sets separately, translating the projection of their sum accordingly. Suppose $\pi A\subseteq K$ for a compact convex body $K=-K$ and

~~~math
                    L\subseteq \pi D+\epsilon K
~~~

for a compact convex set $L$. Put $`\lambda=(\mathop{\mathrm{vol}} L/\mathop{\mathrm{vol}} K)^{1/b}`$. For any $r>0$,

~~~math
       \boxed{\displaystyle
         \frac{|A+D|}{|A|}
              \ge\left(\frac{r}{r+\epsilon}
                           \left(1+\frac{\lambda}{1+r}\right)\right)^b.}  \tag{4}
~~~

To prove this, let $a(x)$ count elements of $A$ projecting into $x+rK$ and let $c(x)$ count elements of $A+D$ projecting into $x+(r+\epsilon)K$. For any $y\in L$ choose a single element of $D$ projecting within $\epsilon K$ of $y$. Adding it is injective, so $c(x+y)\ge a(x)$. For each positive integer $h$ the level set $`\{c\ge h\}`$ therefore contains $`\{a\ge h\}+L`$. The level sets are compact and $`\{a\ge h\}\subseteq(1+r)K`$. Brunn–Minkowski gives

~~~math
          \mathop{\mathrm{vol}}\{c\ge h\}\ge
            \left(1+\frac{\lambda}{1+r}\right)^b
                                      \mathop{\mathrm{vol}}\{a\ge h\}.
~~~

For an empty level the inequality is immediate. Sum over $h$ and use $`\int a=|A|r^b\mathop{\mathrm{vol}}K`$ and $`\int c=|A+D|(r+\epsilon)^b\mathop{\mathrm{vol}}K`$. The argument keeps multiplicities in projection and requires no density assumption on $A$.

For the binary sums we have the exact identity

~~~math
             B_m+\beta^j B_m=B_{m+j}+\beta^j B_{m-j}                 \tag{5}
~~~

with $`B_0=\{0\}`$. Use any conjugation-invariant selection of $b>0$ neutral conjugates. In real coordinates take $`u_i`$ to consist of $\sqrt 2$ times the real and imaginary parts of one member of each chosen pair raised to power $i$. Write

~~~math
                    Z_n=\sum_{i=0}^{n-1}[-u_i/2,u_i/2].
~~~

The first summand on the right of (5) projects after centering into $`Z_{m+j}`$. The second summand has projected convex hull, after centering, a rotation of $`Z_{m-j}`$. Each point of this hull lies within Euclidean distance $\sqrt{mb}$ of an actual projected value. Indeed round each fractional coefficient independently to a bit of the same mean. The expected squared error is at most $mb/4$ since $`\|u_i\|^2=b`$.

For fixed $\beta$ and all neutral conjugates, $`Z_n/n`$ converges to a convex body $Z$ containing a ball about zero. These are the [neutral zonotopes](../2026-12-20/filling-the-embedding-body-with-a-neutral-conjugate.md#the-three-factors-of-the-body) after centering and rescaling. To recall the argument, the empirical law of $`u_i`$ converges by geometric summation on characters of the compact group generated by the neutral rotations. Its covariance is the identity by summing the pairwise products, since the selected conjugates are distinct and none is a root of unity. Thus the limiting support functions, half the limiting averages of absolute scalar products, are positive on the unit sphere. Convergence is uniform by the common Lipschitz bound.

Consequently in (4) we can use $`K=Z_{m+j}`$, the rotated $`Z_{m-j}`$ for $L$, $`\epsilon=O_\beta(m^{-1/2})`$ and

~~~math
                  \lambda=\frac{m-j}{m+j}+o_\beta(1)
~~~

uniformly, also when $m-j$ stays bounded. Take $r=m^{-1/4}$. This proves (2).

## The coefficient for a fixed unit

In the real embedding space scale the expanding coordinates of a word of length $n$ by $\sigma(\beta)^{1-n}$, leave the contracting coordinates unchanged and divide the neutral ones by $n$. Use ordinary plane coordinates for complex embeddings. Denote the product of the two endpoint sets and the limiting neutral body in these coordinates by $\mathcal B$. Explicitly, the contracting endpoint is the set of infinite binary sums of the contracting powers starting at zero, and the expanding endpoint uses the inverse powers. The limiting neutral body here is $Z/\sqrt2$ for the full set of neutral conjugates, since the centers divided by $n$ tend to zero. Omit the neutral factor when $\nu=0$. Put

~~~math
             a=\ln\frac{\mathop{\mathrm{vol}}\mathcal B}
                                  {\mathop{\mathrm{covol}}\mathbb Z[\beta]}-H .
~~~

The [filling theorem (2)](../2026-12-20/filling-the-embedding-body-with-a-neutral-conjugate.md#the-coefficient-bound), including its [extension to identified conjugates](../2026-12-20/filling-the-embedding-body-with-a-neutral-conjugate.md#when-a-power-identifies-conjugates), and [full density in the hyperbolic case](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements) give

~~~math
          S_n=nH+\nu\ln n+a+e_n,\qquad
             -E\le\liminf e_n\le\limsup e_n\le0 ,
             \qquad E\ll \nu H^{2/3}.                               \tag{6}
~~~

Indeed in the neutral case take the power of two there yielding $`1/(400H)<Q\le1/(200H)`$, with loss $E=3\nu/(2(Q-1)^{2/3})$. In the hyperbolic case take $E=0$.

For the needed lattice upper bounds, the scaled order has covering radius tending to zero. A basis is obtained by multiplying the power basis by $\beta^{\lfloor n/2\rfloor}$ before scaling. Each scaled basis vector tends to zero in every coordinate. Attaching fundamental cells therefore bounds the count in a shrinking neighborhood of any fixed compact set by its volume plus $o(1)$, divided by the scaled covolume. This gives the upper side in (6).

For $`B_m+\beta^jB_m`$ scale the endpoints as at length $m+j$ and the neutral coordinates by $1/(2m)$. If $j\to\infty$, the scaled sets lie within a shrinking neighborhood of $\mathcal B$. In fact by (5) each extra endpoint contribution begins at distance $j$ from its end. Both neutral blocks of length $m$ approach the same limiting body after dividing separately by $m$, since the neutral rotations preserve the limiting law. Their half-sum approaches that body by convexity. The same lattice argument gives

~~~math
        \ln|B_m+\beta^j B_m|\le (m+j)H+\nu\ln(2m)+a+o_\beta(1)
                                      \qquad(j\to\infty).
~~~

For bounded $j$ an upper bound with $`O_\beta(1)`$ in place of the last error follows by enclosure in a fixed larger compact body. The lower bound from (2) and (6) differs from the upper main term by at most $`E+o_\beta(1)`$, using (5) alone when $\nu=0$. Thus for $j\to\infty$,

~~~math
               |f_j-jH-\nu\ln2|\le E+o_\beta(1).
~~~

The bounded indices have vanishing weight in the average. The ratio $`m\sum_j r_m^{j-1}/\sum_j j r_m^{j-1}`$ tends to $(e-1)/(e-2)$. The linear part cancels exactly, proving (1).

## A finite family of separated coordinates

We prove (3). Assume $N\ge(100d)^{16}$ since otherwise nonnegativity suffices after enlarging the absolute constant. Set

~~~math
            U=\lceil N^{1/4}\rceil,\qquad
            R_N=d\ln(2d)/\ln N .
~~~

Select a conjugation-invariant sublist of $b$ neutral conjugates at mutual distance at least $N^{-1/8}$, with $`\nu-b=O(R_N)`$. Indeed take a maximal disjoint collection of closer pairs and remove the endpoints and their conjugates. The [discriminant bound for disjoint pairs (3)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) bounds the number removed as claimed. If $b=0$ take all the quantities $`v_n`$ below equal to zero and use (5) alone.

For $b>0$ use these coordinates in $`u_i,Z_n`$. For $n\ge U$ we have

~~~math
       \frac n2 I\ \le\ \sum_{i=0}^{n-1}u_i u_i^{\mathsf T}
                       \ \le\ 2n I .
~~~

Indeed in a unit direction the scalar products are sums of the $b$ neutral powers with conjugate-symmetric coefficients of squared norm one. The off-diagonal terms in the sum of squares cost at most $2bN^{1/8}$ by geometric summation. Since $`\|u_i\|=\sqrt b`$, the support function of $`Z_n`$ is between $n/(4\sqrt b)$ and $n$ on the unit sphere, by the second moment bound and Cauchy–Schwarz.

In fact the volume satisfies

~~~math
         \left(\frac{n}{2\sqrt b}\right)^b
                 \le \mathop{\mathrm{vol}}Z_n
                 \le \left(\frac{C n}{\sqrt b}\right)^b .
~~~

The upper bound is the volume of an enclosing ball. For the lower bound the sum of the squares of the maximal column minors is at least $(n/2)^b$, by Cauchy–Binet, and each minor is at most $b^{b/2}$ by Hadamard. Use the [zonotope formula](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) for the sum of the absolute minors. Put

~~~math
             v_n=b^{-1}\ln\mathop{\mathrm{vol}} Z_n-\ln(n/\sqrt b)
              \quad(n\ge U),\qquad v_n=0\quad(0\le n\lt U).
~~~

These numbers are absolutely bounded. For $M\le m\le N$ and $m-j\ge U$, use (4) as before with

~~~math
      \epsilon=4b/\sqrt m,\quad r=\sqrt\epsilon,\qquad
      \lambda=\frac{m-j}{m+j}\exp(v_{m-j}-v_{m+j}).
~~~

Thus the log gain over $`S_{m+j}`$ is at least $b\ln(1+\lambda)-O(b^{3/2}m^{-1/4})$, with error $`O(R_N)`$ in our range. Linearize $x\mapsto\ln(1+t e^x)$ at zero from below by convexity, with $t=(m-j)/(m+j)$. We obtain

~~~math
 \boxed{\displaystyle
       f_j\ge S_{m+j}-S_m+\nu\ln\frac{2m}{m+j}
               +b\frac{m-j}{2m}(v_{m-j}-v_{m+j})-O(R_N).}           \tag{7}
~~~

We used $`\nu-b=O(R_N)`$. When $`m-j<U`$ the two added terms are $`O(dU/m)=O(R_N)`$, so (7) holds for all $1\le j\le m$. Before linearization the volume bound also gives

~~~math
        f_j\ge S_{m+j}-S_m+c\nu-O(R_N)\qquad(1\le j\le m/2)
~~~

for an absolute $c>0$, since $\lambda$ is bounded away from zero on this interval.

## Logarithmic averaging

Here is a discrete averaging identity for any bounded sequence $`a_n`$ on the nonnegative integers and continuously differentiable $g$ on $[0,1]$. For either sign,

~~~math
     \sum_{m=M}^N \frac1{m^2}\sum_{j=1}^m g(j/m)a_{m\pm j}
        = \left(\int_0^1g(x)\,dx\right)
                    \sum_{n=M}^N\frac{a_n}{n}
                      +O_g(\|a\|_\infty).                            \tag{8}
~~~

Indeed for the plus sign, at $2M\le n\le N$ the coefficient of $`a_n`$ sums $t^{-2}g(n/t-1)$ over integers $`n/2\le t<n`$. The integral is $n^{-1}\int g$, and the sum differs by $`O_g(n^{-2})`$ by integrating the derivative and bounding the endpoints. The remaining indices $`M\le n<2M`$ and $`N<n\le2N`$ have bounded total absolute weight. For the minus sign at $M\le n\le N$ use $t^{-2}g(1-n/t)$ for $`n<t\le N`$. Extending the integral to infinity costs $`O_g(1/N)`$ per index and gives $n^{-1}\int g$, with the same sum error. The indices $`0\le n<M`$ cost at most $`O_g(M\sum_{m\ge M}m^{-2})`$.

For all $n\ge1$ write

~~~math
                  S_n=nH+\nu\ln n+C_n,
             \qquad |C_n|\ll d\ln(2d).
~~~

This is the [uniform binary count (1)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums). In particular the error here needs no fixed-field starting threshold. Substitute in (7) and use the exact value of $`f_m`$,

~~~math
 \begin{aligned}
         f_j&\ge jH+\nu\ln2+C_{m+j}-C_m
                +b\frac{m-j}{2m}(v_{m-j}-v_{m+j})-O(R_N),

         \\ f_m&=mH+\nu\ln2+C_{2m}-C_m .
 \end{aligned}
~~~

In $`D_m`$ the linear terms cancel exactly. The coefficient multiplying $`f_j`$ before subtracting $`f_m`$ is

~~~math
        \frac{m r_m^{j-1}}{\sum_{i=1}^m i r_m^{i-1}}
             =\frac{g(j/m)}m+O(m^{-2}),\qquad
                             g(x)=\frac{e^{-x}}{1-2/e}.
~~~

Its sum over $j$ is $(e-1)/(e-2)+O(1/m)$. Apply (8) to the differences containing $`C_n`$ and $`v_n`$, using the functions $g(x)$ and $(1-x)g(x)/2$. Together they cost $O(d\ln(2d))$ in the unnormalized logarithmic sum, apart from the endpoint $`C_{2m}-C_m`$.

To account for the even indices at that endpoint,

~~~math
   \sum_{m=M}^N\frac{C_{2m}-C_m}{m}
       =\sum_{m=M}^N\frac{C_{2m}-C_{2m+1}}{2m}
                                  +O(d\ln(2d)).
~~~

Indeed the half-sums give the logarithmic sum on $[2M,2N+1]$ up to a summable weight error, and changing the two endpoints by these factors costs $O(d\ln(2d))$. Since $`S_{2m+1}\ge S_{2m}`$, each numerator on the right is at most $H+\nu/(2m)$. Dividing by $`W_N\asymp\ln N`$ gives (3), even with $H/2$ in place of the $O(H)$ loss.

The fixed-unit conclusion (1) separates the two signatures in this test. For units with $H\to0$ it forces divergence in the iterated limit if $\nu\to\infty$. It leaves open a sequence of small measures with bounded $\nu$, as well as the general uniform assertion at a single prime width.
