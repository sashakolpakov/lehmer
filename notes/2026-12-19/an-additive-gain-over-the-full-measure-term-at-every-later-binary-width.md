# An additive gain over the full measure term at every later binary width

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Write $Y_N$ for the number of distinct sums of subsets of $1,\alpha,\ldots,\alpha^{N-1}$, and $Y_{N,k}$ for the count when exactly $k$ sites are selected. Put $R=N/d$.

**Theorem.** For sufficiently small $H>0$ and sufficiently large $R$, uniformly at every integer $k$ with $|2k/N-1|\le1/64$,

~~~math
    \boxed{\displaystyle
       \ln Y_N\ge\ln Y_{N,k}\ge NH+
         c d\min\big\{R^{1/4}(\ln R)^{3/4},
                       \ H^{-1/3}\ln(1/H)\big\}.}                       \tag{1}
~~~

The cutoffs and $c>0$ are absolute. This adds a positive term to the entire $NH$ contribution, including when $NH$ is much larger than the fourth-root bound. There is no restriction on degree changes at powers or on unit-circle conjugates. The estimate does not prove that $H$ is bounded away from zero.

The mechanism is preservation of a gain at an earlier width. For $H\le1/100$, any $1\le L\le N$ satisfies

~~~math
        \boxed{\ln Y_N\ge(N-L)H+\ln Y_L-d\ln64.}                       \tag{2}
~~~

A fixed-cardinality version below retains a free set of final positions. The earlier contribution can in particular come from a word at any stride fitting on those positions.

## Preserving the earlier support

Let $T$ act in real coordinates by multiplication by the reciprocals of all the conjugates outside the unit circle. Represent a complex pair by a single plane, and put $b$ equal to one at each real coordinate and each complex coordinate. Let $a$ be the dimension of this real space. We have $1\le a\le d$, $|\det T|=e^{-H}$ and $b$ is cyclic by Vandermonde. Put

~~~math
      Z=\left\{\sum_{i\ge0}u_i T^i b:|u_i|\le1\right\},\qquad
      A=\left\{\sum_{i\ge0}s_i T^i b:s_i\in\{-1,1\}\right\}.
~~~

The [self-affine inclusion (1)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) gives $Z/32\subseteq A\subseteq Z$. Both sets are compact and $Z$ is centrally symmetric, convex and of positive volume. For every finite length, the distinct values of a sign prefix here correspond exactly to the ordinary binary readings, by changing signs to bits, reversing positions and evaluating at a conjugate. The number of selected sites is the number of positive signs.

Put $m=N-L$. For each $z\in A$ select its first $m$ signs in any expansion. The residual after these signs is in $T^m A$. Append all the length-$`L`$ sign words. This produces $Y_L$ different readings near $z$, each differing from $z$ by a vector in $T^m(2Z)$ since all the appended sums belong to $Z$. Integrate the number of distinct length-$`N`$ readings in $z+T^m(2Z)$ over $z\in A$. Then

~~~math
             Y_L\,32^{-a}\mathop{\mathrm{vol}}Z
                 \le Y_N\, e^{-mH} 2^a\mathop{\mathrm{vol}} Z.
~~~

This proves (2). The choice of an expansion is only used pointwise. The function integrated is a finite sum of indicators of translates.

## Simultaneous control of the count

For $H\le1/100$ and $L\ge 400000d$, take $l=\lfloor L/4\rfloor$. We prove

~~~math
      \boxed{\displaystyle
          \ln Y_{N,k}\ge (N-L)H+\ln Y_l-\ln(l+1)-C d}                 \tag{3}
~~~

whenever $L\le N$ and $|w|\le1/64$ for $w=2k/N-1$. In particular the loss here is independent of how far the word is continued beyond $L$.

Let $u_{-1}=0$ and take any real inputs $|u_i|\le1$ for $i\ge0$. Set

~~~math
                   v_i=w+(u_i-u_{i-1})/128 .
~~~

Then $|v_i|\le1/32$, and $\sum_{i<m}v_i$ differs from $mw$ by at most $1/128$. The set of infinite readings with these inputs is exactly

~~~math
          K=w(I-T)^{-1}b+\frac1{128}(I-T) Z.
~~~

Writing $P$ for the minimal polynomial of $\alpha$, the nonzero integer $P(1)$ gives

~~~math
        1\le|P(1)|\le 2^{d-a} e^H |\det(I-T)| .
~~~

Indeed bound each factor for a conjugate of modulus at most one by two, and factor the outside moduli out of the rest. Thus $`\mathop{\mathrm{vol}}K\ge e^{-C d}\mathop{\mathrm{vol}}Z`$ with an absolute constant. This telescope avoids a volume loss growing with $m$.

For every $z\in K$ we need an exact sign representation with controlled count on its first $m$ sites. Use the real power series

~~~math
           f(z)=\prod_{\gamma\in\mathop{\mathrm{spec}}T}
                     \frac{1-z/\gamma}{1-\bar\gamma z}
                =\sum_{j\ge0}f_jz^j ,
~~~

including both members of a complex pair. This gives $f_0=1$, $f(T)=0$ and modulus $e^H$ on the circle. Thus by Parseval and the [partial sum estimate (2)](the-exact-small-measure-bound-at-one-fixed-cardinality.md#two-estimates-for-partial-sums),

~~~math
         \sum_{j\ge1} f_j^2=e^{2H}-1,\qquad
                 \left|\sum_{j=0}^t f_j\right|\le12a \quad(t\ge0).
~~~

The partial sum estimate uses only the variation $2\pi a e^H$ on the circle, so applies to these roots without change.

Take $`M\ge\max\{m,1\}`$ and $C=(f_{i-j})_{0\le i,j\lt M}$ with negative indices zero. Let $h$ be the indicator column of $[0,m)$ in these coordinates. Use the [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) on

~~~math
      \begin{pmatrix}
            C&0\\ h^* C/(1000a)&1
      \end{pmatrix}
~~~

with the first $M$ inputs $v_i$ and last input zero. The squared off-diagonal norm of each column is at most $e^{1/50}-1+(12/1000)^2<67/3200$. We obtain signs $s_i$ and errors $|e_i|\le50$ satisfying

~~~math
        s_i-v_i=\sum_{j=0}^i f_{i-j}e_j\quad(0\le i\lt M),\qquad
          \left|\sum_{i\lt m}(s_i-v_i)\right|\le51000a .
~~~

The last bound follows from the auxiliary sign and its error. A diagonal subsequence as $M\to\infty$ gives the same constraints on the infinite sequence. The convolution has zero reading since $f(T)=0$ and the series converge absolutely. This gives the desired sign representation of $z$.

If $j$ signs are positive among the first $m$, then

~~~math
        |2(k-j)-L(1+w)|\le51000a+1,\qquad
                     L/3\le k-j\le 2L/3 .
~~~

The second assertion uses $L\ge400000d$ and $|w|\le1/64$. Use the first $l$ of the remaining $L$ sites for the earlier word. Some count $t$ of positive signs on those sites gives at least $Y_l/(l+1)$ distinct readings, by taking the union over all counts. Fill the other $L-l$ sites identically for those words using $k-j-t$ positive signs, possible since $l\le k-j\le L-l$. For each $z\in K$ this gives at least $Y_l/(l+1)$ distinct length-$`N`$ readings with exactly $k$ positive signs inside $z+T^m(2Z)$. Integration over $K$ as before proves (3). The same argument allows any $l$ sites within the length-$`L`$ block, with $Y_l$ replaced by the support size on those sites, including a progression of any stride that fits.

## Choosing the width

The [degree-uniform fourth-root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) uses resultants at many prime strides. The reciprocal of the largest atom is a lower bound on support size, so for $W=L/d$ sufficiently large we have

~~~math
           \ln Y_{\lfloor L/4\rfloor}\ge
                         c_0 d W^{1/4}(\ln W)^{3/4}.
~~~

Take $U=\ln(1/H)$ and

~~~math
               L=\min\{N,\lfloor\varepsilon d H^{-4/3} U\rfloor\}
~~~

for a sufficiently small absolute $\varepsilon>0$. As $R$ grows and $H$ decreases we may ensure $W$ exceeds any fixed threshold. In (3) the cost of using $L$ free sites instead of counting their contribution to $NH$ is $LH$. Divided by $d W^{1/4}(\ln W)^{3/4}$ this is

~~~math
           H(W/\ln W)^{3/4}\le\varepsilon^{3/4}
~~~

for sufficiently small $H$, since $W/\ln W$ is increasing for $W>e$ and $\ln(\varepsilon H^{-4/3}U)\ge U$. Take $\varepsilon^{3/4}\le c_0/4$. The other losses $\ln(l+1)+Cd$ are at most $(c_0/4)d W^{1/4}(\ln W)^{3/4}$ for large $W$, uniformly since $\ln(l+1)/d\le1+\ln(W+1)$. In the branch $L=N$ this gives the first term in (1). In the other branch $W\ge(\varepsilon/2)H^{-4/3}U$ gives the second term up to an absolute factor. This proves (1).

## Reduction at a prime

If $P(x)=0\bmod p$ and $(N-1)H+d\ln N<\ln p$, all the same counts hold for $x$ modulo $p$. Indeed a difference of two binary readings which is nonzero at $\alpha$ has nonzero integer norm of absolute value at most $N^d e^{(N-1)H}$. Equality of the readings at $x$ would make that norm divisible by $p$, a contradiction. Conversely equality at $\alpha$ implies equality at $x$ by divisibility by $P$. This transfer requires the stated size condition on $p$.

## An additive gain at every eligible prime

The size condition in the last paragraph can be dropped for a lift chosen from the modular relations. We keep a bound on the number of distinct readings that can merge in reduction.

Let $n=\lceil\log_2 p\rceil$ and let $x$ have order at least $n$ modulo the odd prime $p$. Write $Y_{n,k}(x)$ for the modular count and take any sufficiently small $0<\sigma\le10^{-40}$, possibly varying. **Either**

~~~math
              \ln Y_{n,k}(x)\ge n\sigma/384
                     \quad\text{for every }|2k/n-1|\le 1/64 ,
~~~

**or** there is a single nontorsion algebraic unit $\alpha$ reducing to $x$, of degree $d$ and log measure $H<\sigma$, with the following properties. For the codimension $D$ defined below, $d\le D\le 2\sigma n$. At $R=n/d$ and all these counts $k$,

~~~math
 \boxed{\begin{aligned}
      \ln Y_{n,k}(x)\ \ge\ nH &+ c D\ln(1/\sigma)
              \\ &+c d\min\{R^{1/4}(\ln R)^{3/4},
                              \ H^{-1/3}\ln(1/H)\}.
 \end{aligned}}                                                        \tag{4}
~~~

Moreover every fiber of the binary reading modulo $p$, over the whole $n$-site cube, has at most

~~~math
                   \exp\big(D e^{-n/(16D)}\big)                        \tag{5}
~~~

distinct readings at $\alpha$. Thus (5) also holds simultaneously on every mask and every fixed-cardinality layer. Taking $\sigma=768\min_k(\ln Y_{n,k}(x))/n$ over the indicated layers forces the second branch whenever this minimum rate is sufficiently small.

### Choosing a lift using the codimension

For each width $j$ let $\Lambda_j$ be the integer kernel of modular evaluation at $x$. Write $M_j(t)$ for the greatest-rank minimizer over sublattices of $\Lambda_j$ of

~~~math
        B_j(t)=\min_M\{(j-\mathop{\mathrm{rank}}M)t+\ln\det M\}.
~~~

Use Euclidean covolumes in the respective spans and $\det0=1$. Write $M'_j$ for the corresponding minimizer at $t=\sigma$ with the extra constraint that every row have integer coordinate sum zero. We use the [inclusion and quotient inequalities](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). In particular isometric padding from any smaller width, even with the sum constraint there, puts its minimizer into the unconstrained one at the same or a larger threshold.

If $M'_{\lfloor n/3\rfloor}=0$, the [zero-minimizer case of the exact fixed-cardinality estimate](the-exact-small-measure-bound-at-one-fixed-cardinality.md#the-lattice-with-a-count-coordinate) gives the first branch, including the elementary small-width bound. Otherwise set

~~~math
     D=n-\mathop{\mathrm{rank}}M_n(\sigma),\qquad t=n/(16D).
~~~

Here $D>0$ since $B_n(\sigma)\le n\sigma<\ln p$. The unconstrained minimizer at $\lfloor n/3\rfloor$ is nonzero by inclusion. Thus the [coordinate projection bound (2)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold) applies at $n$ by translating this shorter minimizer, and its sum gives $D\le 2\sigma n$. In particular $t\ge1/(32\sigma)$.

For $n\le j\le 2n$, the codimensions at $\sigma$ are nonincreasing since every nonzero minimizing span and its shift fit at the next width and increase the dimension by at least one. Hence

~~~math
              B_j(t)\le B_j(\sigma)+Dt\le2n\sigma+n/16<\ln p.
~~~

At threshold $t$ the codimensions are therefore positive and nonincreasing, starting at most $D$. At some $n\le j<2n$ the codimensions at $j,j+1$ agree. By the [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $M_j(t)$ consists of all coefficient shifts in that width and their integer combinations for a primitive polynomial $G$ of degree at most $D$ with $G(x)=0\bmod p$. The cost bound ensures saturation in the ambient integer lattice since the saturation index divides $p$.

Take any irreducible factor $P$ of $G$ vanishing at $x$ and a root $\alpha$ of $P$. Every row of $M_n(t)$ vanishes at $\alpha$, as do the rows of $M_n(\sigma)$ and of every $M'_m$ with $m\le n$. In particular $P$ divides the primitive gcd of $M_n(\sigma)$. As in the [small-threshold projection argument](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold), that gcd has unit end coefficients and log measure below $\sigma$, and no factor vanishing at $x$ can be cyclotomic since the order of $x$ is at least $n$. This gives the claimed unit with $d\le D$.

### Counting the readings lost under reduction

Project $\Lambda_n$ orthogonally off the span of $M_n(t)$, obtaining a lattice $J$ of rank at most $D$. Every sublattice of $J$ of rank $j$ has determinant at least $e^{tj}$ by optimality. In a modular binary fiber subtract one fixed representative from each word, and project. The projected vectors belong to $J$ and have Euclidean norm at most $\sqrt n$. Identical projections imply equal readings at $\alpha$ since all rows of $M_n(t)$ vanish there.

Apply the [stable Gaussian bound (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) to $e^{-t}J$ with squared Gaussian parameter $1/(4\mathrm e t)$. Writing $F$ for the number of distinct projected vectors just obtained gives

~~~math
 \begin{aligned}
      \ln F
       &\le 4\pi \mathrm e\, n t e^{-2t}-D\ln(1-e^{-2t})
       \\ &\le (64\pi \mathrm e\,t^2+2)D e^{-2t}
           \le D e^{-t}
 \end{aligned}
~~~

by $n=16Dt$ and $t\ge1/(32\sigma)$. This proves (5).

### Paying for the loss without reducing the leading term

Use the width $m=n-r$ and the constrained minimizer $M'_m$ of the [fixed-cardinality proof](the-exact-small-measure-bound-at-one-fixed-cardinality.md#the-lattice-with-a-count-coordinate). Let $`D'=m-\mathop{\mathrm{rank}}M'_m`$. Then $D'\ge D$ by inclusion at $m$ and nonincrease of the unconstrained codimensions from $\lfloor n/3\rfloor$ onward. Write $H'$ for the log measure of the primitive gcd at $M'_m$ and $a$ for its number of open-disk roots with multiplicities. The construction gives

~~~math
                H\le H'<\sigma,\qquad
                    1\le a\le D'-1,\qquad r=200000a,
~~~

where $H\le H'$ follows from divisibility by $P$. The [slice volume estimate before its final simplification](the-exact-small-measure-bound-at-one-fixed-cardinality.md#comparing-the-slice-volumes) gives

~~~math
       Y_{n,k}(x)\ge
          \frac{e^{(m-D')H'-7a}}
            {(51000a+1)\sqrt{D'}\,(1600\cdot4080\sqrt\sigma)^{D'-1}} .
~~~

That proof works throughout $0<\sigma\le10^{-40}$ since decreasing the threshold only improves its bounds on projections, the reserved fraction and the squared column norms. The log losses apart from the power of $\sigma$ total at most $36(D'-1)$ after replacing $(m-D')H'$ by $nH'$. Indeed $(r+D')H'\le D'-1$, $\ln(51000a+1)\le11a$, $\tfrac12\ln D'\le D'-1$ and $\ln(1600\cdot4080)<16$. Thus

~~~math
       \ln Y_{n,k}(x)\ge nH+
          (D'-1)\big(\tfrac12\ln(1/\sigma)-36\big)
                   \ge nH+\tfrac1{20}D\ln(1/\sigma).
~~~

Here $D'-1\ge D/2$. On the other hand (5) bounds the log loss from (1) by $D e^{-t}$, and (1) applies for sufficiently small $\sigma$ since $H<\sigma$ and $n/d\ge 1/(2\sigma)$. Averaging these two lower bounds proves (4), with an absolute positive $c$. This argument leaves the common term $nH$ intact.
