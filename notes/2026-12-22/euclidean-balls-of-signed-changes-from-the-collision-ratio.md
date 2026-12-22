# Euclidean balls of signed changes from the collision ratio

Two estimates apply to ordinary binary sums $Y$. The first puts integer Euclidean balls in $Y-Y$ on many classes of positions. The second puts an entire translated path in $Y$ with **arbitrary** successive steps among the signed middle powers. At a small rate $s$ near the degree minimum, the path can have length of order $s^{-67/60}$.

## A finite estimate on the positions

Let $`v_0,\ldots,v_{n-1}`$ lie in a finite abelian group of odd order, and write

~~~math
       Y=\sum_{i=0}^{n-1}\{0,v_i\},\qquad V(a)=\sum_i a_i v_i
                       \quad (a\in\mathbb Z^n).
~~~

For a mask $M$ of positions write $`\mu_M`$ for the law of a fair binary sum on $M$. Take $M$ by including each position independently with probability $q$. Let

~~~math
 P_q(z)=\mathbb E_M \sum_y \mu_M(y)\mu_M(y+z),\qquad
 D=1+\ln\frac{P_{1/2}(0)}{P_1(0)}.
~~~

The two words in the difference have the **same** mask. We use $q=3/4$ below.

**Theorem.** There is a set of at most $n/100$ positions whose removal has the following effect. For every integer $r\ge1$ the remaining positions admit a partition into at most $r$ classes such that for every integer vector $a$ supported on a single class,

~~~math
             1-\frac{P_{3/4}(V(a))}{P_{3/4}(0)}
                     \le C\left(\frac{D}{n}+\frac1r\right)\|a\|_2^2 .      \tag{1}
~~~

Here and below $C,c>0$ are absolute constants. For $1\le D\le n$ take $r=\lceil n/D\rceil$. There is a class of size at least $cD$, and **every** class has

~~~math
         \{V(a): a\text{ supported there},\ \|a\|_2\le c\sqrt{n/D}\}
                           \subseteq Y-Y .                               \tag{2}
~~~

There is also a path assertion. Let $a^{(1)},\ldots,a^{(l)}$ be integer vectors each supported on one class, possibly different classes. If $`\sum_j\|a^{(j)}\|_2\le c\sqrt{n/D}`$ then a single translate of

~~~math
                     0,\qquad \sum_{j=1}^b V(a^{(j)})\quad(1\le b\le l)
~~~

lies in $Y$. In particular one gets progressions in $Y$ with steps $`v_i`$ at all the retained sites.

### An operator bound from two colliding words

Write the value of a character at $`v_i`$ as $`e^{2\pi\mathrm i y_i}`$, with $`-1/2<y_i<1/2`$. The strict inequalities are possible by odd order. Set $`b_i=\sin^2(\pi y_i)`$. Fourier inversion with uniform character measure gives

~~~math
              P_q(0)=\mathbb E_{\chi}\prod_i(1-q b_i).
~~~

In particular $D\ge1$. Write $`\mathbb E_q`$ for expectation under the character law weighted by this product and normalized to mass one. Jensen and $\ln((1-b/2)/(1-3b/4))\ge b/4$ for $0\le b\le1$ give at $q=3/4$

~~~math
                   \mathbb E_q\sum_i b_i\le 4(D-1).                     \tag{3}
~~~

Consider the real functions of the character

~~~math
          w_i=\frac{q\sin(\pi y_i)\cos(\pi y_i)}{1-q b_i}.
~~~

Their Gram matrix satisfies

~~~math
                       \mathbb E_q ww^{\mathsf T}\preceq I .              \tag{4}
~~~

Indeed first fix a mask $M$ and weight the character by $`\prod_{i\in M}\cos^2(\pi y_i)`$, again normalized. On the mask, take the vector with entries $`\tan(\pi y_i)`$ and call its Gram matrix $G$. Take independent fair signs $`X_i,X'_i`$ on $M$, conditional on the binary sums with bits $`(1+X_i)/2,(1+X'_i)/2`$ being equal. Under this conditioning,

~~~math
   \mathbb E XX'^{\mathsf T}=G,\qquad
     (\mathbb E XX^{\mathsf T})_{ij}=-G_{ij}\quad(i\ne j).
~~~

To see this, inserting a sign into the Fourier transform of a bit multiplies its transform by $`\mathrm i\tan(\pi y_i)`$, and for the conjugate transform the multiplier has opposite sign. The two sign vectors are conditionally independent with the same law given the common sum. Consequently $G\preceq\mathbb E XX^{\mathsf T}$ by conditional variance. The sum of these two matrices is diagonal with entries $`1+G_{ii}\le2`$, proving $G\preceq I$.

Now give the mask and character joint law proportional to their independent law times $`\prod_{i\in M}\cos^2(\pi y_i)`$. The character marginal is the law for $`\mathbb E_q`$. Given the character, the inclusion probability at $i$ is $`q\cos^2(\pi y_i)/(1-q b_i)`$. Thus $w$ is the conditional expectation of the masked tangent vector extended by zero. Conditional Jensen proves (4).

### Partition and translation

Discard the sites where $`\mathbb E_q b_i>400D/n`$. By (3) at most $n/100$ are lost. The remaining $`w_i`$ have squared Hilbert norms at most $3600D/n$. By (4) the sum of the rank-one operators $`w_i w_i^*`$ on their span is bounded by the identity. Apply [Marcus, Spielman and Srivastava, Corollary 1.5](https://arxiv.org/pdf/1306.3969#page=3) to partition these vectors into $r$ classes. To get equality with the identity in its hypothesis, split each spectral term of the positive remainder into copies with squared vector norms at most $3600D/n$, then remove all the added vectors after partitioning. On each class this gives

~~~math
         \mathbb E_q\left|\sum_i a_i w_i\right|^2
                  \le \left(r^{-1/2}+60\sqrt{D/n}\right)^2\|a\|_2^2 .
~~~

The factor $q$ is fixed at $3/4$. On $[-1/2,1/2]$ one has $`|y_i-w_i/(q\pi)|\le C b_i`$ by Taylor expansion near zero and continuity elsewhere. Fourier inversion, $`1-\cos(u+v)\le u^2/2+|v|`$, and the integer inequality $`\sum|a_i|\le\sum a_i^2`$ give

~~~math
 \begin{aligned}
 1-\frac{P_q(V(a))}{P_q(0)}
   &=\mathbb E_q\left[1-\cos\left(2\pi\sum_i a_i y_i\right)\right]
   \\ &\le C\mathbb E_q\left|\sum_i a_i w_i\right|^2
                  +C\sum_i |a_i|\mathbb E_q b_i ,
 \end{aligned}
~~~

proving (1). For (2) the right side of (1) is less than one, and every mask uses only positions of $Y$.

For the path put $`z_0=0`$ and $`z_b=\sum_{j\le b}V(a^{(j)})`$. If no translate lies in $Y$, then for every mask and every $y$ at least one $`\mu_M(y+z_b)`$ is zero. Therefore

~~~math
 \mu_M(y)\le \sum_{j=1}^l|\mu_M(y+z_j)-\mu_M(y+z_{j-1})|.
~~~

Take the $L^2$ norm for the mask law times counting measure in $y$. The triangle inequality and division by $`\sqrt{P_q(0)}`$ give

~~~math
            1\le\sum_j\sqrt{2(1-P_q(V(a^{(j)}))/P_q(0))}.
~~~

This contradicts (1) for sufficiently small $c$.

## Paths on all the middle powers

Now take $`v_i=x^i`$ for $`0\le i<n`$ in a prime field of bit length at least $n$, with $x$ of order at least $n$. Write $`s=(\ln|Y|)/n`$, $T=\ln(1/s)$ and let $`h_n`$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$. Assume

~~~math
       s\le(1+\eta)h_n,\qquad
       W=(s-h_n+s^4)s^{1/3}/T
~~~

with the sufficiently small absolute $\eta>0$ of the [thinning theorem](../2026-12-21/thinning-the-binary-word-measures-its-linear-rank.md#a-rank-estimate-from-two-entropies) and $s$ sufficiently small. In particular $`h_n\le s`$. We have

~~~math
                      D\ll 1+nW .                                       \tag{5}
~~~

Indeed the **negative log averaged collision** estimate (1) there, at densities $1$ and $1/2$, has the same determinant term at both densities. Its degree and error are $O(nW)$, since the change from the prime to the native rate is $O(e^{-cT/s})$. Subtraction proves (5). Also $nW\gg1$ for small $s$ by $W\ge s^{13/3}/T$ and the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant) giving $s\gg(\ln\ln n/\ln n)^3$. Thus in (1) we may take $r=\lceil1/W\rceil$ and the squared radius in (2) can be taken to be $c/W$.

For unit steps one can do better than the path estimate after (2). No class restriction is needed in the middle half. Every sequence of steps $\pm x^i$ with $`n/4\le i<3n/4`$, in any order and with repetitions allowed, has its entire path including the starting point translatable into $Y$ if its length is at most

~~~math
           \boxed{\displaystyle c\sqrt{\frac{s^{-9/10}}{T W}} .}         \tag{6}
~~~

This is at least $c' s^{-67/60}$. In particular $Y-Y$ contains all sums on those positions with **integer** coefficients of total absolute value up to (6). The translate in $Y$ can depend on the sequence.

More generally, let $`L_1,\ldots,L_b`$ be the sets of partial sums of $b\le c s^{-9/10}$ such paths, each including zero. If the **total** number of steps satisfies (6), then

~~~math
                  y+L_1+\cdots+L_b\subseteq Y
                       \quad\text{for some } y.                        \tag{7}
~~~

In particular $Y$ contains a translate of the entire box $`\sum_{i\in I}[0,m_i]_{\mathbb Z} x^i`$ for any set $I$ of at most $c s^{-9/10}$ middle sites and any nonnegative integer side lengths with sum at most (6). No injectivity is asserted.

### Using disjoint colors

Put $k=\lfloor s^{-9/10}\rfloor$. Color the $n$ positions independently and uniformly in $k$ colors. For a middle site $i$ and a color set $M$ define

~~~math
        d_i(M)=\tfrac12\sum_y|\mu_M(y)-\mu_M(y+v_i)|.
~~~

This is decreasing under enlarging $M$, by convolution. For any one color,

~~~math
              \mathbb E d_i(M)^2\ll k T W .                              \tag{8}
~~~

Indeed omit $i$ from $M$. For each resulting mask, the two laws of the sum upon inserting a bit at $i$ with specified value have total variation $`d_i(M\setminus\{i\})`$. By Pinsker their mutual information with the fair choice of the bit is at least half the square of this distance, applying Pinsker to each law against their average. The [single bit estimate (4)](../2026-12-21/prescribed-deletions-and-uniform-patterns-near-the-minimum.md#a-bit-tested-at-a-small-sampling-probability) at density $1/k\ge s^{9/10}$ proves (8). Restoring $i$ if present can only lower the distance.

Let $\delta=C\sqrt{kTW}$ for a sufficiently large absolute $C$, so that $`\mathbb E d_i(M)\le\delta/128`$ and $\delta=o(1)$ since $TW\ll s^{4/3}$. Split each proposed path into successive blocks of at most $\lfloor1/\delta\rfloor$ steps. At the stated bounds with $c$ small, the total number of nonempty blocks is at most $k/4$, since it is at most the number of paths plus twice $\delta$ times their combined length and $k/\delta\asymp\sqrt{s^{-9/10}/(TW)}$.

A color is good for a block if the sum of $`d_i(M)`$ over its steps, counting repetitions, is at most $1/2$. For a fixed block a color fails with probability at most $1/64$ by Markov. For any specified $b$ colors the probability that all $b$ fail this bound for that block is at most $64^{-b}$ by [separate averaging](../2026-12-21/deletions-and-disjoint-windows.md#a-shared-collection-of-disjoint-changes). In detail, keep other sites fixed and compare the expectation of a product of decreasing indicators at one site to the value with independent membership in the colors. If the factors for absence are positive, divide them out. The factor for membership in color $j$ then has value $`1-t_j`$ with $`0\le t_j\le1`$. The exclusive expectation is $`1-\sum_j t_j/k\le\prod_j(1-t_j/k)`$, the independent one. If any absence value is zero the whole product vanishes. Repeat at every site.

For a fixed block the probability that fewer than half the colors are good is at most $2^k64^{-k/2}$. Summing over the blocks gives less than one for large $k$. Choose a coloring with at least half the colors good for every block. Assign the blocks one at a time to distinct good colors, which is possible since there are at most $k/4$ blocks. In any assigned color $M$, let $`z_0=0,z_1,\ldots,z_l`$ be the partial sums of its block, respecting the original order. Then

~~~math
       \sum_y\min_{0\le j\le l}\mu_M(y+z_j)
       \ge 1-\sum_{j=1}^l\sum_y
                    (\mu_M(y+z_{j-1})-\mu_M(y+z_j))_+
       \ge 1-\sum_{j=1}^l d_{i_j}(M)\ge\tfrac12.
~~~

Here $`z_j-z_{j-1}=\pm v_{i_j}`$, and either sign costs the same distance. Thus one translate of the entire block path lies in this color's support. Add these translates using disjointness of the colors. Every partial sum of an original path is a sum of endpoints of earlier blocks, a partial sum in its current block and zeros in the rest. The choices for the different original paths are independent, giving (7) and hence (6).

## The original dyadic minima

If uniform exponential growth fails, put $n=2^j$ and take any minimizing pair at the $n$-bit primes with the stated order condition. On the [regular indices](../2026-12-21/a-larger-range-for-the-box-of-middle-powers.md#summing-at-the-original-minima), outside a set of finite reciprocal sum, use the native dyadic minimum $`\sigma_j=s`$ and put $`\Delta_j=\sigma_j-\sigma_{j+1}`$. The statements (5)–(7) hold with

~~~math
             W=(\Delta_j+s^4)s^{1/3}/T .
~~~

Indeed the native partition then agrees exactly and the native rate minus log measure is $`O(\Delta_j)`$. Use the thinning theorem at this unit for (5), and the [last paragraph of the prescribed deletion proof](../2026-12-21/prescribed-deletions-and-uniform-patterns-near-the-minimum.md#applying-the-two-bounds) for (8).

By the [summation at the end of the disjoint mask argument](long-progressions-in-the-binary-sums-from-disjoint-masks.md#longer-progressions-near-a-minimum), $`T s^{-4/3}\Delta_j`$ has bounded average on regular indices through $J$ with denominator $J$. Thus on a set of positive lower density $W\ll s^{5/3}/T^2$, giving length at least

~~~math
                          c\sqrt T\,s^{-77/60}
~~~

in (6). For every positive $\omega(T)\to0$ a length $`\omega(T)\sqrt T\,s^{-77/60}`$ works on a set of density one. Indeed $`\omega(T)^2 T s^{-4/3}\Delta_j`$ has average tending to zero and the floor term in $W$ is $o(s^{5/3}/T^2)$.

These statements control the paths even when the signs and the middle positions are chosen adversarially. They leave open whether one can force the same lengths for paths consisting entirely of the endpoint step $1=x^0$, or deduce a uniform positive lower bound for $s$.
