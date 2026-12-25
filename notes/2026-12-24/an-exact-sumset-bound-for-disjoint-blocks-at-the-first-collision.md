# An exact sumset bound for disjoint blocks at the first collision

## Ordinary sums at every prime

Let $p$ be an odd prime of bit length $n$ and let $x$ have order at least $n$. Let $D$ be the first length $l$ at which distinct words with digits $0,\ldots,l^4$ have the same sum on $1,x,\ldots,x^{l-1}$ modulo $p$. Put $m=D-1$. For a nonempty selection $I\subseteq[0,n)$ write

~~~math
                     Y_I=\sum_{i\in I}\{0,x^i\}.
~~~

**Theorem.** For every union $I$ of $t$ disjoint intervals of length $m$ with $tm$ sufficiently large,

~~~math
                         \boxed{|Y_I|\ge(t+1)^m.}                    \tag{1}
~~~

For $t\ge3$ the inequality is strict. For $t=2$ equality holds precisely when the two sets of powers agree up to signs and permutation. For the two intervals this is equivalent to their starting positions differing by exactly half the multiplicative order of $x$. The case $t=1$ is immediate from the definition of $D$.

In particular $|Y_{[0,n)}|\ge(1+\lfloor n/m\rfloor)^m$ for sufficiently large $n$. The bound gives a positive exponent per position for bounded $t$. Its guaranteed exponent $\ln(t+1)/t$ tends to zero for growing $t$.

More generally, $m$ can be any positive integer and the sets of positions can be **arbitrary disjoint sets** of cardinality $m$, assuming just that on each one separately, the digit sums with digits $0,\ldots,m^4$ are all distinct. No common basis, ordering of the blocks or separation between them is required. The special case follows by multiplying by the starting power of each interval. The proof below actually allows a shorter digit range.

## Addition of a cube with a large injective box

Let $\pi:\mathbb Z^m\to G$ be an additive map to any abelian group, injective on $[0,L]^m\cap\mathbb Z^m$. Write $`B=\pi(\{0,1\}^m)`$ and take any nonempty finite $X\subseteq G$. Set $a=|X|$, $S=a^{1/m}$. We claim

~~~math
  L\ge64(S+1)\big(m+\ln(2+\ln a)\big)
       \quad\Longrightarrow\quad
             |X+B|\ge (S+1)^m.                                    \tag{2}
~~~

If $|X+B|\le(S+1)^m$ under the same condition, all of $X$ lies in the image of one translated integer box, up to a translation in $G$, where addition of the cube has no identifications. In particular equality for $a=2^m$ forces $X$ to be a translate of $B$.

First write $f(u)=(u^{1/m}+1)^m$ for $u>0$, and set $f(0)=0$. For a finite set $A\subset\mathbb Z^m$ we have

~~~math
    |A+\{0,1\}^m|
              \ge\sum_{J\subseteq[1,m]}|\mathop{\mathrm{pr}}_J A|
              \ge f(|A|).                                          \tag{3}
~~~

Here the index set means the $m$ integers from one to $m$. For the first inequality, adding $`\{0,e_i\}`$ increases cardinality by at least the number of nonempty fibers along coordinate $i$, since a finite nonempty subset of an integer line gains at least one point. Apply this successively, also to the projections omitting the added coordinates. Equivalently induct on the set of coordinates added, summing over the projections deleting each subset of those coordinates.

For the second inequality take a uniform point of nonempty $A$. For each $J$ the log projection count is at least the entropy of the coordinates in $J$. By the chain rule this entropy is at least the sum over $i\in J$ of the conditional entropies given **all** coordinates preceding $i$. Thus among sets $J$ of size $j$ the mean log count is at least $(j/m)\ln|A|$. Exponentiating, using the arithmetic-geometric mean inequality and summing proves (3). At equality with $|A|=2^m$, the size-one projections must each have two values. Hence $A$ is their Cartesian product, and each pair must be consecutive for the expanded product to have just $3^m$ points.

## Removing the loss from cutting into boxes

Put $R=\lfloor L/4\rfloor$, $C=[0,R)^m\cap\mathbb Z^m$, and $\gamma=m\ln(1+1/R)$. The hypothesis gives $(S+1)\gamma\le1/8$. In any translate $z+\pi(C)$ addition by $B$ lifts exactly to the integer cube since the enlarged box is still injective. If $X_z=X\cap(z+\pi(C))$ then

~~~math
      (R+1)^m|X+B|\ \ge\sum_{z\in G} f(|X_z|),\qquad
                         \sum_{z\in G}|X_z|=R^m a .                \tag{4}
~~~

Only finitely many summands are nonzero. The first inequality counts each output at most $(R+1)^m$ times, using membership in the corresponding enlarged boxes. As $f(u)/u$ decreases, (4) gives $|X+B|\ge e^{-\gamma}f(a)$. The same argument works for every subset of $X$.

Suppose $|X+B|\le f(a)$. For $0<u\le a$, logarithmic differentiation gives

~~~math
      \frac{u f'(u)}{f(u)}\le\frac S{S+1},\qquad
        f(u)\ge f(a)(u/a)^{S/(S+1)}.                               \tag{5}
~~~

If the largest $|X_z|$ is $\theta a$, (4) and (5) give $1\ge e^{-\gamma}\theta^{-1/(S+1)}$. Thus some box contains at least $e^{-1/8}a$ points. Fix its translate $z$. Enlarge in both directions and put

~~~math
 W_i=X\cap\big(z+\pi([-i,R-1+i]^m\cap\mathbb Z^m)\big),
                       \qquad v_i=a-|W_i|,\qquad 0\le i\le R .
~~~

All these enlarged boxes still lift together with the added cube since $R+2i\le L$. Furthermore $W_i+B$ and $(X\setminus W_{i+1})+B$ are disjoint, since a difference of two cube elements moves a point by at most one per coordinate. Consequently, for $0\le i<R$,

~~~math
 \begin{aligned}
       f(a)&\ge f(a-v_i)+e^{-\gamma}f(v_{i+1})
           \\ &\ge (1-v_i/a) f(a)
                      +e^{-\gamma}(v_{i+1}/a)^{S/(S+1)} f(a).
 \end{aligned}
~~~

If $v_R>0$, write $u_i=\ln(a/v_i)$. We have $u_0\ge\ln 8$ since $1-e^{-1/8}\le1/8$. The preceding inequality gives

~~~math
             u_{i+1}-(S+1)\gamma
                  \ge (1+1/S)(u_i-(S+1)\gamma).
~~~

This forces $u_R\ge(1+1/S)^R\ge\exp(R/(S+1))>\ln a$ by the hypothesis on $L$, contradicting $v_R\ge1$. Hence $X=W_R$, so (3) applies to the whole set. This proves (2) with the stated equality assertion.

## Application to all numbers of blocks

In the general version of (1), let $B_1,\ldots,B_t$ be the ordinary sumsets on the separate blocks. Each has size $2^m$. For each $j$ we may put the $`j`$th set of powers into the columns of $\pi$ and use (2) with $L=m^4$.

Suppose first $t\le m^2$ and $tm\to\infty$, so $m\to\infty$. If the final sumset has size at most $(t+1)^m$, every partial sumset $X$ has $S\le t+1$. The right side of the length condition in (2) is $O(m^3)$, so we can add the sets in any order, starting with the singleton zero. Each addition increases the $`m`$th root of cardinality by at least one. This proves (1), and equality requires equality at each step in every ordering.

At equality any two of the $B_j$ are translates by the two-set case of (2). The directions of their two cubes must agree up to a signed permutation. To see this, identify the second cube with $`\{0,1\}^m`$ using its inverse coordinate map after translating. The resulting bijection from the first Boolean cube preserves all its parallelogram identities over the integers, since sums of two outputs are lifted injectively on $[0,2]^m$. Each output coordinate is therefore affine in the input bits. An integer affine function with values in $`\{0,1\}`$ is constant or a single bit or its complement, by its range. Bijectivity gives a signed permutation. Conversely matching directions up to signs gives translated cubes, whose sum has $3^m$ elements by the same injectivity. Since the original powers are distinct, at most two positions give any one direction up to sign, excluding equality for $t\ge3$.

In the case of two disjoint intervals, the difference between a position in the later interval and one in the earlier lies strictly between zero and the order of $x$. The only possible match up to sign therefore has difference equal to half that order, possible only for even order. Matching all directions translates the whole interval by precisely this difference, which also suffices for equality.

For $t>m^2$ use the [ambient-width independent estimate (2)](a-nearly-linear-bound-in-the-rank-for-integer-relations-between-powers.md#an-estimate-independent-of-the-ambient-width). At $u=tm$ positions it gives

~~~math
             \ln |Y_I|\ge u\exp(-K F(u)),\qquad
     F(u)=(\ln(2u))^{2/3}(\ln\ln(4u))^{1/3}
~~~

with an absolute $K$. Since $u<t^{3/2}$ and $F(u)=o(\ln t)$ in this range, the lower bound divided by $m\ln(t+1)$ tends to infinity. This finishes (1).

In fact one can replace the digit cap $m^4$ in the general version by $\lceil m\exp(C F(m))\rceil$ for a sufficiently large absolute $C$. For $t\le\exp(C F(m)/2)$ this follows from (2) when $m$ is large. For $\exp(C F(m)/2)<t\le m^2$ use $F(tm)\le4F(m)$ for large $m$ and take $C>10K+2$ in the last bound. The remaining range $t>m^2$ has already been treated.

The proof uses only a separate injective box for each summand in the local range. For a single sequence of powers these boxes can have vanishing relative length, and (1) does not provide a positive constant rate independently of that length.
