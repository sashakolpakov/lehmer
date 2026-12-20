# Which positions preserve the first collision and how the count changes after it

Fix a Salem number $\beta$ of degree $D=2r$, with $H=\ln\beta$. Let $E$ be a finite set of $s>D$ nonnegative integer positions. Shift its minimum to zero, which just rescales all sums. Write $\max E=D+n$.

The integer relations on $`(\beta^{qe})_{e\in E}`$ eventually have rank $b=s-D$ by [independence on every set of positions of size equal to the degree](sharp-integer-relations-on-the-coefficients-and-powers-of-a-salem-number.md#the-exponent-for-any-fixed-list-of-positions). Write $\alpha_i$ for the limiting log successive minima divided by $q$, in increasing order. A graph on $n+1$ vertices counts exactly how many $\alpha_i$ equal $H$. **Every other rate is at least $H+H/r$**, and equality can hold for all $b$ rates.

## Why the normalized rates depend only on the positions and degree

In the [successive minima theorem](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#the-formal-space-and-its-degree) use one conjugate from each reciprocal pair. These are multiplicatively independent modulo torsion, since any chosen one can be sent to $\beta$ with all others then of modulus one. The formal rows are $`(X_j^{\pm e})_{e\in E}`$. Each weight $\pm H\mathbf e_j$ occurs equally often among embeddings, so a primitive polynomial Plücker tuple of widths $\mu_j$ gives degree

~~~math
                         d(U)=\frac H{2r}\sum_{j=1}^r\mu_j .
~~~

Thus the polygon divided by $H$ depends only on $D,E$. In fact each vertex has ordinate in $H\mathbb Z$. The [unique flag](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#the-polygon) is invariant under permutations and independent inversions of the variables, which preserve both the formal kernel and degree. All widths at a vertex are therefore equal. For a primitive tuple $P$, inversion of $X_j$ followed by multiplication by $X_j^{\mu_j}$ gives another primitive tuple for the same space, hence $\pm P$ by applying the operation twice. Odd $\mu_j$ would force all entries to vanish at one of $X_j=1,-1$, contradicting primitivity.

## A graph for the first rate

Write the minimal polynomial of $\beta^q$ as $P_q(T)=\sum_{k=0}^D c_k(q)T^k$, with $c_{D-k}=c_k$. Every integer relation has a unique expression

~~~math
       F=P_q U,\qquad U=\sum_{i=0}^n u_i T^i\in\mathbb Z[T],
                        \qquad \mathop{\mathrm{supp}}F\subseteq E
~~~

by monic division. For coefficient maximum norms,

~~~math
                 \|P_q U\|_\infty\asymp_E
      \|P_q\|_\infty\|U\|_\infty\asymp_E e^{qH}\|U\|_\infty .         \tag{1}
~~~

The first comparison follows by compactness of the two fixed-degree unit spheres and absence of zero divisors. The second follows from $M(P_q)=e^{qH}$, the elementary symmetric function bound and $`M(P_q)\le\sqrt{D+1}\|P_q\|_\infty`$.

Set $u_i=0$ outside $[0,n]$. Each missing position $j$ imposes

~~~math
 \sum_{k=0}^{r-1} c_k(q)(u_{j-k}+u_{j-D+k})+c_r(q)u_{j-r}=0.         \tag{2}
~~~

First set each multiplier of a $c_k(q)$ separately to zero. This gives a fixed subspace of quotient vectors described by the following graph on $0,\ldots,n$.

* For each $k<r$ join $j-k$ and $j-D+k$ when both are vertices. The two entries must be negatives of each other. If only one is a vertex, pin it to zero.
* Pin the middle index $j-r$ whenever it is a vertex.

Repeat for every missing $j$. A pin or an odd cycle forces its entire connected component to vanish. Each unpinned bipartite component, including an isolated unpinned vertex, gives one free integer by alternating signs. Let $g$ count these components.

There are $g$ independent bounded quotient vectors, giving $g$ rates $H$ by (1). Outside this subspace some equation (2) gives a nonzero integer relation on $c_0(q),\ldots,c_r(q)$ of norm at most $`2\|U\|_\infty`$. By the [coefficient theorem](sharp-integer-relations-on-the-coefficients-and-powers-of-a-salem-number.md#coefficient-sums) its norm is at least $\exp(qH/r+o(q))$. Thus precisely $g$ rates equal $H$, with the claimed gap thereafter.

## One missing position

Take $`E=\{0,\ldots,D+n\}\setminus\{j\}`$ with $n\ge1$ and $j$ interior. Put

~~~math
         t=\#\{\min(k,D-k):0\le k\le D,\ 0\le j-k\le n\}.
~~~

Here $t\ge2$ since the allowed interval contains consecutive indices and $D$ is even. The $n$ rates are

~~~math
 \boxed{\displaystyle
   H\quad(n+1-t\text{ times}),\qquad
   H+\frac{H}{t-1}\quad(t-1\text{ times}).}                           \tag{3}
~~~

Indeed the $t$ active multipliers in (2) use disjoint nonempty groups of coordinates. Taking each group sum as one coordinate is a fixed unimodular change of variables. This leaves $n+1-t$ free coordinates and one relation on $t$ distinct coefficients. The latter kernel has first rate $H/(t-1)$ by the coefficient theorem. Its covolume is the Euclidean length of the coefficient row divided by its integer gcd, at most $O_D(e^{qH})$. Minkowski's second theorem forces the same rate for all $t-1$ minima. Equation (1) adds $H$ throughout.

For $`E=\{0,\ldots,3r\}\setminus\{r\}`$ we get $t=r+1$, so all $r$ rates equal $H+H/r$. Deleting $r-1$ instead gives one rate $H$ and $r-1$ rates $H+H/(r-1)$.

## Subset sums and reduction

Consider all subsets of $`(2^j\beta^{qe})_{e\in E,\ 0\le j<m}`$. The first collision occurs when $2^m-1$ reaches the first minimum. If $m\ln2/q\to u>0$, the [log count divided by the stride](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#counting-sums-including-at-the-breakpoints) tends to $`su-\sum_i(u-\alpha_i)_+`$. For one missing site this is

~~~math
 su-(n+1-t)(u-H)_+-(t-1)\left(u-H-\frac H{t-1}\right)_+ .
~~~

These counts and collisions hold unchanged at [every reduction](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#transfer-to-prime-cycles) $\beta\mapsto x\in\mathbb F_p$ with $D\ln(s2^m)+q(D+n)H<\ln p$. All asymptotics take $q\to\infty$ with $\beta$ and $E$ fixed.
