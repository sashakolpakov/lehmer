# The subgroup of colliding binary rows and an Abel test

## A finite question about one missing ratio

Let $Q\ge2$ be a stride, $m$ a length, $p$ a prime of bit length $2Qm$ and $x$ of order greater than $\sqrt p$ modulo $p$. Use the ordinary subset sums

~~~math
     B_j=\left\{\sum_{l=0}^{j-1} b_l x^{Ql}: b_l\in\{0,1\}\right\},
         \qquad D_j=B_j-B_j,\qquad t=\lfloor\sqrt m\rfloor .
~~~

Impose one count on the short prefix,

~~~math
                          |B_t|\le 2^{t/150}.                         \tag{1}
~~~

There is no doubling assumption. Consider the question

**Is there a fixed integer $Q\ge2$ such that for all sufficiently large $m$ and every eligible $p,x$ satisfying (1),**

~~~math
                 \boxed{\displaystyle
                   x\notin D_m/(D_m\setminus\{0\})\ ?}               \tag{2}
~~~

This is equivalent to uniform exponential growth of ordinary binary subset sums. The exclusion in (2) says that all $`|B_m|^2`$ pairs give distinct sums $b+xc$. Different descriptions of the same $b$ or $c$ play no role.

We prove a restriction on every possible exception. For $1\le j\le m$ put

~~~math
        C_j=\{0\le i\lt Q: |B_j+x^i B_j|<|B_j|^2\}
                   \ \subseteq\ \mathbb Z/Q\mathbb Z .
~~~

Thus $`C_j`$ records which rows collide with the row at zero. At every sufficiently large $m$, uniformly in $Q,p,x$ satisfying the hypotheses,

~~~math
    \boxed{\begin{gathered}
       C_m\text{ is a subgroup},\qquad
       C_j=C_m\quad(\lceil t(\ln t)^5\rceil\le j\le m),
       \\ |C_m|\ll(\ln t/\ln\ln t)^3 .
    \end{gathered}}                                                  \tag{3}
~~~

In particular a prime stride larger than the bound in (3) gives (2) at that length. For a fixed prime stride, any one collision with a nonzero row forces collisions with **every** row. The open step is to exclude this second possibility at one fixed stride for all large lengths.

## The two values of an Abel average

For each row normalize the extra log count and form an Abel average, with $z=1-m^{-3/4}$,

~~~math
    c_j(i)=\frac{\ln(|B_j+x^iB_j|/|B_j|)}{\ln|B_j|},\qquad
    P_i(z)=\frac{1-z}{1-z^m}\sum_{j=1}^m z^{j-1} c_j(i).
~~~

All coefficients lie in $[0,1]$. Under (1) there are just two ranges, uniformly in the input,

~~~math
 \boxed{\displaystyle
      P_i(z)=1\quad(i\notin C_m),\qquad
      0\le P_i(z)\ll m^{-1/4}(\ln m)^5\quad(i\in C_m).}              \tag{4}
~~~

In particular, for large $m$, a lower bound of $1/2$ for $`P_1(z)`$ forces every single coefficient $`c_j(1)`$ to be one. This Tauberian implication uses the algebraic restriction on the rows. An isolated decrease at the final coefficient of an arbitrary bounded sequence would have negligible effect on this average.

## A small measure from the prefix

Put $y=x^Q$. Condition (1) gives a nonzero difference of two binary words of length $t$ vanishing at $y$. Remove the initial power and choose the monic sign. Some monic irreducible factor $f$ vanishes at $y$ modulo $p$. Its constant term is a unit. Write $\beta$ for a root, $`d=\deg f<t`$, $F=\mathbb Q(\beta)$ and $H=\ln M(\beta)$. The order of $y$ is at least $\sqrt p/Q>2t^2$, excluding cyclotomic factors by $\varphi(l)^2\ge l/2$.

By Jensen and Parseval, $H\le\frac12\ln t$. For a difference $g$ of length $t$ with $g(\beta)\ne0$, the integer norm has log magnitude at most $`tH+d\ln t<\ln p`$. Thus such a difference cannot vanish at $y$. The converse follows by reduction. Fix a prime of the ring of integers of $F$ above the kernel of the reduction $`\mathbb Z[\beta]\to\mathbb F_p`$ sending $\beta$ to $y$. We view $`\mathbb F_p`$ inside its residue field throughout.

Apply [the small-count converse and the contracting volume estimate (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) at $\beta$. The count at length $t$ gives $`H<1/50`$, and the log count at every length $j$ over $\beta$ is at least $jH+\ln2-H$. In particular

~~~math
        (\ln\ln t/\ln t)^3\ll H\le(\ln2)/150                         \tag{5}
~~~

by (1) and the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md), using finiteness in bounded degrees. Since now $`mH+d\ln m<\ln p`$, the norm argument applies through the whole length $m$. We may use

~~~math
                          \ln|B_j|\ge jH\qquad(j\le m).               \tag{6}
~~~

## The exact subgroup

Define $G\subseteq\mathbb Z$ by including an integer $i$ whenever some $\gamma\in F$ satisfies

~~~math
                \gamma^Q=\beta^i,\qquad \bar\gamma=x^i ,              \tag{7}
~~~

where the bar denotes the chosen reduction. Every such $\gamma$ is a unit by its defining equation. Products and inverses show that $G$ is a subgroup, and $Q\in G$ via $\gamma=\beta$.

First $`C_m\subseteq G\bmod Q`$. Indeed a collision gives $x^i=g(y)/h(y)$ with $h(y)\ne0$ and $g,h$ differences of binary words of length $m$. The polynomial $g(Z)^Q-Z^i h(Z)^Q$ vanishes at $y$ modulo $p$. If its value at $\beta$ were nonzero, the log absolute norm would be at most

~~~math
         Qm H+d\ln(2m^Q)<\ln p .
~~~

Here $`0\le i<Q`$ and $`d<t\le\sqrt m`$ ensure the strict inequality uniformly in $Q$. Thus $\gamma=g(\beta)/h(\beta)$ works in (7).

Conversely take $`0\le i<Q`$ satisfying (7). At every embedding $\sigma$ one has $`|\sigma\gamma|=|\sigma\beta|^{i/Q}`$. The sums $`B_j+x^i B_j`$ are reductions of algebraic integers with absolute values in these embeddings at most

~~~math
        2j\max(1,|\sigma\beta|)^j.
~~~

The [elementary norm packing argument](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives

~~~math
        \ln|B_j+x^i B_j|\le jH+d\ln(16j),\qquad
        c_j(i)\le \min\left(1,\frac{d\ln(16j)}{jH}\right).            \tag{8}
~~~

Indeed split each real coordinate, and each real and imaginary component of one embedding from each complex pair, into half-open intervals of length $1/2$. Two distinct points in one box would have nonzero integral difference norm below one. Use (6) for the ratio. By (5), the right side is strictly below one for all $t(\ln t)^5\le j\le m$ for large $m$. Since $`C_j\subseteq C_m`$ by inclusion of the prefixes, this proves $`C_j=C_m=G\bmod Q`$ throughout that range.

Write $G=k\mathbb Z$ with $k\mid Q$ and put $l=Q/k$. A witness $\gamma$ at $k$ satisfies $(\gamma^l/\beta)^k=1$ and $\gamma^l/\beta$ reduces to one. Thus $\gamma^l=\beta$, since $p>k$ and a nontrivial $k$-th root reducing to one would give $k=0$ in the residue field by the geometric sum identity. It follows that $\gamma$ generates $F$ and

~~~math
                     H=l\ln M(\gamma),\qquad l=|C_m|.               \tag{9}
~~~

The degree estimate at $\gamma$ proves the size bound of (3). It also gives $`|C_m|\le(\ln 2)/(150h_*)`$ if $`h_*>0`$ is the infimum of the positive log measures of algebraic units.

For (4), outside $`C_m`$ every coefficient is one. Within $`C_m`$ use (8) and $`\sum_{j\le m}1/j\le 1+\ln m`$ to obtain

~~~math
           P_i(z)\ll m^{-3/4}dH^{-1}\ln^2(16m)
                        \ll m^{-1/4}(\ln m)^5.
~~~

This proves both directions of the finite comparison. It even gives an integer by rounding. For every sufficiently large $m$,

~~~math
              |C_m|=\mathop{\mathrm{round}}
                          \left(\sum_{i=0}^{Q-1}(1-P_i(z))\right).
~~~

Indeed the total error is at most $`O(|C_m|m^{-1/4}(\ln m)^5)=o(1)`$ by (3). Only the colliding rows contribute to the error, even when the number of rows is large.

For prime strides the [full count on several rows](rounding-the-number-of-independent-binary-rows.md) also recovers the first number of rows at which any collision occurs.

## Why a fixed stride suffices

If $`h_*>0`$, choose an integer $`Q>(\ln2)/(150 h_*)`$ with $Q\ge2$. A collision at row one would give $`|C_m|=Q`$, impossible by (9) and (5).

If $`h_*=0`$, fix **any** integer $Q\ge2$. Choose a nontorsion unit $\alpha$ with $`0<\ln M(\alpha)<(\ln2)/(300Q)`$ such that $\beta=\alpha^Q$ generates the same field. For example take a unit of least degree below that bound. Indeed a degree drop would give a nontorsion unit of smaller degree and no larger log measure by taking the norm to $\mathbb Q(\alpha^Q)$, as in the [least degree argument](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width). Keep the unit fixed as $m$ grows.

The [large order reductions](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) give such $x$ reducing $\alpha$ at a positive fraction of primes of every sufficiently large bit length $2Qm$, even with $`\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. In this fixed field of degree $d$, $H=Q\ln M(\alpha)>0$. The same packing bound gives

~~~math
             \ln |B_t|\le tH+d\ln(8t)\le t(\ln2)/150
~~~

eventually. The difference norm bound at $\beta$ preserves the full row partition through $m$. Therefore (6) and (8), using $\gamma=\alpha$ at $i=1$, give a collision at row one for every sufficiently large $m$. In fact every row collides using the corresponding power of $\alpha$.

Together with the [binary growth equivalence](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients), this proves the claim about (2). The same proof works with the extra order restriction and after discarding a vanishing fraction of primes at each length.

There are two equivalent open bounds. One can ask for $`P_1(1-m^{-3/4})\ge 1/2`$ at one fixed stride for all sufficiently large lengths. Or one can ask for a uniform upper bound on $`|C_m|`$ independent of the stride and length for all sufficiently large $m$. Equation (3) still allows this number to grow.
