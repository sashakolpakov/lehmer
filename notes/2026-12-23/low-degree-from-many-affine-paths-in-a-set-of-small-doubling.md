# Low degree from many affine paths in a set of small doubling

The [orbit and path tests](one-orbit-intersection-versus-one-repeated-sumset.md) allow doubling as small as a slowly growing function of the number of steps. In this range the degree in the lower bound can be reduced from nearly the bit length of the prime to $O(\ln(3K)\ln\ln(3K))$, where $K$ is the doubling constant. The key is to find **two paths following the same affine instructions and visiting the same sequence of translates**.

## Estimates for both tests

For a positive integer $m$ put $`q=\lceil\log_2(2m)\rceil^4`$, $n=mq$. Use any $n$-bit prime $p$ and a multiplier $x$ of order greater than $\sqrt p$ modulo $p$. Let $C=-C$ contain zero in $`\mathbb F_p`$ and put

~~~math
      2^{m-1}\le k=|C|\le2^m,\qquad K=|C+C|/k,\qquad
      r=\max(1,\ln(3K)\ln\ln(3K)).
~~~

Take a uniform starting point in $C$ and apply $m$ steps $y\mapsto xy+\xi$, with independent differences of two independent fair bits at each step. Write $P$ for the probability that all states stay in $C$. Let $`J_m(C)`$ be the set of nonzero $z$ for which $x^i z\in C$ at every $0\le i\le m$. Consider either cost

~~~math
            E=-\ln P
       \qquad\text{or}\qquad
            E=\ln\frac{|(m+3)C|}{|J_m(C)|},
~~~

with infinite cost for an empty denominator.

**Theorem.** Fix $0\lt\epsilon\le3$ and suppose $r\le(\ln m)^{4-\epsilon}$. Along any sequence with $E=o(m)$ as $m\to\infty$, there is a monic irreducible integer polynomial $F$ with unit constant term, vanishing at $x$ modulo $p$, such that

~~~math
 \boxed{\begin{aligned}
   d=\deg F&\ll r,\qquad 0\lt H=\ln M(F)\le(1+o(1))E/m,
   \\ E&\ge (9/4-o(1))\,m\left(\frac{\ln\ln d}{\ln d}\right)^3 .
 \end{aligned}}                                                       \tag{1}
~~~

Here $M$ denotes Mahler measure. The implied constant in the degree estimate is absolute. Both $d$ and $K$ must tend to infinity. All binary equalities through the original length $n$ are exactly the equalities at a root of $F$.

Since $d\ll r$, along sequences with $K\to\infty$ we have

~~~math
          E\ge(9/4-o(1))\,m
                 \left(\frac{\ln\ln\ln K}{\ln\ln K}\right)^3 .
~~~

In particular, for $K\le m$ and even for $K\le m^A$ with any fixed $A>0$, the following bound holds **without** assuming small cost.

~~~math
 \boxed{\displaystyle
       E\ge(9/4-o(1))\,m
              \left(\frac{\ln\ln\ln m}{\ln\ln m}\right)^3 .}           \tag{2}
~~~

Indeed any violating subsequence has $E=o(m)$, so (1) applies with $`d\ll_A\ln m\ln\ln m`$. Use eventual monotonicity of $\ln\ln d/\ln d$. For bounded $K$ we get a positive linear bound with constant depending on the bound for $K$. The uniform linear bound as $K$ grows remains open.

## A common sequence of translates

Assume $E=o(m)$. Some fixed sequence of affine instructions keeps $\exp(\Omega(m))$ different starts in $C$ through all $m$ steps. For survival, average the number of starts over the random instruction word to get $kP$. For the orbit use the zero instructions and $`|J_m(C)|\ge k e^{-E}`$.

Use Rushil Raghavan's [Improved Bounds for the Freiman-Ruzsa Theorem, Theorem 1.4 and Question 1.2](https://arxiv.org/pdf/2512.11217v2#page=2), with [Definition 2.6](https://arxiv.org/pdf/2512.11217v2#page=6). This covers $C$ by $\exp(O(r))$ translates of one convex coset progression of dimension $a=O(r)$ and size at most $k\exp(O(r))$. The subgroup is trivial since the size is less than $p$. Write this progression as $B=\phi(Q\cap\mathbb Z^a)$ with $Q$ an origin-symmetric convex body and $\phi$ an additive homomorphism. For every positive integer $h$,

~~~math
                   |h(B-B)|\le(4h+1)^a |B|.                           \tag{3}
~~~

Indeed a maximal family in $2hQ\cap\mathbb Z^a$ with pair differences outside $Q$ has at most $(4h+1)^a$ members by packing translates of $Q/2$ in $(2h+1/2)Q$. Their translates of $Q\cap\mathbb Z^a$ cover the lattice points in $2hQ$. Apply $\phi$. This [count for the actual image](../2026-12-18/the-exact-binary-target-rate-at-nearly-exponential-doubling.md) does not require properness.

Label each state by one covering translate containing it. Set

~~~math
      L=\left\lfloor\frac m{(\ln m)^{4-\epsilon/2}}\right\rfloor,
                     \qquad U=\lfloor e^{m/r}\rfloor .
~~~

The first $L$ states of a path, including the start, have at most $\exp(O(rL))=\exp(o(m))$ label sequences. Choose two different surviving starts with the same label sequence. Their difference $z\ne0$ satisfies $zx^i\in B-B$ for all $0\le i\lt L$, as the additive instructions cancel. Thus for every $t\le L$,

~~~math
    \left|\sum_{i\lt t}\{0,1,\ldots,U\}x^i\right|
            \le |LU(B-B)|\le\exp(O(m)).                               \tag{4}
~~~

The last step uses (3), $r\ln L=o(m)$ and $r\ln U\le m$. Using large integer digits here makes the degree depend on $r$ even when $K$ grows arbitrarily slowly.

## A polynomial of small degree and controlled measure

For $L/2\le t\le L$ let $`W_t`$ be the rational span of the relations $g(x)=0\bmod p$ of degree less than $t$ with integer coefficients of absolute value at most $U$. Set $`h_t=\dim W_t`$ and let $`M_t`$ be the lattice of **all** integral modular relations in this span. We claim

~~~math
         t-h_t\ll r,\qquad \ln\det M_t\ll m,\qquad
                       M_t=W_t\cap\mathbb Z^t,                        \tag{5}
~~~

where the determinant denotes Euclidean covolume in the span.

Choose $`t-h_t`$ coordinate vectors independent modulo $`W_t`$. The digits from zero through $U$ in those positions give distinct sums, so (4) proves the codimension estimate. For the determinant take a largest fiber in (4) and subtract one of its members. There are at least $(U+1)^t\exp(-O(m))$ distinct lattice points in $[-U,U]^t$. Also $`M_t`$ contains $`h_t`$ independent vectors of length at most $`\sqrt t\,U`$ by definition. Rounding coefficients on these vectors bounds the covering radius in the span by $t^{3/2}U$. The Voronoi cells about the displayed lattice points have disjoint interiors and lie in a ball of radius $2t^{3/2}U$. Comparing volumes using a containing cube gives

~~~math
       (U+1)^t e^{-O(m)}\det M_t\le (4t^{3/2}U)^{h_t}.
~~~

Since $t\ln t=O(m)$, the determinant estimate follows. Finally the index in $`W_t\cap\mathbb Z^t`$ is one or $p$ by evaluation at $x$. The latter is impossible since the saturation has covolume at least one and $\exp(O(m))\lt p$ eventually.

Padding and shifting give $`W_t+XW_t\subseteq W_{t+1}`$. As $`h_t>0`$ for large $m$, the codimensions are nonincreasing. At some $t$ in this range below $L$ they are equal at $t$ and $t+1$, since $r=o(L)$. Hence $`\dim(W_t+XW_t)=h_t+1`$. Such a space $`W_t`$ is spanned by the first $`h_t`$ shifts of one primitive integer polynomial $G$. Indeed $`W'=\{f\in W_t:Xf\in W_t\}`$ has dimension $`h_t-1`$. If nonzero then $`W'+XW'=W_t`$ by dimension, so induction applies to $W'$, starting with dimension one.

We have $`\deg G\le t-h_t`$ and $G(x)=0\bmod p$ by (5). The shifts give an integral basis of $`M_t`$ by Gauss's lemma and (5). Each shift has distance at least $M(G)$ from the earlier span, since subtracting any real combination gives $G$ times a monic polynomial and Parseval and Jensen bound its coefficient norm below by its measure. Thus

~~~math
                   \ln M(G)\le (\ln\det M_t)/h_t
                                   \ll (\ln m)^{4-\epsilon/2}.
~~~

Choose a primitive irreducible factor $F$ of $G$ vanishing at $x$ modulo $p$, with positive leading coefficient. Its degree $d\ll r$ and log measure $H$ satisfy the same upper bounds. It cannot be cyclotomic since an index $j$ with $\varphi(j)=d$ has $j\le2d^2\lt\sqrt p$. It cannot be $X$ since $x\ne0$.

## Passing to a longer collision experiment

Put $`a_0=\lfloor(\ln m)^{\epsilon/4}\rfloor`$ and $`T=ma_0`$. Every nonzero ternary polynomial $g$ of degree less than $T$ with $g(x)=0\bmod p$ is divisible by $F$. Indeed $p$ divides the integer resultant and

~~~math
        |\mathop{\mathrm{Res}}(F,g)|\le T^d e^{TH}=e^{o(n)}\lt p .
~~~

This follows by multiplying the bounds at the complex roots of $F$ and including its leading coefficient to the power $\deg g$. It applies before monicity is known.

Write $`R_T`$ for the negative log collision probability of ordinary binary sums through $T$ positions at $x$. The finite estimates of [the orbit and path tests](one-orbit-intersection-versus-one-repeated-sumset.md) give, for either cost,

~~~math
                   \frac{R_T}{T}
                 \le \frac{E}{m}+\frac{\ln k}{T}+\frac{10\ln K}{m}.
                                                                         \tag{6}
~~~

For the orbit cost use the covering iteration there with $`a_0`$ blocks, since $`|x^mJ_m(C)|\le |C\cap x^m C|`$ and collision entropy is at most log support. For survival the [path joining estimate](joining-paths-and-recovering-the-abel-limit-at-any-decay-speed.md#an-upper-bound-on-short-survival-from-one-longer-collision-count) gives

~~~math
       (kP)^{a_0}\le |8C|^{a_0-1}|4C|^2K^{2a_0}e^{-R_T}.
~~~

Use $`|jC|\le kK^j`$ as in the proof of (6) of the orbit and path tests. Both iterations use only the number of blocks, with no restriction tying $T$ to the bit length.

By (6), $`R_T/T=o(1)`$, so a nonzero ternary relation exists. After removing initial zero coefficients this relation has leading and constant coefficients of absolute value one. It follows that $F$ is monic with unit constant term. The binary partition through width $T$ agrees exactly with that at a root of $F$ by divisibility and reduction.

We first infer $H=o(1)$. The [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`T\min(H,\ln\sqrt 2)\le48 R_T`$, as in the proof of [the gcd estimate (2)](one-graph-at-each-strict-degree-record.md#what-the-gcd-costs-in-the-original-graph). Now the [weighted atom lower bound (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) implies $`R_T/T\ge (1-o(1))H`$. The resultant argument now works through the full width $n$, since $d\ln n+nH=o(n)$. In particular the argument proves the asserted exact transfer.

Finally $H\to0$ forces $d\to\infty$ by finiteness at bounded degree, and the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives

~~~math
               H\ge (9/4-o(1))(\ln\ln d/\ln d)^3 .
~~~

Since $d\ll(\ln m)^{4-\epsilon}$, both $`1/a_0`$ and $(\ln K)/m$ are $o(H)$. Substitution in (6) proves (1).

## A bound by the actual dimension

In the construction, $d$ is at most the dimension $a$ of the covering progression itself, even when the latter is smaller than the general estimate. To see this set $V=\lfloor e^{2m}\rfloor$. The $d$ powers from $1$ to $x^{d-1}$ have distinct sums with digits in $[0,V]$. Otherwise a nonzero polynomial of degree below $d$ has resultant with $F$ divisible by $p$ but of absolute value at most $(dV)^d e^{dH}=e^{o(n)}$. This contradicts irreducibility. Since $d\le L$, the same difference $z$ of two starting points and (3) give

~~~math
               (V+1)^d\le(4dV+1)^a |B|.
~~~

Taking logs yields $2m(d-a)\le m\ln2+o(m)$, proving $d\le a$ by integrality. This last use of large digits is possible after the measure estimate, with no need to preserve the original label sequence beyond $L$ steps.
