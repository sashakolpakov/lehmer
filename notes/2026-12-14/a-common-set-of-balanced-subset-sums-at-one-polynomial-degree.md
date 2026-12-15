# A common set of balanced subset sums at one polynomial degree

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and put $H=\log M(\alpha)$. Assume $\mathbb Q(\alpha^k)=\mathbb Q(\alpha)$ for $1\le k\le K$. Among the $n$ positions $0,\ldots,n-1$, form $A_{k,r}$ from the positions congruent to $r\bmod k$ by summing the corresponding powers of $\alpha$ over subsets of exactly half those positions, rounded down. Write $J=K(K+1)/2$ and $c=\pi^2\log(2)/8$.

There are absolute constants $`C,h_*>0`$ such that, if $`KH\le h_*`$ and $K\le n$, there is a *single* set $B$ and there are translations $t_{k,r}$ with $B+t_{k,r}\subseteq A_{k,r}$ for all $k,r$, satisfying

~~~math
 \log |B|\ \ge\ nH\left(1-C\sum_{k=1}^K k\,e^{-c/(kH)}\right)
                     -J(d+1)\log(8n).                                      \tag{1}
~~~

In particular, for every sequence of such units with $H\to0$, choose

~~~math
 K=\left\lfloor\frac{c}{2H\log(1/H)}\right\rfloor,\qquad
 n=\left\lceil d(\log(3d))^{10}\right\rceil .
~~~

Then $\log |B|=(1+o(1))nH$. The same conclusion holds at the determinant's test width $n=d^2$. Both statements are uniform in the numbers of expanding, contracting and unit-circle conjugates. The estimate for all strides in the earlier argument used a separate limit in $n$ at each fixed unit and supplied this stride range under a bound on the number of contracting conjugates. [Earlier common-difference bound](../2026-12-13/how-many-balanced-differences-persist-in-every-residue-class-of-several-strides.md)

## Finite-width proof

For fair independent binary digits, each atom of a word of length $m$ in a unit $\gamma$ of small log measure $h$ has mass at most $\exp[-mh(1-Ce^{-c/h})]$. The exact middle layer has total mass at least $1/(m+1)$ since its binomial coefficient is maximal among the $m+1$ coefficients. Thus the number of endpoints in that layer is at least $\exp[mh(1-Ce^{-c/h})]/(m+1)$. The bound concerns the ordinary fair law on all words, so it also bounds the mass any one endpoint can receive from the middle layer. [All-width atom estimate, equation (5)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Apply this with $\gamma=\alpha^k$. Field stability gives $h=kH$. The $k$ lane lengths sum to exactly $n$, and multiplication by $\alpha^r$ preserves the number of endpoints. Hence their product satisfies

~~~math
 \sum_{r=0}^{k-1}\log|A_{k,r}|
 \ \ge\ nkH(1-Ce^{-c/(kH)})-k\log(n+1).
~~~

Any difference between endpoints of any two lanes is a signed word. At a conjugate $z$, its modulus is at most $n\max(1,|z|)^{n-1}$. Cover each real embedding interval and each real or imaginary coordinate at a complex place by half-open intervals of length $1/2$. Two algebraic integers in the same product cell have difference of modulus less than one at all places, so they coincide by their integral norm. There are at most $(8n)^d e^{(n-1)H}$ cells. Thus the logarithm of the number of possible differences is at most $nH+d\log(8n)$.

List the $J$ sets as $A_1,\ldots,A_J$. Map a tuple of endpoints to the $J-1$ differences from its first coordinate. The largest fiber has at least $\prod_i |A_i|$ divided by the $`(J-1)`$st power of the signed-word bound. Its first coordinates are all distinct, and their set $B$ has a translate in every lane. Substituting the previous two bounds gives (1). This step also proves $B-B\subseteq\bigcap_{k,r}(A_{k,r}-A_{k,r})$.

For the stated $K$, put $L=\log(1/H)$. The sum in (1) is at most $K(K+1)e^{-c/(KH)}/2=O(L^{-2})$. The last term of (1), divided by $nH$, is $O(d\log(8n)/(nH^3 L^2))$. Dobrowolski gives $H^{-1}=O((\log(3d))^3)$ and $d$ tends to infinity as $H\to0$. At $n=\lceil d(\log(3d))^{10}\rceil$ the last relative error is $O(L^{-2})$. At $n=d^2$ it also tends to zero. The embedding box bounds $|B|$ from above by $(8n)^d e^{nH}$, with $d\log(8n)=o(nH)$ at either choice of width. [Dobrowolski's degree-dependent lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## What a degree cutoff would still require

A sequence defeating the determinant margin can be chosen among units with all power fields stable. Its log measures would tend to zero. Equation (1) forces the simultaneous translated sets at the displayed finite widths on every such sequence. The proof gives a lower bound on their sizes. Excluding the sequence by this test requires an independent upper bound incompatible with (1) at every sufficiently large degree. [Determinant reduction and finite-index error](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## An equivalent test using only finite binary sets

Let $P$ range over the degree-$`d`$ candidates in the determinant reduction. In the integer polynomial quotient by $P$, form the unrestricted binary support $A$ and all the balanced lane supports at $n=d^2$. Write $Y=|A|$ and $I_K=\bigcap_{k\le K,r}(A_{k,r}-A_{k,r})$. The uniform measure gap is equivalent to the existence of integers $K,D$ for which every candidate of degree $d>D$ satisfies

~~~math
                         |I_K|^2\le Y.                                      \tag{2}
~~~

Thus each degree uses just one prescribed width and a fixed number of balanced lanes. Both sides are exact integers obtained by reducing binary words modulo the given monic polynomial.

To prove necessity, suppose all candidates have $H\ge\delta>0$. Equation (6) of the atom estimate, with convolution order one, bounds the collision probability at width $n$ by $q(H)^n$. Poisson summation in the quotient of theta series in that equation gives

~~~math
 q(H)=\frac{\sum_{j\in\mathbb Z}\exp(-e^{2H}j^2)}
            {\sum_{j\in\mathbb Z}\exp(-j^2)}
      \ \le\ q(\delta)<1 .
~~~

Cauchy–Schwarz then yields $Y\ge q(\delta)^{-n}$. A single lane modulo $K$ has at most $\lceil n/K\rceil$ positions and at most $3^{\lceil n/K\rceil}$ signed differences. Choose $K>2\log(3)/\log(1/q(\delta))$ and then $D$ large enough to absorb rounding. This gives (2). [Discrete Gaussian collision bound, equation (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Conversely, on a sequence of stable candidates with $H\to0$, the stride range just proved eventually contains any fixed $K$. Since $B-B\subseteq I_K$ and $|B-B|\ge|B|$, the left side of (2) has log at least $(2-o(1))nH$. The embedding bound gives $\log Y\le(1+o(1))nH$. Hence every fixed pair $K,D$ fails (2). A uniform proof of (2) for any one pair would close the degree tail.
