# Squared multiplicities at one height and binary derivatives

## The volume estimate

Let $G$ be a monic integer polynomial with constant term $\pm1$, of degree $1\le D\le W/2$. Write $`t_W(G)`$ for the log Euclidean volume of its first $W-D$ coefficient shifts. Suppose

~~~math
             t_W(G)\le X,\qquad s=X/W\to0,\qquad L=\ln(1/s).
~~~

Write $`b_x`$ for the multiplicity of a distinct nontorsion root $x$, extended by zero elsewhere, and $h(x)$ for its absolute logarithmic Weil height. For $h>0$ set $`w_h=\sum_{h(x)=h} b_x^2`$ and put $`R=\sum_h w_h`$.

**Theorem.** Uniformly in the positive height $h$,

~~~math
             \boxed{\displaystyle w_h\ll Xs^{1/3}/L.}                 \tag{1}
~~~

Thus the [total nontorsion degree estimate](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) holds with **squared** multiplicities at any fixed number of heights. Other factors of $G$ may have arbitrarily many heights.

More generally put $M\asymp s^{-2/3}$ as specified below and define

~~~math
          K(u)=1+\frac{u}{\ln(2+M/(1+u))}.
~~~

For every integer $r\ge1$ we have

~~~math
        \max_{|A|\le r}\sum_{h\in A}w_h
        \ll\frac XL\min\left\{1,\sqrt{\frac{K(\ln r)}{M}}\right\}.    \tag{2}
~~~

For the whole sum $R>0$ we may replace $\ln r$ by the Shannon entropy in nats of the probabilities $`w_h/R`$.

## A comparison using a random subset of primes

Use the [common width and prime list in (4)](the-total-nontorsion-degree-without-counting-heights.md#the-common-resultant-at-several-multiplicities), with $m\asymp s^{-1/3}$, $M=\lfloor m^2/100\rfloor$ primes $q$ in $\mathcal P$, $\ln q\asymp L$, and width $V\le W$. Denote the sorted outputs of $G$ by $`R_q`$ and their nontorsion multiplicities by $`a_{q,y}`$. Sorting preserves the list of positive multiplicities and takes height $h$ to $qh$.

For any subset $I$ of the primes and integer $1\le j\le m$, put

~~~math
       U=\mathop{\rm lcm}_{q\in I}R_q,\qquad J=\gcd(G^j,U),
       \qquad B=\mathop{\rm Res}(G^j/J,U/J),
~~~

using $U=1$ for the empty subset. At places over $q$ normalize $v(q)=1$ and write $`\mathbb E_q`$ for the average with local degree weights. We have

~~~math
        \sum_{q\in I}\mathbb E_q v(B)\ll (j^2+|I|)X/L.                \tag{3}
~~~

Indeed the lcm of $G^j,U$ divides the full lcm with $G^{3m}$, so fits at $V$. The same proof as for the cited (4) bounds the mean log volume of $U$ by $`|I|X`$ and that of $G^j$ by $j^2(X+D/2)$, also for $`j<m`$. The gcd and lcm inequality and the product formula give (3), using $D\ll X/L$.

At each place over $q$ there is a nonnegative matrix with rows on nontorsion inputs and columns on nontorsion outputs satisfying

~~~math
      \sum_y c_{xy}=b_x^2,\qquad \sum_x c_{xy}=a_{q,y}^2,\qquad
      c_{xy}\le b_x a_{q,y}v(x-y),\qquad
      c_{xy}>0\ \Longrightarrow\ h(y)=qh(x).                         \tag{4}
~~~

For each positive integer $k$ and each height separately apply the [valuation matching (3)](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#a-matching-at-every-place-above-the-prime) to the squarefree input on $`b_x\ge k`$ at that height. It is Galois invariant. Sorting commutes with thresholding and different heights never meet. Multiply these matchings by $2k-1$ and sum. An entry is bounded by $`\min(b_x,a_{q,y})^2v(x-y)`$, which suffices.

Fix a set $A$ of positive heights in $G$. Write

~~~math
    R_A=\sum_{h\in A}w_h,\qquad
    C_\pm=\sum_{h\in A,\ q\in\mathcal P}\sqrt{w_h w_{q^{\pm1}h}} .
~~~

Include each prime independently with probability $`0<p\le1`$. Then

~~~math
 R_A\ll \frac{(j^2+pM)X}{pMjL}
               +\frac jM C_+
               +\frac{p+1/M}{j} C_- .                              \tag{5}
~~~

To see this, at each selected prime start with the rows of (4) over $A$. Discard columns with $`a_{q,y}<2j b_y`$. The mass lost at output height $qh$ is at most $`\min(w_h,4j^2w_{qh})`$. Also discard rows with $`\mathop{\rm mult}_x U>j b_x/2`$. A prime $q'$ causing this deletion costs at height $h$ at most $`\min(w_h,4w_{h/q'}/j^2)`$. Conditional on selecting $q$, the inclusion probability for $q'$ is $p$ except when $q'=q$, when it is one.

Every surviving pair contributes at least $`j c_{xy}/4`$ to $v(B)$, since the remaining multiplicities are at least $`j b_x/2`$ and $`a_{q,y}/2`$. Diagonal pairs cannot survive. Sum over places and selected primes, take expectations and divide by $pM$. For each possible deleting prime $q'$ the average conditional probability over the choice of $q$ is $p+(1-p)/M$. Bounding each minimum by the geometric mean gives (5) by (3).

## A bound for the two sums over adjacent heights

For any finitely supported probabilities $`P_h`$ on positive heights of entropy $E$,

~~~math
              \sum_{h,q}\sqrt{P_h P_{qh}}\ll\sqrt{M K(E)} .           \tag{6}
~~~

Partition the heights into orbits under multiplication by integer powers of the primes in $\mathcal P$. Relative to an orbit representative the exponent vector is unique. Thus each pair is an edge in a coordinate direction.

Put $T=\sqrt{M/K(E)}$. For $`T<2`$ the trivial bound $M$ suffices. Ignore edges with a zero probability. If the ratio of the larger to smaller square root exceeds $T$, the edge costs at most the larger probability divided by $T$, giving at most $2M/T$ in total. Otherwise, for probabilities $a\le b$ the edge costs

~~~math
        \sqrt{ab}\ll \frac{T}{\ln T}\, a\ln(1+b/a)
~~~

since $u/\ln(1+u)$ is increasing for $u>0$, applied with $u=\sqrt{b/a}$. Charge this to the smaller endpoint, choosing one in a tie. In direction $i$ each endpoint has at most two neighbors, and $a+b$ is at most the probability of the fiber fixing the orbit and all other coordinates. Thus the sum of the charges before the factor $T/\ln T$ is bounded by twice the sum of the conditional entropies of each coordinate given all the others and the orbit. The chain rule bounds this by $2E$. As $K(E)\ll1+E$ and $T\ge2$, we have $\ln T\gg\ln(2+M/(1+E))$, proving (6).

Take $A'$ to be the union of $A$ with its neighbors in both directions that occur in $G$. Assume $`R_A>0`$. Applying (6) to the weights on $A'$ normalized to sum to one gives $`C_\pm\ll\sqrt{M K}\,R_{A'}`$, with $`K=K(\ln|A'|)`$ or its entropy version. Take a small absolute $c>0$ and

~~~math
             p=c^2/K,\qquad j=\lfloor c\sqrt{M/K}\rfloor .
~~~

When $K\le c^2 M/4$, the last two terms in (5) cost $`O(c) R_{A'}`$. Choosing $c$ small gives

~~~math
           R_A\le C_0\sqrt{K/M}\,X/L+\tfrac14 R_{A'} ,               \tag{7}
~~~

with an absolute $`C_0`$. For larger $K$ the first term alone suffices by the [general quadratic bound (2)](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part), $R\ll X/L$. For the whole support absorb the last term to obtain the entropy version.

For $`|A|\le r`$, iterate (7) for $\lceil\ln M\rceil$ steps. At step $i$ the enlarged set has size at most $r(2M+1)^i$, and
$K(\ln r+i\ln(2M+1))\ll K(\ln r)+i$.
Indeed if $\ln r\ge(\ln M)^2$ the argument increases by at most a constant factor, and otherwise the denominator in $K$ is comparable to $\ln M$. The errors sum geometrically and the final remainder is $O(X/(L\sqrt M))$. This proves (2) and (1).

## Binary derivatives

Let $P$ be the minimal polynomial of a nontorsion algebraic unit of degree $d$, and let $t,n\ge1$. For a polynomial of $n$ independent fair bits let $`A_t`$ be minus the log largest probability of a remainder modulo $P^t$. This reading records the value and the first $t-1$ derivatives at one root. With $a=dt^2/n$,

~~~math
       \boxed{\displaystyle
          A_t/n\gg \min\{1,\,[a\ln(2+1/a)]^{3/4}\}.}                \tag{8}
~~~

The same lower bound holds for the least log covolume per rank of a nonzero sublattice of the integer multiples of $P^t$ in $n$ positions, with minimum $+\infty$ for the zero kernel.

Indeed let $u$ be either $`A_t/n`$ or that least slope, and suppose it is sufficiently small. The [consecutive widths argument for both quantities](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#passing-to-arbitrary-sublattices) gives $W\asymp n$ and a primitive multiple $G$ of $P^t$ with nonzero constant term, $D\le W/2$ and $`t_W(G)\ll nu`$. Jensen on the shifts gives $\ln M(G)\ll u$, so both endpoints are units and we normalize to be monic. Since all roots of $P$ have the same positive height, (1) gives

~~~math
                  a\ln(1/u)\ll u^{4/3}.
~~~

This forces $a$ small. Either $u\ge\sqrt a$, which suffices, or $\ln(1/u)\ge\tfrac12\ln(1/a)$, proving (8). The same estimate applies to the log support divided by $n$. For fixed $t$ and $d/n\to0$ the displayed lower bound still tends to zero.

## At the original prime

Let $p>2^{n-1}$ be prime and let $x$ have order at least $n$ modulo $p$. Write $`S_v`$ for the log number of distinct binary sums of its first $v$ powers starting at exponent zero. Put $`u=S_n/n`$ and $`T=2S_n-S_{2n}`$. For sufficiently small $u$ let $G$ be the [common integral lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). At every positive height $h$,

~~~math
      \sum_{\substack{P\mid G\ {\rm monic\ irreducible}
                       \\ \ln M(P)=h\deg P}}
           \deg P\,\mathop{\rm mult}_P(G)^2
                 \ll\frac{T u^{1/3}}{\ln(1/u)} .                     \tag{9}
~~~

Indeed the [width choice for this lift](a-three-sevenths-bound-for-binary-prefixes.md#the-common-lift-at-the-prime) gives $`Y=S_n-n\ln M(G)>0`$, $Y\ll T$ and $W=D+\lceil Y/u\rceil\ge2D$ with $`t_W(G)\ll Y`$. Apply (1) with $X$ a sufficiently large constant times $Y$, so $X/W\ll u$. This bounds the multiplicities in the lifted polynomial. No identification of the finite derivative partitions is required for (9).
