# The entropy cost of forcing many deletions at one stride

## A finite test on the count of samples

Use the [common sample size and retained strides (4)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride). For each bit length $n$ minimize $`S_n(x)`$ over $n$-bit primes $p$ and multipliers of order at least $n$. Here $`S_m(z)`$ is the natural log of the number of ordinary subset sums of the first $m$ powers of $z$ modulo $p$, starting at one. For any minimizing pair put

~~~math
      s=S_n(x)/n,\qquad W=\tfrac12\ln(1/s),\qquad
      T=\sqrt W\ln W,\qquad b=\lfloor n\sqrt s\,e^{-T}\rfloor ,
      \qquad j=\lceil b/T\rceil .
~~~

Use sufficiently small $s$. Given a retained stride $r$, put

~~~math
       y=x^r,\qquad D=\frac{S_n(y)}{n\ln 2},\qquad
       \rho=b/n,\qquad \Lambda=\ln(D/\rho).
~~~

Take $b\ge1$ and $\Lambda>1$. For an individual $b$-set $I\subseteq[0,n)$ write $L(I)$ for the fewest sites to delete to leave distinct subset sums of the remaining powers of $y$. With $U$ uniform on the $b$-sets put

~~~math
   P_j=U\{L(I)\ge j\},\qquad
   B_j=\inf_{V:\ \mathbb E_V L(I)\ge j}D_{\rm KL}(V\Vert U).
~~~

The infimum runs over laws on the same $b$-sets, with natural logs and infinite cost for an empty constraint. Conditioning on the tail gives $`B_j\le-\ln P_j`$.

**Theorem.** Suppose uniform exponential growth fails. Omit a set of dyadic bands whose indices have finite reciprocal sum, and take every sufficiently large $n$ in any remaining band. At every minimizing pair and every retained stride we have $3T/4-O(1)\le\Lambda\le T+O(1)$ and, uniformly,

~~~math
  \boxed{\displaystyle
      \Lambda-\ln\Lambda-O(1)
        \le \frac{B_j}{j}
        \le \frac{-\ln P_j}{j}
        \le \Lambda+\ln\Lambda+o(1).}                                \tag{1}
~~~

This puts both the least entropy cost **per expected deletion** and the log cost per deletion for the tail event within $\ln\Lambda+O(1)$ of the same finite quantity. The number $j$ grows with the sample size.

The bound on the right amounts to a fraction of at least $(\rho/(D\Lambda))^j\exp(-o(j))$ of all samples. For uniform growth it would suffice to raise this fraction by a polynomial factor in $\Lambda$ per deletion. Specifically, for some $\epsilon>0$ and sufficiently small $`s_0>0`$, take $n=2^a$ on a set of positive integers $a$ with divergent reciprocal sum. Require there that either $`s\ge s_0`$ or there is a minimizing pair and a retained stride with the parameters defined above such that

~~~math
         \boxed{\displaystyle P_j\ge
              \left(\frac{\rho\,\Lambda^{1+\epsilon}}{D}\right)^j.}   \tag{2}
~~~

One can even replace (2) by a single law of mean loss at least $j$ with entropy cost at most $j(\Lambda-(1+\epsilon)\ln\Lambda)$. Under failure all sufficiently large retained indices violate both requirements by (1), and $s\to0$ at those indices. Under uniform growth one can take $`s_0`$ below the uniform lower bound. The new sufficient inequality remains open.

## Lower bound for every law on samples

Use the [lift and degree estimates (6)–(8)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-lower-bound-on-the-number-deleted) on the indicated bands. At $y$ we have a nontorsion algebraic unit $\beta$ of degree $f$ and log Mahler measure $H$ giving exactly the same binary equalities through width $n$. We have

~~~math
   c\sqrt s\,e^{-T/4}\le H\le D\ln 2\le 2\sqrt s,\qquad
   f\ln(4n)\ll n s^{13/12}/\ln(1/s),\qquad
   D\ln 2\le H+(f/n)\ln(4n).                                        \tag{3}
~~~

The [band degree estimate (4)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) at the original unit also bounds the degree of its power. For the last inequality use the [embedding box bound](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications). In particular $H\sim D\ln 2$, and $\Lambda$ lies in the stated interval. Here $n s^{13/12}\gg1$ by the positive degree, so $b$ grows faster than any power of $T$.

Put $K=\lceil\Lambda\rceil$. By the [short relation exclusion at the retained strides](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted), no signed return has positive weight below $K$. For $t>0$ the [packing argument](../2026-12-22/the-fraction-of-a-random-set-lost-to-subset-collisions.md#an-exponential-moment-by-packing-relations) and the [contour estimate (1)](../2026-12-22/merging-several-neighbors-at-once-in-the-return-polynomial.md) give

~~~math
    \ln\mathbb E_U e^{tL(I)}
     \le C n u(C K u/H)^{K-1},\qquad
        u=\rho e^t\le c_0 H/K.                                       \tag{4}
~~~

Indeed a maximal packing of disjoint signed returns leaves distinct subset sums off its union, so its union has size at least $L(I)$. It gives one signed return of that weight, using the zero word for an empty packing. Any fixed support of size $k$ appears in $I$ with probability at most $\rho^k$. Sum over the signed returns at $\beta$ and apply the contour estimate.

Take $`u=c_1 H/K`$ with $`c_1\le c_0`$ small enough that $`C c_1\le e^{-3}`$. Thus

~~~math
            t=\ln(u/\rho)=\Lambda-\ln\Lambda+O(1).
~~~

The right side of (4) is $O(b\exp(t-3K))=o(j)$ since $j\ge b/T$ and $\Lambda\asymp T$. By relative entropy against the law proportional to $e^{tL}U$,

~~~math
        D_{\rm KL}(V\Vert U)
            \ge t\mathbb E_V L-\ln\mathbb E_U e^{tL}.
~~~

This proves the first inequality of (1).

## A law supported entirely on the event

Choose the length and the required number of sampled sites in one initial segment as

~~~math
      m=\left\lfloor\frac{j}{D\Lambda}\right\rfloor,\qquad
      k=j+\left\lceil mD+\frac{f\ln(4n)}{\ln 2}\right\rceil .
~~~

Here (3) gives $f\ln(4n)=o(j/T)$ since $`j\sim n\sqrt{s}\,e^{-T}/T`$ and $T=o(\ln(1/s))$. Consequently

~~~math
 \frac kj=1+\frac1\Lambda+o(1/\Lambda),\qquad
 \frac{k}{b}\to0,\qquad \frac{k}{m}\sim D\Lambda\to0,\qquad
 \frac{m\rho}{j}\sim \frac{e^{-\Lambda}}{\Lambda}.
~~~

In particular $m=o(n)$ and the event of exactly $k$ initial sites in $I$ is possible. The whole segment has log binary count at most $mH+f\ln(4n)$ by the box bound. Thus no subset of that segment with distinct sums has size exceeding $k-j$, by $H\le D\ln 2$. Every sample in the event needs at least $j$ deletions.

For the falling factorial $`(a)_h=a(a-1)\cdots(a-h+1)`$, the probability of the event is

~~~math
     \binom mk\frac{(b)_k}{(n)_k}
           \prod_{i=0}^{m-k-1}\left(1-\frac{b-k}{n-k-i}\right).
~~~

The log of the product is $O(m\rho)=o(j)$. The log of the ratio of falling factorials is $k\ln\rho+O(k^2/b)=k\ln\rho+o(j)$. Finally $\ln\binom mk=k\ln(m/k)+k+o(j)$ by $k=o(m)$ and Stirling's formula. Hence

~~~math
   \begin{aligned}
     \frac{-\ln P_j}{j}
        &\le \frac{k}{j}\left(\ln\frac{k}{m\rho}-1\right)+o(1)
        \\ &=\left(1+\frac1\Lambda+o(1/\Lambda)\right)
             \left(\Lambda+\ln\Lambda-1+o(1)\right)+o(1)
        \\ &=\Lambda+\ln\Lambda+o(1).
   \end{aligned}
~~~

This proves the upper bound in (1). In particular, the conditional law given this one segment count has the required mean. The open step in (2) asks for more ways to force deletions than this concentration of sites in a single segment provides.

## A sufficient test using only families of sets

The preceding construction can be combined on different sets if they have small pairwise intersections. Keep the same $m$ and put

~~~math
       d=\left\lceil\frac{j}{\Lambda}+\frac{j}{\Lambda^2}\right\rceil,
             \qquad k_0=j+d .
~~~

Call an $m$-set admissible if its largest subset with distinct binary sums at $y$ has size at most $d$. It suffices that the whole $m$-set have at most $2^d$ distinct sums. Under the hypotheses of (1), every consecutive segment of $m$ positions is admissible, since $f\ln(4n)=o(j/\Lambda^2)$ by (3).

In the sufficient test (2) one can instead ask for the following purely deterministic construction for some fixed $\gamma>0$. Set $A=\Lambda^{2+\gamma}$. Find a family $\mathcal F$ of admissible sets with

~~~math
      |\mathcal F|\ge A^j,\qquad
      |F\cap G|\le m/(100 A)\quad(F\ne G,\ F,G\in\mathcal F).          \tag{5}
~~~

To see the sufficiency, suppose growth fails and work on the retained bands. Keep $\lceil A^j\rceil$ sets. For each $F$ take the event $`E_F`$ that $`|I\cap F|=k_0`$. This forces $L(I)\ge j$. The previous calculation of the probability of an exact count applies unchanged with $`k_0`$ since $`k_0/j=1+1/\Lambda+o(1/\Lambda)`$. Hence

~~~math
              \Pr(E_F)=\exp(-j(\Lambda+\ln\Lambda+o(1))).
~~~

Given $`E_F`$, the samples inside and outside $F$ are independent and uniform of the specified sizes. The number $`Z=|I\cap G|`$ is the sum of two counts in sampling without replacement. For a count $X$ of this kind, $\mathbb E\binom Xl\le(\mathbb E X)^l/l!$ by bounding the probability that $l$ specified sites appear. Expand $`\binom Z{k_0}`$ across the two samples. It follows that

~~~math
 \begin{aligned}
   \Pr(E_G\mid E_F)
    &\le\mathbb E\left[\binom Z{k_0}\,\middle|\, E_F\right]
    \\ &\le \left[\mathrm e\left(
           \frac{|F\cap G|}{m}+\frac{bm}{k_0(n-m)}
                             \right)\right]^{k_0}
    \le (10 A)^{-k_0}.
 \end{aligned}
~~~

Here $`bm/(k_0(n-m))=O(e^{-\Lambda}/\Lambda)=o(1/A)`$. The sum of conditional probabilities for all the other sets is $o(1)$. Thus

~~~math
             P_j\ge (1-o(1))A^j\Pr(E_F)
                =\exp(-j(\Lambda-(1+\gamma)\ln\Lambda+o(1))).
~~~

This contradicts (1). The sets need only be separated by a power of $\Lambda$ in relative intersection, even though the event for one set has exponentially small probability in $j\Lambda$. Constructing a family as in (5) remains open.
