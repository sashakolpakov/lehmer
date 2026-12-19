# Transporting small overlaps to shorter and longer binary words

We assume the loss on doubling is bounded in terms of the **unrestricted minimum**, with no upper restriction on the ratio of the starting rate to that minimum. In this range the polynomial governing the loss has only one nontorsion factor. The leading constant in transporting the maximum overlap from one width to any bounded multiple is one.

## The loss and the maximum overlap

For an integer $n$ let $R(n)$ be the least log number of ordinary binary subset sums per site at $n$-bit primes and multipliers of order at least $n$. For such a pair $p,y$ put

~~~math
   B_l(y)=\left\{\sum_{i=0}^{l-1}b_i y^i:b_i\in\{0,1\}\right\},
      \quad S_l(y)=\ln|B_l(y)|,\qquad Q_l(y)=2S_l(y)-S_{2l}(y).
~~~

Count pairs of **values** of the two blocks, ignoring the numbers of words giving those values. Define the log maximum overlap by

~~~math
       M_l(y)=\ln\max_z
              \#\{(a,b)\in B_l(y)^2:a+y^l b=z\}.
~~~

The same notation applies to algebraic units. The mean over attained totals gives $Q_l\le M_l$. Moreover $M_l$ is nondecreasing in $l$. If $w\ge l$, map the pairs at $z$ to $(y^{w-l}a,b)$ at total $y^{w-l}z$ for the longer blocks. This centers the smaller blocks at the cut.

**Theorem.** Fix $C>0$ and $D\ge2$. Let $n\to\infty$ with

~~~math
          u=S_n(y)/n\longrightarrow0,\qquad
          Q_n(y)\le C nR(n)/\ln n .                                   \tag{1}
~~~

There is a nontorsion unit $\beta$ of degree $d$ and log Mahler measure $H$ reducing to $y$. Write $X=S_n(y)-nH$. Then

~~~math
  \begin{gathered}
         X>0,\qquad d\ll X\,u^{1/3}/\ln(1/u),\qquad
                   d\ln n=o(nR(n)),
         \\ S_l(y)=lH+X+o(X),\qquad
         Q_l(y)\sim M_l(y)\sim X\qquad(n/D\le l\le Dn).              \tag{2}
  \end{gathered}
~~~

All asymptotics are uniform. The entire labeled binary partition through $\lceil 2Dn\rceil$ sites is that of $\beta$. It can also be realized at primes of any prescribed bit length $w\in[n/D,Dn]$ with order at least $w$.

For $n=2^k$ the absolute condition $Q_n(y)\le C n/k^4$ implies the loss inequality of (1) by the [all-prime bound](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the [degree bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error), since $R(n)\gg(\ln k/k)^3$. In particular when $u\to0$, (2) applies in this range even at indices where the minimum decreases abruptly.

## Why no extra factor survives

Use the [weighted lift (1)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement), with parameter $\lceil(\ln2)/u\rceil-1$. Write $F$ for the monic gcd of the minimizing rows at threshold $\ln\sqrt2$, $H_0$ for its log measure and $X_0=nu-nH_0$. It has $\beta$ as a root and is the same polynomial at the native reading at $\beta$. The lift gives $X_0>0$ and $S_n(\beta)=nu+o(X_0)$. Reduction gives $S_{2n}(\beta)\ge S_{2n}(y)$, so the [native two-block decrease](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) gives

~~~math
                  X_0\ll Q_n(y)\ll nR(n)/\ln n.                      \tag{3}
~~~

Every nontorsion irreducible factor of $F$ of degree $e$ satisfies

~~~math
                e\ll X_0\,u^{1/3}/\ln(1/u).                         \tag{4}
~~~

This is the [shorter-width argument (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess). Indeed $\deg F+E_F(n)\ll X_0$ by the native estimates, where $E_F$ is the log shift volume minus its linear measure term. At $m=\lceil X_0/u\rceil\le n$ this bounds $\deg F+\ln T_F(m)$ by $O(X_0)$ for the volume $T_F$ of the first $m$ shifts. The [fourth-root bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives (4), without a minimality assumption on $u$.


Thus $e\ln n=o(nR(n))$ for each factor. In particular the embedding upper bound for $\beta$ gives

~~~math
           nu\le S_n(\beta)\le nH+d\ln(2n),\qquad
                 0\le H_0-H\le u-H=o(R(n)).                          \tag{5}
~~~

If there is any additional nontorsion factor, counting repetitions, one of its roots $\gamma$ has log measure at most $H_0-H=o(R(n))$. The [prime count with trivial extension](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) gives a degree-one reduction of $\gamma$ at some $n$-bit prime since its log discriminant is $O(e\ln(2e))=o(n)$. For $1\le i<n$ the log absolute norm of $\gamma^i-1$ is at most $e\ln2+n\ln M(\gamma)=o(n)$, so the order is at least $n$. The embedding upper bound at $\gamma$ gives an eligible log count at most $n\ln M(\gamma)+e\ln(2n)=o(nR(n))$, a contradiction. Hence $H_0=H$ and $X_0=X$. This comparison uses the full count at the original multiplier to charge every other factor, even when $u/R(n)$ is large.

By (4) and $H\le u$, the log absolute norm of every nonzero binary difference at $\beta$ through $\lceil 2Dn\rceil$ sites is at most $d\ln\lceil2Dn\rceil+\lceil2Dn\rceil H=o(n)$. This gives the claimed partition at the starting prime and, by the same reduction argument, at each of the other bit lengths as well. The equality of labeled partitions preserves the overlaps since it preserves equality both on individual blocks and on their concatenation.

## Moving the cut and the ends of the word

Work at $\beta$. By the [upper estimate (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) and [continuation estimates (1)–(2)](counting-word-growth-at-all-integer-ratios.md#a-lower-bound-for-the-increase), for each fixed integer $a\ge2$,

~~~math
              S_{an}=anH+X+o(X).
~~~

Indeed the lower estimate loses at most $O(du^{1/6})=o(X)$. Thus $Q_n\sim X$ and $Q_v\sim X$ for $v=\lceil D\rceil n$. The [overlap estimate (26)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) gives $M_n\sim X$ and $M_v\sim X$.

At any $n/D\le l\le Dn$ we have $S_l/l\ll_D u$ by subadditivity and monotonicity. Let $H_l$ be the full gcd log measure at this native width, so $H_l\ge H$. By the [shorter word estimate (5)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) and the upper estimate (24),

~~~math
           0\lt X_l=S_l-lH_l\le S_l-lH\ll_D X.
~~~

It follows that $H_l-H=O_D(X/n)=o(R(n))$. Apply (4) at $l$ to each nontorsion factor of the new gcd. Its degree $e$ again satisfies $e\ln n=o(nR(n))$. The argument after (5), still comparing to the minimum at the original $n$-bit primes, rules out every extra factor of positive log measure. Hence $H_l=H$.

At width $l$ apply (24) and the continuation bound out to $2l$, this time with error $o(X_l)$ by (4) at $l$. Thus $X_l\sim Q_l\sim M_l$ by (26). Since $M_l\le M_v$ this gives $X_l\le(1+o(1))X$. For $l\ge n$ the reverse bound follows from $M_l\ge M_n$. For $l<n$ apply (24) from $l$ to $n$ to get $X\le X_l+o(X_l)$. This proves (2).


## Detecting an independent split by counting at the square

Take $n$ even. Under (1), eventually the following are equivalent.

* $S_n(y^2)\le 3 S_n(y)/2$.
* $S_n(y^2)<S_n(y)$.
* At length $2n$, two words have equal readings exactly when they have equal readings separately on even and on odd positions.
* The field degree $[\mathbb Q(\beta):\mathbb Q(\beta^2)]$ is two.

In that case

~~~math
 \boxed{\begin{aligned}
         S_n(y^2)&=S_n(y)-Q_n(y)/2,
         \\ S_{n/2}(y^2)&=S_n(y)/2,\qquad
         M_{n/2}(y^2)=M_n(y)/2 .
 \end{aligned}}                                                     \tag{6}
~~~

Indeed if the degree is two then $1,\beta$ are linearly independent over the smaller field. Thus each reading is indexed by an arbitrary pair of readings at the square, with the same description at lengths $n$ and $2n$. This holds at the prime by partition preservation. In particular $S_{2n}(y)=2S_n(y^2)$, and the number of decompositions into two consecutive blocks factors into the two independent numbers of decompositions at half length. Their maxima can be attained simultaneously. This proves (6), with $Q_n>0$ by (2).

If the degree is one, $\ln M(\beta^2)=2H$. The [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power), applied to the even positions using partition preservation, gives

~~~math
             2nH\le S_n(y^2)\le S_{2n}(y)\le 2S_n(y).
~~~

Since $H/u\to1$ by (5), the ratio $S_n(y^2)/S_n(y)$ tends to two in this case. Even and odd positions cannot split independently, since that would give $2S_n(y^2)=S_{2n}(y)$. This proves the equivalences.

For any fixed $C,D$, the partition assertions, the degree bound $d\ln n\le nR(n)$ and the displayed equivalences hold at all sufficiently large widths with $u$ below a sufficiently small absolute cutoff depending only on $C,D$, subject to the loss inequality of (1). The same applies to any fixed positive tolerances in (2). Otherwise one could choose counterexamples with $n\to\infty$ and $u\to0$. The next [two tests for uniform growth](the-cost-of-halving-a-maximum-overlap-and-of-splitting-even-and-odd-positions.md) use these fixed tolerances.
