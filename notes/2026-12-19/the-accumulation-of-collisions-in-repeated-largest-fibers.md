# The accumulation of collisions in repeated largest fibers

At a fixed selected near-minimum the binary blocks give a finite alphabet $D$ in the prime field. We measure three losses on consecutive copies of that alphabet. Each has a limiting loss per position on lifting to the algebraic unit. One sufficiently long word in the original prime field measures **all three rates with additive error $O(Q/k)$**, where $k$ is the number of copies and $Q$ is the two-block loss at the original bit length.

There is a dichotomy involving only finite counts. Either the largest fiber already falls below the cube root of the two-block count by a definite amount in logarithms, or a loss accumulates on long masks, including all masks with a small specified fraction of erasures. The accumulated lower bound on log multiplicity in the second case is of order $Q/\rho$, larger than the original two-block loss. Neither alternative by itself excludes slow growth.

## The three losses

Use the [shorter test with two adjacent blocks](one-and-three-for-the-shifts-of-two-common-return-sets.md#a-shorter-test-with-two-adjacent-ordinary-blocks), under failure of uniform exponential growth. Write $B_t$ for the ordinary binary support at $y$ on positions $0,\ldots,t-1$ in a prime field of bit length $n=2^j$. Put

~~~math
 \begin{gathered}
 S=\ln|B_n|,\qquad \rho=S/n,\qquad Q=2S-\ln|B_{2n}|,\qquad
 T=\ln(1/\rho),
 \\ v=\max\{1\le t\le n/2:\ln|B_{2t}|\ge 3t\rho\},\qquad
 B=B_v,\qquad \tau=y^v,\qquad U=(B-B)\cap\tau\cdot(B-B).
 \end{gathered}
~~~

Let $W$ be the first coordinates of any largest fiber of $(a,b)\mapsto a+\tau b$ on $B^2$. Take $D=W$ or $U$ and put $a=\ln|D|$. For $k\ge1$ let

~~~math
 \begin{gathered}
 Z_k=\sum_{i=0}^{k-1}\tau^i\cdot D,\qquad
 N_k=\max_z\#\{(d_i)\in D^k:\sum_{i=0}^{k-1}\tau^i d_i=z\},
 \\ L_k=ka-\ln|Z_k|,\qquad
 J_k=ka-\mathsf H\Big(\sum_{i=0}^{k-1}\tau^i d_i\Big),\qquad
 M_k=\ln N_k ,
 \end{gathered}
~~~

using independent uniform letters $d_i$ and natural logarithms. Thus $0\le L_k\le J_k\le M_k$.

**Theorem 1.** There are numbers $0\le\lambda_L\le\lambda_J\le\lambda_M=o(a)$, depending on the selected input and the alphabet, such that for every fixed $0<\epsilon<1$, simultaneously for $X=L,J,M$,

~~~math
 \boxed{\displaystyle
        0\le k\lambda_X-X_k\ll Q
       \qquad (1\le k\le (1-\epsilon)\ln p/a).}                       \tag{1}
~~~

In particular at $k=\lfloor(\ln p)/(2a)\rfloor$ the error in measuring each rate by $X_k/k$ is $O(\rho vQ/n)=o(vQ/n)$. The error in (1) does not multiply by the number of copies. The rates are defined below before reduction. A single actual collision on a mask of span $m$ within this range implies $\lambda_L>0$ and $\lambda_M\ge(\ln 2)/m$, with no uniform claim about the size of $\lambda_L$.

**Theorem 2.** Fix $0<\delta<1$ and $0<c_1<c_2<1$. At every sufficiently large selected input for which

~~~math
                  a\ge \frac{\ln |B_{2v}|}{3}
                                   -(1-\delta)\frac{vQ}{n},           \tag{2}
~~~

take any $c_1\ln p/a\le k\le c_2\ln p/a$ and any mask $I\subseteq[0,k)$ omitting at most $\delta k Q/(3S)$ positions. Use $Z_I,N_I$ for the corresponding sumset and maximum fiber. Then

~~~math
 \boxed{\displaystyle
       \ln N_I\ \ge\ |I|a-\ln|Z_I|
                 \ \ge\ \frac{\delta k vQ}{2n}
                         \ \gg_{\delta,c_1} Q/\rho .}                 \tag{3}
~~~

For the whole interval the sharper lower bound is $(\delta-o(1))kvQ/n$. Thus a sequence along which even one such mask has log multiplicity $o(Q/\rho)$ must violate (2). The hypothesis (2) has not been proved. The earlier estimates $a\sim v\rho$ and $\ln|B_{2v}|\sim3v\rho$ do not decide it.

In particular, if log multiplicity is $o(Q/\rho)$ on one interval with $k\asymp\ln p/a$ below the indicated cutoff, the ordinary prefix alone must satisfy

~~~math
             \ln |B_v|\le 2v\rho-\left(\frac12-o(1)\right)\frac{vQ}n .
~~~

Indeed $a\ge 2\ln |B_v|-\ln|B_{2v}|$ for either alphabet by averaging the pair count and translating $W$ into $U$. Maximality of $v=o(n)$ gives $\ln|B_{2v}|<3(v+1)\rho$. Substitute the failure of (2) for each fixed $\delta>0$ and use $\rho=o(vQ/n)$ by $v\gg n/j^2$ and $Q\gg S/(j(\ln j)^2)$.

## A uniform bound for the ambiguity at a join

Let $\beta$ be the lifting unit with minimal polynomial $P$, degree $d$ and log measure $H$. Write $E(t)$ for the log Euclidean volume of the first $t$ coefficient shifts of $P$ less $tH$. We use [the prefix estimates (4)–(11)](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#locating-the-scale-before-counting) and the [shorter test](one-and-three-for-the-shifts-of-two-common-return-sets.md#a-shorter-test-with-two-adjacent-ordinary-blocks). In particular

~~~math
 \begin{gathered}
     a\sim vH\sim E(v),\qquad d\ln(2v/d)=o(a),\qquad
     \ln(v/d)\gg T,\qquad \ln(n/d)\gg T,
     \\ E(n)\asymp Q,\qquad d\ll Q\rho^{1/3}/T,\qquad
     \rho\gg(\ln j/j)^3,\qquad d\ln n=o(S).
 \end{gathered}                                                       \tag{4}
~~~

In $O=\mathbb Z[\beta]$ take the lifts of the letters. For $W$ one can translate by a single fixed letter before lifting. It is the differences that matter. Each difference has a representation by a word of width $v$ with coefficients bounded by two, and a second such representation starting at $v$. Indeed $W-W\subset U$ and $U$ is symmetric. All the short equalities lift by the norm test. Use tildes for the corresponding counts and losses over $O$ with multiplier $\beta^v$.

For any $k\ge1$, in addition of two copies of $\widetilde Z_k$ at starts $0,kv$ the log maximum number of pairs of distinct block values at a given total is at most

~~~math
        e(k)=\big(V(kv+d)-(kv+v)H\big)_++C d             \tag{5}
~~~

for an absolute $C$. Here $V(u)$ is the log volume of the width $u$ unit cube image in the integral power basis of $O$. The same estimate applies when the two copies have different masks within $[0,k)$.

To prove this put $t=kv$ and subtract one fixed pair from all pairs giving the total. The differences of the first coordinates are distinct. They have representations of width $t$ starting at zero and at $t+v$, since the second block admits the later representation. Coefficients have absolute value at most two, independently of $k$, as the positions of consecutive letters in either representation are disjoint.

For $t\le u\le t+d$ use the [Lewis norm](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) of width $u$ on $O$, denoted by $|\cdot|_u$. Take the paired norm

~~~math
               \|x\|_u^2=|x|_u^2+|\beta^{-(t+v)}x|_u^2.
~~~

The differences lie in the ball of radius $\sqrt{8d}$ at width $t$ by least squares. Multiplication by $\beta$ and the identity both contract from $u$ to $u+1$. The exponent $t+v$ is fixed throughout.

The [ball bound (2)](linear-equations-on-several-binary-words.md#counting-in-balls) costs $O(d)$ beyond the maximum negative log covolume over sublattices. By the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks), the greatest-rank optimizer includes both images of its predecessor. Within $d$ steps the optimizer must be zero or the entire lattice, since the action is irreducible over the rationals and the optimizer is saturated. The objective is nondecreasing. The negative log covolume in the single norm at $t+d$ is at most $V(t+d)$ by the lower bound of one for the volume of the cube image in that metric. The second representation multiplies covolume by at least $\exp((t+v)H)$, by the [exterior power estimate](one-and-three-for-the-shifts-of-two-common-return-sets.md#counting-two-representations-at-a-distance). This proves (5).

The same proof on the ideal of reduction modulo the original prime gives, **at every length** $k$, the following bound on the number of distinct lifted sums in one field class,

~~~math
 \ln\max_z\#\{x\in\widetilde Z_k:x\bmod p=z\}
        \le \big(V(kv+d)-vH-\ln p\big)_++Cd .                          \tag{6}
~~~

Indeed subtract a fixed representative within the class and use the representations at starts $0,v$. The ideal is the kernel of the surjection $O\to\mathbb F_p$ sending $\beta$ to $y$ and has index $p$. Thus its full-rank trial costs an additional $\ln p$. The same bound works for every mask on those $k$ sites. In particular in passing to field losses one adds a nonnegative amount bounded by (6) for each of the three losses, by conditioning on the reduced output.

## Accumulation and the size of the error

Each $\widetilde X_k$ is superadditive in $k$. For log support this follows from the product upper bound, for entropy from independence, and for maximum fibers by concatenating two fibers. All three are bounded by $ka$. Thus $\lambda_X=\lim_{k\to\infty}\widetilde X_k/k=\sup_k\widetilde X_k/k$ exists at each fixed input. By (5),

~~~math
                0\le\widetilde X_{2k}-2\widetilde X_k\le e(k).
~~~

For entropy the cost is the conditional entropy of the two block values given the total. For the maximum fiber each pair of block values contributes at most the square of the single-block maximum. Iterating gives the explicit estimate

~~~math
  0\le k\lambda_X-\widetilde X_k
          \le\sum_{l\ge0}2^{-l-1}e(2^l k).                            \tag{7}
~~~

Write $R(u)$ for the radial term

~~~math
         R(u)=\frac12\sum_{P(z)=0}
                  \ln^+\frac{\min(u,1/|\ln|z||)}{d}
~~~

with $1/0=\infty$. For $t=kv$, the series in (7) is bounded above by

~~~math
 \big(E(t)+R(t+d)-vH\big)_+
           +O\left(\frac{E(t)}{\ln(t/d)}+
                       d\left(1+\ln(1+E(t)/d)\right)\right).          \tag{8}
~~~

Indeed [complementary minors (5)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum) and the [projection bounds (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give

~~~math
     V(t+d)=tH+E(t)+R(t+d)+O(d(1+\ln(1+E(t)/d))).
~~~

The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
        0\le E(2^l t)-E(t)\ll d+(1+l)(E(t)+d)/\ln(t/d).
~~~

The radial term grows by at most $ld\ln(2)/2$, and replacing $t$ by $2^l t$ inside the logarithm in the error adds $O(1+l)$. Summing proves (8).

At $k=1$ this is $o(a)$ by (4), proving the claim about $\lambda_M$ since $\widetilde M_1=0$. For $t\le C_1 n/H$ with any fixed $C_1$, $E(t)\ll Q$ by the same width comparison from $n$ and monotonicity. The [triangular block estimate](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#the-radial-contribution) gives $R(t+d)\le E(t)+O(d)$ since $H=o(1)$. Consequently (8) is $O(Q)$ in this entire range.

When $k\le(1-\epsilon)\ln p/a$ we have $t=O(n/H)$ and $tH\le(1-\epsilon/2)\ln p$ eventually. Each difference of sums is represented at width $t$ by a polynomial with coefficients bounded by two. If its value at $\beta$ is nonzero, its absolute norm has logarithm at most

~~~math
                      tH+d\ln(2t)<\ln p
~~~

by (4). Thus all equalities agree in the lift and the field, proving (1). A collision on any mask of span $m$ (largest position minus smallest plus one) gives one on the full interval by translation and padding. This proves the asserted rate lower bounds. More explicitly, on every longer interval of length $k$ the maximum fiber is at least $2^{\lfloor k/m\rfloor}$ by concatenation, including in the prime field.

## When the first block forces a loss

There is a lower bound on the rates,

~~~math
                        \lambda_L\ge (a-vH)_+.                       \tag{9}
~~~

Indeed at width $t=kv$ the lifted sums, after a fixed translation, belong to the image of the bounded integer cube. The first $d$ columns give a basis, so packing its unit cells gives log cardinality at most $V(t)+O(d)$. By the preceding estimates $V(t)\le tH+o(t)$ as $k\to\infty$ at fixed input, since $E(t)=O_P(1+\ln t)$ by width comparison. This proves (9).

The [single-reading support formula (6) and its double-width comparison](each-additional-derivative-costs-more-than-the-previous-one.md#extracting-the-curvature) give $S-nH=Q+O(Q/T)$. Also $\ln|B_{2v}|/3\ge v\rho$. Under (2) it follows that

~~~math
              a-vH\ge(\delta-O(1/T))vQ/n.
~~~

By (1) and (9) the whole interval therefore loses at least $(\delta-o(1))kvQ/n$ in log support, since $kv/n\asymp 1/\rho\to\infty$. Deleting $s$ positions cannot increase log support (fix any letters at those positions). The new loss is thus at least $L_k-sa$. For $s\le\delta kQ/(3S)$ we have $sa\le(\delta/3+o(1))kvQ/n$ by $a\sim v\rho$. Averaging over output values proves (3).

The scale of (3) is smaller than a fixed fraction of $ka$. The remaining issue is to force such a fixed fraction, or to contradict one of the necessary estimates by an independent bound at the smaller scale.
