# Conditional growth by multiplying the exponent list

The earlier [simultaneous stride estimate](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-simultaneous-estimate) gives the leading loss for lists whose average exponent tends to infinity. We compare two **fixed** lists instead. The existing excess over the measure term survives when a larger exponent is added, even after all the previous readings have been revealed.

## A finite inequality

Use the [ordinary minimizing experiment](the-loss-at-many-strides-of-the-same-minimizing-word.md). At $n=2^j$ choose any minimizing multiplier $x$ at a prime of bit length $n^2$ with order at least $n^2$. Let $Y_m(x)$ count the sums of subsets of its first $m$ powers. Write

~~~math
     S=\ln Y_n(x),\qquad s=S/n,\qquad b=1-\frac{\ln Y_{2n}(x)}{2S}.
~~~

For a nonempty finite set $I$ of positive integers put

~~~math
       V(I)=\ln\#\{(W(x^i))_{i\in I}: W\in\mathcal W_n\},
       \qquad
       \mathcal W_m=\{\textstyle\sum_{a=0}^{m-1} e_a T^a:e_a\in\{0,1\}\}.
~~~

Take a fixed integer $t>\max I$. Suppose that all the primes dividing any member of $`I\cup\{t\}`$ are odd, and no two such primes $p,\ell$ satisfy $p\mid\ell-1$. In particular one can use the odd primes in $[u,2u]$ and all products made from them, together with the index one.

**Theorem.** Suppose $s_j\to0$ for the minimum rates. Among indices with $0<b_j<\eta(s_j)$, where $\eta$ is any positive function tending to zero, remove only the exceptional set in [equations (1) and (4) of the stride estimate](the-loss-at-many-strides-of-the-same-minimizing-word.md#summing-the-exceptions). Thus the removed indices through $N$ have total $b_j$ of order $o(\ln(1/s_N))$. On the remaining indices,

~~~math
  \boxed{\displaystyle
           V(I\cup\{t\})-V(I)
                      \ge tS(1-2b)-o(b S).}                           \tag{1}
~~~

The same exceptional set works for every fixed list. The convergence rate can depend on the list. For $`I=\{1\}`$ and $t=3$ this gives $`V(\{1,3\})\ge (4-6b-o(b))S`$ instead of the earlier $(4-8b-o(b))S$.

At the scale $bS$ the quantity $V(I)-(1-2b)S\sum_{i\in I}i$ thus cannot decrease on adjoining the indicated exponents in increasing order. Starting with the index one, the normalized deficit $1-V(I)/(S\sum_{i\in I}i)$ is at most

~~~math
                2b\left(1-\frac1{\sum_{i\in I}i}\right)+o(b).
~~~

## Multiplying all the exponents by the same integer

We give the counting argument first. Let $P$ be monic integral of degree $D$ with unit constant coefficient and only nontorsion roots. Write $H=\ln M(P)$. Let $G_v$ have the $v$-th powers of the roots of $P$ with maximum multiplicity in each fiber. Thus

~~~math
       P\mid W(T^v)\quad\Longleftrightarrow\quad G_v\mid W(T) .
~~~

Indeed the power map has nonzero derivative at every root. The polynomials are integral by Galois invariance. Write $L_m(A)$ for the log number of joint remainders of words in $\mathcal W_m$ modulo the $G_v$ for $v\in A$, and set $L_m(\varnothing)=0$.

Put $\mathcal P$ equal to the set of primes used in $`I\cup\{t\}`$. For an integer $K\ge1$ form the box of products

~~~math
     \mathcal R=\left\{\prod_{p\in\mathcal P}p^{a_p}:
                                0\le a_p\lt K\right\},\qquad
     B=(I\mathcal R)\setminus(t\mathcal R),\qquad R=|\mathcal R| .
~~~

Here $I\mathcal R$ denotes the set of all products. Unique factorization gives $R=K^{|\mathcal P|}$ and $|B|\ll_{I,t}R/K$. Indeed $i\mathcal R$ and $t\mathcal R$ are two translates of the same box of integer vectors, with fixed translation difference.

Assume on $B\cup t\mathcal R$ that all power maps are injective on the roots of $P$ and the $G_v$ are pairwise coprime. Thus each has degree $D$ and log measure $vH$. Assume also $H\sum_{v\in B\cup t\mathcal R}v\le1/100$. Define the conditional count

~~~math
    \Delta=\ln\max_y\#\{ W\bmod G_t: W\in\mathcal W_n,
                      \ (W\bmod G_i)_{i\in I}=y\}.
~~~

We claim

~~~math
    \boxed{\displaystyle
       R\Delta\ge RntH-
                \left(L_n(B)-nH\sum_{v\in B}v\right)
                -(\ln64)D R (|B|+R).}                               \tag{2}
~~~

For each nonempty $A\subseteq B\cup t\mathcal R$ and $0\le w\le m$ we use

~~~math
        L_m(A)\ge L_w(A)+(m-w)H\sum_{v\in A}v-(\ln64)D|A|.             \tag{3}
~~~

The joint count is the count modulo the product of the $G_v$. Divisibility by each implies divisibility by the product over the rationals and then over the integers by monicity. Use the [earlier support inequality (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) with this product. To justify repeated roots, take the real polynomial quotient by the expanding factors with their multiplicities, use the inverse of multiplication by the variable, and take the cyclic vector one. Its determinant in absolute value is $\exp(-H\sum_{v\in A}v)$. The [self-affine inclusion](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) applies to this cyclic contraction. Each irreducible has an expanding root, so vanishing there to the required order detects its full multiplicity by conjugacy. Reversal of the word and the change from bits to signs therefore give exactly the count used in the volume argument. The same integration works with the empty word when $w=0$.

Order the members $r_1<\dots<r_R$ of $\mathcal R$ numerically. Set

~~~math
      m_a=\lceil n/r_a\rceil,\qquad m_{R+1}=0,\qquad
      A_a=B\cup\{tr_1,\ldots,tr_a\}\quad(0\le a\le R).
~~~

Every $ir_a$ with $i\in I$ belongs to $A_{a-1}$. Indeed it belongs to $B$ or equals $tr_c$ with $r_c<r_a$ since $i<t$. On a fiber of the $A_{a-1}$ readings at width $m_a$, insert zeros by sending $W$ to $W(T^{r_a})$. The result has degree below $n$ and all its $I$ readings modulo the corresponding $G_i$ are fixed. Its reading modulo $G_t$ distinguishes exactly the new remainders modulo $G_{tr_a}$ by the divisibility equivalence. Consequently

~~~math
             L_{m_a}(A_a)\le L_{m_a}(A_{a-1})+\Delta .
~~~

Subtract (3) with $A=A_a$, $m=m_a$, $w=m_{a+1}$ and sum. The log counts telescope, with $m_1=n$. Each member of $B$ contributes its measure over the full width. Each $tr_a$ contributes over width $m_a$, and $m_a tr_a\ge nt$. This gives (2). Only the excess of the boundary list $B$ remains to be paid.

## From the remainders to the maximizing fiber

Take the native lift $\alpha$ of the chosen pair and the nontorsion part $P$ of its actual gcd at threshold $\ln\sqrt2$. On the indices in the theorem, by [the common polynomial and (5)](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths),

~~~math
              H=\ln M(P),\qquad X=S-nH=(2+o(1))bS,\qquad D=o(X).
~~~

Fix $K$ first. All the exponents in (2) are then fixed. The [composite power theorem](composite-powers-at-a-minimizing-multiplier.md#result) gives injectivity, since every prime used comes from $\mathcal P$. The [distinct power comparison (13)–(14)](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers) gives coprimality and $D+E_{G_v}(n)\ll X$ for every such exponent, with an absolute constant. The total measure tends to zero. The [recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) yields

~~~math
                       L_n(B)\le nH\sum_{v\in B}v+C|B|X
~~~

with $C$ independent of $K$. Divide (2) by $R$ and first let $j$ tend to infinity. The last error divided by $RX$ tends to zero. The preceding error divided by $RX$ is $O_{I,t}(1/K)$. Taking $K$ arbitrarily large proves

~~~math
                            \Delta\ge ntH-o(X).                       \tag{4}
~~~

For clarity we transfer this estimate at **one** width, with no cost per member of the box. Fix a power of two $k\ge t$ independent of $K$. At width $kn$ the same nontorsion polynomial $P$ occurs, and its excess is $O_k(X)$ by [the later-width estimate (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). The hypotheses of the [higher threshold comparison (8)–(9)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#the-higher-threshold-preserves-all-nontorsion-factors) hold there by the choice of exceptional set. Its codimension is $O_k(X/\ln(1/s))=o(X)$. The proof of (9) bounds the number of different remainders modulo $P$ in **each** fixed reading at $\alpha$ by $\exp(o(X))$, since $P$ divides the higher threshold gcd.

Apply this to $W(T^t)$ padded to width $kn$. Agreement at $\alpha^t$ leaves at most $\exp(o(X))$ different remainders modulo $G_t$. Agreement modulo each $G_i$ implies agreement at $\alpha^i$ because $P(\alpha)=0$. All the native readings involved have the same partitions as their finite counterparts by the [norm comparison](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#counting-the-long-words-at-the-same-multiplier). Thus some single fiber of the $I$ readings at the prime contains at least $\exp(ntH-o(X))$ different $t$ readings.

## From one fiber to the total count

Let $U$ be the set of joint readings for $`A=I\cup\{t\}`$ at the prime. We claim

~~~math
                           \ln|U+U|\le\ln|U|+o(X).                    \tag{5}
~~~

Reduction at the prime cannot enlarge the native sumset, and preserves the original count. At the native joint reading let $F_A$ be the actual gcd at threshold $\ln\sqrt2$. It contains $\prod_{v\in A}G_v$ by [insertion of zeros as in (7)](the-loss-at-many-strides-of-the-same-minimizing-word.md#the-joint-bounds). Hence by (6) there,

~~~math
        0\le X_A=V(A)-n\ln M(F_A)
                     \le V(A)-nH\sum_{v\in A}v\ll_A X .
~~~

Use the [projected volume formula (4)–(5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) for this joint reading. Its applicability is explained [for a pair in (5)](the-joint-deficit-over-an-expanding-window-of-earlier-minima-and-strides.md#the-projected-volume-for-the-pair). The same proof uses a finite product of unit rings here. The kernel is saturated and consists of the fitting multiples of the lcm of the minimal polynomials. Shifting acts invertibly on the product and its dual and doubling is injective in the additive image. The joint log count divided by $n$ tends to zero. Thus $f=\deg F_A=o(X_A)$ and the log count is the log determinant plus the log projected volume modulo the remaining relations, up to $o(X_A)$.

For the native sumset use digits $0,1,2$. The upper bound by disjoint cells in that formula holds with the same determinant and projected volume, with $f\ln3$ in place of $f\ln2$. Indeed adding the cell from the first $f$ sites to each ternary reading uses at most three times the unit cube, and scaling by three multiplies volume on the quotient by at most $3^f$. This proves (5).

Finally add the entire large fiber to one chosen element from each of the $\exp(V(I))$ different earlier readings. The resulting translates in $U+U$ are disjoint because their earlier coordinates differ. Therefore

~~~math
                      V(I)+ntH-o(X)\le\ln|U+U|\le V(A)+o(X).
~~~

This proves (1). It keeps the excess already present in the earlier list. Bounding the accumulation of losses at successive minimizing widths remains open.
