# Independent signed returns at the wraps of many permutations

The [cyclic quotient estimate](many-readings-on-the-same-mask-at-a-near-minimum.md#disjoint-masks-retaining-the-leading-term-to-within-the-drop) supplies the leading term for a joint reading. There is another contribution of size $Q$ **per coordinate**. We recover it by varying a signed return across one wrap of that coordinate, keeping all previous coordinates fixed and preserving the entire quotient reading. This removes the loss of order $rtQ$ in [the common signed set (11)](many-readings-on-the-same-mask-at-a-near-minimum.md#a-consequence-in-the-original-prime-alone) on suitable lists.

The resulting permutations can all be powers of one permutation. There is a single map from an alphabet to binary masks. Permuting the same map to disjoint positions gives a translated Cartesian power of the alphabet inside the binary image. We can use a common alphabet of ordinary signed returns, with simultaneous zeroes in the other readings, as well.

## A necessary configuration in the prime field

Assume failure of uniform exponential growth and use the [near-minimum](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) in the original prime. Pass to the subsequence in the [divisor law](a-uniform-divisor-law-for-growing-lists-of-powers.md#statement-at-the-original-prime). As there, $n=2^j$, $p$ has bit length $n$, $y$ is the near-minimizer of order at least $n$, and $Q$ is the two-block loss of an original minimizing multiplier. For a prime $q\in[n/4,n]$ put

~~~math
 A=\left\{\sum_{i=0}^{q-1}b_i y^i:b_i\in\{0,1\}\right\},\qquad
 S_q=\ln|A|,\qquad Q_q=2S_q-\ln|A+y^q\cdot A|.
~~~

Here and below brackets $`[\,\cdot\,]_q`$ denote least nonnegative residues. Dots denote scalar multiplication.

**Theorem.** There are integers $t\to\infty$ and primes $\ell\to\infty$ chosen before $q$, with $(\ell^t)^{1/j}\to1$, for which the following holds at a relative proportion $1-o(1)$ of the indicated primes $q$. Use the permutation $\pi(i)=[\ell i]_q$, acting on words by moving the bit at $i$ to $\pi(i)$. Write

~~~math
            R_h(b)=\sum_{i=0}^{q-1}b_i y^{[\ell^h i]_q}.
~~~

There exist a set $B\subseteq A$, a mask $J$ with $J,\pi J,\ldots,\pi^{t-1}J$ pairwise disjoint, and a map $b\mapsto u(b)$ to binary words on $J$ such that

~~~math
 \boxed{\begin{aligned}
      &\ln|B|\ge S_q-o(Q_q),\qquad Q_q=Q+o(Q),
      \\ &R_{t-1}(u(b))=b,\qquad
        R_h(u(b))=c_h\quad(0\le h\le 2t-2,\ h\ne t-1)
 \end{aligned}}                                                       \tag{1}
~~~

with constants $c_h$ independent of $b$. In particular the binary word

~~~math
               U(b_0,\ldots,b_{t-1})
                   =\sum_{i=0}^{t-1}\pi^{t-1-i}u(b_i)
~~~

satisfies $R_h(U)=b_h+a_h$ for $0\le h\lt t$ with fixed constants $a_h$. This follows by disjointness and $R_h(\pi^i u)=R_{h+i}(u)$.

**Simultaneous ordinary returns.** There is a set $C\subseteq B$ with $\ln|C|=Q_q+o(Q_q)$ and an injection $\psi:C\to B$ such that $b+y^q\psi(b)$ is constant on $C$. In particular for each $d=(d_i)_{i\lt t}\in(C-C)^t$ there exist two signed words $u_0,u_1$ on the $q$ positions satisfying

~~~math
                 R_h(u_0)=y^q R_h(u_1)=d_h \qquad(0\le h\lt t).        \tag{2}
~~~

Each coordinate can be supplied on its own fixed mask, with all other readings zero, using the same two maps into binary words up to permutation and subtraction. In fact take a largest fiber on $B^2$ of $(b,b')\mapsto b+y^q b'$. Its log cardinality is at least $2\ln|B|-\ln|A+y^q\cdot A|=Q_q-o(Q_q)$. Thin it to the required size if necessary. The first coordinate determines the second and vice versa. For $d=b-b'$ coordinatewise, use $U(b)-U(b')$ and $U(\psi(b'))-U(\psi(b))$.

The proof of (1) will allow arbitrary offsets at each reading before taking the largest fiber, without moving the mask. We set them to zero to deduce (2).

## Fixed parameters first

Write $\beta$ for the lifted unit of degree $f$ and log measure $H$, with reduction $y$ and minimal polynomial $P$. We have

~~~math
     H\sim \rho\to0,\quad nH=S-Q+o(Q),\quad Q\ll S/j,\qquad
                  f=o(Q),\quad f\ln n=o(S),
~~~

where $S=n\rho$ is the original minimum. Use the nonnegative weights $\lambda_{ab}$ of total mass at most one in the divisor law, and put for a fixed list $I$ of distinct positive strides

~~~math
  W(I)=\sum_{i\in I}i,\qquad
  g(I)=|I|-\Delta(I),\qquad
  \Delta(I)=\sum_{a\ge2,\ 1\le b\le a}\lambda_{ab}
                       \#\{d\ge1:da,db\in I\}.
~~~

For a binary word of width $m$ read the same polynomial at every $\beta^i$, $i\in I$, and denote the log count by $V_m(I)$. For fixed $I$ and $\delta>0$, uniformly for $\delta n\le m\le 2n$,

~~~math
                 V_m(I)=mHW(I)+g(I)Q+o(Q).                            \tag{3}
~~~

The same formula holds at $y$, and replacing the digits by $0,1,2$ costs $o(Q)$. We detail the width and digit conventions used here.

At $n$ use [the divisor law (2) and comparison (5)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width). For fixed $I$ the proof of (6) there holds throughout the indicated range. In the extra-factor argument the shift excess at $m$ is $O_I(Q)$ and the extra log measure is $O_I(Q/m)$. Passing from $m$ to $n$ costs at most a fixed factor in these upper bounds by subadditivity of the shift excess. Thus an extra nontorsion factor would still have log count $O_{I,\delta}(Q)=o(S)$ at $n$. In the cyclotomic estimate the cap $\lfloor m/2\rfloor$ is comparable to $n$, and the same width comparison changes the shift excess by $o(Q)$ and the radial sum by $O_{I,\delta}(f)=o(Q)$. Equivalently this is the [fixed-list width argument for (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess) with degree preserved at every fixed power. The digit extension follows by the [projected cube argument for (4)](the-same-abel-slope-at-all-intermediate-scales.md#controlling-increments-by-a-bounded-set-of-predecessors) and reduction preserves all these partitions by the norm bound $f\ln(4n)+2nH\max I=o(n)$. In particular

~~~math
                 S_q=qH+Q+o(Q),\qquad Q_q=Q+o(Q).
~~~

Fix $t\ge2$ and write $s=2t-1$. Choose three distinct primes $\ell,w,u$ larger than $s+2$, with $\ell$ the smallest, such that

~~~math
         s^2\sum_{a\ge\ell,\ b\le a}\lambda_{ab}\le t^{-2},
                       \qquad w>4t^2\ell^{2t}.
~~~

Use $D=wu$, $v_h=\ell^{h+1}$, $d_h=Dv_h$ for $0\le h\lt s$ and $`I=\{d_h:0\le h\lt s\}`$. Every divisor $a>1$ of a member of $I$ is at least $\ell$, whence

~~~math
                0\le s\Delta(I)\le t^{-2}.                           \tag{4}
~~~

All parameters so far are fixed when taking the limit in $j$.

## Disjoint masks along the permutation

We choose $0\le c\lt w$ and take

~~~math
       J=\{[\ell a]_q: 0\le a\lt q,\ a\equiv c\bmod w\}.
~~~

To make its first $t$ images starting with $J$ disjoint, it suffices to make the residue sets modulo $w$

~~~math
            \{\ell^h c-kq:0\le k\lt\ell^h\},\qquad 0\le h\lt t
~~~

pairwise disjoint. Indeed remove the common permutation by $\ell$ first. For $h\ne h'$ each pair of choices for $k,k'$ excludes a single $c$ modulo $w$ since the powers of $\ell$ are distinct modulo $w$. Fewer than $w$ residues are excluded. This proves the required disjointness.

Split this mask into subclasses by the residue of $a$ modulo $D$. Use the subclass with $a\equiv c\bmod D$ for the cyclic quotient. Reserve a separate subclass with $a\equiv c+(h+1)w\bmod D$ for each $h\lt s$. These are disjoint since $u>s$. On each subclass the input index is $[\ell a]_q$, and the exponent in reading $h$ with offset $b_h$ is

~~~math
                        [v_h a+b_h]_q.
~~~

As $a$ increases by $D$ the unreduced exponent increases by $d_h$.

## The whole cyclic quotient on the first subclass

Discard a proportion $o(1)$ of primes as in [the cyclic quotient estimates (3)–(6)](many-readings-on-the-same-mask-at-a-near-minimum.md#a-cyclic-quotient-with-a-controlled-size). In

~~~math
             R_q=\mathbb Z[\beta]/(\Phi_q(\beta)),\qquad z=\bar\beta
~~~

we have $z^q=1$, $z-1$ a unit, and $\ln|R_q|=qH+o(Q)$. The image of $\mathbb Z[X]$ by evaluation at $(z^{d_h})_{h\lt s}$ is a subring $R'\subseteq R_q^s$ with $\ln|R'|=sqH+o(Q)$ since $I$ is fixed. Offsets and the initial residue in the first subclass just multiply its separate readings by units.

We claim the binary image of this subclass in the quotient already has log size $sqH+o(Q)$. Here the number $m$ of inputs is $q/D+O(1)$, so we check the shortening explicitly. For $P_i$ the minimal polynomial of $\beta^i$ put $A_I=\prod_{i\in I}P_i$. Reading modulo $A_I$ represents precisely the native joint reading. Let $F$ be the full gcd at threshold $\ln\sqrt2$ at width $m$. As in (3), $F$ is $A_I$ times a cyclotomic product and $\deg F=o(Q)$. The [ideal image estimate](all-ideals-at-a-single-slow-binary-word.md#statement) for the reduction to $R'$ gives the log count up to $o(Q)$ as

~~~math
      \min_{G\mid F}
        \left\{S_G+\ln|G((z^{d_h})_{h\lt s})R'|\right\} .                \tag{5}
~~~

The minimum runs through monic divisors and $S_G$ is the log binary count modulo $G$ at width $m$. This is the [same product-ring application as for (9)](many-readings-on-the-same-mask-at-a-near-minimum.md#disjoint-masks-retaining-the-leading-term-to-within-the-drop), using $X_m\le V_m(I)-mHW(I)=O_I(Q)$ in the proof of the ideal estimate. In particular the binary relation kernel is saturated, the ring is free over $\mathbb Z$, shifting is invertible and doubling is injective before reduction.

If $P_i\mid G$ for some $i\in I$, then by (3)

~~~math
      S_G\ge V_m(\{i\})\ge \ell qH-O_I(Q)>s qH+o(Q)
~~~

for large $j$. Otherwise every factor of $G$ is cyclotomic of order prime to $q$, since an order divisible by $q$ would have degree at least $q-1$. In every residue field of $R_q$, the image of $z$ has exact order $q$ because $z-1$ is a unit. Thus each $G(z^{d_h})$ is a unit. Multiplication by the tuple is injective on the finite ring $R'$ and therefore surjective. This gives $\ln|R'|$ as the minimum in (5), attained at $G=1$, proving the claim.

## A signed return varying one prefix

Use any width $m$ comparable to $n$ with $2m\le 2n$. Fix $h\lt s$. Consider the pairs of native reading vectors $L,R$ on $I$ from two independent binary blocks of length $m$. The combined vector has components

~~~math
                     L_i+\beta^{mi} R_i\qquad(i\in I).
~~~

A largest fiber of this map on the product of the two supports has log size at least $2V_m(I)-V_{2m}(I)=g(I)Q+o(Q)$. Within this fiber, $L$ determines $R$.

For one coordinate $i$, keep the combined value fixed. There are at most $\exp(Q+o(Q))$ possible left readings. Indeed write $A_m$ for the single support at $\beta^i$ and $\gamma=\beta^{mi}$. Let $N$ count pairs $(a,b)\in A_m^2$ with $a+\gamma b$ fixed. For each distinct value in $A_m+\gamma A_m$ fix one representing pair $(a',b')$. The map to $(a+a',b+b')$ is injective on the product of the first fiber and these representatives, since their combined value recovers the second representative. Therefore

~~~math
        N\,|A_m+\gamma A_m|\le |A_m+A_m|^2,\qquad
        \ln N\le g(\{i\})Q+o(Q)\le Q+o(Q)
~~~

by (3). Applying this bound in all slots except $d_h$ gives at least

~~~math
                 \exp\big((1-\Delta(I))Q-o(Q)\big)                    \tag{6}
~~~

distinct values of $L_{d_h}$ in the joint fiber. Keep one pair of words per such value. Any difference of two of these word pairs is a signed relation on the combined block in every native slot. The estimate is uniform for $m/n$ bounded below by a fixed positive constant.

## Recovering each missing term

Fix arbitrary offsets $b_0,\ldots,b_{s-1}$ in $[0,q)$. In the real interval $[0,q]$ the wraps of $`a\mapsto [v_h a+b_h]_q`$ occur where $v_h a+b_h$ is a multiple of $q$. There are at least $v_h-1$ interior wraps, separated by $q/v_h$. We can choose one of them, $x_h$, at distance at least $q/(4v_h)$ from both endpoints and all wraps for indices $k\lt h$. Each forbidden point removes at most one candidate. Counting at most $v_k$ interior wraps for each earlier index and the two endpoints gives at most $2+\sum_{k\lt h}v_k\lt v_h-1$ by the choice of $\ell$.

Use the reserved subclass for $h$. Take

~~~math
                         m=\lfloor q/(16 D v_h)\rfloor
~~~

consecutive subclass sites immediately before $x_h$ and the next $m$ starting at or after $x_h$. The cut convention places equality in the right block. Both blocks fit inside the interval. On these sites there is no wrap at any earlier index and exactly this one at $h$.

Use the binary choices giving (6). Their image in $R_q^s$ is constant, since every native combined reading is fixed and wrapping does not affect that quotient. At each earlier slot the actual reading at $\beta$ is constant too, since the whole exponent sequence is an arithmetic progression. At $h$ the actual reading is

~~~math
          \beta^{e}\big(L_{d_h}+\beta^{m d_h-q}R_{d_h}\big)
            =\beta^{e-q}\big((\beta^q-1)L_{d_h}
                                   +L_{d_h}+\beta^{m d_h}R_{d_h}\big),
~~~

where $e$ is the first reduced exponent. The last two terms inside the parentheses have fixed sum, so all the distinct prefix values remain distinct. Later slots are unrestricted.

First choose one representative on the first subclass for each quotient output. Independently add one of the above pairs of blocks on every reserved subclass. All supports are disjoint. The resulting joint reading determines the first choice by reduction, then the remaining choices in increasing order of $h$, since later choices are constant in earlier coordinates. Each slot uses a subset of the first $q$ exponents exactly once, so equality at $y$ implies equality at $\beta$ by the same norm bound as in (3). Thus the log binary image on $J$ in the original prime satisfies

~~~math
         \ln|\text{joint image}|
              \ge s qH+s(1-\Delta(I))Q-o(Q)
              \ge sS_q-t^{-2}Q-o(Q).                                 \tag{7}
~~~

All errors here can depend on the fixed parameters, uniformly over the retained primes $q$ and all offsets. Fix every slot except $t-1$ at a largest fiber. They have at most $|A|^{s-1}$ possible tuples, so (7) gives $\ln|B|\ge S_q-t^{-2}Q-o(Q)$.

Finally choose successive thresholds for $j$ so that for each fixed $t$ the errors in (7) and in $Q_q=Q+o(Q)$ are at most $Q/t$, the discarded proportion is at most $1/t$ and $t\ln\ell\le j/t$. Taking $t$ to infinity sufficiently slowly proves (1).

## A remaining obstruction

A loss of a fixed positive multiple of $Q_q$ in the largest central fiber in (1) would suffice to contradict this construction, even if the loss is imposed only for a positive proportion of the auxiliary primes. The cyclic quotient alone leaves a loss on that scale at **every** coordinate. The argument here fills it using the private wraps. It does not rule out the simultaneous binary representations or establish uniform growth.
