# One and three for the shifts of two common return sets

At the [last prefix with rate at least five fourths of the full rate](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#the-finite-assertion), the ordinary signed sums on two adjacent blocks have many common values. So do the first derivatives of words returning to zero separately on each block. We show that the second common set has three times the log size of the first and takes three times the shift to reach the maximal exponent two in the sumset bound.

## A test with two sets in one prime field

Assume failure of uniform exponential growth. Use the [selected pairs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at bit length $n=2^j$. At the selected multiplier $y$ let $B_v$ be the subset sums on the first $v$ powers, starting at exponent zero. Put

~~~math
 \rho=\frac{\ln|B_n|}{n},\qquad
 w=\max\{1\le v\le n:\ln|B_v|\ge (5/4)\rho v\},\qquad
 b=w/4,\qquad A_0=\tfrac15\ln|B_w|.
~~~

Form the sets

~~~math
 \begin{aligned}
 Y_1&=B_w-B_w,
 \\ Y_2&=\left\{\sum_{a=0}^{w-1} a c_a y^a:
     c_a\in\{-1,0,1\},\quad \sum_{a=0}^{w-1}c_a y^a=0\right\},
 \\ X_i&=Y_i\cap y^w\cdot Y_i \qquad(i=1,2).
 \end{aligned}
~~~

The dot denotes scalar multiplication. The use of $a$ instead of $w+a$ in the second block of $X_2$ makes no difference because the ordinary value on that block is zero.

**Theorem.** Fix any positive integer $k$ and any constant $M>0$. Uniformly over $0\le t_1\le\cdots\le t_k\le Mw$ integral, including repetitions, the four sets have the following law,

~~~math
 \boxed{\displaystyle
 \frac1{A_0}\ln\left|\sum_{j=1}^k y^{t_j}\cdot D\right|
     =c(D)+\sum_{j=2}^k \min\left(c(D),\frac{t_j-t_{j-1}}b\right)+o(1),
 \qquad
 \begin{array}{c|cccc}
     D&X_1&X_2&Y_1&Y_2\\ \hline
     c(D)&1&3&5&7
 \end{array}}                                                         \tag{1}
~~~

The sum is an ordinary sumset with independent choices. Each of the four sets satisfies $|D+D|=|D|^{1+o(1)}$. In contrast, at $a=\lfloor b\rfloor$,

~~~math
 \begin{aligned}
    |X_1+y^a\cdot X_1|&=|X_1|^{2+o(1)},
    \\ |X_2+y^a\cdot X_2|&=|X_2|^{4/3+o(1)},
    \\ |X_2+y^{3a}\cdot X_2|&=|X_2|^{2+o(1)}.
 \end{aligned}                                                        \tag{2}
~~~

At the same time these sets have a common rate of growth **before** saturation. This property also has an intersection formulation. Uniformly for $0\le t\le Mw$,

~~~math
 \boxed{\displaystyle
    \frac{\ln |D\cap y^t\cdot D|}{A_0}
           =\left(c(D)-\frac tb\right)_++o(1).}                       \tag{3}
~~~

## The two lattices for the four sets

Let $P,d,H$ be the [lifting polynomial, degree and log measure](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#locating-the-scale-before-counting). We have $w=o(n)$, $bH\sim A_0\to\infty$, $d=o(A_0)$, and $d\ln n+nH=o(n)$. Let $\Lambda_i=\mathbb Z[Z]/(P^i)$ and let $\theta$ denote multiplication by $Z$ on either lattice. Put $J_i=P^{i-1}\Lambda_i$ for $i=1,2$. These two lattices have rank $d$. The operator $\theta$ on each $J_i$ is unimodular, has irreducible characteristic polynomial $P$ and acts invertibly.

For fixed $C\ge1$ and $w\le v\le Cw$, let $Y_i(v)$ be the remainders in $J_i$ from signed words of width $v$. Take the same notation at width $w$ as in the statement, identifying the relevant elements with their reductions. In the second case the identification takes a class represented by $F$ to $yF'(y)$, since $F(y)=0$. Translation by $\theta^t$ acts by $y^t$ on both readings. All equalities of the individual elements and of bounded sums on the intervals used below lift. In fact, at width $O(w)$ and with bounded integral coefficients, the logs of the norms of nonzero values or first Hasse readings at the lifting unit are $O(d\ln n+wH)=o(n)$. Apply the [norm test](each-additional-derivative-costs-more-than-the-previous-one.md#identifying-all-the-collisions) to differences. The same argument identifies the two representations at a common return. Thus each $X_i$ is the reduction of $Y_i(w)\cap\theta^wY_i(w)$ with no new coincidences.

Write $L_i(v)$ for the log number of binary remainders in $\Lambda_i$ and $L_0(v)=0$. The [prefix count (9)–(11)](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#the-count-at-the-borderline-for-an-extra-factor) gives

~~~math
           K_i(v):=L_i(v)-L_{i-1}(v)=vH+(2i-1)A_0+o(A_0)              \tag{4}
~~~

uniformly for $w\le v\le Cw$, also up to $Cw+2d$ by enlarging $C$. Give $\Lambda_i$ the Lewis metric at width $v$ and $J_i$ the restricted metric, denoted by $`\|\cdot\|_v`$. Then

~~~math
                         -\ln\det_v J_i=K_i(v)+o(A_0).                \tag{5}
~~~

Indeed the log volume of the cube in the power basis is $L_i(v)+o(A_0)$ by the cell and minor bounds in the same prefix proof. Its volume in the Lewis metric and the volume of its projection to the quotient metric modulo the span of $J_i$ are both between $\exp(-O(d))$ and $\exp(O(d))$, by [volume disintegration](each-additional-derivative-costs-more-than-the-previous-one.md#counting-in-the-chain-of-ideals). Subtract the estimates for the two lattices. Also each signed representative with coefficients bounded by $k$ has norm at most $k\sqrt{2d}$ by least squares.

### Counting two representations at a distance

For any integer $h\ge0$ and fixed $k\ge1$ the number of $z\in J_i$ with

~~~math
           \|z\|_v\le k\sqrt{2d},\qquad
           \|\theta^{-h}z\|_v\le k\sqrt{2d}
~~~

has logarithm at most

~~~math
                        (K_i(v)-hH)_++o(A_0).                         \tag{6}
~~~

Here uniformity in $h$ is a lattice statement. To prove it use the squared norm $`\|z\|_v^2+\|\theta^{-h}z\|_v^2`$. Both the identity and $\theta$ are contractions to the corresponding norm at the next width, by the [metric comparison (6)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) and commutation. By the [ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls) the log count is at most the greatest negative log covolume over sublattices, plus $O_k(d)$. By the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks), within $d$ extra positions this maximum is bounded above by the value for either zero or all of $J_i$. Indeed any nonzero proper rational span must increase in rank by irreducibility and the maximizer is saturated.

In the doubled metric the covolume of $J_i$ is multiplied by the product of $\sqrt{1+s_j^2}$ over singular values $s_j$ of $\theta^{-h}$. This product is at least $\exp(hH)$ by taking the exterior power corresponding to the expanding eigenvalues and comparing spectral radius with operator norm. Now use (4)–(5) and $dH=o(A_0)$. This proves (6).

## Large subsets whose differences stay in the set

For each one of the four sets $D$ there is a subset $E\subseteq D$ with

~~~math
         E-E\subseteq D,\qquad \ln|E|=c(D)A_0+o(A_0).                  \tag{7}
~~~

First, (6) at $v=w$ gives the matching upper bound on $\ln|D|$ by taking $h=0$ for $Y_i$ or $h=w$ for $X_i$. For $Y_i$ choose a largest fiber of the binary remainders in $\Lambda_i$ over the binary remainders in $\Lambda_{i-1}$, using the constant observation for $i=1$. Subtract one fixed member. The translated set $E_i$ has differences in $Y_i$, and log size at least $K_i(w)$.

For $X_i$ use the map $(a,b')\mapsto a+\theta^w b'$ on $E_i^2$. Its image lies in $Y_i(2w)$ and has log size at most $K_i(2w)+o(A_0)$ by (6). A largest fiber has log size at least

~~~math
               2K_i(w)-K_i(2w)-o(A_0)=(2i-1)A_0-o(A_0).
~~~

Within that fiber the first coordinate determines the pair. All differences of the first coordinates belong to $X_i$. Subtract a fixed first coordinate from every first coordinate of the fiber. This gives (7).

## Counting a sum of translates

Let $D=Y_i$ or $X_i$, and set $h_0=0$ or $w$ respectively. Write $c=c(D)$, so $K_i(w)-h_0 H=cA_0+o(A_0)$. By translation suppose $t_1=0$.

For the upper bound, a sum of translates with starts in an interval of diameter $s$ has log count at most

~~~math
                          cA_0+sH+o(A_0).                             \tag{8}
~~~

Translate the earliest start to zero. Every output has a representation of width $w+s$ with digits bounded by $k$, and another of the same width starting at $h_0$. Use (6). Now split the ordered list at every gap with $(t_j-t_{j-1})H>cA_0$. Apply (8) to each part, and bound the size of their sum by the product of the sizes. The result is at most

~~~math
                cA_0+\sum_{j=2}^k\min(cA_0,(t_j-t_{j-1})H)+o(A_0)
~~~

in logarithms.

For the reverse bound add the translates in order. At step $j$ take a pair consisting of one distinct earlier sum and one member of $\theta^{t_j}D$. In any fiber of their addition, subtract a fixed pair. The first-coordinate differences are distinct and have representations of width $v=w+t_{j-1}$ starting at zero, with coefficient bound $2k$. Their negatives have representations starting at $t_j+h_0$ of width $w$, which can be padded to $v$. Thus (6) gives a log fiber bound

~~~math
  (K_i(v)-(t_j+h_0)H)_++o(A_0)
           =(cA_0-(t_j-t_{j-1})H)_++o(A_0).
~~~

The log input count gained at this step is $cA_0+o(A_0)$ by (7). Subtracting the fiber bound and summing proves (1) since $bH\sim A_0$. This proof uses only the outer representations, so overlapping intervals and repetitions need no separate argument.

For (3) apply (6) at width $w$ and distance $t+h_0$ for the upper bound. For the lower bound take $E$ from (7) and add $E$ to $\theta^tE$. Formula (1) gives an upper bound on the image. Subtraction within a largest fiber gives distinct first-coordinate differences in $D\cap\theta^t D$ of the required log size. This completes the proof.

## A shorter test with two adjacent ordinary blocks

A further simplification dispenses with the weights and uses the same shift in both operations. Put

~~~math
     v=\max\{1\le m\le n/2:\ln|B_{2m}|\ge 3m\rho\},\quad
     B=B_v,\quad \tau=y^v,\quad U=(B-B)\cap\tau\cdot(B-B).
~~~

Then $v\sim b$. Indeed for $m\sim(1\pm\epsilon)b$ with $0<\epsilon<1/2$ the [prefix count (9)](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#the-count-at-the-borderline-for-an-extra-factor) gives $\ln|B_{2m}|=(3\pm 2\epsilon+o(1))A_0$ while $3m\rho=(3\pm3\epsilon+o(1))A_0$. The [decreasing upper bound on the log count per bit](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#the-last-prefix-is-intrinsic-to-the-two-lists) excludes all later widths past the upper bracket.

At $v$ itself the multiplicity-one hypothesis of that same (9) holds at its endpoint $vH=A_0+o(A_0)$. Thus $\ln|B|=(2+o(1))A_0$ and $\ln|B+\tau\cdot B|=(3+o(1))A_0$. The proof of (4)–(6) for $i=1$ applies on the entire range $v$ through any fixed multiple of $v$ by that endpoint condition. In particular (6) bounds $|U|$ above by $\exp(A_0+o(A_0))$.

Take **any** largest fiber of $(a,c)\mapsto a+\tau c$ on $B^2$ and write $W$ for its first coordinates. Then $W-W\subseteq U$ and $\ln|W|\ge A_0+o(A_0)$ by the pair count. Moreover, for every fixed positive integer $k$,

~~~math
 \boxed{\displaystyle
 \ln|W|\sim\ln|U|\sim\tfrac12\ln|B|,\qquad
 \ln\left|\sum_{i=0}^{k-1}\tau^i\cdot W\right|
                          = k\ln|W|+o(\ln|W|).}                      \tag{9}
~~~

To see this, translate $W$ into $U$ by any one of its members. Repeat the lower bound in (1) with starting positions $0,v,\ldots,(k-1)v$, block length $v$, and $h_0=v$. Every fiber cost is $o(A_0)$ because $vH\sim A_0$. The product of sizes gives the reverse bound. Also $|W-W|\le |U|=|W|^{1+o(1)}$. For $U$ itself, $|U+U|=|U|^{1+o(1)}$ by (6) with coefficient bound two.

There is an additive covering consequence. For any $z\in W$ put $F=W-z$ and form $D=F+\tau^{-1}\cdot F$. Then $D\subseteq 2(B-B)$ and $\ln|D|=\ln|B|+o(A_0)$ by (9). The log size of $B+D$ is at most $2A_0+o(A_0)$ by the same cell upper bound at width $v$ with a fixed enlargement of the digit alphabet. Choose a maximal disjoint family of translates of $D$ by members of $B$. Its set of centers $R$ has size $\exp(o(A_0))$, and maximality gives

~~~math
                B\subseteq R+(W-W)+\tau^{-1}\cdot(W-W).
~~~

## Arbitrary masks up to the size of the field

In fact (9) persists up to the information limit of the prime field and allows arbitrary deletions. Let $D=W$ or $U$, put $a_D=\ln|D|$, and write

~~~math
       Z_I=\sum_{i\in I}\tau^i\cdot D,\qquad
       N_I=\max_z\#\{(d_i)\in D^I:\sum_{i\in I}\tau^i d_i=z\}.
~~~

For every fixed $\epsilon>0$, uniformly over **all nonempty masks** $`I\subseteq\{0,\ldots,\lfloor(1-\epsilon)\ln p/a_D\rfloor-1\}`$,

~~~math
 \boxed{\displaystyle
        \ln|Z_I|=(1+o(1))|I|a_D,\qquad
        \ln N_I=o(|I|a_D).}                                          \tag{10}
~~~

The same holds after any common translation of the mask. For consecutive positions, uniformly over all integers $k\ge1$,

~~~math
 \boxed{\displaystyle
            \ln|Z_{[0,k)}|=(1+o(1))\min(k a_D,\ln p).}                  \tag{11}
~~~

This asserts proximity to the maximal **log count**. It allows collisions and does not imply that any particular set of sums fills the field.

### Long consecutive strings

We have $a_D\sim vH\sim A_0$ and $\ln p/a_D\to\infty$. For each fixed positive integer $q$, $\ln|qD-qD|=a_D+o(a_D)$, where $qD$ is a sum of $q$ copies. Indeed $W$ translates into $U$, the set $U$ is symmetric, and each bounded sum of copies of $U$ still has both representations at distance $v$ with bounded coefficients. Apply (6) at width $v$.

Take $K=\lfloor (1-\epsilon/2)\ln p/a_D\rfloor$, with $0<\epsilon<1$. The ordinary binary log count on $Kv$ sites is at least $KvH$ for sufficiently large indices. To check this, $Kv=O(n/H)$ and $KvH\le(1-\epsilon/3)\ln p$ eventually. Since $d\ln(Kv)=o(n)$, every difference lifts by the norm bound. The native log count per site tends to zero by concatenating $K$ blocks of length $v$. The [full gcd bound (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) therefore applies. Its gcd vanishes at the unit and has log measure at least $H$.

Use the cover of $B$ above with $D-D$ in place of $W-W$, valid for $U$ as well since $W$ translates into $U$. Adding the $K$ blocks starting at $0,v,\ldots,(K-1)v$ gives

~~~math
        KvH\le K\ln|R|+
              \ln\left|\sum_{i=0}^{K}\tau^i\cdot D'\right|,
                      \qquad D'=2D-2D.
~~~

Here one may multiply the sum by $\tau$ to move the earliest exponent from $-1$ to zero. To replace $D'$ by $D$, for any additive map $\pi$ and finite nonempty sets $E,F$ in its domain use

~~~math
                   |\pi E|\,|F|\le |E+F|\,|\pi F| .
~~~

Indeed take one representative per image in $E$ and add every element of $F$. From the sum and the image of the second term one recovers the representative, then the second term. Apply this with $E=(D')^{K+1}$ and $F=D^{K+1}$. The replacement costs $o(Ka_D)$ because $\ln|D'+D|=a_D+o(a_D)$. We have proved

~~~math
            \ln |Z_{[0,K+1)}|=(K+1)a_D-o(Ka_D).                       \tag{12}
~~~

### From one long string to every earlier mask

For any mask $I$, choose one representative in $D^I$ of each output. Add to these the differences from one member of a largest fiber. All the resulting points are distinct, since the output identifies the representative. Hence

~~~math
                  |Z_I|\,N_I\le |2D-D|^{|I|} .
~~~

For $I=[0,K+1)$ this gives $\ln N_I=o(Ka_D)$ by (12). Let the $d_i$ be independent uniform elements of $D$, and write $h_k$ for the Shannon entropy of $\sum_{i<k}\tau^i d_i$ with indices starting at zero. Then $h_{K+1}\ge(K+1)a_D-o(Ka_D)$ by the maximum fiber bound.

The increments $h_{l+1}-h_l$ are nonincreasing and at most $a_D$. Indeed each increment is the mutual information of $d_0$ with the sum through position $l$, by independence and invertibility of $\tau$. The next sum adds independent noise. Therefore

~~~math
              h_{l+1}-h_l\ge a_D-o_\epsilon(a_D)
                     \qquad(0\le l\le (1-\epsilon)\ln p/a_D).
~~~

Otherwise a deficit would persist for at least a fixed fraction of the $K+1$ increments. Now add the positions of $I$ from right to left. The entropy gain from each position is its mutual information with the sum so far including that position. Filling in every omitted later position through the end of the interval can only decrease this information, again by adding independent noise. The resulting quantity is one of the increments just bounded. Thus the entropy, and therefore the log support, is at least $|I|(a_D-o_\epsilon(a_D))$. The fiber inequality proves the other part of (10).

Finally for consecutive sets the log count cannot decrease with length. Use (10) up to $\lfloor(1-\epsilon)\ln p/a_D\rfloor$ and keep the lower bound at that length thereafter. Since $\epsilon$ is arbitrary and the upper bound in (11) is immediate, this proves (11).

## One remaining inequality involving ordinary sums only

Here is a test in which the mask may be chosen after inspecting the finite sets. Use the [finite near-minimum conditions](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#what-remains-to-exclude) with $v$ as above satisfying $n/j^2\le v\le n/\sqrt j$ in place of the condition on $w$. Use $D=W$ and require $|B|^{1/3}\le |W|\le |B|^{2/3}$ and $|W-W|\le |W|^{1+\epsilon}$. These restrictions hold eventually on the selected sequence by (8) of the prefix theorem and (9) above. It would suffice to prove that for some fixed $\eta,\delta>0$ and $0<\epsilon<1$, at every sufficiently large such input one can choose a largest fiber and a nonempty mask from (10) giving

~~~math
                            |Z_I|\le |W|^{(1-\delta)|I|}.
~~~

Even a single fiber of size at least $|W|^{\delta |I|}$ for this mask would suffice instead, by the other conclusion of (10).

Even $X_1$ alone gives a test. Use the [finite near-minimum conditions](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#what-remains-to-exclude) and $a=\lfloor w/4\rfloor$. It suffices to prove that for some fixed $\eta,\delta>0$ and every sufficiently large eligible input with $\ln|X_1|\ge(\ln|B_w|)/6$,

~~~math
                |X_1+y^a\cdot X_1|\le |X_1|^{2-\delta}.               \tag{13}
~~~

Indeed (1) forces $\ln|X_1|\sim(\ln|B_w|)/5$ while (2) contradicts (13). One may impose $|X_1+X_1|\le |X_1|^{1+\epsilon}$ for any fixed positive $\epsilon$ in that test. The special construction of $X_1$ matters. Small doubling alone does not supply the desired bound, and (13) remains open.
