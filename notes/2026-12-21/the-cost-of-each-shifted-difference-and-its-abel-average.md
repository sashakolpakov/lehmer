# The cost of each shifted difference and its Abel average

## A finite Abel and ordinary average

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. For a residue $y$ write $|y|_p$ for its distance to zero in integer units. Define one set and its intersections with dilates,

~~~math
 \begin{aligned}
 \mathcal C&=\left\{u:16\sum_{i=0}^{n-1}|ux^i|_p\le3np\right\},
       & C&=|\mathcal C|,\quad B=\ln(p/C),\quad b=B/n,
 \\ D(h)&=\#\{u\in\mathcal C:(1-x^h)u\in\mathcal C\},
       & F(h)&=\ln(C/D(h))\qquad (1\le h\le n).
 \end{aligned}
~~~

Each coefficient $F(h)$ is the negative log conditional probability of success in a second test given success in the first. Zero always qualifies. In particular all coefficients are finite and nonnegative. Put $t=\lceil n^{2/3}\rceil$, $\rho=1-1/t$, and take

~~~math
     \mathcal A=(1-\rho)\sum_{h=1}^n \rho^{h-1} F(h),\qquad
     \mathcal M=\frac1t\sum_{h=1}^t F(h).
~~~

The finite Abel transform here acts on **logarithms**. In particular $\exp(-\mathcal A)$ is a weighted product of conditional probabilities.

The open estimate is the existence of absolute $\eta,\delta>0$ such that at every sufficiently large prime and every eligible multiplier,

~~~math
            B\le\delta n \quad\Longrightarrow\quad
                                \mathcal A\ge\eta B .                 \tag{1}
~~~

The same question with $\mathcal M$ in place of $\mathcal A$ is equivalent. Each is equivalent to uniform exponential growth of the binary subset sums of the first $n$ powers.

To specify the range of the proved estimate take $Q=2^t$, $m=\lceil n/4\rceil$ and

~~~math
        V_j=\#\{u:Q^j|ux^i|_p\le p\ (0\le i\lt m)\},\qquad
        A=\ln(p/V_1).
~~~

There are absolute $c,\delta_0>0$ such that for sufficiently large $n$,

~~~math
 \boxed{\quad A\le\delta_0 n,\quad \ln(V_1/V_2)\le A/2
 \quad\Longrightarrow\quad
        cB^2/n\ \le\ \min(\mathcal A,\mathcal M)
        \le\max(\mathcal A,\mathcal M)\ \le\ A-B .\quad}              \tag{2}
~~~

The lower bound holds already at **every** $n^{3/5}\le h\le n$ for $F(h)$. The upper bound for the averages uses that their typical shift is much smaller than $B$. Long shifts have an extra cost even when a fixed gain fails.

## The scales

Use [the parameters and coupling for the joint test](a-joint-mean-distance-test-at-a-shifted-difference.md#parameters-and-independent-pieces). As there, work along any sequence with $n\to\infty$, $A/n\to0$ and $\ln(V_1/V_2)\le A/2$. The lifted nontorsion unit $\theta$ has degree $d$ and log Mahler measure $H$. Put $L=d\ln(2n)$, $G=\lceil20L/H\rceil$, $s=1/4$. With $`\phi(y)=1-4\|y\|`$ in turns, $P$ its pressure, $I$ its rate at $s$ and $z$ a maximizing tilt,

~~~math
 \begin{aligned}
    A &= snH+d\ln Q+O(L), & B &= nI+O(L),
    \\ I &= sz-P(z)\sim sH, & z&\sim H,\qquad P(z)=o(H),
    \\ B&\asymp A,\qquad H\to0, & d &\ll H n^{1/3}.
 \end{aligned}                                                        \tag{3}
~~~

We record a crude degree estimate to make the shift range explicit. Choose by Bertrand's postulate a prime $l$ between $4d^2$ and $8d^2$. The conjugates $\alpha_i$ of $\theta$ have distinct $l$-th powers, since otherwise a primitive $l$-th root of unity would have degree at most $d^2$. The two sets are disjoint, as the second consists of conjugates of a unit of strictly larger maximum modulus. The two monic polynomials on them agree modulo $l$ by Frobenius. Evaluating their difference at $\theta$ and taking norms, their nonzero resultant has magnitude at least $l^d$. Their individual discriminants have magnitude at least one, so the absolute Vandermonde determinant on the union is at least $l^d$. By the column norm bound it is at most $(2d)^d\exp((2d-1)(l+1)H)$. Thus $H\gg d^{-2}$, which together with (3) gives

~~~math
 H\gg n^{-2/9},\qquad
 L/H^2\ll n^{5/9}\ln(2n)=o(n^{3/5}),\qquad
 L=o(nH^3),\qquad t=o(nH).                                          \tag{4}
~~~

## A gain along the entire chain

For a Haar character $X$ of $\mathbb Z[\theta]$ in turns write $S_r(X)=\sum_{i<r}\phi(X(\theta^i))$. In the [inequality for averaging translates](a-joint-mean-distance-test-at-a-shifted-difference.md#the-loss-from-averaging-translates) take two translates, zero and $Y$. With $R_r(Y)=\sum_{i<r}\sin^2(\pi Y(\theta^i))$ this gives

~~~math
 \mathbb E_X \exp\left\{\frac z2(S_r(X)+S_r(X-Y))
                            + c_0 z^2 R_r(Y)\right\}\le e^{rP(z)} .  \tag{5}
~~~

Put $n=qh+r$ with $0\le r<h$ and $K=\lceil n/h\rceil$. Split the $n+h$ positions into $q+1$ full blocks of length $h$ and a final block of length $r$ if $r>0$. Use independent Haar starts $X_0,\ldots,X_K$. There are $K$ comparisons, indexed by $0\le j<K$, of lengths $l_j=\min(h,n-jh)$. Define

~~~math
       U=\sum_{j\lt K}S_{l_j}(X_j),\qquad
       W=\sum_{j\lt K}S_{l_j}(X_j-X_{j+1}),\qquad
       R=\sum_{j\lt K}R_{l_j}(X_{j+1}).
~~~

Success in both prime tests implies $U,W\ge sn-O(KG)$ in the coupling. Integrate (5) first in $X_0$, then $X_1$, and so on. At each step the positive term involving the next block cancels the loss from averaging translates. This gives the single estimate

~~~math
                 \mathbb E e^{z(U+W)/2+c_0 z^2 R}\le e^{nP(z)}.       \tag{6}
~~~

If $R\le n/100$, then $\sum_{j<K}S_{l_j}(X_{j+1})\ge4n/5$ by $`2\|y\|\le|\sin(\pi y)|`$ and Cauchy–Schwarz. The latter sum uses independent blocks, so this event costs at least $n(4z/5-P(z))$ in negative log probability. Otherwise apply Markov directly in (6). Since $zG=O(L)$, (3) gives

~~~math
             F(h)\ge c_1 nH^2-O(KL).                                 \tag{7}
~~~

In particular $F(h)\gg B^2/n$ uniformly for $n^{3/5}\le h\le n$, by (4). Conditioning on all differences at once would charge just one starting block for this gain. The order of integration in (6) charges every comparison.

## The extra cost of long shifts

Keep $q,r,K$ as in the previous section and set

~~~math
         T_h=\max\left\{\frac{sn}{q+1},\frac{sn-r}{q}\right\}.
~~~

For all shifts with $KG=o(n)$ one has

~~~math
 \begin{aligned}
   F(h)&\ge zT_h-hP(z)-O(KL),
   \\ F(h)&\le n(sH-I)+HT_h+O(KL+H\sqrt n).
 \end{aligned}                                                        \tag{8}
~~~

In particular for every fixed $\epsilon>0$, uniformly over $\epsilon n\le h\le n$,

~~~math
                F(h)=HT_h+o(nH).
~~~

In fact $F(h)\gg hH$ whenever $h\ge nH$, using $T_h\ge sh/2$ and $L=o(nH^3)$. Together with (7) this gives $F(h)\gg nH^2+hH$ for $h\ge n^{3/5}$.

For the lower bound in (8), the differences $X_j-X_{j+1}$ are independent Haar. The second test costs at least $nI-O(KL)$ by Markov at $z$. Given the differences, the blocks are translates of one Haar start. Apply Markov to the first test at $z/(q+1)$. Its conditional log moment is at most $hP(z)$ by Jensen over the $q+1$ blocks, padding with a zero sum when $r=0$. Alternatively discard the last $r$ terms at a loss of at most $r$ and use $z/q$ on the $q$ full blocks. These give the two terms defining $T_h$.

For the upper bound, split each full block into parts of lengths $r$ and $h-r$. This makes two chains, with $q+1$ comparisons on the first and $q$ on the second. Mark an initial segment of length $u$ in each first part and of length $v$ in each second part, including the terminal parts used only by the difference test. Use the same $u$ and $v$ throughout, filling the longer chain first, until

~~~math
               (q+1)u+qv\ \ge\ sn+C_1(KG+\sqrt n).
~~~

Here $0\le u\le r$, $0\le v\le h-r$ are integers. This is feasible eventually. The overshoot is at most $q+1$, and $u+v=T_h+O((KG+\sqrt n)/q+1)$ by solving first with real lengths and then rounding up. Use independent Haar starts on all pieces, requiring each marked piece of length $w$ to start in the box of half-widths $1/(100nd\max(1,|\sigma\theta|^{\max(w,d)}))$ in embedding coordinates. Extending short pieces to $d$ for this box ensures injectivity and adds at most $dH=O(L)$ per piece. As in the [joint lower probability bound](a-joint-mean-distance-test-at-a-shifted-difference.md#a-lower-bound-on-the-joint-probability), the cost is at most

~~~math
             ((q+2)u+(q+1)v)H+O(KL).
~~~

Each marked comparison contributes $1-O(1/n)$ to each sum. On the unmarked pieces the ordinary sum and the difference sum are centered, each of variance at most $n$, by independence along each chain for the difference characters and pairwise independence of distinct powers within each piece. Thus both are at least $-4\sqrt n$ with probability bounded below independently of the boxes. Take $C_1$ sufficiently large to cover the joining and rounding errors as well. Subtracting $B$ from this cost proves (8).

## Cutting two rectangles into the same pieces

We next prove a quantitative comparison, uniform for $1\le h,g\le n$,

~~~math
 \boxed{\displaystyle
     |F(h)-F(g)|\ll (h+g)H+\left(\frac nh+\frac ng\right)L .}         \tag{9}
~~~

This will allow averaging without losing the gain in (7). The two terms account for cutting between rows and cutting inside rows.

Write

~~~math
             E=h+g+(n/h+n/g)G.
~~~

All the costs $F(h)$ are at most $O(nH)$ by requiring the whole $2n$-word to lie near zero, using one embedding box as above and grid rounding. So we may assume $E\le c_2 n$ for a sufficiently small absolute $c_2$.

Write the first $n$ sites in rows of width $h$, retaining the $\lfloor n/h\rfloor$ full rows. Form a second rectangle using width $g$ instead. The two areas differ by at most $h+g$. They can be partitioned into matching rectangles in the same orientation, except for this area difference, so that the common rectangles have

~~~math
       \sum \text{widths}\le h+g,\qquad
       \sum \text{heights}\le n/h+n/g .                               \tag{10}
~~~

Indeed cut from both the corner rectangle of the smaller width and the smaller height. If one rectangle contains the other, stop and discard the excess, made of at most two rectangles. Otherwise the remainders are rectangles and the sum of their widths and the sum of their heights have decreased by the width and height just used, respectively. Repeat until termination, which follows from integrality.

For each row of each common rectangle use one independent Haar word of that row's width, the same in both layouts. Use fresh independent Haar pieces for discarded intervals and any final incomplete row. Read each layout in its own row order and couple separately to a uniform prime word. This gives a coupling of the two uniform starts. By (10) the total error in turns in each layout is $O((n/h+n/g)G)$. The ordinary sums agree up to $O(E)$. For the difference sums, all vertical pairs internal to the common rectangles coincide before rounding. Each rectangle loses at most its width in potential pairs from its last row. The discarded sites and the incomplete rows also account for only $O(h+g)$ missing pairs. Thus these sums too agree up to $O(E)$, including any terms using positions beyond $n$.

In particular the probability of passing at $h$ is at most the probability that in the width $g$ layout both sums over its $q'=\lfloor n/g\rfloor$ full rows are at least $sn-C_2 E$, for an absolute $C_2$. Here include the next row for the differences, so that the full sums use $q'+1$ rows. This only adds $O(g)$ to the comparison error.

## Restoring the threshold

Call a full-row sum deficient if it is less than $sn+C_3 E$. We take $C_3$ large enough to absorb two couplings on a bounded number of pieces per row and the loss of at most $g$ on the incomplete row. For a deficient sum the total deficit from one per term is at least $n/2$, since $q'g\ge n-g$ and $c_2$ is sufficiently small. Each deficit is nonnegative. By averaging over cyclic column intervals of width

~~~math
                    w=\lceil C_4 E/q'\rceil
~~~

there is such an interval on which the deficit is at least $wn/(2g)\ge C_4 E/2$. Choose $C_4$ sufficiently large compared to $C_2,C_3$, and only then take $c_2$ small enough that $w\le g$. Do this separately for each deficient sum and take the union of the chosen columns. This preserves the deficit bound for each. Fix the choice, allowing an empty interval for either test, retaining probability at least $D(h)/(p(g+1)^2)$ by pigeonholing.

Split all $q'+1$ rows at the endpoints of these fixed intervals. Couple the uniform prime word of length $(q'+1)g\le2n$ to independent Haar pieces. Replace the selected pieces across **all** rows by fresh independent Haar pieces, keeping the rest, and couple back to a uniform prime word. Before imposing any events this preserves the target marginal. Independently of the input event we can require the fresh pieces to be in the near-zero boxes used above, at negative log cost

~~~math
                    O(q'wH+q'L)=O(EH).
~~~

On these boxes the terms of both tests in selected columns are $1-O(1/n)$ before rejoining, since both endpoints of every selected difference were replaced. The other terms stay unchanged between the two couplings. The full sums therefore gain the corresponding original deficits up to $O(q'G+1)$ total error. The constants in this error are independent of the interval lengths. The two sums now pass at the original threshold even after including the incomplete row. Thus

~~~math
                D(g)/p \ \ge\ \frac{D(h)}{p(g+1)^2}e^{-O(EH)} .
~~~

Since $\ln(2n)\le L\ll EH$, reversing the roles gives (9).

## The Abelian and Tauberian comparison

The quantitative conclusion is

~~~math
 \boxed{\displaystyle
  |\mathcal A-F(t)|+|\mathcal M-F(t)|
    \ll tH+\frac{nL\ln(2n)}{t}+nH e^{-n/t}
    =o(B^2/n).}                                                       \tag{11}
~~~

Indeed apply (9) with $g=t$ and average. Both sets of weights are at most $1/t$ and their first moments are at most $t$. The reciprocal term sums with a factor at most $(1+\ln n)/t$. The omitted Abel weight is $\rho^n\le e^{-n/t}$ and $F(t)=O(nH)$. This proves the bound and (4) gives the final estimate.

Combining (7), (8) and (11), all three quantities $J=\mathcal A,\mathcal M,F(t)$ satisfy

~~~math
                c_5 nH^2\le J\le n(sH-I)+o(nH^2).
~~~

To see the upper bound explicitly use $T_t\le sn/\lfloor n/t\rfloor=O(t)$ in (8). The total error there and in (11) is also $o(d\ln Q)$, since $H=o(1)$, $L=d\ln(2n)$ and $t\asymp n^{2/3}$. Thus $J\le A-B$ by (3). This proves (2) and shows that the ratios between the three quantities tend to one. All constants in the leading lower bound are absolute, so the finite assertions follow by contradiction along sequences with $A/n\to0$.

The Abelian direction passes from an estimate on the coefficients to their geometric average. In the reverse direction positivity alone would allow the mass to be concentrated away from a given index. The comparison of rectangles supplies the needed control of variation. In particular (11) transfers the averaged bound back to a single coefficient with an error smaller than its proved lower bound.

## The remaining proportional gain

By the [prefix criterion](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-a-fixed-gain-suffices), failure of uniform growth would provide a sequence with $A/n\to0$, $B/A\to1$ and $\ln(V_1/V_2)=o(A)$, even with order greater than $p^{1/3}$. On this sequence all three $J$ are at most $A-B=o(B)$. This proves sufficiency of (1), equally with $\mathcal M$ or $F(t)$, even if one imposes both prefix conditions and the higher order restriction. Conversely uniform growth gives $B\gg n$ by the [cosine estimate for the mean distance set](a-joint-mean-distance-test-at-a-shifted-difference.md#why-the-critical-exponent-is-three-halves), so a small enough cutoff makes these implications true.

The argument transfers gains between the three formulations. The gap from $B^2/n$ to a fixed positive multiple of $B$ remains open.
