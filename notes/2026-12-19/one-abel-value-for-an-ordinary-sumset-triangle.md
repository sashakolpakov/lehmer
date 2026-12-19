# One Abel value for an ordinary sumset triangle

There is a test using just two ordinary blocks, with the same multiplier for the shift and the original powers. A single geometric average controls two entire lists of counts. The estimate is uniform on the scale of the **loss** between two consecutive blocks, which can be much smaller than the log size of one block.

## The finite theorem

Let $B$ be a finite subset of an abelian group, $|B|>1$, with $-B$ a translate of $B$. Let $U$ be an automorphism. Use natural logs and write

~~~math
       P_i=|B+U^i B|,\qquad S=\ln|B|,\qquad
       F(i)=\ln(P_i/|B|).
~~~

For a positive integer $n$ let

~~~math
 Q=S-F(n)=\ln(|B|^2/P_n),\qquad
 G(i)=F(n+i)-F(n)=\ln(P_{n+i}/P_n).
~~~

Assume $0<Q\le S/2$. Put $`N=\min\{i\ge1:F(i)\ge Q\}`$. This is at most $n$ because $F(n)=S-Q$. Suppose $N\ge8$. With $z=1-1/N$ compute the one truncated Abel average

~~~math
 \boxed{\displaystyle
        J=\frac1N\sum_{i=1}^N z^{i-1}
            \left(2F(i)-G(i)-\frac iN F(N)\right).}                   \tag{1}
~~~

**Theorem.** Write

~~~math
     D=\max_{1\le i\le N}\max\left\{
        \left|F(i)-\frac iN Q\right|,
        \left|G(i)-\frac iN Q\right|\right\}.
~~~

With an absolute constant $C$,

~~~math
                    \boxed{0\le J\le 4D,\qquad D^2\le C QJ.}          \tag{2}
~~~

Thus $J/Q\to0$ is equivalent to simultaneous linearity to error $o(Q)$, including at the first and last shifts. The individual summands in (1) need not be assumed positive. In particular the endpoint obeys

~~~math
          \ln(P_N/|B|)-Q\le C\sqrt{QJ},\qquad
          \ln(|B|^2/P_{n+N})\le C\sqrt{QJ}.                           \tag{3}
~~~

These two quantities are nonnegative by definition. The first measures an overshoot. The second measures the remaining loss when the gap has reached the first crossing.

## The Tauberian step

By the [sumset triangle inequality](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#the-triangle-inequality-and-a-decreasing-sequence), $F$ is even and subadditive. In detail, $|X-Z||Y|\le|X-Y||Y-Z|$ follows by choosing one pair representing each difference in $X-Z$ and mapping the difference and $y\in Y$ to $(x-y,y-z')$ for that pair $(x,z')$. Apply this to $B,U^a B,U^{a+b}B$, using symmetry up to translation. Consequently

~~~math
    G(i)\le F(i),\quad G(i)\le Q,\quad
    |F(i)-F(l)|,\ |G(i)-G(l)|\le F(|i-l|).
~~~

Also $Q\le F(N)\le F(N-1)+F(1)<2Q$ and $F(i)<Q$ for $1\le i<N$. Decompose (1) as $J=J_0+J_1$, where

~~~math
 \begin{aligned}
     J_0&=\frac1N\sum_{i=1}^N z^{i-1}\left(F(i)-\frac iN F(N)\right),

     \\ J_1&=\frac1N\sum_{i=1}^N z^{i-1} E_i,\qquad E_i=F(i)-G(i).
 \end{aligned}
~~~

Here $E_i\ge0$. The [one-list Abel estimate (1)](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#one-finite-inequality) gives

~~~math
       J_0\ge0,\qquad
       \max_{1\le i\le N}|F(i)-(i/N)F(N)|\ll\sqrt{QJ_0}.              \tag{4}
~~~

In that proof the only use of $S$ is as an upper bound on $F(i)$ for $1\le i\le N$. Indeed the initial partial sum argument uses subadditivity alone, and in [the two ends](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#controlling-the-two-ends) the bounds used are on the chord slope, the size of the deviations and the costs at indices at most $N$. Thus $2Q$ may replace $S$ throughout. Including the last zero term changes nothing.

It remains to bound **each** triangle deficit from its average. We have $\sum_i E_i\ll NJ_1$ because $z^{N-1}$ is bounded below. If $J\le Q/N^2$ this already gives $\max E_i\ll\sqrt{QJ}$. If $J\ge Q/16$ the bound follows from $|G(i)|\le F(i)\le2Q$. Otherwise put $b=\lfloor N\sqrt{J/Q}\rfloor$. Around any $i$ choose $b$ consecutive indices in $[1,N]$ including $i$. For any other such index $l$, (4) gives

~~~math
           |E_i-E_l|\le2F(|i-l|)\ll Q b/N+\sqrt{QJ}.
~~~

Average over this interval to obtain

~~~math
                E_i\ll NJ/b+Q b/N+\sqrt{QJ}\ll\sqrt{QJ}.
~~~

At $i=N$, $E_N=(F(N)-Q)+(Q-G(N))$ is the sum of the two nonnegative errors in (3). This pins down the slope in (4) and proves the second inequality of (2) for both lists. The upper bound $J\le4D$ follows by subtracting the common line $(i/N)Q$ in (1).


## Why this applies to the ordinary subset sums

Take an $n$-bit prime $p$, a multiplier $y$ of order at least $n$, $U(x)=yx$ on the additive group of the field, and

~~~math
               B=\left\{\sum_{l=0}^{n-1} b_l y^l:b_l\in\{0,1\}\right\}.
~~~

Bit complementation gives the required symmetry. Each $P_i$ uses only ordinary sums of two independently chosen blocks, and $P_n$ is the support at width $2n$.

**Necessary condition under failure of uniform growth.** At the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) with $n=2^j$, write $\rho=S/n$ and $T=\ln(1/\rho)$. Then

~~~math
             N=\frac{Q}{\rho}(1+O(1/T)),\qquad
             D\ll Q/T,\qquad 0\le J\ll Q/T .                          \tag{5}
~~~

To check this, let $H$ be the log measure of the lifting unit. We have [the estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction), including $S-nH=Q+O(Q/T)$, $S/(j(\ln j)^2)\ll Q\ll S/j$ and $H/\rho=1+O(1/j)$. The [two-letter case of (3)](decoding-with-one-unlabeled-letter-and-unequal-gaps.md#the-observation-and-the-labels) gives, uniformly for $1\le l\le2n$,

~~~math
                   F(l)=\min(lH,S)+O(Q/T).                           \tag{6}
~~~

The terminal condition holds because $2nH+S=o(n)$ and $\ln p\asymp n$. In particular $N$ exists and tends to infinity. To locate the first crossing, every index below $(1-C/T)Q/H$ fails and the ceiling of $(1+C/T)Q/H$ succeeds for a sufficiently large absolute $C$. Both are $o(n)$ and the rounding costs $O(H)=o(Q/T)$. Thus $NH=Q+O(Q/T)$. For $i\le N$ we obtain

~~~math
 \begin{aligned}
 F(i)&=iH+O(Q/T),
 \\ G(i)&=\min(iH,S-nH)+O(Q/T)
                    =iH+O(Q/T).
 \end{aligned}
~~~

This proves (5) by the easy direction of (2). Conversely (2) shows that an $o(Q)$ upper bound for this one average alone recovers both linear profiles up to $o(Q)$ without using a lift or knowing $H$.

## A single rational inequality still to prove

For $n=2^j$ let $`S_*`$ be the least $S$ over eligible pairs at this bit length. Restrict to

~~~math
          S\le\eta n,\qquad 0\le S-S_*\le Q/10,\qquad
          \frac{S}{j(\ln j)^3}\le Q\le\frac{S\ln j}{j},\qquad N\ge8 .
~~~

For large $j$ this gives $0<Q\le S/2$. To prove uniform growth it suffices to find $\eta>0$ and an integer $m\ge1$ such that at every sufficiently large $j$ and every such pair,

~~~math
                                m J\ge Q .                            \tag{7}
~~~

Indeed the selection would meet all these restrictions along a sequence with $J/Q\to0$ if uniform growth failed. One way to establish (7) would be to prove a fixed positive lower bound on $D/Q$ on the indicated pairs. It is enough to find **one** exceptional shift in either list for each pair. Even a lower bound on one of the two errors in (3) by a positive fraction of $Q$ would suffice.

For a version of (7) using just positive rational numbers, put $a_i=(N-1)^{i-1}N^{N-i}$. The first crossing uses $P_i P_n\ge |B|^3$. Exponentiating $m N^{N+1}J\ge N^{N+1}Q$ gives precisely

~~~math
 \boxed{\displaystyle
  \prod_{i=1}^{N}
   \left[
    \left(\frac{P_i}{|B|}\right)^{2N}
    \left(\frac{P_n}{P_{n+i}}\right)^N
    \left(\frac{|B|}{P_N}\right)^i
   \right]^{m a_i}
    \ \ge
   \ \left(\frac{|B|^2}{P_n}\right)^{N^{N+1}} .}                         \tag{8}
~~~

This removes the need for numerical precision in the target comparison. The number of bit lengths is still unbounded. The universal estimate (2) proves nonnegativity of $J$ and the converse at zero. The strict uniform margin (7) remains open.

One may even let $m$ grow with the finite input, as long as $m=o(T)$ when $\rho\to0$, by (5). For example use $m=\max(1,\lfloor\sqrt l\rfloor)$ where $l$ is the largest nonnegative integer with $|B|^{2^l}\le 2^n$. Then $l=T/\ln2+O(1)$. The same rational comparison (8) suffices with this choice.

## A power saving from overlaps alone

There is a stronger necessary estimate if the two blocks are required to overlap or touch. Keep the same crossing $N$ and assume $N<n$. Instead of $G(i)$ in (1) take

~~~math
        G_{\rm in}(i)=\min\left(Q,
         \ \min_{1\le a\le n-N}\ln(P_{a+i}/P_a)\right)
                    \qquad(1\le i\le N).
~~~

Call the resulting scalar $J_{\rm in}$. The whole proof of (2) applies with this substitution. Each function in the minimum changes by at most $F(|i-l|)$ from $i$ to $l$, so its minimum does too. Each increment $F(a+i)-F(a)$ lies between $-F(i)$ and $F(i)$. The cap by $Q$ gives the endpoint inequality. In particular

~~~math
 \boxed{\displaystyle
      \max_{\substack{1\le a\le n-N\\1\le i\le N}}
       \left|\ln(P_{a+i}/P_a)-\frac iN Q\right|
                           \ll\sqrt{QJ_{\rm in}} .}                   \tag{9}
~~~

Indeed every increment lies between $G_{\rm in}(i)$ and $F(i)$. The Tauberian assertion holds for all eligible finite sets, without a lift.

For ordinary subset sums at the selected near-minima there is a sharper bound than (5),

~~~math
                  0\le J_{\rm in}\ll Q\rho^{1/15}.                    \tag{10}
~~~

In fact the maximum on the left in (9) is also $O(Q\rho^{1/15})$ there. To prove this, put $\Delta=Q\rho^{1/15}$, write $d$ for the degree of the lifting unit, let $L_m=\ln|B_m|$ denote the ordinary log support at width $m$, and use the log cube volume $V(m)$ in the power basis of the lifting unit. For $0\le l\le n$ the two blocks together contain every binary reading of width $n+l$. Their sums have digits at most two. Thus

~~~math
       L_{n+l}\le\ln P_l\le V(n+l)+d\ln 3,\qquad
       L_{n+l}=V(n+l)+O(\Delta).                                     \tag{11}
~~~

For the upper bound add unit cells in the power basis to the lifted sums. For the equality use the [volume comparison (4)](each-additional-derivative-costs-more-than-the-previous-one.md#an-error-smaller-than-one-second-difference). All constants are uniform in $l$.

For $n\le m\le m+i\le 2n$ the [volume formula in the cluster estimate](decoding-with-one-unlabeled-letter-and-unequal-gaps.md#matching-the-total-cost-by-counting-clusters) gives

~~~math
        V(m+i)-V(m)=iH+O(\Delta+iQ/n).
~~~

Indeed, the angular excess $E$ is nondecreasing and concave with $E(0)=0$. Its increment between $m-d$ and $m+i-d$ is at most $iE(m-d)/(m-d)\ll iQ/n$. The radial term changes by at most $(d/2)\ln(1+i/m)$, and both projection errors are $O(\Delta)$. By (5), $N/n\ll Q/S\ll1/j\ll\rho^{1/15}$, using $\rho\gg(\ln j/j)^3$. Thus the error is $O(\Delta)$ for $i\le N$.

Consequently $F(i)=iH+O(\Delta)$ for $1\le i\le N$. The first crossing at $N$ and the failure to cross at $N-1$ give $NH=Q+O(\Delta)$ since $H=o(\Delta)$. The same volume difference at $m=n+a$ gives $F(a+i)-F(a)=iQ/N+O(\Delta)$ for every entry of (9). The cap by $Q$ preserves the estimate, proving (10).

There is an even simpler necessary condition using **only ordinary prefix sizes**. By (11), uniformly for $n\le m\le m+i\le 2n$ with $1\le i\le N$,

~~~math
              \left|L_{m+i}-L_m-\frac iN Q\right|\ll Q\rho^{1/15}.    \tag{12}
~~~

One can eliminate $N$ as well. Put $b=\lfloor nQ/S\rfloor$. Then $b/n\ll 1/j$ and $|H-\rho|\ll\rho/j$ by (5) and its input estimates. Repeating the volume difference for $i\le b$ gives

~~~math
     \boxed{\displaystyle
       \max_{\substack{n\le m\le m+i\le 2n\\1\le i\le b}}
                  |L_{m+i}-L_m-i S/n|\ll Q\rho^{1/15}.}              \tag{13}
~~~

Thus even a lower bound of $Q\rho^{1/16}$ on this maximum on the finite inputs used in (7) would prove uniform growth, since $\rho^{1/15}=o(\rho^{1/16})$. For this last test one may omit the condition $N\ge8$. All the inputs to (13) are counts on consecutive initial segments. In particular $L_{n+b}=S+Q+O(Q\rho^{1/15})$ since $\rho=o(\Delta)$. Proving the required separation in (13) remains open.
