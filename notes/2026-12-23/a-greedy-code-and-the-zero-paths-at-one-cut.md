# A greedy code and the zero paths at one cut

## The packing and the two state counts

Take $x\ne0$ in a prime cycle, set $`A_v=\sum_{i=0}^{v-1}\{0,x^i\}`$ and $`S_v=\ln|A_v|`$. Fix $n\ge1$ and put $`A=A_n`$ and $`S=S_n`$. We insert a word of $h\ge0$ bits between two blocks of $n$ unknown bits. At the start of the inserted word the set of possible contributions of the two outside blocks is

~~~math
                   B_h=x^{-n}A+x^hA .
~~~

Run through the binary words of length $h$ in **any order**. Keep a word of value $w$ if $`w+B_h`$ is disjoint from all translates already kept. Let $`K_h`$ be the final number kept. The outside blocks cannot obscure which retained word was used. No maximization over codes is needed.

Use the difference sets $`C_v=A_v-A_v`$ and include zero in the following sets,

~~~math
     D(a,b)=x^{-a}C_a\cap C_b,\qquad
     J_h=x^{-n-h}C_n\cap C_n,\qquad D_h=D(n+h,n).
~~~

In particular $`J_h\subseteq D_h`$ and $`J_0=D_0`$. The set $`J_h`$ counts paths on which the inserted digits are all zero. At cut $i$, $0\le i\le h$, use vertex set $D(n+i,n+h-i)$ and edge label $`y_i-xy_{i+1}`$. For two inserted words there is a path labeled by their digit differences exactly when their translates meet. Indeed an equality of the two totals starts the recurrence with the negative of the normalized left-block difference and ends with the right-block difference. Looking backward and forward at each cut gives the two required representations. Conversely the initial and final representations give outside blocks producing the equality. With zero labels the last vertex $z$ determines $`y_i=x^{h-i}z`$ and the endpoint conditions are exactly $`z\in J_h`$. This uses a different state set at each cut, in contrast with the [fixed graph for the whole path](binary-codes-separated-by-paths-in-the-two-block-overlap.md#an-inequality-for-every-distribution-of-words).

Put $`L=\ln(|5A|/|A|)`$, with $5A$ denoting fivefold addition. We have the following finite bounds.

~~~math
 \boxed{\begin{aligned}
  S_{2n+h}-2S-4L &\le \ln(K_h/|J_h|)\le S_{2n+h}-2S
                                            &&(h\ge0),
  \\ \ln\frac{K_h|D_h|}{|J_h|}
       &=S_{n+h}-S+O(L)                     &&(0\le h\le n).
 \end{aligned}}                                                        \tag{1}
~~~

In the second line the correction to $`\ln K_h`$ is nonnegative. It counts the loss of possible final vertices on insisting that the entire path to the vertex have zero labels.

## Proof by disjoint translates

Write $P=x^{-n}A$, $Q=x^h A$, and $B=P+Q$. By maximality of the packing, $`A_h+B`$ is covered by the selected translates of $2B-B$. Also

~~~math
                  |2B-B|=|3B|\le e^{2L}|B|.
~~~

For the equality use central symmetry. To prove the inequality, observe that for any summand $U$ of $V=U+W$, and integer $j\ge1$,

~~~math
          \frac{|V+jU|}{|V|}\le\frac{|(j+2)U-U|}{|U|}.
~~~

Indeed take a maximal disjoint family of translates of $U$ by points of $W$. There are at most $`|V|/|U|`$ of them and every other translate meets one of them. Apply this first with $U=P$ and then $U=Q$, adding two copies each time. The resulting estimate uses $`|5A|`$ by central symmetry. Consequently

~~~math
   S_{2n+h}-2L\le \ln K_h+\ln|B|\le S_{2n+h}.
~~~

For the zero paths, $`x^h J_h=(P-P)\cap(Q-Q)`$. A largest fiber of addition on $P\times Q$, after one pair is subtracted, shows $`|J_h|\ge |A|^2/|B|`$. Conversely, fix a representation $`p_b+q_b`$ of each $b\in B$. The map sending $(b,z)$ to $`(p_b+x^h z,q_b-x^h z)`$ on $`B\times J_h`$ is injective, by adding the two coordinates first. Its image has size at most $`|3A|^2`$. This proves

~~~math
        2S\le \ln|J_h|+\ln |B|\le 2S+2L
~~~

and yields the first line of (1). The same fiber proof with lengths $n+h,n$ and no gap gives

~~~math
  0\le\ln|D_h|-(S_{n+h}+S-S_{2n+h})
       \le L+\ln(|3A_{n+h}|/|A_{n+h}|).
~~~

For $0\le h\le n$, $`A_{n+h}`$ is contained in $A+x^h A$ and has each of these two blocks as a summand. The preceding covering argument adding two copies of each gives $`|3A_{n+h}|\le e^{2L}|A_{n+h}|`$. This completes (1).

## The Abel sum from one graph at each length

At length $n$ take a prime of $n^3$ bits and a multiplier of order at least $n^3$, minimizing $`|A_n|`$. Write $s=r(n)=S/n$, $`Z=2S-S_{2n}`$ and $`b=\ln |D_0|`$. By the [ordinary minimum and overlap bounds (5)–(7)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition), for some absolute $\rho>0$, at sufficiently large $n$ with sufficiently small $s$,

~~~math
       0\lt Z\le 2n(s-r(2n)),\qquad L\ll s^\rho Z,\qquad
                       Z\le b\le Z+2L.                                \tag{2}
~~~

For $N=2^i$, $`s_i=r(N)`$ take the smallest power of two $`m_i\ge s_i^{-\beta}`$ capped at $N$, with $\beta>0$ sufficiently small. Put $`h=N/m_i`$ and take any winner separately at each $n=N+jh$, $`0\le j<m_i`$. Form the nonnegative numbers

~~~math
       W_i=\sum_{j=0}^{m_i-1}
         \frac{\left(hs-\ln(K_h |D_h|/|J_h|)\right)_+}{(n+h)s}.
~~~

Then uniformly over winners and greedy choices, for some $\gamma>0$ and all sufficiently large $I$ with sufficiently small $`s_I`$,

~~~math
  \boxed{\begin{aligned}
    \sum_{i\ge I}|W_i-\ln(s_i/s_{i+1})|&\ll s_I^\gamma,
    \\ \sum_{i\ge I} W_i z^{i-I}
      &=(1-z)\sum_{i\ge I}z^{i-I}\ln(s_I/s_{i+1})+O(s_I^\gamma)
                         \qquad (|z|<1).
  \end{aligned}}                                                       \tag{3}
~~~

Indeed by (1) each term differs from $`(1-S_{n+h}/((n+h)s))_+`$ by $O(s^\rho Z/S)$. The [left endpoint estimate and its error summation](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#recovering-the-log-drop-with-coefficient-one) give the first assertion. Specifically the error from (1) at stage $i$ is at most a constant times $`s_i^{\rho-\beta}\sup_{N\le n\le2N}(r(n)-r(2n))/r(n)`$ by (2) and $`s\asymp s_i`$. The [majorant bound (7)](summing-the-loss-on-shortening-a-minimizing-word.md#a-concave-upper-bound-for-the-minimum) sums this with a positive power to spare upon decreasing $\beta$ and the exponent there. The second line follows by telescoping. Its error extends continuously to the closed disk.

The Abelian direction in (3) turns a positive limiting rate into a bounded sum. The Tauberian direction needs only a bounded subsequence of the sum at positive real $z$ tending to one, since $`W_i\ge0`$. Indeed under failure of [uniform exponential growth](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) one has $`s_i\to0`$, so the first line forces divergence. The [two-dilation converse](the-constant-term-in-the-abel-sum-of-ordinary-losses.md#one-window-and-the-individual-rates) also applies when the sum is unbounded. Neither statement supplies boundedness.

## Where the code overtakes the zero paths

There are absolute $c,\eta>0$ with the following property. Write $\ell=\ln(1/s)$. At any of the winners above with $s$ sufficiently small and $n$ sufficiently large, for **every** $0\le h\le n$ and every greedy order,

~~~math
        \ln(K_h/|J_h|)\le hs-(1+h/n)b+O(s^\eta b).                    \tag{4}
~~~

Assume just that the next three doublings together lose less than a fixed fraction of the rate,

~~~math
                           r(8n)>(1-c)s .
~~~

Then the reverse inequality holds to the following precision,

~~~math
 \boxed{\displaystyle
    \ln(K_h/|J_h|)=hs-(1+h/n)b
               + O\left(\left(\frac{h}{n\ell}+s^\eta\right)b\right).} \tag{5}
~~~

Thus the first $h$ with $`K_h>|J_h|`$ satisfies

~~~math
     \boxed{\displaystyle
           h=\frac{nb}{S-b}
                  \left(1+O\left(\frac b{S\ell}+s^\eta\right)\right).} \tag{6}
~~~

In fact the comparison holds above that window and fails below it throughout $0\le h\le n$. There is no assumption of monotonicity of the greedy sizes. Along any sequence satisfying the three-doubling condition with $s\to0$ and $b=o(S)$ this gives the profile

~~~math
        \frac1b\ln(K_{\lfloor t b/s\rfloor}/|J_{\lfloor t b/s\rfloor}|)
                             \longrightarrow t-1
~~~

uniformly on every fixed bounded interval of $t\ge0$.

### A slope away from the exceptional lengths

For the upper bound we only need a chord estimate. On $[n,4n]$ one has $`\ln(|2A_v|/|A_v|)\le 4L`$, by adding at most four length-$`n`$ blocks covering the positions as in the proof of (1). Consequently on every integer subinterval the chord joining the endpoints lies at most $O(L)$ above $`S_v`$. Indeed $`S_{v-t}+S_{v+t}\le2S_v+8L`$ by the [overlapping block injection](the-volume-of-the-projected-cube-from-the-radial-lengths.md#a-necessary-loss-of-a-nontorsion-factor). A maximum of the chord minus the count at an interior integer is at most half the maximum plus $4L$ by using the nearer endpoint in the midpoint inequality. Use the chord from $n$ to $2n+h$ at $2n$ to obtain

~~~math
      S_{2n+h}\le S_{2n}+(h/n)(S_{2n}-S)+O(L).
~~~

Now (1) and (2) give (4).

For the reverse, we show that a single polynomial supplies the slope through $4n$. Here are the details extending the [two-doubling argument (11)–(12)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#disappearance-forces-a-fixed-drop-in-two-doublings). Work at the winning algebraic unit. Binary counts through $4n$ agree with the prime counts by the [norm test](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). At $8n$ only an upper bound for the minimum from an algebraic trial is needed.

Use the [weighted divisors, volume and estimates (4)–(6)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum). Put $`F=F_n`$, $`B=F_{4n}\mid F`$, $D=\deg F$, $`Y=S-nH_F`$, $`W=S-nH_B`$, using $H$ with a polynomial subscript for log Mahler measure. Thus $Y\ll Z$, $`0<Y\le W\le S`$, $D\le k\ll s^\rho Y$ where $k$ is the ordinary codimension at $n$. The ordinary codimension at $4n$ is at most $k$ by nesting. Since $`S_{4n}\le4S`$, the ordinary native excess at $4n$ is at most

~~~math
      Y_4=S_{4n}-4nH_B=4W-(4S-S_{4n})\le4W .
~~~

The weighted volume estimate at $4n$ therefore gives $`S_{4n}=\ln Z_B(4n)+O(s^\eta W)`$, decreasing $\eta$ when needed. Here $`Z_B(v)`$ denotes the volume of the remainder zonotope at length $v$, and $`E_B`$ is the log shift covolume less its linear term. Since the orthogonal projection volume is at least one, $`E_B(4n-\deg B)\ll W`$. We also have $`E_F(n)\ll Y`$ by the same estimates and concavity. Apply the signed quotient bound (12) cited above at $n$ to get $`E_{F/B}(n)\ll W`$.

If $`H_F>H_B`$, a nontorsion root of $F/B$ gives an ordinary trial with $`S\le n(H_F-H_B)+O(E_{F/B}(n)+D)\ll W`$ by the [recurrence volume bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width). Thus $`W\ge c_0 S`$ for some absolute $`c_0>0`$. Either $`4S-S_{4n}\ge 2c_0S`$, or $`Y_4\ge2c_0S`$. In the latter case use the upper volume comparison (4) cited above at $B$ from $4n$ to $8n$. Its error is $o(S)$ since $D\ll s^\rho S$ and the shift excess is $O(S)$. Hence

~~~math
       8n r(8n)\le S_{8n}\le S_{4n}+4nH_B+o(S)
                                  =2S_{4n}-Y_4+o(S)
~~~

using the algebraic count at $8n$. In the former case use $`8n r(8n)\le 2S_{4n}`$. Both contradict the three-doubling condition for sufficiently small $c$.

We now have $`H_B=H_F`$ and $W=Y$. The lower volume comparison (4) applied twice at $B$, and $`S\le\ln Z_B(n)+D\ln2`$, give

~~~math
      S_{4n}\ge S+3nH_F-O(s^\eta Z).
~~~

Indeed the excess at each of the shorter widths is $O(Y)$ by monotonicity, and $D\ln(2+Y/D)\ll s^\eta Y$. At $2n$, (6) of the same volume result gives $`S_{2n}-S\le nH_F+O(Z/\ell)`$. It follows that

~~~math
         S_{4n}-S_{2n}\ge 2(S_{2n}-S)-O(Z/\ell).
~~~

Evaluate the chord from $2n$ to $4n$ at $2n+h$ and apply (1)–(2). This proves (5), with the factor $h/n$ on the logarithmic error.

Finally, $`r(8n)\le S_{2n}/(2n)`$ gives $`Z<2cS`$. Choose $c$ small enough that $`b<S/4`$. In (5) the main term is $(S-b)h/n-b$. The error divided by $b$ is $O((h/n)/\ell+s^\eta)$, so the sign is fixed outside the relative window of (6). Integer rounding costs $O(s/b)$ in relative terms and is absorbed since $b\gg s^{-\rho}$ by the [degree bound at the winner](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). This proves (6) and the profile.

### A test with only one inserted length

At $n=2^i$ set $h=n$. Under failure of uniform growth, for any fixed $\epsilon>0$, the inequality

~~~math
               K_n\le |J_n|\, |A_n|^{1-\epsilon}                      \tag{7}
~~~

can hold for some winner and some greedy order on at most $`O_\epsilon(\ln(2j))`$ indices $i\le j$. Indeed by (5) it would require either the fixed fractional drop at $8n$ or $`b\gg_\epsilon S`$, which by (2) also forces such a drop, with possibly a different constant. The sum of $`\ln(s_i/s_{i+3})`$ through $j$ is $O(\ln(2j))$ by cancellation and the [degree floor](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) $`s_j\gg j^{-3}`$. In particular (7) on a set of indices with divergent sum of reciprocals would suffice for uniform growth, by partial summation.

The actual bound (7) on such a set remains open. The estimate on the number of exceptions does not bound the portion of the total decrease carried by them.

## One sparse block per dyadic length suffices for boundedness

There is a simpler test for boundedness that discards the zero-path count and uses just one insertion at each $n=2^i$. The two-sided code works, as does a code protecting against just the preceding block. We can also restrict all the blocks to a common sparse list of sites.

More precisely, there are absolute $C,\xi>0$ such that at a winner with sufficiently small $s$ we can take $U$ to be the subset sums on **any** list maximizing their number among sublists of the first $n$ powers of size at most

~~~math
                            C n s^{1/2+\xi}.
~~~

Taking $U=A$ also works. Let $`T=\ln |U|`$ and take **any** noise set $B$ with
$x^{-n}U\subseteq B\subseteq x^{-n}U+x^nU$. Keep $w\in U$ greedily when $w+B$ misses all the translates already kept. Write $K$ for the final count and set $`a_i=1-(\ln K)/T`$. Then at all sufficiently large indices of small rate,

~~~math
      \boxed{\displaystyle
              \tfrac12\ln(s_{i-1}/s_i)\le a_i
                          \le 5\ln(s_i/s_{i+2}).}                      \tag{8}
~~~

For the full block the largest choice of $B$ gives exactly $`K_n`$ in (7). For the sparse version only three copies of the same list are needed after selecting the winner and the list. No regularity condition on the next three doublings occurs in (8).

To prove it, choose a small absolute $\delta>0$. By the [two successive selections (1)](two-successive-selections-of-binary-sites.md#trading-a-fraction-of-the-loss-for-fewer-sites), using $R=s^{-\xi}$ with $\xi$ sufficiently small, the allowed size ensures

~~~math
                    0\le S-T\le\delta Z.
~~~

The case $U=A$ has zero error. Disjointness on the left alone gives $`K |U|\le |A_{2n}|`$. Hence

~~~math
                      T-\ln K\ge (1-2\delta)Z .                       \tag{9}
~~~

For the opposite inequality, maximality gives $U\subseteq W+B-B$ where $W$ is the set of kept values. Add $x^{-n}U+x^nU$ to both sides. The right side has size at most $`K|3U|^2\le K e^{2S+2L}`$. The log size of the left side is at least $`S_{3n}-3(L+S-T)`$. Indeed start with the three copies of $U$ and add the corresponding copies of $A$ successively. At each step the current set has the form $U'+V$ with $U'$ the relevant scaled copy of $U$. A maximal disjoint family of $U'+v$, $v\in V$, as in the proof of (1), bounds the expansion factor by $`|A+U+U-U|/|U|\le e^{L+S-T}`$. The final sum contains a scaled copy of $`A_{3n}`$. It follows that

~~~math
              T-\ln K\le 3S-S_{3n}+5L+3\delta Z .
~~~

Here $`3S-S_{3n}\le 4S-S_{4n}`$ by concatenation, and $`Z\le 4S-S_{4n}`$. Now use (2), $T\ge(1-\delta)S$ and $`S_{4n}\ge4n s_{i+2}`$, choosing $\delta$ small enough. This gives the upper bound in (8) since $1-u\le-\ln u$. For the lower bound use the [supporting line inequality (4)](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets) at $n/2$,

~~~math
      n(s_{i-1}-s_i)\le 2S_{n/2}-S\le(1+o(1))Z .
~~~

Divide by $S$ and apply (9) and $u-1\ge\ln u$.

For the smallest allowed noise set $B=x^{-n}U$, (8) improves to $`a_i\le 3\ln(s_i/s_{i+1})`$. Indeed the same translate argument now gives

~~~math
           S_{2n}-2(L+S-T)\le\ln|U+x^{-n}U|\le\ln K+S+L.
~~~

Together with (9) this bounds $T-\ln K$ between $(1-2\delta)Z$ and $(1+\delta)Z+3L$. Apply (2) and take $\delta$ small. In particular for the full block the last comparison gives $S-\ln K=Z+O(L)$.

For example, let $I$ be sufficiently large with $`s_I`$ sufficiently small, $`0<z<1`$, and define $`\mathcal T(z)=\sum_{i\ge I}\ln(s_i/s_{i+1})z^{i-I}`$. Then

~~~math
          \frac{z}{2}\mathcal T(z)\le
                 \sum_{i\ge I}a_i z^{i-I}
                        \le 5(1+z^{-1})\mathcal T(z).
~~~

In particular under failure the sum of the fractions $`a_i`$ is infinite **for every greedy order and every allowed choice of the noise sets**. Conversely the existence of an integer $q\ge1$ for which the sum over $i$ with $`q s_i\le\ln2`$ is finite would imply uniform growth. Under growth one can choose a cutoff with no sufficiently late terms. For any initial indices where the size cap would give $T=0$, use the full block instead. This is a boundedness test, whereas (3) retains the coefficient of the log drop. Proving the required finite sum remains open.
