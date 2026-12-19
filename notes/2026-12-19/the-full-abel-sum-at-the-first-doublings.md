# The full Abel sum at the first doublings

The first doubling of a relation length determines a cutoff for a second count. The count uses the **same prime interval** and the same order restriction, with the word extended to the bit length of the prime. The logarithmic decreases of the running minimum of these counts reproduce the original Abel sum up to a constant and an error tending to zero. This works even if the price of the relation takes up nearly the whole minimizing score.

## The additional finite count

Use the [selection and doubling rule](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). Thus at $n=n_j=2^j$ take all primes $`2^{n^2-1}<p<2^{n^2}`$ and multipliers $x$ of order at least $n^2$. Write $Y_m(x)$ for the number of ordinary binary sums of the first $m$ powers starting at exponent zero. Let $d(x)$ be the least degree $`1\le k<n`$ of an integral polynomial vanishing at $x$ modulo $p$ with coefficient one-norm at most $2^{k+1}$, with default $n$. Use any minimizer $x_j$ of $Y_n(x)(2n)^{2d(x)}$. Write

~~~math
 \begin{aligned}
  d_j&=d(x_j),\qquad t_j=2\ln(2n_j),\qquad
  f_j=\frac{\ln Y_{n_j}(x_j)+t_jd_j}{n_j},
  \\ D_j&=\frac{t_jd_j}{n_j}=u_j f_j,\qquad
  s_j=\min_{p,x}\frac{\ln Y_{n_j}(x)}{n_j},\qquad
  \delta_j=\ln(s_{j-1}/s_j).
 \end{aligned}
~~~

Keep a sufficiently large fixed $j_0\ge1$, then after each kept $h$ keep just the first later $j$ with $d_j\ge2d_h$, stopping if there is none. Denote this set by $K$.

At each $h\in K$, put $n=n_h$ and $M=n^2$. In the experiment at $h$ impose the additional restrictions

~~~math
           d(x)<2d_h,\qquad Y_n(x)\le 2^{\lfloor n/4\rfloor}.
~~~

Set

~~~math
       r_h=\min_{p,x\ \mathrm{restricted}}\frac{\ln Y_M(x)}{M},
       \qquad
       R_j=\min_{\substack{h\le j\\ h\in K}} r_h ,
       \qquad v_j=\ln(R_{j-1}/R_j)\quad(j>j_0).                       \tag{1}
~~~

Use $r_h=1$ if the restricted set is empty. Every count is at least two by the empty sum and the first singleton. Thus every finite running minimum is positive, including before the estimates below apply. Comparison of two nonempty minima only requires comparison of integer powers of cardinalities. The second minimizer may differ from $x_h$. No index after $h$ is needed for $v_h$, and $v_j=0$ off $K$.

**Theorem.** For every sufficiently large fixed $J$ and real $z\uparrow1$,

~~~math
 \boxed{\displaystyle
     \sum_{j>J}(v_j-\delta_j)z^{j-J}
            =\ln(R_J/s_J)-B+o(1),\qquad
      B=\begin{cases}
            0 & \text{if }s_j\to0,
            \\ \ln(R_\infty/s_\infty) & \text{if }s_\infty>0 .
         \end{cases}}                                                \tag{2}
~~~

Here the subscripts $\infty$ denote limits, and $`R_\infty>0`$ in the second case. In particular $`\sum_{j>j_0}v_j<\infty`$ is equivalent to uniform exponential growth at every sufficiently large prime, by the [ordinary minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). This convergence remains open.

## Transferring the restricted count

For a nontorsion algebraic unit $\gamma$ write $d(\gamma)$ for its degree, $H(\gamma)$ for its log Mahler measure and $L_m(\gamma)=\ln Y_m(\gamma)$. Recall the [score transfer and volume bound](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact)

~~~math
      f_j=\min_\gamma\frac{L_{n_j}(\gamma)+t_jd(\gamma)}{n_j},
      \qquad L_m(\gamma)\le mH(\gamma)+d(\gamma)\ln(2m).              \tag{3}
~~~

The first equality holds eventually, with a minimizing lift $\alpha_j$ of degree $d_j$. In particular $`f_j<0.17`$ eventually by the degree-ten trial, so $d_j=O(n_j/j)$. The cutoff in (1) is slightly more generous than this trial rate.

For every sufficiently large $h$ and every restricted pair we claim that there is a lift $\gamma$ satisfying

~~~math
      d(\gamma)=d(x),\qquad H(\gamma)<0.4,\qquad
      L_M(\gamma)=\ln Y_M(x).                                        \tag{4}
~~~

Indeed $`Y_n(x)<2^n`$ gives a nonzero binary difference. Trim the initial zeros, normalize the leading sign and choose a monic irreducible factor vanishing at $x$. Its constant term is a unit. As in the [ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), a cyclotomic factor of order $r$ would have $r\ge n^2$ and degree at least $`r/(1+\log_2 r)>n`$. At a root $\gamma$ of the chosen factor write $`d=d(\gamma)<n`$ and $H=H(\gamma)$. Jensen and Parseval give $e^H\le\sqrt n$ from the difference. Every nonzero binary difference value through width $n$ has absolute norm at most $`n^d e^{nH}<p`$ eventually. Hence reduction preserves the width-$`n`$ partition.

The [collision estimate (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives $L_m(\gamma)/m\ge I(H)$ for every $m$ since log support dominates negative log collision probability and the latter is subadditive. The function $I$ is increasing, positive away from zero, and

~~~math
           I(0.4)>0.34>\frac{\ln 2}{4}>0.17 .
~~~

Thus the actual cutoff $L_n(\gamma)/n\le(\ln 2)/4$ forces $`H<0.4`$. Now $`M^d e^{MH}<p`$ eventually, since $d\ln M=o(M)$ and $`0.4<\ln 2`$. The same argument preserves the partition through width $M$.

The minimal polynomial has coefficient one-norm at most $`2^d e^H<2^{d+1}`$ by its root factorization, so $k=d(x)\le d$. A defining relation $Q$ of degree $k$ has $`k<2d_h=O(n/h)`$. If $Q(\gamma)\ne0$, its absolute norm would be divisible by $p$ yet at most $`2^{(k+1)d}e^{kH}=\exp(o(M))<p`$. Hence $k\ge d$, proving (4).

In particular $r_h\ge s_{2h}$ eventually, by the ordinary native minimum at width $M=2^{2h}$, also when $r_h=1$. Thus if $`s_\infty>0`$, the positive early values and this tail bound give $`R_\infty>0`$, even if $K$ ends. Both series in (2) then converge absolutely at one and telescoping proves (2).

## A degree minimum between two nearby scores

Suppose from now on that $s_j\to0$. By the [two score estimates](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling), $f_j\to0$, the degrees tend to infinity, $d_j=o(n_j/j)$, and with $H_j=H(\alpha_j)$ eventually

~~~math
                  H_j+D_j\le f_j\le H_j+\tfrac32D_j.                 \tag{5}
~~~

Thus $K$ is infinite. At sufficiently late kept indices define

~~~math
     a_h=\min_{d(\gamma)<2d_h} H(\gamma),\qquad
     \kappa(j)=\max\{h\in K:h\le j\},\qquad A_j=a_{\kappa(j)} .
~~~

The minima range over nontorsion units as in (3). They are attained and positive by finiteness at bounded degree and measure, using the coefficient bound above and the competitor $\alpha_h$. They decrease weakly to zero since $d_h$ increases and $a_h\le H_h\to0$.

For every sufficiently large $j$, set $l=\lceil 7\log_2 j\rceil$. Then

~~~math
              f_{j+l}-O(j^{-6})\le A_j\le H_j\le f_j.                 \tag{6}
~~~

Indeed the definition of the first doubling gives $`d_j<2d_{\kappa(j)}`$ even when $j$ itself is kept. In the other direction, testing a unit attaining $A_j$ at $j+l$ in (3) gives

~~~math
    f_{j+l}\le A_j+\frac{3t_{j+l}d_{\kappa(j)}}{n_{j+l}}
             \le A_j+3t_{j+l}2^{-l},
~~~

since $d_{\kappa(j)}\le n_j$. The [ordinary lower bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives $f_i\ge s_i\gg i^{-3}$, so $A_j\gg j^{-3}$ as well.

Put $\Delta_i=\ln(f_{i-1}/f_i)$. Both $s_i$ and $f_i$ are eventually nonincreasing and the $\Delta_i$ have partial sums $O(\ln N)$ through $N$. Taking logarithms in (6) gives

~~~math
             0\le \ln(f_j/A_j)
                     \le \sum_{j\lt i\le j+l}\Delta_i+O(j^{-3}).
~~~

In the sum over $j\le N$ each decrease occurs $O(\ln N)$ times. The [comparison of the two selection rules](a-binary-count-at-the-first-doubling-of-the-relation-length.md#the-abel-sums-for-the-two-selection-rules) also gives $\sum_{j\le N}\ln(f_j/s_j)=O((\ln N)^2)$ from any sufficiently late start. Consequently

~~~math
                  \sum_{J\le j\le N}|\ln(A_j/s_j)|
                                  =O((\ln N)^2).                      \tag{7}
~~~

## Accuracy of the finite minimum

For sufficiently late $h\in K$ we have

~~~math
       a_h\le R_h\le r_h\le a_h+2D_h/n_h.                             \tag{8}
~~~

To see the upper bound take a minimizing unit for $a_h$, of degree $`d'<2d_h=o(n/h)`$. It has $`a_h<0.4`$ eventually and $d'\ln(n^2)=o(n^2)$. The [uniform prime estimate used for (3)](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives a reducing root of order at least $n^2$ in this prime interval. Its defining polynomial gives $d(x)\le d'$ and (3) gives

~~~math
            \ln Y_n(x)\le n a_h+d'\ln(2n)=o(n).
~~~

Thus it qualifies. Applying (3) at $M=n^2$ gives

~~~math
       r_h\le a_h+\frac{d'\ln(2n^2)}{n^2}
                         \le a_h+\frac{2D_h}{n}.
~~~

In particular $r_h\to0$. For any restricted winner the lift in (4) therefore has $H\to0$, since $I(H)\le r_h$. The [small-measure support theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $L_M(\gamma)/M\ge H$ eventually, so $r_h\ge a_h$. Monotonicity of $a_h$ passes this lower bound to $R_h$ once $a_h$ lies below all the finitely many strictly positive early minima. This proves (8).

By (6) and (8), both $\ln(R_h/a_h)$ and $\ln(r_h/a_h)$ are $O(h^3 2^{-h})$ on $K$. Between kept indices $R_j$ and $A_j$ are constant, so $\ln(R_j/A_j)\to0$ regardless of the lengths of these intervals. Combining this with (7) yields

~~~math
              (1-z)\sum_{j>J}\ln(R_j/s_j)z^{j-J-1}\longrightarrow0 .
~~~

Indeed the contribution from (7) is $O_J((1-z)\ln^2(2/(1-z)))$ by partial summation and the remaining term is an Abel average of a sequence tending to zero. Finally $v_j-\delta_j=\ln(R_{j-1}/s_{j-1})-\ln(R_j/s_j)$. Summation gives (2) with $B=0$.

## Strict decrease after at most two doublings

The degree minima need not be assumed to change at each kept index. At any sufficiently late pair $`i<h`$ in $K$ with $d_h\ge4d_i$ we have

~~~math
 \boxed{\begin{aligned}
      a_i-a_h &\ge \tfrac14 D_h,
      \\ R_i-R_h &\ge (\tfrac14-2/n_h)D_h,
      \\ \ln(R_i/R_h)&\ge
       \ln\left(1+\frac{(1/4-2/n_h)u_h}{1-u_h+2u_h/n_h}\right).
 \end{aligned}}                                                       \tag{9}
~~~

In particular this applies between consecutive indices after keeping every other member of $K$. It also applies to adjacent members whenever the degree jumps by a factor of four.

Indeed a unit attaining $a_i$ has degree below $2d_i\le d_h/2$. The [whole degree range estimate following (1)](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree) gives $a_i\ge H_h+D_h/4$. Explicitly (3) and (5) give $H_h+D_h\le f_h\le a_i+3D_h/4$. Now $a_h\le H_h$ gives the first inequality. Use (8) for the second and $R_h\le f_h-D_h+2D_h/n_h$ for the third.

For the reverse comparison take any late pair of **consecutive** kept indices $`i<h`$. Then $\kappa(h-1)=i$ in the notation of (6), so testing an optimizer for $a_h$ at width $n_h/2$ gives

~~~math
      a_i\le f_{h-1}
             \le a_h+\frac{3t_{h-1}d_h}{n_{h-1}}
             \le a_h+6D_h .                                          \tag{10}
~~~

Thus a single kept step has an upper bound and the two most recent steps together have a lower bound, both on the scale of the same $D_h$.

## A comparison using only the current count

Here is a consequence that dispenses with the running minimum for a two-sided bound. At each kept index put

~~~math
                    c_h=\ln(1+D_h/r_h).
~~~

If $s_j\to0$ then

~~~math
 \boxed{\displaystyle
     \frac15-o(1)\ \le
     \ \frac{\sum_{h\in K}c_h z^h}{\sum_{j>j_0}\delta_j z^j}
           \ \le\ \frac{16}{3}+o(1)\qquad(z\uparrow1).}               \tag{11}
~~~

There is no smallness hypothesis on $u_h$. In fact (5) and (8) give

~~~math
       c_h\ge \ln(1+D_h/a_h)-\ln(r_h/a_h)
              \ge -\ln(1-u_h)-O(h^3 2^{-h})
~~~

in this case, since $a_h\le f_h-D_h$. The comparison retains a logarithmic contribution even for prices tending to the whole score.

If $`s_\infty>0`$ then $`\sum_{h\in K}c_h<\infty`$ by $`R_\infty>0`$, boundedness of $f_h$ and [summability of the prices](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling). Thus convergence is again equivalent to uniform exponential growth.

For the proof in the zero-limit case use the ideal quantities

~~~math
       C_h=\ln(1+D_h/a_h),\qquad V_h=\ln(a_i/a_h)
~~~

with $i$ the preceding kept index. Start sufficiently late that these are defined. Replacing $c_h,v_h$ by $C_h,V_h$ changes the two Abel sums by $O(1)$ uniformly, since

~~~math
     0\le C_h-c_h\le \ln(r_h/a_h),\qquad
     |V_h-v_h|\le\ln(R_i/a_i)+\ln(R_h/a_h)
~~~

and the errors are summable **on the kept indices** by (8) and (6). By (10), $V_h\le6C_h$ using $\ln(1+6x)\le6\ln(1+x)$ for $x\ge0$. For $`d_h<n_h/h^7`$ both terms are summable since $C_h\le D_h/a_h=O(h^{-3})$. It remains to treat $d_h\ge n_h/h^7$.

In this range the [volume estimate behind (3)](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis) gives, for $m=n_h$ or $n_h/2$ and any competitor of degree $d'\le\lambda d_h$ with $\lambda=1/2$ or $2$,

~~~math
 \begin{aligned}
       L_m(\gamma)+2d'\ln(2m)
       &\le m H(\gamma)+
           d'\big(2\ln(2m)+\tfrac12\ln m+\ln 2\big)
                          +\tfrac{d'}2\ln(e m/d')
       \\ &\le m H(\gamma)+(5/4+o(1))\lambda t_h d_h .
 \end{aligned}
~~~

Indeed $`\lambda d_h<m`$ eventually and $d'\ln(e m/d')$ is increasing up to $m$, so this last term is $O(d_h\ln h)=o(t_h d_h)$. The first line uses $\binom m{d'}\le(e m/d')^{d'}$. Taking $m=n_h/2$ and $\lambda=2$ improves (10) to $a_i-a_h\le(5+o(1))D_h$. Taking $m=n_h$ and $\lambda=1/2$ in the proof of (9), with $k$ the kept index immediately before $i$, improves the first line there to $a_k-a_h\ge(3/8-o(1))D_h$. Consequently, by concavity of $\ln(1+x)$,

~~~math
       V_h\le(5+o(1))C_h,\qquad
       V_i+V_h\ge(3/8-o(1))C_h .
~~~

Multiply by $z^h$ and sum. Since $z^h\le z^i$ and each preceding index is used at most once, the second left side sums to at most twice the full sum of $V_h z^h$ up to a fixed initial error. By (2) the latter sum diverges with the same leading term as the ordinary Abel sum. The first inequality implies divergence of the sum of $C_h z^h$ as well. Bounding the $o(1)$ coefficients by any fixed tolerance on a sufficiently late tail and then sending the tolerance to zero proves (11).
