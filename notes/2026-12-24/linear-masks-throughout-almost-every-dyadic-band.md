# Linear masks throughout almost every dyadic band

## Statement at the original bit length

Suppose uniform exponential growth fails. Write $`s_j`$ for the minimum log binary count divided by $2^j$ at width $2^j$ over nontorsion algebraic units. Then $`s_j\downarrow0`$ eventually by the [minimum and concatenation theorem](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). There is a set $\mathcal E$ of band indices such that for all sufficiently large $J$,

~~~math
           \boxed{\displaystyle
               \sum_{j\in\mathcal E,\ j\ge J}\frac1j\ll s_J^{1/300}.} \tag{1}
~~~

Take **any** $`2^j\le n<2^{j+1}`$ with $j$ sufficiently large outside $\mathcal E$. Choose **any** minimizing pair among primes $p$ of bit length $n$ and multipliers $x$ of order at least $n$ modulo $p$. For $I\subseteq[0,n)$ put

~~~math
       A_I=\left\{\sum_{i\in E}x^i\bmod p:E\subseteq I\right\},
       \qquad S_I=\ln|A_I|,\qquad Q_I=2S_I-\ln|A_I+x^n A_I|.
~~~

Omit subscripts for the full interval and put $s=S/n$. There are absolute constants $C,\delta>0$ such that every mask $I$ maximizing $`S_I`$ subject to $`|I|\le CS`$ satisfies

~~~math
         \boxed{\displaystyle
           S-S_I+|Q-Q_I|\ll s^\delta Q.}                              \tag{2}
~~~

In particular, on such a mask there are at least $cS$ positions on which **every** subset sum is distinct, for an absolute $c>0$. This removes the logarithmic loss of the elementary rank bound at these minima. The result extends [the construction at selected widths](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md) to whole bands and controls the exceptional set. It still allows some bands to carry large relative decreases.

## Choosing the exceptional bands

Use a fixed integer $a$ at least two larger than the one in the [original-width theorem](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). Put

~~~math
       \Delta_j=s_j-s_{j+a},\qquad
       z_j=\Delta_j/s_j,\qquad L_j=\ln(1/s_j).
~~~

For each fixed $`0<\gamma<1`$,

~~~math
    \sum_{j\ge J} z_j s_j^\gamma
        \le \sum_{j\ge J}\int_{s_{j+a}}^{s_j} v^{\gamma-1}\,dv
        \le (a/\gamma)s_J^\gamma .
~~~

Exclude indices where either of the inequalities

~~~math
                  z_j\le s_j^{33/100},\qquad
                  jz_j\le s_j^{-1/4}                                 \tag{3}
~~~

fails. By the [degree lower bound for the rate](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess), $`s_j\gg(\ln j/j)^3`$. At a failure of the first inequality we have $`1/j\ll s_j^{1/3}\le z_j s_j^{1/300}`$. At a failure of the second we have $`1/j<z_js_j^{1/4}`$. This proves (1).

On the remaining bands $`j\Delta_j s_j^{1/3}\le s_j^{13/12}=o(L_j)`$. Thus the original-width theorem and [its degree estimate (10)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) apply. Every winning input lifts to a winning algebraic unit $\alpha$ of degree $`d_0`$, reducing to $x$ and satisfying

~~~math
            d_0\ln(4n)\ll n j\Delta_j s_j^{1/3}/L_j
                                      \ll n s_j^{13/12}/L_j .         \tag{4}
~~~

The [neighboring-width bounds (6)–(7)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) give $`s=s_j+O(\Delta_j)`$, and the algebraic minimum at $2n$ divided by $2n$ is at least $`s_{j+a}`$. The two extra indices in the choice of $a$ cover the next band.

Let $P$ be the minimal polynomial and $H=\ln M(P)$. For the full gcd at the native lattice threshold $u=\ln\sqrt2$, its log measure is at most $s$ by [the native volume estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Hence $H\le s$. The box upper bound $`S\le nH+d_0\ln(20n)`$ and (4) imply $H\sim s$. The gcd has log measure exactly $H$, since each nontorsion factor has degree bounded by the analogue of (4) by [the factor estimate (6)](../2026-12-19/long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) with native excess $`X\ll n\Delta_j`$. By minimality and the same box bound each such factor has log measure at least $(1-o(1))s$, so there is only one, with multiplicity one.

The bound $`d_0\ln(2n)+2nH=o(n)`$ on log norms of nonzero binary differences gives exact agreement through width $2n$. Thus

~~~math
                 0\lt Q\ll n\Delta_j,\qquad
                   Q/S\ll s^{33/100},\qquad Q/S\ll s^{-1/4}/j.        \tag{5}
~~~

Here $Q$ is positive by the two-block estimate at the unit, and the upper bound follows by comparison with the minimum at $2n$.

## Applying the construction uniformly in a band

If $Q/S\le s^{11/10}$, the [earlier mask estimate (1)](../2026-12-23/the-size-of-a-sparse-subset-in-terms-of-the-two-block-loss.md#a-bound-linear-in-the-log-count-at-small-losses) at the unit with $\epsilon=1/100$ already gives (2). In fact the extra term in the mask size divided by $S$ is at most $O(s^{-1/100}\sqrt{Q/(s S\ln(1/s))})=o(1)$. Now assume $Q/S>s^{11/10}$. By (5),

~~~math
         j\ll s^{-27/20},\qquad n/Q\le s^{-21/10},
                     \qquad \ln j\asymp\ln(1/s).
~~~

We detail the inputs to the [three intermediate widths](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#the-scales), since their original selection required upper and lower bounds on $Q$ involving $j$.

* The comparison of lattice costs $C(w)\le ws+O(Q)$ follows at the present minimizing unit by the same monotonicity and $`0<X\ll Q`$. Each of the three widths $`w_i\asymp Q s^{-a_i}`$ with $`a_i=0.64,0.82,1`$ fits, since $Q/(ns)=o(1)$. Their consecutive-width choices and estimates (4) there use just these facts.
* The exclusion of units of degree at most $`d_0`$ and log measure at most $H/2$ follows from (4) here and minimality. The stride primes have size polynomial in $1/s$ and are $o(n)$ by $s\gg(\ln j/j)^3$. The [argument at the marked root](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#powers-at-the-marked-root) uses $H\sim s$, this exclusion and the estimate for the abelian subfield degree $`O((\ln(2d_0))^3)=O(s^{-6})`$, since $j\le s^{-2}$ eventually. Consequently the sorting step there gives the same degree saving (5) at each intermediate width.
* The [first mask and successive extensions](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#starting-the-induction-and-returning-to-the-prime) use $n/Q\ll s^{-4}$ to absorb the projected volume errors. The total site cost is

~~~math
                   O(Qs^{-0.3264}+Qs^{-0.18}+S)=O(S)
~~~

by (5), since $`0.3264<0.33`$. The proof through the final quotient therefore gives the same power saving in log count relative to $Q$. The [largest-fiber argument (7)](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#consequences-for-the-loss) applies to every mask with at most this deficit. This proves (2) in the prime cycle.

Finally let $k$ be the largest number of positions with all their subset sums distinct inside the mask. The [binary Sauer inequality](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) gives

~~~math
                  (1-o(1))S\le S_I\le k\ln(\mathrm e CS/k).
~~~

As $v\ln(\mathrm e C/v)\to0$ at zero, $k\ge cS$ follows. A bound $k\gg n$ would give exponential growth. The ratio $S/n$ in this argument can still tend to zero.
