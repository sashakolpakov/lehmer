# One collision at the original prime size on any short progression

We strengthen the [marked progression criterion](one-marked-progression-at-a-sparse-sequence-of-widths.md#tests-on-one-residue-class) in three respects. A single collision suffices, the multiplier can choose the stride, and the digits may grow polynomially in the length of the progression. We select one width from a finite list by comparing ordinary minima at the original prime size. The relative error required of the competing multiplier is smaller here.

## A statement entirely in prime fields

For any positive integer $k$ sufficiently large put $n_k=2^k$ and define

~~~math
    R_k=\min_{p,y} S_{n_k}(y)/n_k,\qquad
    S_n(y)=\ln\#\left\{\sum_{l=0}^{n-1}b_l y^l:b_l\in\{0,1\}\right\}.
~~~

Use primes $p$ of $n_k$ bits and multipliers $y$ of order at least $n_k$. The question is whether the ordinary log count per bit is bounded away from zero at every sufficiently large bit length, including lengths between the $n_k$.

Start with $J_0=4096$. At step $i\ge1$ put

~~~math
    L=J_{i-1}/128,\qquad J_i=2^L,\qquad m=2^{64L}=J_i^{64}.
~~~

Use the **first** $k=J_i+64Ls$, $0\le s<L^3$ an integer, satisfying

~~~math
                        R_k\le (1+1/L)R_{k+64L}.                       \tag{1}
~~~

Such a choice exists for every sufficiently large step. Put $n=2^k$. Thus $m\sim(\log_2 n)^{64}$.

**Theorem.** Suppose uniform growth fails. For any fixed $C,B>0$ there are infinitely many steps at which **every** eligible pair satisfying

~~~math
                       S_n(y)/n\le (1+C/L)R_k                         \tag{2}
~~~

has the following property. For **every** integer $q\ge1$ with $(m-1)q<n$ the map

~~~math
         (a_0,\ldots,a_{m-1})\ \longmapsto
                       \ \sum_{b=0}^{m-1} a_b y^{bq}\pmod p,\qquad
                  0\le a_b\le\lfloor m^B\rfloor                       \tag{3}
~~~

on integer vectors is injective. The same holds after any common shift of the positions. In fact it holds with any number of positions from two through $m$, allowing any stride fitting that shorter progression inside the word.

Consequently it would suffice to prove that for some fixed $C,B,\tau>0$, at every sufficiently late selected width with $R_k<\tau$ one can find **one** pair in (2) and **one** nonzero signed relation of the indicated size on any such progression. This sufficient assertion remains open.

## Selecting the width

Write $h_k$ for the least positive log Mahler measure of an algebraic unit through degree $2^k$. By the [degree bound and the trial at full width](the-summable-price-of-replacing-a-prime-entropy-test-by-exact-vanishing.md#a-uniform-trial-for-exact-vanishing), with $t(k)=\lceil30\log_2 k\rceil$,

~~~math
         R_k\gg k^{-3},\qquad R_k\le h_{k-t(k)}+O(k^{-28}).
~~~

For the lower bound, at sufficiently small rate use the weighted lift, and otherwise the estimate holds directly. All indices in the scan, including the final comparison index, lie in $[J_i,2J_i]$ eventually. If (1) fails everywhere then $R_{J_i}/R_{J_i+64L^4}>(1+1/L)^{L^3}$, impossible since its log is $O(L)$. Under failure, all rates on the list tend uniformly to zero since $h_k\to0$.

The important feature of (1) is that the shift $64L$ exceeds $t(k+64L)$. Hence

~~~math
               R_k\le(1+1/L)\big(h_k+O(J_i^{-28})\big).               \tag{4}
~~~

The width was chosen without evaluating any $h_k$.

## Lifting just one collision

Work under failure of uniform growth. Take any pair as in (2) and write $u=S_n(y)/n$. The [weighted lift (1)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with parameter $\lceil(\ln2)/u\rceil-1$ gives a nontorsion unit $\beta$ reducing to $y$, with degree $d<n$ and log measure $H\le u$. If $H_0$ denotes the log measure of the full polynomial gcd in that lift, then $h_k\le H\le H_0\le u$ and

~~~math
         d\ll n(u-H_0)\frac{u^{1/3}}{\ln(1/u)} .
~~~

By (2) and (4), $u\le(1+O_C(1/L))h_k$, absorbing the trial error by $h_k\gg k^{-3}$. It follows that $d\ln m=o(n)$.

A collision gives $F(y^q)=0$ for a nonzero integer polynomial of degree below $m$, with $q\deg F<n$ and sum of absolute coefficients at most $m^{B+1}$. If $F(\beta^q)\ne0$, its absolute norm is divisible by $p$ and has log at most

~~~math
                  d(B+1)\ln m+nH=o(n)<\ln p,
~~~

a contradiction. Hence $F(\beta^q)=0$. By [taking the norm to the smaller field](one-marked-progression-at-a-sparse-sequence-of-widths.md#removing-the-stride-by-a-norm) we get

~~~math
        h_{64L}\le H\le u\le (1+O_C(1/L))h_k.                          \tag{5}
~~~

If even one such collision were available at every sufficiently late step, then the log decreases of the height minimum across all intervals $(J_{i-1}/2,J_i]$ would sum to a finite value by (5) and $\sum_i 1/J_{i-1}<\infty$. These intervals cover every sufficiently large index. This contradicts $h_k\to0$ and proves the theorem.

We can omit the search by taking $k=J_i$ itself and replacing $R_k$ on the right of (2) by $R_{k+64L}$. The upper trial at that later index gives the needed bound on $u$ directly. This version compares two bit lengths.

## Progressions of length almost a full power of the width

There is a second conclusion for much longer progressions. It uses many possible widths instead of the single selected width.

**Theorem.** Fix $0<\epsilon<1$ and $C,B>0$. If uniform growth fails, there is a fixed $a>1$ and there are arbitrarily large integers $K$ such that at all but $o(K)$ indices $k\in[K,aK]$ the following holds. With $n=2^k$, every eligible pair satisfying

~~~math
                   S_n(y)/n\le(1+C/k)R_k                              \tag{6}
~~~

has **no** nonzero integer relation on any arithmetic progression of at most $\lfloor n^{1-\epsilon}\rfloor$ positions within the word, with coefficients of magnitude at most $n^B$. The $o(K)$ assertion is along the indicated sequence of intervals. One may use any fixed $a>1$ with $(1-\epsilon)a^2<1$.

In particular a positive proportion of indices with even one such relation in every sufficiently late interval of this form at small rates would suffice for uniform growth.

### Degree control at most indices

Write $s_k$ for the minimum native log binary count per site at length $2^k$ over nontorsion algebraic units. By [comparison at the original prime size (1)–(2)](the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments), $R_k=s_k$ outside a set of finite reciprocal sum. Also $s_k$ decreases to zero under failure. The set where $s_k-s_{k+1}>1/k$ has finite reciprocal sum by telescoping. Exclude both sets.

For a pair in (6) use the weighted lift as before, and put $X=n(u-H_0)$. Its native count satisfies $S_n(\beta)=nu+o(X)$ and its full gcd at threshold $\ln\sqrt2$ is the modular one. Indeed the error is $O(f U e^{-2U})=o(X)$ in the notation of the lift, since the gcd degree $f$ satisfies $f\ln(1/u)\ll X$ and $U\to\infty$. The [two-block decrease (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) then gives

~~~math
           s_{k+1}\le \frac{S_{2n}(\beta)}{2n}
                           \le u-c X/n
~~~

for an absolute $c>0$ eventually. Thus $X/n\ll u-s_{k+1}=O_C(1/k)$ and

~~~math
                \frac{d\ln n}{n}
                   \ll_C \frac{u^{1/3}}{\ln(1/u)}=o(1).               \tag{7}
~~~

For any relation under consideration the preceding norm argument therefore applies with $m^{B+1}$ replaced by $n^{B+1}$. Put $r_k=\lceil(1-\epsilon)k\rceil$. Taking the relative norm again gives, at every nonexcluded index admitting a relation,

~~~math
       h_{r_k}\le u\le(1+C/k)R_k
                          \le(1+O_C(1/k))h_{k-t(k)}.                 \tag{8}
~~~

### Intervals containing a drop

Take $K_l=\lfloor a^l\rfloor$. For $K_l\le k\le aK_l$ the interval $(r_k,k-t(k)]$ contains

~~~math
             I_l=\big(\lceil(1-\epsilon)aK_l\rceil,\,
                               K_l-t(\lceil aK_l\rceil)\big].
~~~

The intervals $I_l$ cover every sufficiently large integer because $(1-\epsilon)a^2<1$. The total log decrease of $h$ over them diverges. Since $\sum_l 1/K_l<\infty$, along a subsequence the log decrease on $I_l$ multiplied by $K_l$ tends to infinity. At all nonexcluded indices in these blocks this contradicts (8) if a relation exists. The excluded indices contribute $o(K_l)$ in the block since their reciprocal sum is finite. This proves the second theorem.

## A single collision through length n divided by a fifth power of the logarithm

There is a longer range if we only require infinitely many widths. We give a criterion with an Abel sum and a pointwise bound. Fix $B>0$, put $n=2^k$ and set

~~~math
                         m_k=\left\lfloor n/k^5\right\rfloor .
~~~

Let $U_k$ minimize $S_n(y)/n$ among pairs admitting at least one relation

~~~math
       \sum_{b=0}^{l-1} c_b y^{bq}=0,\qquad
       2\le l\le m_k,\qquad q\ge1,\qquad (l-1)q\lt n,\qquad
       c_b\in\mathbb Z,\qquad 0<\max_b |c_b|\le n^B.                 \tag{9}
~~~

The empty minimum is infinity. For any fixed $\tau>0$ put $P_k=\ln(\min(U_k,\tau)/\min(R_k,\tau))$.

**Theorem.** If uniform growth fails, then for every such $B,\tau$ at least one of the following quantities is infinite.

~~~math
             \boxed{\displaystyle
             \limsup_{k\to\infty} kP_k,\qquad
             \sup_{0\lt z<1}\sum_{k\ge3}\frac{P_k}{\ln k}z^k .}          \tag{10}
~~~

Consequently uniform growth is equivalent to finiteness of both for some $B,\tau>0$. In the forward direction take $\tau$ below the uniform growth rate.

For example if uniform growth fails, given any $B,C,\eta>0$, infinitely many $k$ have **no** relation (9) at any pair with

~~~math
                 S_n(y)/n\le
                  \left(1+\frac{C}{k(\ln\ln k)^{1+\eta}}\right)R_k .  \tag{11}
~~~

Indeed the opposite conclusion gives finite bounds in (10) by the integral test. One may vary the prime, the multiplier, the stride and all the coefficients of the desired relation at each width.

### A large one-step decrease would force an unbounded relative price

Suppose uniform growth fails and $kP_k$ is bounded eventually. Then $R_k\to0$, so at every sufficiently large $k$ we can take an actual pair satisfying (9) with $u=U_k=R_k e^{P_k}$.

Use the same native minima $s_k$ as in (7). Put $\Delta_b=s_b-s_{b+1}$. Call $b$ a drop index if $\Delta_b>1/b$. Let $A$ be the fixed integer in the [criterion for equality of the original and native minima](the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). Whenever none of $k,\ldots,k+A-1$ is a drop index, $s_k-s_{k+A}\le A/k$. Hence $k(s_k-s_{k+A})s_k^{1/3}=o(\ln(1/s_k))$, so $R_k=s_k$ eventually at all such indices. The proof of (7) applies there, giving $d\ln n=o(n)$ for the lift of the chosen pair. Thus (9) lifts and the relative norm gives a unit of degree below $m_k$ and log measure at most $u$.

Put $b_k=\lfloor\log_2 k\rfloor$. The embedding estimate for this last unit at width $2^{k-b_k}$ gives

~~~math
               s_{k-b_k}\le e^{P_k}s_k+
                         O\left(\frac{m_k k}{2^{k-b_k}}\right)
                          \le e^{P_k}s_k+O(k^{-3}).                  \tag{12}
~~~

If there are infinitely many drop indices $b$, infinitely many of them are followed by at least $A$ indices outside that set. Otherwise the drop indices eventually have bounded gaps, contradicting $\sum_b\Delta_b<\infty$. Take $k=b+1$ after each of these decreases. The left side of (12) is at least $s_k+1/(k-1)$, whereas the right side is $s_k+o(1/k)$ since $s_k\to0$ and $P_k=O(1/k)$. This is impossible. Hence (12) holds for all sufficiently large $k$.

### Summing shorter windows

First repeat the embedding estimate in (12) with any **fixed** positive window length $w$ in place of $b_k$. The absolute error is $O_w(k^{-4})$. The [degree lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) gives $s_k\gg(\ln k/k)^3$, since ordinary log support dominates entropy. Thus

~~~math
        \ln(s_{k-w}/s_k)\le P_k+O_w(1/(k(\ln k)^3)).
~~~

Write $d_l=\ln(s_{l-1}/s_l)\ge0$. Summing up to $N+w$ counts each sufficiently late $d_l$ with $l\le N$ at least $w$ times. If $kP_k\le C_0$ eventually we obtain

~~~math
             w\ln(1/s_N)\le C_0\ln N+O_w(1).
~~~

Since $w$ is arbitrary this proves $s_N=N^{-o(1)}$. Return now to the full window in (12). Its log error is $O(k^{-3+o(1)})$, which is summable. Thus

~~~math
                  \sum_{k-b_k\lt l\le k}d_l
                            \le P_k+O(k^{-3+o(1)}).
~~~

Divide by $\ln k$ and sum. Every late $d_l$ receives at least an absolute positive total weight, already from $l\le k< l+b_l$. Since $\sum_l d_l$ diverges, so does $\sum_k P_k/\ln k$. Nonnegativity gives the second divergence in (10) by monotone convergence. This proves the criterion.
## A single Abel bound using two ordinary counts

The pointwise requirement in (10) can be removed by checking the count at twice the length at the **same** pair. We keep $m_k=\lfloor n/k^5\rfloor$, $n=2^k$, and the $n$-bit prime and order restriction used for $R_k$. Fix any $B>0$ and now use the numerical cap $\tau=10^{-18}$. Minimize $S_n(y)/n$ subject to (9) and

~~~math
                     2 S_n(y)-S_{2n}(y)\le n/k .                     \tag{13}
~~~

Call this minimum $V_k$ and put $A_k=\ln(\min(V_k,\tau)/\min(R_k,\tau))$. Again cap the empty minimum at $\tau$.

**Theorem.** For every fixed $B>0$,

~~~math
   \boxed{\displaystyle
     \text{uniform exponential growth}
       \quad\Longleftrightarrow\quad
        \sup_{0\lt z<1}\sum_{k\ge3}\frac{A_k}{\ln k}z^k<\infty .}        \tag{14}
~~~

The same statement holds if (9) is restricted to $q=1$ and coefficients in $`\{-1,0,1\}`$. In that version the test in (9) just says $S_{m_k}(y)<m_k\ln2$. Thus three ordinary counts at the chosen pair suffice, at lengths $m_k,n,2n$. The unrestricted comparison rate uses just length $n$.

### Upper comparison

Write $g_l=\min(\tau,h_l)$. By the [all-prime inequality (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) we have $R_k\ge g_k$. For $t=\lceil 7\log_2 k\rceil$ we claim

~~~math
                     \min(V_k,\tau)\le g_{k-t}+O(k^{-6}).             \tag{15}
~~~

We need only treat $h_{k-t}<\tau$. Take a unit $\alpha$ attaining this value, of degree at most $n/k^7$. The [reduction argument at full bit length](one-marked-progression-at-a-sparse-sequence-of-widths.md#the-estimate-at-every-selected-width) again gives a degree-one reduction $y$ of order at least $n$. It preserves the partition through **twice** the width, since the log norm bound for a nonzero binary difference there is at most $(n/k^7)\ln(2n)+2n\tau<\ln p$. At width $m_k$ the embedding bound gives

~~~math
                S_{m_k}(y)/m_k\le h_{k-t}+O(1/k)<\ln 2 .
~~~

This supplies even the binary collision with stride one. At width $n$ the same bound gives $S_n(y)/n\le h_{k-t}+O(k^{-6})$. At width $2n$ the [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives $S_{2n}(y)\ge2nh_{k-t}$. This proves (13) and (15).

It follows that $A_k\le\ln(g_{k-t}/g_k)+O(k^{-3})$ by the degree lower bound. Each one-step log decrease occurs $O(\ln k)$ times at comparable indices, so the sum of $A_k/\ln k$ converges when the height minimum has positive limit. This proves the forward implication of (14).

### Converse without a bound on individual terms

Suppose uniform growth fails. By (15), $V_k\to0$ and the minimum is attained for large $k$. Put $u=V_k$ at an attaining pair. The weighted lift gives $S_n(\beta)=S_n(y)+o(X)$, with $X$ as in (7), while reduction gives $S_{2n}(y)\le S_{2n}(\beta)$. The native two-block decrease therefore implies

~~~math
             n/k\ge 2S_n(y)-S_{2n}(y)
                         \ge cX-o(X).
~~~

This proves $d\ln n=o(n)$ directly, with no exclusion of indices. Thus (9) lifts for any allowed stride and coefficients. The relative norm gives a unit of degree below $m_k$ and log measure at most $u$. Write $r_k=k-\lfloor 5\log_2 k\rfloor$. We have proved

~~~math
                        h_{r_k}\le V_k=R_k e^{A_k}.                   \tag{16}
~~~

The unrestricted trial at degree through $2^{r_k+1}$ gives $R_k\le h_{r_k+1}+O(k^{-4})$ by the same embedding and reduction argument. Hence

~~~math
          \ln(h_{r_k}/h_{r_k+1})
                     \le A_k+O(1/(k(\ln k)^3)).                     \tag{17}
~~~

Here $h_l\gg(\ln l/l)^3$ by the same degree lower bound. The integers $r_k$ eventually increase in steps of zero or one and hit every sufficiently large integer.

If the Abel sum in (14) is bounded, then $\sum_k A_k/\ln k<\infty$ by nonnegativity. This implies $\sum_{k\le N} A_k=o(\ln N)$ by separating a fixed initial segment from a tail of arbitrarily small weighted mass. Summing (17) now gives $h_N=N^{-o(1)}$, since $r_{2N}\ge N$ eventually.

Use the unrestricted trial a second time, now at degree through $2^{v_k}$ with $v_k=k-\lceil3\log_2 k\rceil$. Its rate is at most $h_{v_k}+O(k^{-2})$. With (16) this yields

~~~math
                 \ln(h_{r_k}/h_{v_k})\le A_k+O(k^{-2+o(1)}).
~~~

On division by $\ln k$ and summation the right side is finite. But each log decrease from $h_{l-1}$ to $h_l$ receives at least an absolute positive total weight. Indeed $r_k<l\le v_k$ for every sufficiently large $l$ and every integer $k$ between $l+3.5\log_2 l$ and $l+4.5\log_2 l$. This contradicts $h_l\to0$ and proves (14).

The remaining estimate in (14) involves only finite counts in prime fields. The proof supplies the comparison with height decreases and leaves the upper bound on their total open.
