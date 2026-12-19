# The cost of halving a maximum overlap and of splitting even and odd positions

We compare two restrictions on a finite minimum. One tightens a bound on the largest number of decompositions of a total. The other asks for a small count at the **square** of the same multiplier. The price of either restriction detects uniform exponential growth. For the first price we obtain the full leading coefficient in an Abel comparison, without assuming regular spacing of drops of the minima.

## Two tests at the original prime size

At index $k\ge3$ set $n=2^k$. Use all primes of $n$ bits and residues $y$ of order at least $n$. Write $B_n(y)$ for the set of ordinary subset sums of the powers from $1$ to $y^{n-1}$, and put

~~~math
        S_n(y)=\ln|B_n(y)|,\qquad
        M_n(y)=\ln\max_z\#\{(a,b)\in B_n(y)^2:a+y^n b=z\}.
~~~

Fix a sufficiently small constant $\tau>0$. Define the two minima, capped at $\tau$ even if empty, by

~~~math
 \begin{aligned}
     T_k&=2^k/k^4,
     \\ W_k(t)&=\min\left(\{\tau\}\cup
          \{S_n(y)/n:M_n(y)\le 2^t T_k\}\right),
     \\ E_k(t)&=\min\left(\{\tau\}\cup
          \{S_n(y)/n:M_n(y)\le 2^t T_k,\ S_n(y^2)\le 3S_n(y)/2\}\right).
 \end{aligned}
~~~

Both tests use ordinary values, counting each block value just once. Write

~~~math
       L_k(t)=\ln\frac{\tau}{W_k(t)},\qquad
       D_k(t)=\ln\frac{W_k(t)}{W_k(t+1)},\qquad
       P_k(t)=\ln\frac{E_k(t)}{W_k(t)}.
~~~

Thus $D_k$ prices a halving of the allowed **log** overlap and $P_k$ prices the extra condition at the square. All three quantities are nonnegative.

**Theorem.** Each of the following is equivalent to a uniform positive lower bound on $S_n(y)/n$ at all sufficiently large prime bit lengths and all eligible multipliers.

~~~math
              \sum_{k\ge3} D_k(0)<\infty,\qquad
              \sum_{k\ge3} P_k(0)<\infty .                           \tag{1}
~~~

The assertions hold at every fixed $0\le t\le1$ in place of zero. Either series can be replaced by boundedness of its Abel sums. In fact even the sum of the **smaller** of $D_k(t)$ and $P_{k+1}(t)$ at each $k$ is a test.

If uniform growth fails, we have the sharp comparison

~~~math
 \boxed{\displaystyle
        \int_0^1\sum_{k\ge3}z^k D_k(t)\,dt
            \sim (1-z)\sum_{k\ge3}z^k L_k(0)
            \longrightarrow\infty\qquad (z\uparrow1).}               \tag{2}
~~~

It will also hold with $D_k(t)$ replaced by the smaller price just described. There are also a [sharp cutoff comparison](#a-sharp-cutoff-in-the-width-index) and a [liminf identity at almost every fixed allowance](#a-fixed-allowance-with-no-smoothing-of-the-partial-sums). Proving an absolute bound on the sums in (1) remains open.

## How low the constrained minima can go

Write $h_j$ for the least positive log Mahler measure of an algebraic unit through degree $2^j$, $g_j=\min(h_j,\tau)$ and $a_k=\lceil 7\log_2 k\rceil$. For large $k$, uniformly on $-4\le t\le5$,

~~~math
        g_k\le W_k(t)\le E_k(t)\le g_{k-a_k}+O(k^{-6}).              \tag{3}
~~~

The first inequality follows from the [all-prime lower bound (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) for $\tau<10^{-14}/144$. For the upper bound suppose $h_{k-a_k}<\tau$ and choose a unit $\alpha$ attaining it. It is not a square in its field, since a square root there would be a unit generating the same field with half the log measure. Thus $\xi^2=\alpha$ gives a degree two extension, $d=\deg\xi\le 2n/k^7$ and $\ln M(\xi)=h_{k-a_k}=H$.

Use the [prime reduction through twice the width](one-collision-at-the-original-prime-size-on-any-short-progression.md#upper-comparison) on $\xi$. The log discriminant is $O(d\ln(2d))=o(n)$, and the log absolute norms for nonzero binary differences through $2n$ are at most $d\ln(2n)+2nH<(n-1)\ln2$. This gives an eligible multiplier with the native partition at all required lengths. The even and odd positions split, so $2S_n(y^2)=S_{2n}(y)\le 2 S_n(y)$.

For $A=B_n(\xi)$ the [overlap injection (11)](guessing-the-block-readings-from-their-total.md#the-worst-overlap-and-one-count-at-zero) gives

~~~math
          M_n(y)\le 2\ln|A-A+A|-S_{2n}(\xi)\le 2d\ln(4n).
~~~

Indeed the triple sum is a translate of the readings with digits zero through three. Apply the embedding box upper bound to those readings, and the [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) at $2n$ with $\tau$ below its cutoff. The ordinary box upper bound gives $S_n(y)/n\le H+d\ln(2n)/n$, proving (3).

By the [height comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) uniform growth is equivalent to $`h_*=\lim_j h_j>0`$. Hence all $L_k(t)$ stay bounded in that case and tend to infinity uniformly in the other. In both cases $L_k(t)=O(\ln k)$ by the [degree estimate](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error), which gives $g_k\gg(\ln k/k)^3$.

## Moving an overlap bound between widths

Use $-2\le t\le3$ below. By the [transport theorem (2)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap), for all large $k$,

~~~math
 \begin{aligned}
     L_{k+1}(t)&\ge L_k(t),&
     L_{k+2}(t)&\ge L_k(t+1),
     \\ L_{k+1}(t)&\le L_k(t+1)+e_k,&
     e_k&=C/(k(\ln k)^3).
 \end{aligned}                                                       \tag{4}
~~~

Indeed use the theorem with factor four and a fixed constant covering all the indicated thresholds, since $2S_n-S_{2n}\le M_n$. Choose $\tau$ small enough for the fixed tolerances there. Whenever the right-hand minimum for a lower bound on $L$ is below the cap, move its partition forward to $2n$ or $4n$ bits. The maximum log overlap increases by a factor at most $3/2$, while $T_{k+1}/T_k\to2$ and $T_{k+2}/(2T_k)\to2$. The rate cannot increase by subadditivity. This proves the first line.

Conversely take a winner for $W_{k+1}(t)$ below the cap. Transfer it to $n$ bits. Monotonicity gives $M_n\le M_{2n}\le 2^tT_{k+1}\le 2^{t+1}T_k$. The rate increases by

~~~math
       \frac{2S_n-S_{2n}}{2n}\le\frac{M_n}{2n}\ll k^{-4}.
~~~

The second line follows on taking logs by (3). Cases with the relevant minimum capped are immediate. Thus at every $t\in[0,1]$,

~~~math
  L_{N+1}(t)-O(1)
       \le\sum_{k=3}^N D_k(t)
       \le L_{N+1}(t)+L_{N+2}(t)+O(1) .                             \tag{5}
~~~

Indeed $D_k(t)=L_k(t+1)-L_k(t)$ lies between the one-step increase minus $e_k$ and the two-step increase. This proves the first test in (1).

Under failure, (3) lets us tighten the forward tolerance to any fixed positive amount, since winning rates tend to zero. Thus for every $0<\eta<1$ and all sufficiently large $k$ depending on $\eta$,

~~~math
                L_{k+1}(t)\ge L_k(t+1-\eta).                        \tag{6}
~~~

Here $T_{k+1}/(2^{1-\eta}T_k)\to 2^\eta>1$.

## The square and the half width

For $\lambda_k=4\log_2(k/(k-1))$ we claim

~~~math
               E_k(t)\ge W_{k-1}(t-\lambda_k).                      \tag{7}
~~~

Indeed $2^{t-\lambda_k} T_{k-1}=2^t T_k/2$. For a winner below the cap apply the [independent split (6)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#detecting-an-independent-split-by-counting-at-the-square). At half width the square has exactly the original rate and half the log overlap. Transfer the partition to a prime of $n/2$ bits and take the square of the transferred multiplier. The order of that square is at least $n/2$, since the full transferred partition through $2n$ sites agrees with that of the nontorsion unit. This proves (7).

In the rest of the note a winning lift means one supplied by the transport theorem (2). There is equality whenever the earlier minimum is capped or some earlier winner has a lift $\alpha$ which is not a square in its own field. Indeed in the latter case take $\xi^2=\alpha$ as in (3). The log measure is at most the earlier rate, and the degree is twice the earlier degree. In the proof of the [transport estimate (4)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#why-no-extra-factor-survives) the bound on the degree of $\alpha$ is $O(T_{k-1})$, since the log overlap is bounded by a fixed multiple of $T_{k-1}$. This bound holds uniformly at a sufficiently small fixed cutoff by the same sequential argument as there. In particular $\deg\xi\cdot\ln(2n)=o(n)$. Reduction through $2n$ works as in (3). The independent split doubles both the log count and log overlap of the earlier winner, proving the reverse inequality.

The same conclusion holds if $-\alpha$ is not a square in the field. Complementing all odd bits gives an affine bijection of the readings at $\alpha$ and $-\alpha$. On two consecutive blocks this amounts to a bijection on each block value separately and a bijection on totals, so it preserves the maximum overlap too. Thus a strict inequality in (7) requires **both signs** of every winning lift to be squares in its field. The quotient of their square roots then puts a square root of $-1$ in the field, impossible for a field admitting any real embedding.

Under uniform growth there is equality in (7) for every sufficiently large $k$. If $`h_*\ge\tau`$ this follows from (3). Otherwise (3) gives $`W_{k-1}(t-\lambda_k)\to h_*>0`$. A square root of a winning lift inside its field would have log measure at most $`W_{k-1}(t-\lambda_k)/2<h_*`$.

Under failure, there are at most $O((\ln N)^2)$ indices through $N$ at which equality in (7) can fail for **any** $0\le t\le1$. Indeed put $j=k-1$. A square root in the field of the lift has degree at most $2^j$. Thus by (3) an exception requires

~~~math
            2h_j\le W_j(t-\lambda_k)
                       \le h_{j-a_j}+O(j^{-6}),
         \qquad h_{j-a_j}\ge (3/2)h_j
~~~

eventually. The last implication uses the degree lower bound. In summing $\ln(h_{j-a_j}/h_j)$ each log decrease of $h$ occurs $O(\ln N)$ times, and all the decreases together through $N$ cost $O(\ln N)$.

For the second test in (1), monotonicity in $t$ and (7) give

~~~math
           P_{k+1}(t)\ge L_{k+1}(t)-L_k(t).                          \tag{8}
~~~

In case of equality in (7) at $k+1$, the price is at most $L_{k+1}(t)-L_{k-2}(t)$ by $\lambda_{k+1}\le1$ eventually and (4) at $t-1$. Thus under uniform growth the sum is finite by telescoping. Under failure the common lower bound

~~~math
        \min\{D_k(t),P_{k+1}(t)\}
                \ge L_{k+1}(t)-L_k(t)-e_k                            \tag{9}
~~~

forces divergence. This proves all tests in (1), including their Abel versions by nonnegativity.

## The leading coefficient at the Abel boundary

Assume failure and put $F(z)=(1-z)\sum_{k\ge3} z^k L_k(0)$. We have $F(z)\to\infty$ by (3). Since $L_k(0)\le L_k(t)\le L_{k+2}(0)$ eventually for $0\le t\le1$, the same normalized sum with $t$ in place of zero is asymptotic to $F(z)$ uniformly. Shifting a series by one index therefore gives

~~~math
         \sum_{k\ge3} z^k\big(L_{k+1}(t)-L_k(t)\big)\sim F(z).
~~~

This and (9) give the lower bound even for the smaller price. For the upper bound, fix $0<\eta<1$. By (6), for all sufficiently large $k$ the integral of $D_k(t)$ over $[0,1]$ exceeds the integral of the one-step increase by at most

~~~math
 \begin{aligned}
  \int_0^1 \big(L_k(t+1)-L_k(t+1-\eta)\big)\,dt
     &\le\eta\big(L_k(2)-L_k(0)\big)
     \\ &\le\eta\big(L_{k+4}(0)-L_k(0)\big).
 \end{aligned}
~~~

The last step uses (4) twice. The Abel sum of this last bound is at most $\eta(z^{-4}-1)F(z)/(1-z)+O_\eta(1)$. Divide by $F(z)$, take a limit superior, then send $\eta$ to zero. This gives (2). All integrals are of finite step functions at individual indices and all the series in use converge absolutely for $0<z<1$ by (3).

One can also replace $F(z)$ in (2) by the Abel sum of the log decreases of the degree minima,

~~~math
              \sum_{k\ge4} z^k \ln(g_{k-1}/g_k).
~~~

Indeed the Abel mean of the absolute difference of $L_k(0)$ and $\ln(\tau/g_k)$ tends to zero. By (3) that difference is at most $\ln(g_{k-a_k}/g_k)+O(k^{-3})$ for large $k$, with partial sums $O((\ln N)^2)$ by the same counting of repetitions as after (7). Its arithmetic means tend to zero and so do its Abel means by summation by parts. A single shift then gives the assertion up to a bounded initial term.

## No full power substitution at any winning lift

There is a restriction at every sufficiently late $W_k(t)$ below the cap for $0\le t\le1$. With $\tau$ sufficiently small, for every winner and its lift $\beta$ the positive exponents in its minimal polynomial have gcd one. Equivalently

~~~math
                 [\mathbb Q(\beta):\mathbb Q(\beta^q)]\lt q
                          \qquad\text{for every integer }q\ge2.       \tag{10}
~~~

The [field equivalence](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#the-integer-controlling-all-exceptions) follows by substitution in the minimal polynomial. In particular an actual winner must have $S_n(y^2)>3S_n(y)/2$, and this ratio tends to two when its rate tends to zero. Thus $P_k(t)>0$ whenever the cap is inactive at $W_k(t)$, even though the size of the price is undetermined.

To prove (10), work along any sequence of winners with $k\to\infty$ and $S_n(y)/n\to0$. Put $H=\ln M(\beta)$ and $X=S_n(y)-nH$. By [transport (2)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap), $M_n(y)\sim X$ and the full gcd at $n$ has log measure $H$. For all integers $q\ge2$, including growing ones, the [later-width estimate (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) and [continuation bound (1)–(2)](counting-word-growth-at-all-integer-ratios.md#a-lower-bound-for-the-increase) give

~~~math
 \begin{aligned}
        S_{qn}(\beta)&\le qnH+X+o(X)(1+\ln q),
        \\ S_{2qn}(\beta)&\ge 2qnH+X-o(X).
 \end{aligned}
~~~

Since the rate at $qn$ is at most that at $n$, the [overlap comparison (26)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps) applies uniformly at $qn$. Thus $M_{qn}(\beta)\le X+o(X)(1+\ln q)$.

If the relative degree is $q$, put $\gamma=\beta^q$. Independence of the $q$ classes over the field of $\gamma$ gives

~~~math
         S_n(\gamma)=S_{qn}(\beta)/q,\qquad
         M_n(\gamma)=M_{qn}(\beta)/q .
~~~

The $q$ classes can choose maximizing totals independently, since each block has length $qn$. Now $(1+\ln q)/q$ is bounded and $1/q\le1/2$. Consequently

~~~math
            S_n(\gamma)\le nH+(1/2+o(1))X,\qquad
            M_n(\gamma)\le(1/2+o(1))X.
~~~

Both quantities are strictly smaller than at the winner. These inequalities hold at **the original prime** with multiplier $y^q$, because $\ln M(\gamma)=H$ and $\deg\gamma=\deg\beta/q$. Every nonzero binary difference through $2n$ has log absolute norm at most $\deg\gamma\cdot\ln(2n)+2nH=o(n)$ there. This also guarantees order at least $n$. We obtain an admissible improvement, a contradiction. The sequential argument gives the fixed cutoff assertion.

The exclusion concerns a full substitution. It leaves open degree drops by factors strictly between one and $q$.

## A sharp cutoff in the width index

We can also keep the leading coefficient one with an abrupt stop at $N$. Use an exponentially weighted range of log allowances. Set

~~~math
 \begin{aligned}
       b_k&=\log_2\ln k,\qquad w(t)=2(\ln 2)4^{-t},
       \\ J_N&=\int_0^{b_N}w(t)L_{N+1}(t)\,dt,\qquad
       C_N=\sum_{k=3}^N \int_0^{b_k}w(t)D_k(t)\,dt .
 \end{aligned}
~~~

**Sharp cutoff theorem.** Under failure of uniform growth,

~~~math
                       \boxed{C_N\sim J_N\longrightarrow\infty .}     \tag{11}
~~~

The same holds with the smaller of $D_k(t)$ and $P_{k+1}(t)$ inside $C_N$. Under uniform growth both $C_N$ and $J_N$ stay bounded. In particular a fixed proportional shortfall in $C_N$ compared with $J_N$ along any unbounded sequence would suffice to prove uniform growth. The sharp cutoff statement uses no hypothesis on ratios such as $L_{N+2}(0)/L_N(0)$.

To prove this, the comparisons (4), (7)–(9) hold on $0\le t\le b_k$ for all sufficiently large $k$, with $e_k$ enlarged to $C/(k(\ln k)^2)$. Indeed the largest overlap budget needed at $k$ and nearby indices is $O(T_k\ln k)$, which still satisfies the loss inequality of [transport (1)](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap), since $R(2^k)\gg(\ln k/k)^3$. The absolute increase in the backward rate is now $O(k^{-4}\ln k)$. In (7) only the inequality is needed. Under failure (6) also holds uniformly on this interval, by monotonicity of $W_k$ and (3) at zero.

Put $I_k(t)=L_{k+1}(t)-L_k(t)$ and choose $k_0$ sufficiently large for these fixed comparisons. For any $t\ge0$ the first index in the range of integration after this start is

~~~math
              r(t)=\max\{k_0,\lceil\exp(2^t)\rceil\}.
~~~

Thus summing the integrals of $I_k$ from $k_0$ to $N$ gives $J_N+O(1)$. The initial term is bounded since $L_j(t)\ll 1+\ln j$ for all $t$ by the unrestricted lower bound, and $`\int_0^\infty w(t)(1+2^t)\,dt<\infty`$. This proves the lower bound $J_N-O(1)$ for either price by (9). Under uniform growth use $D_k(t)\le L_{k+2}(t)-L_k(t)$ from (4) and telescope twice at each $t$ to see boundedness.

Assume failure. Then $J_N\to\infty$ by (3) at zero. We can discard the top strip $b_k-1<t\le b_k$ at bounded total cost in $C_N$. Indeed for fixed $t$ these indices are between $r(t)$ and $\lceil\exp(2^{t+1})\rceil$, apart from finitely many initial indices. The two-step upper bound on $D_k$ again telescopes, giving $O(1+2^t)$ even for the whole strip at that $t$.

Fix $0<\eta<1/8$. For $0\le t\le b_k-1$ and all sufficiently large $k$, (6) gives

~~~math
    D_k(t)\le I_k(t)+L_k(t+1)-L_k(t+1-\eta).
~~~

Integrating the last difference with weight $w$ costs at most

~~~math
                     8\eta\int_0^{b_k}w(t)D_k(t)\,dt .
~~~

Indeed a jump of $L_k$ at $x$ can contribute to the last difference only for $1-\eta\le x\le b_k$, on a set of $t$ of length at most $\eta$ with $w(t)\le4w(x)$. The same jump contributes to $D_k(t)$ for $\max(0,x-1)\le t<x$, an interval of length at least $1/2$ where $w(t)\ge w(x)$. This proves the estimate by adding the jumps.

Since $I_k$ is nonnegative from $k_0$ on, we get $C_N\le J_N+8\eta C_N+O_\eta(1)$. Divide by $J_N$ and then send $\eta$ to zero. Together with the lower bound this proves (11) for both prices, including when the last few widths carry a large part of the total.

## A fixed allowance with no smoothing of the partial sums

Here is a consequence using only ordinary finite sums at a **single** $t$. Write

~~~math
     B_N(t)=\sum_{k=3}^N D_k(t),\qquad
     A_N(t)=\sum_{k=3}^N\min\{D_k(t),P_{k+1}(t)\}.
~~~

If uniform growth fails then, for Lebesgue almost every $t\in[0,1]$,

~~~math
 \boxed{\displaystyle
    \liminf_{N\to\infty}\frac{B_N(t)}{1+L_{N+1}(t)}
      =\liminf_{N\to\infty}\frac{A_N(t)}{1+L_{N+1}(t)}=1.}           \tag{12}
~~~

In fact both ratios tend to one along the same subsequence independent of $t$, outside one null set. The denominator may also be replaced by $1+L_N(0)$. Thus to prove uniform growth it suffices, for example, to prove a strict excess above one in the first limit inferior on a set of positive measure. The argument does not identify a particular $t$ in the full-measure set.

Indeed put $l_N=L_N(0)$. Equation (9) and monotonicity give, uniformly on $[0,1]$,

~~~math
           B_N(t)\ge A_N(t)\ge L_{N+1}(t)-O(1)\ge l_N-O(1).
~~~

Since $l_N\to\infty$ and $l_N=O(\ln N)$, arbitrarily large $N$ have $l_{N+4}/l_N$ arbitrarily close to one. Otherwise iteration in steps of four would force exponential growth. Choose a sequence along which this ratio tends to one. By (4), $l_N\le L_{N+1}(t)\le l_{N+3}$ there for large $N$.

Sum the integrated estimate used in (2) only up to $N$. For each fixed $0<\eta<1$ we obtain

~~~math
              \int_0^1 B_N(t)\,dt
                   \le l_{N+3}+4\eta l_{N+4}+O_\eta(1).
~~~

The four endpoint terms come from summing $l_{k+4}-l_k$. Divide by $l_N$ along the chosen sequence, then let $\eta$ decrease to zero. The uniform lower bound now gives convergence in mean absolute difference to one for both ratios with either denominator. Pass to a common subsequence on which the integrals of the absolute differences sum to a finite number. The sum of the absolute differences is then finite almost everywhere. This proves convergence there along that subsequence, and the uniform lower bound for all late $N$ proves (12).


In particular, in the failure case, for almost every fixed $t$ the prices at individual indices satisfy

~~~math
 \liminf_{N\to\infty}
     \frac{\sum_{k=3}^N |D_k(t)-(L_{k+1}(t)-L_k(t))|}
          {1+B_N(t)}=0 .                                             \tag{13}
~~~

Indeed the negative parts of the differences inside the absolute values have bounded sum by (4), and the signed sum telescopes to $B_N(t)-L_{N+1}(t)+L_3(t)$. Use the subsequence above. This also gives a test based entirely on the individual comparisons. If on a positive-measure set of fixed allowances the indices with

~~~math
           L_{k+1}(t)-L_k(t)\le (1-\delta)D_k(t)
~~~

carry at least a fixed positive fraction of $1+B_N(t)$ in total $D_k(t)$ for every sufficiently large $N$, for some $\delta>0$, uniform growth follows. Forcing such a discrepancy is open.
