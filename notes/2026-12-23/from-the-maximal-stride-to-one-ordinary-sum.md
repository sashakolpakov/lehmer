# From the maximal stride to one ordinary sum

The [jump test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-two-abel-kernels) looks at changes in the largest passing stride. Here we estimate ordinary binary counts **on the inputs attaining that maximum**. The conclusion under failure is an upper bound on an Abel mean. A positive lower bound along any sequence tending to the boundary would suffice for uniform exponential growth.

## A test stated in finite groups

Let $B=2^n$, $\lambda=(\ln2)/150$. Take primes $`2^{B^3}<p\le 2^{B^6}`$ and $x$ of order at least $`\lceil\log_2 p\rceil`$ modulo $p$. On a binary word of length $L$ take the array

~~~math
       \left(\sum_{0\le a+ij\lt L,\ j\ge0} b_{a+ij}x^j\bmod p
                           \right)_{1\le i\le s,\ 0\le a\lt i}.
~~~

Let $`S_s(L)`$ be the natural log of the number of distinct arrays. Put $`T_n`$ equal to the largest $t\le B$ for which $`S_t(B)\le\lambda B`$ at some input. If none pass put $`T_n=0`$. Where $`t=T_n>0`$ define

~~~math
     W_n=\max_{\substack{p,x\\ S_t(B)\le\lambda B}}
          \frac{S_1(\lceil B/t\rceil)}{\lceil B/t\rceil} .
~~~

Use $`W_n=\ln2`$ at $`T_n=0`$, and put $`U_n=\max(1,T_n)`$. This looks for the **largest** ordinary growth among the maximizing inputs.

**Theorem.** Unconditionally,

~~~math
                 \boxed{\displaystyle
             \sum_{n\le N} \frac{U_n W_n}{\ln^2(2U_n)}\ll N .}                      \tag{1}
~~~

If uniform growth fails then for every fixed $`0\le\gamma<1`$,

~~~math
 \boxed{\displaystyle
  \lim_{N\to\infty}\frac1N\sum_{n\le N} U_n^\gamma W_n
       =\lim_{z\uparrow1}(1-z)\sum_{n\ge1} U_n^\gamma W_n z^n=0.}    \tag{2}
~~~

If uniform growth holds, the lower limits in (2) are strictly positive. Thus it suffices to show a positive **upper** limit for either expression, even with a single choice of maximizing input per index. Equivalently, it suffices that for some $`0\le\gamma<1`$ and $c>0$ the inequality $`W_n\ge c/U_n^\gamma`$ holds on a set of positive upper density. In fact under failure the fraction of such indices goes to zero by (2).

There is a sharper conclusion at the original length $B$. Among the inputs passing at $`t=T_n>0`$ take only those minimizing $`S_t(B)`$. For **any** choice among these ties put $`C_n=t S_1(B)/B`$, and put $`C_n=0`$ if $`T_n=0`$. Then

~~~math
 \boxed{\displaystyle
    \lim_{N\to\infty}\frac1N\sum_{n\le N} C_n
       =\lim_{z\uparrow1}(1-z)\sum_{n\ge1}C_n z^n
       \begin{cases}
         =\lambda &\text{under failure of uniform growth},
         \\ \lt\lambda &\text{under uniform growth}.
       \end{cases}}                                                   \tag{2a}
~~~

The proof bounds the mean absolute error of replacing the minimum joint rate by $`C_n`$. The tie rule gives the strict upper bound in the bounded case. The [estimate for every maximizing input](the-ordinary-rate-at-every-maximizing-input.md) removes this rule under failure. The short counts in (1) and (2) allow **all** maximizing inputs.

Uniform growth here concerns the ordinary sums at **all** sufficiently large primes and all multipliers of order at least $`\lceil\log_2 p\rceil`$, on words of that length. We use its [equivalence to boundedness of the nondecreasing count](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#concatenation-removes-the-delay), together with $`T_n\ll(n/\ln n)^3`$ for large $n$.

## A simultaneous finite estimate

Take $`t=T_n\ge1`$ and any passing input at $t$. Write

~~~math
        n^+=n+\lceil10\log_2(n+2)\rceil,\qquad
        M=T_{n^+}+1 .
~~~

We will show, uniformly for every $1\le s\le t$ and every $\lceil sB/t\rceil\le L\le B$,

~~~math
      \boxed{\displaystyle
           \frac{S_s(L)}{L}\ll \frac s t+
                            \frac{T_{n^+}-t}{t}+n^{-3}.}             \tag{3}
~~~

In particular the ordinary bound holds at all lengths from $\lceil B/t\rceil$ through $B$ on the original input. The constant in (3) is absolute. The key is to reach stride one with **bounded total loss** even when the number of successive row decompositions grows.

For $M/t\ge3/2$ the estimate follows from $`S_s(L)\le L\ln2`$ since $`(s+T_{n^+}-t)/t\ge(M-t)/t`$. Take $`M/t<3/2`$ and $n$ sufficiently large. By the [lifting theorem](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) the input gives a monic minimal polynomial $P$ of a nontorsion unit with degree $d$ and log measure $H$ satisfying

~~~math
      dt(t+1)/2\le B/150,\qquad tH<\lambda .
~~~

For $s,L$ under consideration the array count is exactly the binary remainder count modulo $`Q_s(P)=\prod_{i\le s}P(X^i)`$. Write $`S_s(P,L)`$ for that log count over the integers, defined now for all lengths. Concatenation makes it subadditive in $L$ and extending by zero makes it nondecreasing.

Every nontorsion unit of degree at most $B$ and log measure $`h<\ln2`$ satisfies

~~~math
                    Mh\ge\lambda-O(n^{-3}).                          \tag{4}
~~~

Indeed [apply the upper bound at the later width](where-prediction-fails-at-a-maximizing-stride.md#a-lower-bound-on-the-log-measure-at-any-pass) to this unit. Its degree fits there and $M$ fails everywhere. In particular

~~~math
              0\le\lambda-tH\le
                  \lambda(M-t)/M+O(n^{-3}).                         \tag{5}
~~~

## Degree losses at prime exponents

Here each powering step uses a prime $q$. If a root $\alpha$ of $P$ has $`e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$ with $`1<e_q<q`$, put $N$ equal to its relative norm and choose integers $a,b$ with $`ae_q+bq=1`$. Then $\beta=N^a(\alpha^q)^b$ belongs to $\mathbb Q(\alpha^q)$ and $\beta^q=\alpha^q$. It generates that field, is a nontorsion unit, and has log measure $`H/e_q`$, since its absolute logarithmic height equals that of $\alpha$. This contradicts (4) by $`MH/e_q<3\lambda/4`$.

If $`e_q=q`$ we have $`P(X)=P_q(X^q)`$ by divisibility and degree, with $`P_q`$ the minimal polynomial of $\alpha^q$. Its log measure is again $H$. Repeat as long as there is such a prime. The degree drops at every step and (4) still applies. This yields

~~~math
                     P(X)=P_0(X^e),\qquad 1\le e\le d ,
~~~

where raising a root of $`P_0`$ to any prime exponent preserves degree. No assertion about composite powers is needed.

At lengths divisible by $e$ there is an exact count

~~~math
                  S_s(P,eL)=e S_s(P_0,L).                           \tag{6}
~~~

Indeed $`Q_s(P)(X)=Q_s(P_0)(X^e)`$ and the $e$ residue lists read independently. We will round the length just once, so no divisibility of $B$ by $e$ is required.

## One prime step

For $u\le t$ write
$`\Delta_u(l)=S_u(P_0,l)/l-uH`$.
Take a prime $q\le u$ with $quH\le1/50$ and put $v=\lfloor u/q\rfloor$. For all integers $l\ge1$ we claim

~~~math
                 \boxed{\displaystyle
           \Delta_v(l)\le\frac q{q-1}\Delta_u(ql).}                  \tag{7}
~~~

Interlace $q$ words of length $l$ as $`\sum_{c=0}^{q-1}X^c f_c(X^q)`$. The factors at strides divisible by $q$ give all $q$ remainders modulo $`Q_v(P_0)`$ separately. In rows $1,\ldots,q-1$ keep one word per such remainder. After decoding those rows, subtract them. Row zero is now read modulo

~~~math
       F=Q_v(P_0)\prod_{\substack{1\le i\le u\\ q\nmid i}} P_{0,q}(X^i),
~~~

where $`P_{0,q}`$ is the minimal polynomial of the $`q`$th power of a root of $`P_0`$. Indeed for $q\nmid i$ taking $`q`$th powers maps the roots of $`P_0(X^i)`$ bijectively to those of $`P_{0,q}(X^i)`$ by degree preservation and coprimality. The listed factors are pairwise coprime by distinct absolute heights, since $`H/(j\deg P_0)`$ cannot equal $`qH/(i\deg P_0)`$ for $q\nmid i$. Thus $\ln M(F)=(v+q(u-v))H\le1/50$.

The [contracting volume bound](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives at least $l\ln M(F)$ in log support on row zero. The contracting roots are taken together, with cyclic vector one. Consequently

~~~math
        S_u(P_0,ql)\ge(q-1) S_v(P_0,l)+l(v+q(u-v))H .
~~~

After subtracting the full measure term this is (7).

## Reaching a prescribed smaller stride

Start with $Q=1$ and $u=t$. Maintain $u=\lfloor t/Q\rfloor\ge s$. Stop as soon as $`u<2s`$. Otherwise set $k=\lfloor u/s\rfloor\ge2$.

* If $k>2Q$, take a prime $`Q<q\le2Q`$.
* If $k\le2Q$, take a prime $`k/2<q\le k`$.

These primes exist by Bertrand's postulate, including $q=2$ when required. Replace $Q$ by $qQ$ and $u$ by $\lfloor u/q\rfloor$. This preserves the stated invariant, and the second case is always the last step since $`u<(k+1)s\le2qs`$ before the replacement. At each step $`quH\le2tH<1/50`$. The cumulative factor in (7) is bounded absolutely,

~~~math
           \prod_{\rm steps}\frac q{q-1}
             \le 2\exp\left(\sum_{\rm first\ case}\frac1Q\right)
             \le 2\exp(2) .                                         \tag{8}
~~~

Here the $Q$ in the sum is taken before each replacement, so it at least doubles from one term to the next. The final product of the primes satisfies $`t/(2s)<Q\le t/s`$.

Set $l=\lceil B/(eQ)\rceil$, $N=eQl$. Since $`B\le N<B+eQ`$, monotonicity, (6) and the cost of the added bits give

~~~math
 \begin{aligned}
     \Delta_t(Ql)
         &=S_t(P,N)/N-tH
         \\ &\le \lambda-tH+(eQ/B)\ln2
           \ll (M-t)/M+n^{-3}+1/t ,
 \end{aligned}
~~~

using (5) and $eQ\le dt\le B/(75(t+1))$. Iteration of (7) at the successive integer lengths from $Ql$ down to $l$, with (8), now gives

~~~math
        S_s(P,el)/(el)\le S_u(P_0,l)/l
            \ll s/t+(M-t)/M+n^{-3}.
~~~

Indeed $`u<2s`$ and $H\le\lambda/t$. Finally $`sB/t\le el<2sB/t+e\le3sB/t`$. For $L\le el$ in (3) use monotonicity, and for $L>el$ use concatenation into $\lceil L/(el)\rceil$ blocks. This proves (3).

In particular when the full count nearly pays its measure term, (7) gives an estimate without a length rounding cost at the original width. For the compressed polynomial, apply (7) starting at $QB$ and ending at $B$ with $s=1$. By concatenation,

~~~math
 \frac{S_1(P_0,B)}B-H
           \le 2\exp(2)\left(\frac{S_t(P_0,B)}B-tH\right).          \tag{9}
~~~

The same inequality holds for $P$ itself. Apply (9) at each of the $e$ lengths in the split of $[0,B)$ into residue classes modulo $e$, multiply by the corresponding length and add. Both counts split exactly by the same argument as (6). There is no logarithmic loss in $t$ here.

## The logarithmic weight

Put $`t'=T_{n^+}`$. For $`t=T_n\ge1`$ let $\delta=\min(1,(t'-t)/t)$. We claim

~~~math
      W_n\ll \frac1t+\min(1,n/t)\delta .                            \tag{10}
~~~

First (3) and the trivial upper bound give $`W_n\ll 1/t+\delta`$, since $n^{-3}\ll1/t$. For the other estimate take an arbitrary maximizing input. When $t\ge2$ put $D=dt(t+1)/2$. By the [additive rank estimate (3)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#back-to-every-successful-input),

~~~math
           D/B\ll S_t(B)/B-tH\le\lambda-tH
                   \ll 1/t+\delta.
~~~

Here (4) suffices on every input, including when $M/t\ge3/2$. Packing ordinary sums in the embeddings as in [the upper bound (4)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives $`S_1(L)\le LH+d\ln(8L)`$. At $L=\lceil B/t\rceil$ this gives

~~~math
          S_1(L)/L\ll 1/t+(n/t)(1/t+\delta).
~~~

Use this for $t\ge n$, and use the first estimate otherwise. The case $t=1$ is immediate. This proves (10).

For a fixed endpoint $N$ let

~~~math
       F_N(v)=\int_1^v\frac{\min(1,N/y)}{\ln^2(2y)}\,dy
                     \qquad(v\ge1).
~~~

The supremum is $O(N/\ln(2N))$ by splitting the integral at $\sqrt N,N$. For $n\le N$ and $t\ge1$ integrate from $t$ to $\min(2t,t')$ to obtain

~~~math
 \frac{t\,\min(1,n/t)\delta}{\ln^2(2t)}
                   \ll F_N(t')-F_N(t).
~~~

Thus for all indices, including $t=0$,

~~~math
     \frac{U_n W_n}{\ln^2(2U_n)}
           \ll 1+ F_N(U_{n^+})-F_N(U_n).
~~~

By monotonicity each increment occurs at most $`\lceil10\log_2(N+2)\rceil`$ times on summing through $N$. The bound on the supremum now proves (1).

Under failure $`U_n\to\infty`$. Multiplying the summands of (1) by any nonnegative function of $`U_n`$ tending to zero gives an average tending to zero, by splitting off any fixed initial segment. This proves the first limit in (2), even with $`U_n^\gamma`$ replaced by any nonnegative $`o(U_n/\ln^2(2U_n))`$. The second follows from

~~~math
     (1-z)\sum_{n\ge1}a_n z^n
       =(1-z)^2\sum_{N\ge1} z^N\sum_{n\le N}a_n .
~~~

If $`T_n`$ stabilizes at a positive $t$, (4) gives $H\ge(\lambda-o(1))/(t+1)$ on every maximizing input. The ordinary volume lower bound gives $`W_n\ge H`$ by lifting at the shorter length. If it stabilizes at zero the convention gives the desired bound directly.

## A full-length count with a specified tie rule

Let $`J_n`$ be the minimum of $`S_t(B)/B`$ among inputs passing at $`t=T_n`$, with zero at $t=0$. For the same $`C_n`$ as in (2a) we show

~~~math
             \boxed{\displaystyle
         \sum_{n\le N}|C_n-J_n|\ll \sqrt N\ln^2(2N).}               \tag{11}
~~~

Let $`h_n`$ denote the least positive log measure of an algebraic unit of degree at most $2^n$ **in this section**, and $`r_n=\lambda/h_n`$. The degree bound gives $`r_n\ll n^3`$ and $`r_n`$ is nondecreasing. Take $`m=n-\lceil20\log_2(n+2)\rceil`$ for sufficiently large $n$. For $t\ge1$ the selected unit satisfies

~~~math
                  h_n\le H\le J_n/t\le h_m+O(n^{-12}).               \tag{12}
~~~

For the upper bound apply the prime construction at width $B$ to a unit attaining $`h_m`$ if $`h_m<\ln2`$. The normalized cost per stride is at most

~~~math
              h_m+\frac{2^m(t+1)}{2B}\ln(8B)\le h_m+O(n^{-12}).
~~~

If the constructed input fails, its cost exceeds $\lambda/t$ and still bounds $`J_n/t`$ from above. If $`h_m\ge\ln2`$ the claim is immediate. The lower estimate on $`J_n/t`$ follows by volume. This continuous comparison avoids paying for one additional integer stride in (4).

Write $`\eta=J_n-tH\ge0`$. Since $`t h_n\le\lambda`$ and $`J_n\le\lambda`$, (12) implies

~~~math
              \eta\ll \min(1,\ln(r_n/r_m))+n^{-9}.                   \tag{13}
~~~

Indeed for $`r_n/r_m\le 3/2`$ use $`t(h_m-h_n)\le\lambda(r_n/r_m-1)`$, and otherwise the trivial bound suffices.

Set $`E=S_1(B)/B-H\ge0`$. For $t=1$ the difference in (11) vanishes. For $t\ge2$, rank and packing as in (10) give

~~~math
                         t E\ll(n/t)\eta .
~~~

If $`r_n/r_m\le3/2`$, each unit after stripping full prime substitutions has measure $`H\le(3/2)h_n+O(n^{-12})<2h_n`$. Thus partial degree loss at a prime is impossible by the norm argument above, since the smaller unit would have degree at most $B$. Consequently (9) gives $E\ll\eta$ at this input. If $`r_n/r_m>3/2`$, use $E\le\ln2$ instead. In both cases

~~~math
      |C_n-J_n|\le t E+\eta
        \ll(1+\min(t,n/t))\big(\ln(r_n/r_m)+n^{-9}\big).
~~~

Use $\min(t,n/t)\le\sqrt n$. The sum of the logarithms through $N$ is $O(\ln^2(2N))$ by counting each increment of $`\ln r_n`$ at most $O(\ln N)$ times. This proves (11).

If $`T_n\to\infty`$ then $`J_n\to\lambda`$ in mean absolute difference. Indeed (4) gives
$`0\le\lambda-J_n\ll 1/t+\ln(U_{n^+}/U_n)+n^{-3}`$ for $t\ge1$. The log terms again sum to $O(\ln^2(2N))$. If $`T_n`$ stabilizes at $`t_{\infty}>0`$, (12) gives $`J_n\to t_{\infty} h_{\infty}`$, where $`h_{\infty}=\lim h_n`$. The [strict passage criterion](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#concatenation-removes-the-delay) gives $`t_{\infty}h_{\infty}<\lambda`$. Stabilization at zero gives $`J_n=0`$. This proves (2a) by (11) and the same summation identity used in (2). In fact in the bounded case the ordinary rates converge pointwise after multiplication by $t$, by (12) and (9) for large $n$.

The remaining issue is to force the Abel limit in (2a) strictly below $\lambda$, or a positive upper limit in (2). The estimates still permit ordinary rates of order $`1/T_n`$ with unbounded $`T_n`$.
