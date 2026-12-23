# The exceptional traces in one cyclic quotient

At prime period, a small binary support can persist along many generators of the same cycle. In the full cyclic quotient attached to a fixed unit we classify **every** generator of small support. This gives a count with bounded error at fixed rates. Near the minimum we determine the first growing list of support sizes, including their logarithmic corrections.

## A finite consequence

Let $q$ be an odd prime. Use any integer $2\le b\le 2^q$ coprime to $q$ and any $y$ modulo $b$ for which $`\Psi_q(y)=0\bmod b`$, where $`\Psi_q`$ is the minimal polynomial of $2\cos(2\pi/q)$. Use the trace recurrence

~~~math
 C_0=2,\qquad C_1=y,\qquad C_{i+1}=y C_i-C_{i-1}.
~~~

The sequence has period $q$, and $`C_{-i}=C_i`$. Indeed the free quadratic algebra over $\mathbb Z/b$ with $Z^2-yZ+1=0$ has $`\Phi_q(Z)=Z^{(q-1)/2}\Psi_q(y)=0`$, and $`C_i=Z^i+Z^{-i}`$. At any prime dividing $b$ the roots of this quadratic have order $q$. Thus $`C_a=C_{a'}`$ holds exactly when $a=\pm a'\bmod q$, by comparing their unordered pairs of inverse roots after reduction at one such prime.

Take one $a$ from each sign pair. With the same $b,y$ at both lengths, put

~~~math
 \begin{aligned}
   S_m(a)&=\ln\left|\left\{\sum_{i=1}^m e_i C_{ai}\bmod b:
                                             e_i\in\{0,1\}\right\}\right|,
   \\ V_m&=\min_a S_m(a),\qquad
   D_m=|2V_m-V_{2m}|+\ln\ln m .
 \end{aligned}
~~~

Use $`m=\lfloor\log_2 q\rfloor`$ for the following test. Uniform exponential growth means that at every sufficiently large $n$-bit prime and every multiplier of order at least $n$ the log number of ordinary binary sums of its first $n$ powers is at least $cn$ for an absolute $c>0$.

**Theorem.** If uniform exponential growth fails, then for every fixed $w>0$ one can choose $b,y$ at **every sufficiently large prime** $q$ so that $`V_m\le wm`$ and

~~~math
       \frac1{\sqrt m}\#\{a:S_m(a)\le V_m+\sqrt m\,D_m\}
                  \longrightarrow 2\quad\text{or}\quad+\infty .      \tag{1}
~~~

In fact a single sequence of inputs works simultaneously for all fixed $`0<\theta<1`$ with $\sqrt m$ replaced in both places by $m^\theta$ and $2$ replaced by $1/(1-\theta)$.

Consequently, for one fixed $w>0$, a bound strictly below $2$ on the liminf over prime $q$ of the maximum ratio in (1) subject to $`V_m\le wm`$ would prove uniform growth. Take an empty maximum as zero. Conversely, under uniform growth some small fixed $w$ makes the maximum empty eventually. Indeed projection to any prime $p\mid b$ cannot increase support and gives one of the [prime trace tests (1)](a-binary-trace-at-prime-order.md). At this prime the order $q$ roots are sent to themselves or their inverses by Frobenius, giving $p\equiv\pm1\bmod q$. The strict bound remains open.

## The quotient and the list of small supports

Fix a nontorsion reciprocal algebraic unit $\alpha$ of degree $2d$, with $H=\ln M(\alpha)$ positive and less than $10^{-3}$. Assume $H$ is minimal among nontorsion units of degree at most $2d$, with this degree least among ties. Let $\nu$ be the number of conjugates of $\alpha$ on the unit circle. Write $\tau=\alpha+\alpha^{-1}$ with minimal polynomial $Q$. Take

~~~math
             b=\max_{y\in\mathbb Z}\gcd(Q(y),\Psi_q(y))
~~~

and a maximizing $y$. By the [cyclic quotient estimate (7)](a-binary-trace-at-prime-order.md#one-trace-for-each-prescribed-prime-period), these are admissible inputs at all sufficiently large prime $q$ and

~~~math
                          2\ln b=qH+o_\alpha(q).                      \tag{2}
~~~

Through (9) we assume that $q$ tends to infinity through primes, $m\to\infty$ and $m\ln m=o(q)$. In particular the argument needs no rate in (2). The last section treats lengths up to a fixed positive fraction of the period.

**Classification.** For all large inputs every step with $`S_m(a)\le10^{-3}m`$ has a unique representation up to sign

~~~math
          a=\pm r/k\bmod q,\qquad (r,k)=1,\qquad
          1\le k\le2m,\qquad 0\lt rH<1/100.                              \tag{3}
~~~

For every fraction in (3) the partition of the binary words by equality of trace sums is exactly the partition over the algebraic numbers at $\beta^k=\alpha^r$, using $\beta^i+\beta^{-i}$. Uniformly over these fractions,

~~~math
    \boxed{\displaystyle
      S_m(r/k)=m rH+\frac{k\nu}{2}\ln(2+m/k)+O_\alpha(k).}             \tag{4}
~~~

We also obtain, for absolute $`c_0>0`$,

~~~math
                      S_m(r/k)\ge m rH+c_0 k-O_\alpha(1).             \tag{5}
~~~

### A short fraction from one collision

Take the centered representatives of $ia\bmod q$ for $0\le i\le m$. Partition them into four consecutive intervals of lengths at most $\lceil q/4\rceil$. In an interval containing at least $(m+1)/4$ points, subtract the point of **least time index** from the others. This gives at least $m/5$ different indices $1\le i\le m$ with $ia\bmod q$ represented by $`j_i`$ of absolute value at most $q/4$ for large $m$. The $`|j_i|`$ are different and positive since $`2m<q`$.

At a step with $`S_m(a)\le10^{-3}m`$ two different words supported on these indices must agree. There is a nonzero Laurent polynomial

~~~math
                F(X)=\sum_i c_i(X^{j_i}+X^{-j_i}),\qquad
                c_i\in\{-1,0,1\},\qquad F(Z)=0 .
~~~

The order $\mathbb Z[\alpha]$ surjects onto the free quadratic algebra above by $\alpha\mapsto Z$, since the minimal polynomial of $\alpha$ is $X^d Q(X+X^{-1})$. A nonzero element in the kernel has absolute norm at least $b^2$, the index of the kernel. After multiplying $F$ by a monomial to remove negative exponents, its degree is at most $q/2$. The log absolute norm at $\alpha$, if nonzero, is at most $`2d\ln(2m)+qH/2<2\ln b`$ by (2). Hence $F(\alpha)=0$.

Fix a conjugate $\rho$ of $\alpha$ with $`|\rho|>1`$ and an integer $R$ with $`|\rho|^R>2`$. If all successive exponents in the support of $F$ were spaced by at least $R$, the largest term at $\rho$ would dominate all the others by the geometric series. Thus two signed indices give $ka=\pm r\bmod q$ for $1\le k\le 2m$ and $1\le r\le R$. Cancel their common divisor. This bound is independent of the unknown remainder in (2).

### Transfer for every bounded numerator

For every positive integer $r$, $\mathbb Q(\alpha^r)=K=\mathbb Q(\alpha)$. Otherwise the norm of $\alpha$ down to that smaller field is a unit of smaller degree and log measure at most $H$ by taking products over fibers of embeddings. It is nontorsion since its $`r`$th power is $(\alpha^r)^{[K:\mathbb Q(\alpha^r)]}$. This contradicts minimality. In particular $\alpha^r$ has log measure $rH$ and $\nu$ neutral conjugates.

Let $(r,k)=1$, $\beta^k=\alpha^r$ and $e=[K(\beta):K]$. The unit $`\gamma=N_{K(\beta)/K}(\beta)`$ satisfies $\gamma^k=\alpha^{re}$. Bézout gives a unit $\mu\in K$ with $\mu^k=\alpha^{\gcd(k,re)}$ by multiplying suitable powers of $\gamma$ and $\alpha$. Its log measure is at most $H\gcd(k,re)/k$ by summing over the embeddings of $K$. Minimality forces $k\mid e$, so $e=k$. Thus the minimal polynomial of $\beta$ is $`P_r(X^k)`$ with $`P_r`$ the minimal polynomial of $\alpha^r$. It has degree $2dk$, log measure $rH$ and $k\nu$ neutral roots.

Choose the sign of $a$ so that $ka=r\bmod q$. The order $\mathbb Z[\beta]$ maps to the quadratic algebra by $\beta\mapsto Z^a$, since $`P_r(Z^r)=0`$. This map is onto since $Z$ has order $q$. Now every difference of two trace words, after multiplication by $X^m$, has degree at most $2m$ and coefficient one-norm at most $2m$. For bounded $r$ and $k\le2m$, a nonzero evaluation at $\beta$ has log absolute norm at most

~~~math
                    2dk\ln(2m)+2mrH=o(q)<2\ln b .
~~~

It therefore remains nonzero on reduction. This proves the partition assertion for any fixed bound on $r$, including the bound $R$ just obtained and every numerator in (3).

Finally the ordinary binary sums on $\beta,\ldots,\beta^m$ have log support at most $`2S_m(a)+\ln2`$. Indeed

~~~math
  (\beta-\beta^{-1})\beta^i
    =(\beta^i+\beta^{-i})\beta-(\beta^{i-1}+\beta^{1-i}).
~~~

At a small step this upper bound is at most $m(\ln2)/150$ for large $m$. By the [ordinary small-count converse and (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), the log measure $rH$ is less than $1/50$ and the ordinary log support is at least $mrH$. Hence $`rH<1/100`$. Two different fractions in (3) cannot agree up to sign modulo $q$, since the sum of their cross products is $`O_\alpha(m)<q`$. This proves (3).

## Splitting the words at a fraction

Let $\lambda=\alpha^r$. At integers $n\ge1$ write

~~~math
       s_r(n)=\ln\left|\left\{\sum_{i=0}^{n-1}e_i\lambda^i:
                                             e_i\in\{0,1\}\right\}\right|.
~~~

Extend $`s_r`$ by linear interpolation on $[1,\infty)$. We prove the more precise estimate

~~~math
       \boxed{\displaystyle
          S_m(r/k)=\frac{k}{2}s_r(2m/k)+O(d\ln(2d)).}                 \tag{6}
~~~

In particular the error here does not grow with $k$.

The powers $1,\beta,\ldots,\beta^{k-1}$ form a basis over $K$. Sort the positive times by their classes modulo $k$ up to sign. Each such class uses a separate subset of the basis, so its log support adds independently. For a residue $j\bmod k$ put

~~~math
             n_j=\#\{i\in[-m,m]\cap\mathbb Z:i=j\bmod k\}.
~~~

For $j\ne-j\bmod k$ the two residues together contribute exactly $`s_r(n_j)`$. Indeed in the coordinate of $\beta^j$, with $`1\le j<k/2`$, the signed times appearing are precisely those $i$ in $[-m,m]$ congruent to $j$. Their coefficients $\lambda^{(i-j)/k}$ are consecutive powers, and each uses a distinct bit. The coefficient of $\beta^{k-j}$ is $\lambda^{-1}$ times the image of that sum under the automorphism $\lambda\mapsto\lambda^{-1}$ of $K$. Thus the first coordinate determines the other.

There are at most two self-paired residues. We claim each contributes $`\tfrac12 s_r(n_j)+O(d\ln(2d))`$. Use the [ordinary count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md) and the [native trace count (1)](the-binary-trace-count-through-saturation.md). At $j=0$ the contribution is the log trace count of length $l=\lfloor m/k\rfloor$ at $\lambda$, with $`n_0=2l+1`$. For $l\ge1$ this is

~~~math
        l rH+\frac\nu2\ln l+O(d\ln(2d))
                    =\frac12 s_r(2l+1)+O(d\ln(2d)).
~~~

For $l=0$ the contribution vanishes and the bound still holds. If $k$ is even then $r$ is odd and $j=k/2$ uses the odd positive trace indices through $2l-1$ at $\xi=\beta^{k/2}$, where now $`2l=n_{k/2}`$. By the same degree calculation with denominator two, $\xi^2=\lambda$ gives a reciprocal unit of degree $4d$, log measure $rH$ and $2\nu$ neutral roots. The even and odd indices use the independent spaces $K$ and $\xi K$. Subtracting the log trace support of length $l$ at $\lambda$ from that of length $2l$ at $\xi$ gives

~~~math
             l rH+\frac\nu2\ln(2l)+O(d\ln(2d))
                       =\frac12 s_r(2l)+O(d\ln(2d)).
~~~

Consequently $`S_m(r/k)`$ equals $`\tfrac12\sum_{j\bmod k}s_r(n_j)`$ up to $O(d\ln(2d))$. The $`n_j`$ take at most two consecutive values with average $(2m+1)/k$. All are positive. Linear interpolation gives the exact average of the $`s_r(n_j)`$, and changing the argument to $2m/k$ costs at most $(\ln2)/k$ since adding a bit at most doubles the support. This proves (6).

The ordinary estimate gives $`s_r(t)=trH+\nu\ln t+O(d\ln(2d))`$ for real $t\ge1$. Also the [endpoint gain (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives

~~~math
                           s_r(t)\ge trH+\ln2-rH .
~~~

These two estimates in (6) yield (4) and (5), for instance with $`c_0=1/3`$.

## An exact leading coefficient at fixed rate

At any fixed $`0<w\le10^{-3}`$ count the traces with log support at most $wm$. The formula is

~~~math
  \boxed{\begin{aligned}
        \#\{a:S_m(a)\le wm\}&=m\,A_\alpha(w)+O_{\alpha,w}(1),
         \\ A_\alpha(w)&=
           2\sum_{1\le r\lt w/H}\frac{\varphi(r)}r
                \int_1^\infty\mathbf1_{\{s_r(t)\le wt\}}
                                      \frac{dt}{t^2}.
       \end{aligned}}                                                 \tag{7}
~~~

Here $\varphi$ is Euler's totient function. In particular $`A_\alpha(w)>0`$ exactly for $w>H$, by the ordinary asymptotic.

Indeed (3) lists all possibilities and (5) leaves at most $`O_\alpha(1)`$ denominators at each $rH\ge w$. For $`rH<w`$, the piecewise linear function $`f(t)=s_r(t)-wt`$ is eventually strictly negative with $f(t)\le-(w-rH)t/2$ for large $t$. Its finitely many relevant segments have no interval of zeros. Otherwise $e^{nw}$ and $e^{(n+1)w}$ would both be integers for some positive integer $n$, making $e^w$ rational and hence integral, impossible for $`1<e^w<2`$.

For $`0<u\le2`$ the function $u f(2/u)/2$ is bounded away from zero near zero and piecewise linear on the remaining compact interval. At any zero its adjacent linear pieces have nonzero slopes. By (6), the condition on $`S_m(r/k)`$ therefore agrees with $f(2m/k)\le0$ except for $`O_{\alpha,w}(1)`$ values of $k$. Indeed the possible discrepancy requires $k/m$ within $`O_{\alpha,w}(1/m)`$ of a zero. In a fixed finite union of intervals for $k/m$, counting integers coprime to $r$ has density $\varphi(r)/r$ with bounded error in the count by periodicity. The change of variables $t=2/u$ gives (7).

When $\nu>0$ we obtain the edge asymptotic

~~~math
         A_\alpha(H+\epsilon)\sim
                    \frac{2\epsilon}{\nu\ln(1/\epsilon)}
                            \qquad(\epsilon\downarrow0).              \tag{8}
~~~

Only $r=1$ enters. On every bounded interval $`s_1(t)-Ht`$ has a strictly positive lower bound by the endpoint gain. For large $t$ it is $`\nu\ln t+O_\alpha(1)`$. Thus for any fixed $`0<\eta<1`$, the set $`s_1(t)-Ht\le\epsilon t`$ contains the ray from $(1+\eta)T$ and is contained in the ray from $(1-\eta)T$, where $T=\nu\ln(1/\epsilon)/\epsilon$. This follows by comparing $(\nu\ln t\pm C)/t$ on their decreasing tails. Integrating and letting $\eta$ decrease to zero proves (8). If $\nu=0$, the two constant bounds on $`s_1(t)-Ht`$ instead give $`A_\alpha(H+\epsilon)\asymp_\alpha\epsilon`$.

## The ordered supports near the minimum

Let $`V_{m,j}`$ denote the $`j`$th smallest $`S_m(a)`$, including repetitions across different traces. For every sequence of positive integers $j=o(m)$ we have

~~~math
     \boxed{\displaystyle
         V_{m,j}=mH+\frac{\nu j}{2}\ln(m/j)+O_\alpha(j).}             \tag{9}
~~~

When $\nu=0$ the excess above $mH$ is $`\asymp_\alpha j`$ for $j\to\infty$ in this range.

For the upper bound take $r=1$, $1\le k\le j$ in (4). The function $k\ln(2+m/k)$ increases with $k>0$, and the resulting bound is $mH+o(m)$. Thus every one of the first $j$ traces satisfies (3), with $r=1$ and $k=o(m)$ by (5). Some denominator among them is at least $j$. For $\nu=0$ this proves the strengthened lower bound by (5). For $\nu>0$ apply (4) at this denominator. The lower bound function $`(\nu/2)k\ln(m/k)-C_\alpha k`$ is increasing up to this denominator for large inputs, by differentiation. This proves (9). In particular when $\nu>0$ each fixed initial list is eventually in the exact order $1,1/2,1/3,\ldots$ modulo $q$ up to sign, by the same lower bound at the next denominator and the growing separation in (4).

### The finite test

If uniform growth fails, [the choice of a record unit](a-binary-trace-at-prime-order.md#an-interval-of-steps-at-every-prime-divisor) allows $`H<\min(w,10^{-3})`$. Keep this unit fixed and use (2) at every large prime. By (9) at both lengths,

~~~math
      V_m=mH+\frac\nu2\ln m+O_\alpha(1)\le wm,\qquad
      D_m=\frac\nu2\ln m+\ln\ln m+O_\alpha(1).
~~~

Fix $`0<\theta<1`$. For $\nu>0$ and $j\sim c m^\theta$ with $c>0$, (9) gives

~~~math
             \frac{V_{m,j}-V_m}{m^\theta D_m}
                       \longrightarrow c(1-\theta).
~~~

Taking $c$ just below and above $1/(1-\theta)$ proves the finite limit. For $\nu=0$ the ratio tends to zero for every such $c$, proving the divergent alternative. The term $\ln\ln m$ ensures this conclusion even when the uncorrected difference $`2V_m-V_{2m}`$ stays bounded. In (1) the count includes each sign pair once, giving the finite limit $2$ at $\theta=1/2$.

This order estimate uses (6) and (9) directly. The error in (7) was allowed to depend on the fixed rate and would not in itself justify a moving threshold.

## Fixed rates up to a positive fraction of the period

Keep $\alpha$ fixed and choose a sufficiently small constant $`c_\alpha>0`$. We now allow $m\to\infty$ with $`m\le c_\alpha q`$. Put

~~~math
      D=(qH-2\ln b)_+,\qquad
      E=1+\frac mq\big(D+\ln(2m)\big)=o_\alpha(m).
~~~

For each fixed $`0<w\le10^{-3}`$ the count in the same quotient satisfies

~~~math
        \boxed{\displaystyle
        \#\{a:S_m(a)\le wm\}=m\,A_\alpha(w)+O_{\alpha,w}(E).}         \tag{10}
~~~

In particular at $`m=\lfloor c_\alpha q\rfloor`$ the error is $`O_{\alpha,w}(1+D+\ln q)`$. The representation (3) still holds for every small step. At every fraction in (3) we have

~~~math
           S_m(r/k)=\frac{k}{2}s_r(2m/k)+O_\alpha(E).                \tag{11}
~~~

The proof transfers a subset of the positions exactly. We will bound the loss from the other positions by the number erased times $\ln2$.

### Keeping complete residue classes

The centered collision argument above still gives $a=\pm r/k$ with $k\le2m$ and bounded $r$ at every small step. Indeed $2d\ln(2m)=o(q)$ and we can require $`2m<q`$. Fix the earlier integer $R$ large enough to include all $r$ in (3) as well. Take $`4Rm<q`$ so all reduced fractions with $1\le r\le R$, $1\le k\le2m$ represent distinct steps up to sign.

For any of these fractions define $`S^*_m(r/k)`$ as the native log trace count at $\beta^k=\alpha^r$. We claim

~~~math
              0\le S^*_m(r/k)-S_m(r/k)\ll_\alpha E.                 \tag{12}
~~~

Reduction gives the first inequality. When $k\le Hq/(8d\ln(2m))$, the previous transfer by the norm at $\beta$ is exact. The bound $2dk\ln(2m)+2mrH$ is then below $2\ln b$ by (2) and $`4Rm<q`$, after decreasing $`c_\alpha`$ if needed. Otherwise

~~~math
                         \frac mk\ll_\alpha\frac mq\ln(2m).          \tag{13}
~~~

Choose the sign with $ka=r\bmod q$. To each signed time $i$ with $`1\le |i|\le m`$ assign a block index $l$ modulo $k$ by

~~~math
                 l=-ri q^{-1}\bmod k,\qquad
                 t_i=(ri+lq)/k=ai\bmod q .
~~~

Here $`t_i`$ is an integer for every representative $l$. The blocks correspond bijectively to time residues modulo $k$. Put $G=(D+2d\ln(2m)+1)/H=o(q)$ and retain exactly the blocks with a representative satisfying

~~~math
                   |l|\le\frac k2(1-G/q)-rm/q .
~~~

The representatives are unique, and the choice is symmetric under $i\mapsto-i$. The retained exponents satisfy $`|t_i|\le(q-G)/2`$. The number of omitted blocks is at most $kG/q+2rm/q+1$. Each has at most $2m/k+1\le4m/k$ signed times. Consequently by (13) at most $`O_\alpha(E)`$ positive positions are erased.

### Separating the retained blocks

A collision on the retained positions gives a Laurent polynomial $`F(X)=\sum_i c_i X^{t_i}`$ with $`c_i`$ in $`\{-1,0,1\}`$ and $`c_i=c_{-i}`$, satisfying $F(Z)=0$. After a shift its degree is at most $q-G$. If $F(\alpha)$ were nonzero its log absolute norm would be at most

~~~math
              (q-G)H+2d\ln(2m)=qH-D-1<2\ln b .
~~~

Thus $F(\alpha)=0$.

Write $`F_l`$ for the part of $F$ from block $l$, and put $x=m/k\ge1/2$. We show that a nonzero block evaluation at the chosen expanding conjugate $\rho$ satisfies

~~~math
    e^{-C_\alpha x}|\rho|^{lq/k}
                \le |F_l(\rho)|\le e^{C_\alpha x}|\rho|^{lq/k}.     \tag{14}
~~~

Indeed all exponents in this block lie within $rx$ of $lq/k$. After removing the least exponent the resulting polynomial has degree at most $2Rx$ and coefficient one-norm at most $4x$. Its absolute values at all conjugates are bounded by $`\exp(O_\alpha(x))`$. Its absolute norm, if nonzero, is at least one. Taking the product over the other conjugates gives the lower bound and reinstating the monomial proves (14).

If any such evaluation were nonzero, the largest block index with nonzero evaluation would dominate all smaller blocks. In fact the sum of their absolute values divided by the absolute value at that index is at most

~~~math
            e^{2C_\alpha x}\sum_{j\ge1}|\rho|^{-jq/k}<1
~~~

for sufficiently small $`c_\alpha`$, since $`q/k\ge x/c_\alpha`$ and $x\ge1/2$. This contradicts $F(\rho)=0$. Therefore every retained block vanishes separately at $\alpha$.

Within one block choose a signed time $`i_0`$. Since $`i-i_0`$ is a multiple of $k$, the equality

~~~math
           \alpha^{t_i-t_{i_0}}=(\alpha^r)^{(i-i_0)/k}
                                  =\beta^{i-i_0}
~~~

shows that the corresponding part of the signed sum vanishes at $\beta$. This holds at every retained block, proving equality of the native and modular partitions on the retained mask. Restoring the erased bits costs at most $`O_\alpha(E)`$ in log support, proving (12).

### Returning to the count

At a small step, (12) gives $`S^*_m(r/k)\le(10^{-3}+o(1))m`$. The ordinary small-count argument used for (3) still applies, so $`rH<1/100`$. The native splitting proof of (6) applies at every such fraction independently of $q$. Combining it with (12) gives (11) and the lower bound $`S_m(r/k)\ge mrH+c_0 k-O_\alpha(E)`$.

For $rH\ge w$ at most $`O_\alpha(E)`$ denominators per numerator remain. For $`rH<w`$ the proof of (7) now allows discrepancies within $`O_{\alpha,w}(E/m)`$ of each of the finitely many zeros in the variable $k/m$. These contribute $`O_{\alpha,w}(E)`$ integers. This proves (10). Likewise the argument for (9) gives the same expression with error $`O_\alpha(j+E)`$. At this longer length (2) alone does not control that error at every moving threshold in (1).

## Which generators attain the low ranks

The numbers of exceptional generators in (1) differ between the two signatures. Their actual locations at a prescribed rank obey the same rule.

Use the quotient in (2). Take $j\to\infty$ with $j=o(m)$, initially in the range $m\ln m=o(q)$. For $x>0$ let $\mathcal I(x)$ be the set of sign pairs of $k^{-1}\bmod q$ with $1\le k\le x$. For any fixed $\lambda>0$ put

~~~math
       \mathcal T_\lambda=
         \{a:S_m(a)\le V_m+\lambda(V_{m,j}-V_m)\}
~~~

as a set of sign pairs. For every fixed $`0<\eta<1`$ we have eventually

~~~math
     \boxed{\displaystyle
       \mathcal I((1-\eta)\lambda j)\subseteq \mathcal T_\lambda
                            \subseteq\mathcal I((1+\eta)\lambda j).}  \tag{15}
~~~

In particular $`|\mathcal T_\lambda|/j\to\lambda`$, including multiplicities at tied values. The same statement holds in the longer range of (10) whenever $E=o(j)$.

Here is the extra input when $\nu=0$. The [full density formula (2) for hyperbolic units](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements) applies since $`H<10^{-3}`$. It gives

~~~math
            s_1(t)=Ht+2\gamma_\alpha+o_\alpha(1)
                         \qquad(t\to\infty)
~~~

with a fixed constant $`\gamma_\alpha`$, first for integers and then by interpolation. In fact $`2\gamma_\alpha\ge\ln2-H>0`$ by the endpoint gain. Consequently (6) gives $`S_m(1/k)=mH+\gamma_\alpha k+o_\alpha(k)+O_\alpha(1)`$ for $k=o(m)$, with the little-oh uniform for $`1\le k\le b_m`$ whenever $`b_m=o(m)`$. In the longer range replace the last error by $`O_\alpha(E)`$ using (11).

For either signature define

~~~math
       F_m(k)=
       \begin{cases}
          (\nu/2)k\ln(m/k) & \nu>0,
          \\ \gamma_\alpha k & \nu=0 .
       \end{cases}
~~~

On every range $`1\le k\le b_m=o(m)`$ we have
$`S_m(1/k)=mH+(1+o(1))F_m(k)+O_\alpha(E')`$, where $E'=1$ in the first range and $E'=E$ in the longer one. For positive $\nu$ this is (4) or (11). The error $E'$ is $`o(F_m(j))`$. Also $`F_m`$ is increasing on these ranges for large inputs and $`F_m(\lfloor c j\rfloor)/F_m(j)\to c`$ for each fixed $c>0$.

The first $j$ inverse steps give $`V_{m,j}\le mH+(1+o(1))F_m(j)`$. Every step up to this bound has numerator one and denominator $o(m)$ by (3), (5) and their longer versions. At least one among the first $j$ has denominator at least $j$, proving the matching lower bound. Also $`V_m=mH+o(F_m(j))`$ by taking $k=1$ and using the lower bound in (5) or its longer version. The same restriction to numerator one and denominator $o(m)$ thus applies to all of $`\mathcal T_\lambda`$. Comparing with $`F_m`$ at the two cutoffs proves (15).

### A test using only the order of integer counts

Take $`m=\lfloor\log_2 q\rfloor`$, $j=\lfloor\sqrt m\rfloor$, $\lambda=1$ and for example $\eta=1/100$. To select inputs $b,y$ in the finite test at the start of this note, retain only those for which (15) holds. This selection requires just sorting the integer counts, including all ties at rank $j$, and checking the two inclusions. In particular the selection uses no measure, degree, or unknown rate.

Uniform exponential growth is equivalent to the existence of $c>0$ and infinitely many prime periods $q$ for which **every retained input** has at least $\exp(cm)$ different sums at generator $1$. The forward implication follows by projection to any prime factor and the prime trace test. For the reverse implication, under failure take the same fixed record unit as in (1), with $`H<c`$. Its inputs pass both inclusions at every sufficiently large prime by (15), yet $`S_m(1)=mH+O_\alpha(\ln m)`$ by (4). This also shows that any fixed positive tolerance in (15) suffices. The exponential lower bound on the selected inputs remains open.
