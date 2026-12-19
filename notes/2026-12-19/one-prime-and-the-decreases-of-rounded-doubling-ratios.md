# One prime and the decreases of rounded doubling ratios

We can put the whole list of coefficients through index $J$ into **one prime cycle at one word length**. Only the size of the digit interval changes. The total absolute error in the list tends to zero exponentially in $J$. For the boundedness question we can keep only the places where a rounded doubling ratio drops. Every degree selected in this calculation strictly improves on all smaller degrees.

## A finite experiment

For an integer $J>11$ set

~~~math
    n=8^J,\qquad m=2^n,\qquad a=4^J,\qquad b=n/1024.
~~~

Use primes $p$ of exactly $m$ bits and elements $x$ of multiplicative order at least $m$ modulo $p$. In the additive group of residues put

~~~math
 A_x=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
             \qquad B_k(x)=2^k A_x\qquad (a\le k\le b).
~~~

Here $2^k A_x$ is the sum of $2^k$ copies, so each digit is an integer from zero through $2^k$. At each prime minimize $|B_k(x)|$ over eligible $x$ separately for each $k$. Choose a prime minimizing the **product** of these minima. Resolve all ties arbitrarily.

**Theorem 1.** For every sufficiently large $J$, any prime so chosen attains the individual global minima simultaneously. At the chosen prime let $x_k$ be any minimizer at $k$ and put

~~~math
 \begin{aligned}
       B_k&=B_k(x_k),\qquad s_k=\ln|B_k|,\qquad
       u_k=\ln\frac{|B_k+B_k|}{|B_k|},
       \\ d_k&=\mathop{\mathrm{round}}(u_k/\ln2),\qquad
       I_k=s_k-kd_k\ln2 .
 \end{aligned}
~~~

Use the **same** multiplier for the two sets in $u_k$, even at $k=b$. Then $I_k>0$ and the $d_k$ are positive nonincreasing integers. Define

~~~math
     \mathcal J_J=\{a\le k\lt b:d_{k+1}\lt d_k\},\qquad
     V_J=\sum_{k\in\mathcal J_J}
          \ln\left(1+\frac{k(d_k-d_{k+1})\ln2}{I_k}\right).
                                                                         \tag{1}
~~~

Uniform exponential growth of ordinary binary sums at every sufficiently large prime, using its own bit length and all multipliers of order at least that length, is equivalent to

~~~math
                        \boxed{\liminf_{J\to\infty} V_J<\infty .}       \tag{2}
~~~

In fact $V_J$ has a limit in $[0,\infty]$ and $V_J\le3\ln J-3\ln\ln J+O(1)$. The boundedness in (2) is open. There are at most $2^J$ decreases, among order $8^J$ alphabet levels. The test uses integer counts and elementary functions. One can determine the rounding comparisons by squaring rational numbers.

## The generating function in the same cycle

Write $H(\alpha)=\ln M(\alpha)$ for the log Mahler measure of a nontorsion algebraic unit, and $d(\alpha)$ for its degree. Define

~~~math
     F(t)=\min_\alpha\{H(\alpha)+t d(\alpha)\},\qquad
     t_j=2^{-j}\ln2,\qquad h=\inf_\alpha H(\alpha).
~~~

The minimum exists for $t>0$ by finiteness in bounded degree and measure, which follows by bounding coefficients via the product of the linear factors. Also $F(t)\downarrow h$ as $t\downarrow0$ by comparison with each fixed unit.

**Theorem 2.** For $11\le j\le J$ put

~~~math
  W_{J,j}=\sum_{n/2^j\le k\lt n/2^{j-1}}\frac{u_k}{s_k},\qquad
  L_j=\ln\frac{F(t_{j-1})}{F(t_j)}.
~~~

Then uniformly over all choices of ties,

~~~math
        \boxed{\displaystyle
            \sum_{j=11}^J |W_{J,j}-L_j|\ll J4^{-J}.}                   \tag{3}
~~~

In particular one cycle gives the partial sums of $\sum_{j\ge11} L_j z^j$ with this absolute error throughout $|z|\le1$. Multiplying the error by $J^r$ suffices even for any fixed number $r$ of derivatives. There is a corresponding formula for the part supported on the decreases alone,

~~~math
          V_J=\ln(I_b/I_a)+O(J^3 4^{-J}).                              \tag{4}
~~~

In (4) the two endpoint terms remove the part of each endpoint rate that is linear in the digit parameter. If $`H_*`$ is the log measure of a minimizer of $F(t_{10})$ with **least** degree, then

~~~math
         I_b/n\longrightarrow H_*,\qquad I_a/n\longrightarrow h.
                                                                         \tag{5}
~~~

In particular the limit in (2) is $`\ln(H_*/h)`$ with the infinite convention. The Abel limit of the series in (3) is $\ln(F(t_{10})/h)$ by positivity and telescoping. The two different numerators come from the endpoint correction.

## Lifting a single minimum

First minimize at each $k$ over all admissible pairs, allowing the prime to vary. Uniformly over these levels we have $s_k<0.2n$ for large $J$. Indeed the [fixed degree-ten example and reduction to a prime of the specified size](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range) give a trial with log count at most $0.17n+10k\ln2+O(\ln n)$ by the volume upper bound below.

At a minimizing pair some two binary words already agree, since $s_k<n\ln2$. Remove any initial zeros from their difference and take a primitive irreducible factor $P$ vanishing at $x$ modulo $p$. This polynomial is monic after sign normalization and has unit constant coefficient. A complex root $\alpha$ is nontorsion. A cyclotomic order divisible by $p$ costs degree at least $p-1$, and otherwise the order is at least $m$ by reduction, impossible by $\varphi(r)\ge r/(1+\log_2 r)$.

Every equality of readings at this pair through digit bound $2^{b+1}$ holds at $\alpha$ and conversely. Indeed all conjugates of $\alpha$ have modulus at most two by the binary difference. A nonzero native difference has absolute norm with log $O(n^2)$, so cannot vanish at reduction since $\ln p\gg 2^n$. The converse follows from monic divisibility. The first $d=\deg P$ positions are independent at $\alpha$, giving

~~~math
                       d k\ln2\le s_k,\qquad d\le n/k\le2^J .
~~~

In fact $H=H(\alpha)<0.2$. Apply [the logarithmic alphabet bound (1)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) with parameter $\mathrm e^{0.2}$ in the native reading. Each rank-$`r`$ relation lattice has log covolume at least $rH$. To see this order an integer basis by increasing last pivot. Each orthogonal residual is a real polynomial multiple of $P$ with quotient leading coefficient of absolute value at least one. Jensen and Parseval bound its norm below by $e^H$. Thus if $H\ge0.2$ the alphabet bound gives $s_k\ge0.2n$, a contradiction.

## One prime for all the separate minima

Select one such unit $\alpha_k$ for each $k$ and let $K$ be their compositum, of degree $D$. There is enough room even in the product bound,

~~~math
       D\le\prod_{k=1}^{b}\frac nk
          \le(1024\mathrm e)^{n/1024}\lt e^{0.008n}.
~~~

Products of powers of the units with individual exponents less than their respective degrees span $K$ over the rationals. Choose $D$ independent products. Each is integral, and each conjugate has log modulus at most $0.2\sum_k d_k'\ll n\ln n$, where $d_k'=\deg\alpha_k\le n/k$. The discriminant of these $D$ elements bounds the absolute field discriminant $\Delta$ from above by the index formula. Hadamard gives

~~~math
             \ln(\Delta D^D)\ll D(n\ln n+\ln D)=o(m).
~~~

Thus $K$ has a prime ideal of residue degree one over a rational prime of exactly $m$ bits. For detail, apply [Thorner and Zaman, Corollary 1.2 and (1.7)](https://arxiv.org/pdf/1803.02823#page=3) to $K/K$, as in the [dyadic prime count (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md). At $X=2^m$ and $X/2$ the prime ideal counts have relative errors $o(1)$ against $\mathrm{Li}(X)$ with the possible subtraction of $\mathrm{Li}(X^\beta)$ for the same exceptional zero. The difference of these main terms over the dyad is comparable to $c_X X/\ln X$ with $c_X=1-X^{\beta-1}$ in the subtractive case and one otherwise. This follows by integrating the derivative, and each endpoint main term is $O(c_X X/\ln X)$. The lower bound (1.7) of that paper gives $c_X\ge e^{-o(m)}$ here. The contribution of residue degrees at least two is $O(D\sqrt X)$, negligible. In fact division by $D$ still leaves $X^{1-o(1)}$ rational primes.

At each such ideal reduce all the chosen units. None has order $l<m$, since the nonzero norm of $\alpha_k^l-1$ in its own field has log absolute value at most $d_k'\ln2+0.2l<(m-1)\ln2$. Each reduction can only decrease its own native count, already a global minimum. Hence all individual minima are attained at this prime. Each prime minimizing the product must therefore attain them all. The preceding lifting argument applies anew to any tied choices there.

## The doubling ratio recovers an integer

Consider any unit $\alpha$ as above, $d\le2^J$, $H<0.2$. In the power basis $1,\ldots,\alpha^{d-1}$ write $L$ for the $d$ by $n$ matrix of the first $n$ powers, and put

~~~math
        Z=L[-1/2,1/2]^n,\qquad C_\alpha=\ln\mathop{\mathrm{vol}}_d Z .
~~~

We use two estimates. With $S_l(\alpha)$ the log count for digits zero through $2^l$,

~~~math
 \begin{aligned}
       (n-d)H &\le C_\alpha \le nH+O(d\ln n),
       \\ S_l(\alpha)&=l d\ln2+C_\alpha+O(\epsilon_J)
          \quad(a-1\le l\le b+1),\qquad \epsilon_J=2^{-a/2}.
 \end{aligned} \tag{6}
~~~

For the first line the volume is the sum of absolute maximal minors of $L$, between $`\sqrt{\det LL^*}`$ and $`\binom nd^{1/2}\sqrt{\det LL^*}`$. This row volume equals the covolume of the fitting shifts of $P$ by orthogonal complementarity. Both integer lattices are primitive since $L$ begins with the identity and the shifts have a unit minor. Apply the pivot lower bound above and the [Vandermonde upper bound (7)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range).

For the second line put $Q=2^l$ and center the digits. Adding the half-open unit cube at each integral output gives disjoint cells inside $(Q+1)Z$, since the first $d$ columns are the identity. This gives the upper bound even without a lower bound on $l$.

For the reverse bound any real vector in $\ker L$ can be rounded to a fitting integer multiple of $P$ with coordinate errors at most $`\|P\|_1/2`$. Indeed round its coefficients in the shift basis independently. Here $`\|P\|_1\le 2^d e^H`$. Given any point in $`(Q-1-\|P\|_1)Z`$, round its $d$ coordinates to the nearest integers. The result lies in $`(Q-\|P\|_1)Z`$ and has both an integer lift, by the first columns, and a real lift in the centered cube of side $`Q-\|P\|_1`$. Round the difference in the kernel and subtract the rounded vector from the integer lift. This realizes the rounded output with allowed digits. Thus the cells cover the smaller body up to null sets. The log volume loss is $`O(d(1+\|P\|_1)/Q)=O(\epsilon_J)`$, proving (6).

In particular $u_k=d(\alpha_k)\ln2+O(\epsilon_J)$ for the selected units at the common prime. This proves exact recovery by rounding. We use $d_k=d(\alpha_k)$ and $H_k=H(\alpha_k)$ from now on.

### Every degree is a strict record

Suppose a nontorsion unit of degree $e<d_k$ had log measure $H'\le H_k$. Reduce it at an available prime in the specified range using the same [uniform transfer](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range). Global minimality and (6) would imply

~~~math
      nH_k+kd_k\ln2-O(d_k)\le s_k\le nH'+ke\ln2+O(e\ln n).
~~~

This is impossible since $k\ge4^J$ and $d_k\le2^J$. In particular the norm to any proper subfield is torsion. Indeed its degree is smaller and its log measure is at most $H_k$, by grouping the positive log radii over embeddings. Taking the subfield generated by a positive power proves that all positive powers retain degree, as in the [norm argument (7)](radial-widths-and-all-powers-of-a-minimizing-digit-set.md#the-norm-to-every-proper-subfield).

## The total cost of switching minimizers

Set $\Delta_k=d_k-d_{k+1}$ and $\lambda=\ln2$. Try the winner at $k$ one step later and the next winner one step earlier. By (6),

~~~math
        d_{k+1}\lambda-O(\epsilon_J)
            \le s_{k+1}-s_k\le u_k=d_k\lambda+O(\epsilon_J).           \tag{7}
~~~

Integrality forces $\Delta_k\ge0$. Thus $\sum_{a\le k<b}\Delta_k\le 2^J$. From (7),

~~~math
      k\lambda\Delta_k-O(\epsilon_J)
             \le I_{k+1}-I_k
             \le (k+1)\lambda\Delta_k+O(\epsilon_J).
~~~

By (6) and the [degree lower bound (8)](a-summable-tauberian-error-at-the-original-near-maximal-cutoff.md#transporting-a-low-cost-to-the-next-prime-range),

~~~math
             I_k=nH_k+O(d_k\ln n),\qquad
             I_k\gg n(\ln J/J)^3 .
~~~

Taking log ratios, the absolute error in replacing $\ln(I_{k+1}/I_k)$ by the summand of (1), taken as zero off the decreases, is at most $O(J^3(\Delta_k+\epsilon_J)/n)$. Sum to obtain (4).

For the list of coefficients, (7), $s_k\ge kd_k\lambda$ and monotonicity of the counts give

~~~math
      0\le \frac{u_k}{s_k}-\ln(s_{k+1}/s_k)
           \ll\frac{\Delta_k+\epsilon_J}{s_k}+\frac1{k^2}.
~~~

We need the cost of the first term through all switches. Its denominator satisfies $s_k\ge kd_k\lambda$, so

~~~math
   \sum_{a\le k\lt b}\frac{\Delta_k}{s_k}
       \le\frac1{a\lambda}\sum_{a\le k\lt b}\ln(d_k/d_{k+1})
       \le J/a .
~~~

Therefore $W_{J,j}$ differs from the log ratio of the endpoint counts $s_{n/2^{j-1}}/s_{n/2^j}$ by nonnegative errors of total $O(J/a)$.

## Comparing each endpoint with its limiting value

Put $t=k\lambda/n$. Uniformly for $a\le k\le b$,

~~~math
                   \left|\ln\frac{s_k}{nF(t)}\right|
                        \ll\frac{\ln n}{k}.                           \tag{8}
~~~

For the upper bound a minimizer of $F(t)$ has log measure below $0.2$ by the same degree-ten trial. Its degree $e$ satisfies $ke\lambda\le nF(t)<0.2n$, hence $e\le2^J$. Use reduction and (6), paying $O(e\ln n)$ above $nF(t)$. For the lower bound use (6) directly on the winner, giving $s_k\ge nF(t)-O(d_k)$ and $d_k\le s_k/(k\lambda)$. This proves (8). At the geometric endpoints the sum of the errors is $O((\ln n)/a)$. Together with (7) this proves (3).

Finally $s_a/n\to h$ by (8), while $h\le H_a\le s_a/n+O(d_a/n)$. This proves (5) at the lower end. At the upper end the possible units have bounded degree and bounded measure. By (6) and (8) eventually each one selected minimizes $F(t_{10})$. All such minimizers have the same degree. In fact $e^{H(\alpha)}$ is an algebraic unit, being the modulus of the product of the conjugates outside the unit circle, a real product up to sign. Equality of scores at different degrees would make a nonzero integer power of two an algebraic unit after raising the ratio to the power $1024$. This proves (5) at the upper end.

Since $`H_*>0`$, (4) and (5) prove the stated limit for $V_J$. Its upper bound follows from the lower bound on $I_a$ and $I_b\le0.2n$. By the [ordinary binary comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), $h>0$ is precisely uniform exponential growth. This proves (2).
