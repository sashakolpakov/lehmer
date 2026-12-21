# The largest loss per power and the exact bit count

For a prime $p$ of bit length $2N$ take $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Let $`S_v(y)`$ be the natural log of the number of distinct sums of subsets of $1,y,\ldots,y^{v-1}$ in this prime field. Write

~~~math
     S=S_N(x),\qquad s=S/N,\qquad R=\ln(1/s),\qquad
                \delta=2-S_{2N}(x)/S .
~~~

For an integer $q\ge2$ let $`m_j=\lceil N/q^j\rceil`$. Compare the two finite maxima

~~~math
 \begin{aligned}
       D_q&=\max_{j\ge1}\frac R{j\ln q}
                      \left(1-\frac{S_{m_j}(x^{q^j})}S\right),
       \\ D_q^0&=\max_{j\ge1}\frac R{j\ln q}
                      \left(1-\frac{m_j\ln2}S\right).
 \end{aligned}                                                         \tag{1}
~~~

One may stop at $j=\lceil\ln N/\ln q\rceil$ for $N\ge2$. Both numerators in parentheses then agree and stay constant. The second maximum needs only $N,S,q$. The number of available bits gives $`D_q\ge D_q^0`$ on every input.

## Sharp threshold with a fixed doubling deficit

**Theorem.** Suppose uniform exponential growth fails. For all but at most an absolute constant number of primes $q$, there is a $`c_q>0`$ with the following property. For every sufficiently large fixed integer $t$ and every $\epsilon>0$, at every sufficiently large $N$ a positive fraction of the primes $p$ admit one eligible multiplier $x$ satisfying

~~~math
 \boxed{\displaystyle
   s<\epsilon,\qquad \frac1{2t}<\delta<\frac2t,\qquad
          0\le D_q-D_q^0\le\exp(-\exp(c_q R)).}                      \tag{2}
~~~

The threshold on $t$ is absolute. The positive fraction can depend on $t,q,\epsilon$. Here uniform growth means $`S_v(y)\ge cv`$ for some absolute $c>0$, every sufficiently large $v$-bit prime and every multiplier of order at least $v$.

The factor $t$ is fixed **before** sending the rate to zero. The doubling deficit therefore stays bounded away from zero. This is a different range of doubling ratios from the [earlier estimate](from-a-prime-average-to-one-fixed-stride-and-all-its-powers.md#a-fixed-stride-with-an-inverse-logarithmic-bound) near $3/2$. The longer starting length will let us make the contribution of all the early powers strictly smaller than the elementary bound.

For fixed $q$ as $s\to0$ on eligible inputs,

~~~math
                   D_q^0=1-\frac{\ln R+O_q(1)}R .                   \tag{3}
~~~

In particular the sharp leading threshold in (2) is one. The comparison with the **exact** expression in (1) keeps the rounding dependence on $q$ even beyond (3).

**A sufficient strict improvement.** For one sufficiently large fixed $t$ and infinitely many fixed primes $q$, it would suffice to prove that at arbitrarily large $N$, on every eligible input with $`1/(2t)<\delta<2/t`$ and sufficiently small $s$,

~~~math
               \boxed{\displaystyle
                   D_q>D_q^0+\exp(-\exp(\sqrt R)).}                 \tag{4}
~~~

Here one may take the assertion for arbitrarily large fixed $t$ to avoid any dependence on the absolute threshold. The cutoffs and lengths may depend on $q,t$. One may discard a vanishing fraction of the primes. Indeed fix a nonexceptional $q$ and then take $R$ sufficiently large that $`c_q R>\sqrt R`$. Conversely under uniform growth we have $s\ge c$ by subadditivity at $2N$. The strict improvement (4) remains open.

## Where the elementary maximum occurs

Set $y=s q^j$, so $j\ln q=R+\ln y$. At any positive candidate for $`D_q^0`$, $y>\ln2$. Its value is at most

~~~math
                   \frac{R}{R+\ln y}\left(1-\frac{\ln2}{y}\right).
~~~

Choose the first $j$ with $y\ge R$, so $`R\le y<qR`$. The actual candidate is then at least $`1-(\ln R+C_q)/R`$ for a fixed $`C_q>0`$, since $`m_j/S\le1/y+1/S`$. Here $R/S=o(1)$ follows from the [uniform rate estimate in the moving interval argument](a-summable-loss-for-prime-strides-inside-one-word.md#a-positive-lower-bound-when-the-scale-moves-with-the-length).

We record a comparison that works also for the first maximum. For any fixed $\kappa>0$, for all sufficiently large $R$,

~~~math
    \frac{R}{R+\ln y}\left(1-\frac{\kappa}{y}\right)
            \ge 1-\frac{\ln R+C_q}R,\qquad R+\ln y>0
           \quad\Longrightarrow\quad
                a_q R\le y\le b_q R .                                \tag{5}
~~~

Here $`a_q,b_q>0`$ may depend on $\kappa$. Indeed positivity gives $y>\kappa$, and deleting the negative term gives $`\ln y\le\ln R+C_q+o(1)`$. Rearranging the original inequality now yields

~~~math
                 \ln(y/R)+\kappa R/y\le C_q+o(1).
~~~

The left side tends to infinity at both ends of the positive axis in $y/R$. This proves (5). Taking $\kappa=\ln2$ gives (3) and locates every elementary maximizer at $`j\ln q=R+\ln R+O_q(1)`$.

## A longer word before choosing the starting multiplier

Use [the coprime power estimate and selection in (4)–(5)](from-a-prime-average-to-one-fixed-stride-and-all-its-powers.md#a-sum-over-coprime-powers-with-a-growing-product). Under failure, on records $\alpha$ of degree $d$ with log measure $H=\ln M(\alpha)\to0$, let $L=\ln(1/H)$ and $T=nH$. All positive powers have degree $d$. We have $d=o(T)$, $\exp(O(L))=d^{o(1)}$ and, for every fixed integer $v\ge1$,

~~~math
                      S_{vn}(\alpha)=(v+1+o(1))T .                   \tag{6}
~~~

Here $S$ counts algebraic readings. Equation (6) is [the growth estimate at the record width (5)](a-single-square-root-for-all-coprime-strides.md#choosing-a-width-where-the-excess-and-the-linear-term-agree).

Choose the absolute integer $r$ in that coprime power argument sufficiently large that $A/r\le1/200$. Among any $r$ distinct fixed primes there is a fixed $q$ and a subsequence with

~~~math
        h=\left\lfloor\frac L{10000r\ln q}\right\rfloor,\qquad
        S_{\lceil n/q^h\rceil}(\alpha^{q^h})
                               \ge(1-1/200) S_n(\alpha).
~~~

Thus at most $r-1$ primes fail to have such a subsequence. Round $n$ up to a multiple of $q^B$ for $B=\lceil3L/\ln q\rceil$, using the rounded $n,T=nH$ below. This changes the displayed counts and each fixed multiple in (6) by $`O_{v,q}(\exp(3L))=o(T)`$. By inclusion for every $0\le i\le h$,

~~~math
                  S_{n/q^i}(\alpha^{q^i})\ge 1.97 T
~~~

eventually. Fix a large integer $t$. For $v=t,2t$, the [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) at each power gives

~~~math
       (v+0.96)T\le S_{vn/q^i}(\alpha^{q^i})
                             \le (v+1+o(1))T .                       \tag{7}
~~~

Indeed the gain from length $n/q^i$ is at least $(v-1)T-d\ln64$, since the log measure is $q^i H=o(1)$ uniformly. The upper bound follows by inclusion in the original word.

Set $`u_i=1-S_{tn/q^i}(\alpha^{q^i})/S_{tn}(\alpha)`$. Then $`0\le u_i\le1/(10t)`$ eventually. Choose $i$ maximizing $`u_i-i/(th)`$. Comparison with zero gives $i\le h/10$. For $\theta=\alpha^{q^i}$, $m=tn/q^i$ and $1\le j\le h-i$,

~~~math
       1-\frac{S_{m/q^j}(\theta^{q^j})}{S_m(\theta)}
                =\frac{u_{i+j}-u_i}{1-u_i}
                \le\frac{2j}{th} .                                   \tag{8}
~~~

By (7), $`2-S_{2m}(\theta)/S_m(\theta)`$ lies strictly between $1/(2t)$ and $2/t$, with slack depending only on $t$. The rate $`s_*=S_m(\theta)/m`$ satisfies

~~~math
             H(\theta)=q^i H,\qquad
             1\le s_*/H(\theta)\le2,\qquad
             R_*=\ln(1/s_*)=L-i\ln q+O(1).                            \tag{9}
~~~

Here $H(\theta)$ denotes log measure.

## Only powers with nearly all words distinct can maximize

Use (1) at the algebraic input $(m,\theta)$, with $`s_*,R_*`$ and $`S_*=S_m(\theta)`$. Denote the two maxima by $`D_*,D_*^0`$. The proof of (3) applies here too since $`R_*\le L`$ and $`S_*\gg T\gg d`$. For $j>\lfloor2L/\ln q\rfloor$ both candidates are at most $1/2$. For the remaining $j$, the width $w=m/q^j$ is integral by the rounding above. We show that every maximizing $j$ for $`D_*`$ satisfies

~~~math
               a_q R_*\le y=s_* q^j\le b_q R_* .                     \tag{10}
~~~

First consider $j\le h-i$. By (8) the candidate is at most $2L/(th\ln q)\le40000r/t$ for late records. If $j>h-i$ but $q^j H(\theta)\le1/100$, preservation at $\theta^{q^j}$ from length one gives

~~~math
         S_w(\theta^{q^j})\ge w q^j H(\theta)-d\ln64=tT-d\ln64 .
~~~

Thus the loss is at most $2/t$ by (7), and its normalized value at most $80000r/t$ since $j>h/2$. Fix $t>200000r$. Both cases give values below $1/2$, whereas $`D_*\ge D_*^0`$ and $`D_*^0\to1`$.

For all remaining $j$, apply the [one-site collision ratio (2)](../2026-12-18/a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) at $\theta^{q^j}$. It gives

~~~math
       S_w(\theta^{q^j})\ge w\,f(q^j H(\theta)),\qquad
         f(u)=\ln2-\ln(1+\exp(-(e^{2u}-1)/2)).
~~~

As $f$ is increasing and $\kappa=f(1/100)>0$, this is at least $w\kappa$. Divide by $`S_*=wy`$ and apply (5) to prove (10).

At every such maximizer we now have $`q^j H(\theta)\ge y/2\ge a_q R_*/2`$. The same collision ratio gives

~~~math
      0\le w\ln2-S_w(\theta^{q^j})
            \le w\exp(-(e^{a_q R_*}-1)/2).
~~~

Consequently, evaluating the second maximum at a maximizing index of the first,

~~~math
            0\le D_*-D_*^0
                 \le\exp(-\exp(a_q R_*/2))                            \tag{11}
~~~

eventually, since $`w/S_*=1/y`$ and $`R_*/(j\ln q)\le1`$ here. The entropy deficit per bit is small. Actual injectivity is unnecessary.

## Keeping the error through reduction

Take $`c_q=a_q/4`$. Choose one sufficiently late record so $`s_*<\epsilon/2`$, $`S_{2m}(\theta)/(2m)<(\ln2)/8`$ and (11) gives strict slack for the desired error with $`c_q`$. Fix that record before taking $N$ large.

Use [repetition and reduction at the new multiplier](from-a-prime-average-to-one-fixed-stride-and-all-its-powers.md#transfer-and-the-exceptional-strides) for the finite list $q^j$, $1\le j\le\lfloor2L/\ln q\rfloor$. Every stride divides $m$. On a positive proportion of primes we have a choice of $x$ at which $`s\to s_*`$, $`\delta\to 2-S_{2m}(\theta)/S_*`$, and each of the finitely many candidates for **both** maxima tends to the corresponding algebraic value. For the second maximum this follows from $\lceil N/q^j\rceil/N\to q^{-j}$ and the integral widths at the algebraic input. The omitted candidates are all at most $`R/(2L)<0.6`$ eventually. Thus both maxima converge. Continuity and the strict slack prove (2), even for the stated small error.

The order of choices does not give a usable lower bound for the fraction of primes as the record varies. It gives a positive fraction at every sufficiently large length once $t,q,\epsilon$ are fixed.
