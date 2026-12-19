# Controlling the public sign deficit by ordinary counts

Use the [first-bit experiment with independent public signs](the-first-bit-at-the-cap-with-public-signs.md) at an odd prime $p$, width $n=\lceil\log_2p\rceil$ and $\mathrm{ord}_p(x)\ge n$. In nats put

~~~math
  S_q=\ln\#\left\{\sum_{i=0}^{n-1} b_i x^{qi}:b_i\in\{0,1\}\right\},
   \qquad a=S_1/n,\qquad L=\ln2,\qquad T_M=M(M+1)/2 .
~~~

Let $J_M$ be the information about the initial bit of a fair word in the vector of its first $M$ power evaluations, with independent uniform signs for every position and coordinate, conditional on all signs. Use $J_M=0$ for $M>n$. Write

~~~math
          D_* = 1-\frac{1}{8a}\sum_{M=1}^n 2^{1-M} J_M ,
      \qquad W(a)=a^{-1/2}\exp(-L\sqrt{2L/a}) .
~~~

Only two statistics of the **ordinary unsigned supports** will be needed,

~~~math
      \lambda=1-S_2/(2S_1),\qquad
      Q=\min\{q\ge2: 4S_q\le 3qS_1\}.
~~~

The minimum is finite since $S_q\le nL$. Recall that $H_n$ is the least positive log measure of a unit of degree at most $n$.

**Theorem.** Assume $a\le5H_n/4$ and $a$ sufficiently small. Then

~~~math
 \boxed{\displaystyle
    W(a)+\lambda+Q2^{-Q}
            \ll D_* \ll W(a)+\lambda\ln(2/\lambda)+Q2^{-Q}.}           \tag{1}
~~~

The constants are absolute and a vanishing logarithmic term is interpreted by continuity. The lower bound holds for every eligible pair. For instance if $4S_q>3qS_1$ for $2\le q\le\lceil\sqrt{2L/a}\rceil$ and $\lambda\le\exp(-L\sqrt{2L/a})$, then $`D_*\asymp W(a)`$ under the hypotheses. Thus a list of order $1/\sqrt a$ of ordinary support tests can certify that the conditional initial-bit deficit has the scale forced just by its one-bit limit. No assumption on the degrees of all the higher powers is needed.

The upper bound concerns the average over public signs. It does not establish a corresponding upper bound for the ordinary joint readings.

## Lower bounds and the unit at the prime

We have $J_M\le \min(L,\sum_{q\le M} S_q/n)$ by [the first-bit inequality (3)](the-first-bit-at-the-cap-with-public-signs.md#first-bit-information-and-the-cap). Also $S_q\le qS_1$ by padding and splitting. Thus

~~~math
    D_*=\frac18\sum_{M\ge1}2^{1-M}(T_M-J_M/a)
          \ge\frac12\sum_{q\ge1}2^{-q}(q-S_q/S_1).
~~~

Use the terms at $2,Q$ and the [one-bit lower bound](the-first-bit-at-the-cap-with-public-signs.md#a-sharp-scale-for-the-deficit). This proves the lower half of (1).

For the upper bound take $\lambda$ sufficiently small, since otherwise $`D_*\le1`$ suffices. The [unit on every mask](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) gives a nontorsion unit $\alpha$ reducing to $x$. Write

~~~math
       H=\ln M(\alpha),\quad e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],
                    \quad g_q=\ln M(\alpha^q)=qH/e_q.
~~~

By the [square estimate in the central-bit argument](how-many-central-bits-the-joint-power-readings-can-hide.md#identifying-the-measure-from-the-square),

~~~math
                     |H/a-1|\ll \lambda\ln(2/\lambda).               \tag{2}
~~~

Indeed that argument uses only $a\le5H_n/4$ and the smallness of $a$ and $\Delta/S_1$ in the comparison of measures. Its $\Delta$ equals $\lambda S_1$ here. No small joint deficit is required for this step.

With $\epsilon=C\exp(-c\ln(1/a)/a)$ the [independent directions estimate](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md#two-restrictions-on-a-small-deficit) gives $S_q/n\le q(a+\epsilon)/e_q$ for every $q$. Hence

~~~math
              e_q=1\quad(1\le q\lt Q),\qquad
              \sum_{q\ge1} q2^{-q}(1-1/e_q)\ll Q2^{-Q}.               \tag{3}
~~~

## Conditioning on the positions of disagreement

We first give an algebraic estimate for **any** nontorsion unit of sufficiently small log measure $H$, without the assumptions at the prime. Use fair bits of variable width $w$ at $\alpha$ with public signs. Write $s_w(M)$ for the joint Shannon entropy conditional on the signs. If $h=HT_M\le L$, we will prove

~~~math
             \frac{s_w(M)}w\ge\sum_{q\le M}g_q-E_M,\qquad
          \sum_{M:HT_M\le L}\frac{2^{-M}E_M}{H}\ll W(H),              \tag{4}
~~~

uniformly in $w$ and in the unit. Each $E_M$ can be taken nonnegative.

Take two words using the same signs. The set $I$ of sites where they differ is an independent fair mask. Given $I$, the probability of a return in coordinate $q$ is

~~~math
                P_q(I)=\Pr\left(\sum_{i\in I}\eta_i\alpha^{qi}=0\right)
~~~

for independent fair signs $\eta_i$. These returns are conditionally independent across $q$. Indeed conditioning also on the individual bit differences merely multiplies the public signs by fixed signs. Therefore the averaged joint collision probability is $\mathbb E_I\prod_{q\le M}P_q(I)$. Hölder with exponents $T_M/q$, followed by monotonicity of probability norms, bounds it by

~~~math
              \prod_{q\le M}(\mathbb E_I P_q(I)^{r_q})^{1/r_q},
                   \qquad r_q=\lceil T_M/q\rceil.                     \tag{5}
~~~

This allows **a different stride in each coordinate**. The price is having to estimate many copies at one and the same power. In particular $r_q g_q\le h+g_q$.

### Repeating one reading

Fix $q$ and abbreviate $g=g_q$, $r=r_q$, $\beta=\alpha^q$, $t=3/4$ and $k=\lfloor t/g\rfloor$. Uniformly as $H\to0$ we have $g\le MH\to0$ and $r/k\le (L+g)/(t-g)<1$. We claim

~~~math
  \limsup_{w\to\infty}\frac1w\ln\mathbb E_I P_q(I)^r
                \le -rg+\frac{R_q}k ,
~~~

where

~~~math
    R_q=e^{-k(L-rg)}+Ck^{40}e^{-kL+0.691r}+Cr e^{-0.40k}.             \tag{6}
~~~

Choose $b=ke$ with $e=[\mathbb Q(\beta):\mathbb Q(\beta^b)]$. As in the [power field iteration](what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure), start with $b=k$ and iterate $b\mapsto k[\mathbb Q(\beta):\mathbb Q(\beta^b)]$. Successive divisibility and boundedness give such a $b$. The log measure of $\beta^b$ is $l=kg\le t$.

In the Fourier integral for the repeated experiment use $r$ independent characters of $\mathbb Z[\beta]$, with phases $y_{ij}$ at $\beta^i$ measured in turns. The site factor is $(1+\prod_{j\le r}\cos(2\pi y_{ij}))/2$. Apply Hölder with exponent $k$ on the $k$ consecutive groups of $e$ residue classes modulo $b$. In each resulting integral bound the $`k`$th power of each factor by the expectation of $\prod_{j\le r}|\cos(2\pi y_{ij})|^{m_i}$ for independent $m_i\sim{\rm Bin}(k,1/2)$. Delete sites with $m_i=0$.

After fixing the $m_i$, the integrals separate by character. Within one character apply the periodic Gaussian majorant at doubled phase, with variances $m_i/4$ on retained sites. Doubling preserves Haar probability. The resulting Gaussian integer return in a group of $e$ consecutive classes requires a separate zero in each class by linear independence of $1,\ldots,\beta^{e-1}$ over $\mathbb Q(\beta^b)$ after cancelling the initial factor. Thus the [unequal variance estimate (5)](the-first-bit-at-the-cap-with-public-signs.md#gaussian-summation-with-different-variances) applies to each class at log measure $l$, with degree $d'=\deg(\beta^b)$. Its proof allows arbitrary deleted positions.

For each class this costs a factor $e^{rld'}$ independent of width. Each retained site costs $e^{-rl}$ times an error factor of log at most $0.691r$ for $m_i\le40$ and $2.1 r e^{-1.10m_i}$ otherwise. Here we use the largest of the [four quarter bounds](the-first-bit-at-the-cap-with-public-signs.md#averaging-the-binomial-counts) for all copies. A deleted site costs one. Relative to $e^{-rl}$ the average factor is at most $1+R_q$. The zero count contributes $2^{-k}e^{rl}$, and positive counts up to forty contribute at most $Ck^{40}2^{-k}e^{0.691r}$. At larger counts the mean excess over one is at most

~~~math
             2.1 r e^{2.1r e^{-44}}
                    ((1+e^{-1.10})/2)^k\ll r e^{-0.40k},
~~~

using $r<k$. Multiplying, taking the Hölder roots and then sending $w$ to infinity leaves $-rl/k+\ln(1+R_q)/k\le-rg+R_q/k$ in the exponent per position. This proves (6).

### Uniform error through the transition

In (5) write $k_q=\lfloor t/g_q\rfloor$. Then (6) and Jensen for the negative log of the conditional collision probabilities give the first estimate of (4) in the limit of large $w$, with

~~~math
                    E_M=\sum_{q\le M}\frac{R_q}{r_q k_q}.
~~~

It holds at every width because the [conditional entropy increments decrease](the-first-bit-at-the-cap-with-public-signs.md#first-bit-information-and-the-cap). Since $r_q\ge T_M/q$ and $1/k_q\ll q H$, we have $\sum_{q\le M}1/(r_q k_q)\ll MH$. Put $z=MH$. We have uniformly

~~~math
   E_M\ll z\left(
           e^{-t(L-h)/z}
             +z^{-40}e^{-(tL-0.691h)/z}
             +z^{-1}e^{-0.40t/z}\right).                             \tag{7}
~~~

Indeed $r_qg_q\le h+g_q$ gives $k_q(L-r_qg_q)\ge t(L-h)/g_q-O(1)$ even if $r_qg_q>L$. Also $k_q L-0.691r_q\ge(tL-0.691h)/g_q-O(1)$. The latter numerator is bounded below by $(t-0.691)L>0$. Thus for sufficiently small $H$ the polynomial times exponential bounds for the last two errors increase throughout $0<g_q\le z$, giving (7).

Put $m_0=\sqrt{2L/H}$ and $`M_0=\max\{M:HT_M\le L\}=m_0+O(1)`$. The first term in (7) gives a geometric series after inserting $2^{-M}/H$, since

~~~math
         ML+\frac{t(L-h)}{MH}
              \ge Lm_0+(t-L)(m_0-M)-O(1).
~~~

This is the tangent inequality at $m_0$ for $(L-t/2)M+tL/(MH)$, and $t>L$. For the other terms,

~~~math
 \begin{aligned}
     ML+\frac{tL-0.691h}{MH}
              &\ge 2\sqrt{(L-0.691/2)tL/H}-O(1),
     \\ ML+\frac{0.40t}{MH}
              &\ge 2\sqrt{0.40tL/H}.
 \end{aligned}
~~~

Both constants multiplying $H^{-1/2}$ strictly exceed $L\sqrt{2L}$ since $2t(L-0.691/2)>L^2$ and $2t(0.40)>L^2$. Their margins absorb all polynomial factors. This proves the summation in (4).

## Passing to the original length

Return to $x$ and let $s'_w(M)$ be the modular output entropy conditional on the signs at width $w$. For $M\le M_0$ the exponents in the $2n$-site experiment lie below $2n M_0\ll n/\sqrt a$. The [mask comparison (5)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) therefore gives

~~~math
                     s'_{2n}(M)\ge s_{2n}(M)-2n M\epsilon .
~~~

For each fixed sign table, complementing the negative sites in any one coordinate translates that coordinate's outputs and is a bijection on input words. In any modular joint fiber the number of algebraic tuples is therefore at most the product of the individual bounds, irrespective of whether the complementations agree across coordinates.

By decreasing increments and $s'_n(M)\le n a T_M$ we obtain

~~~math
 \begin{aligned}
 J_M&\ge \big(s'_{2n}(M)-s'_n(M)\big)/n,
 \\ aT_M-J_M&\le
       2\left(|a-H|T_M+
             H\sum_{q\le M} q(1-1/e_q)+E_M+M\epsilon\right).
 \end{aligned}                                                       \tag{8}
~~~

Here $M_0<n$ for small $a$ by $na\ge\ln(n+1)$, which follows by successively adding the nonzero powers in the prime field. For $M_0<M\le n$ use $J_M\ge J_{M_0}$, so the bound at $M_0$ needs only the additional term $a(T_M-T_{M_0})$. Under the weights $2^{-M}/a$ that additional tail costs $O(W(H))$, since $T_{M_0+j}-T_{M_0}\ll jM_0+j^2$. Beyond $n$ the total $O(n^2 2^{-n})$ is $O(W(a))$.

Sum (8) using (2)–(4). The repeated bound at $M_0$ costs at most its original term by geometric summation. The transfer error is $O(\epsilon/a)=O(W(a))$. Finally $W(H)\le W(a)+C|H-a|$ by boundedness of the derivative near zero. This gives (1).

The remaining issue in the [signed growth test](the-first-bit-at-the-cap-with-public-signs.md#a-sharp-scale-for-the-deficit) is to force the deficit above every fixed multiple of $W(a)$ as $a\to0$ on some unbounded sequence of bit lengths. Formula (1) identifies two ordinary ways the deficit can be larger near the minimum. Neither is yet forced.
