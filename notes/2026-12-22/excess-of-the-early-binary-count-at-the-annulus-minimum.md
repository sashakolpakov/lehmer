# Excess of the early binary count at the annulus minimum

## A restriction at every early width

Run the [annulus experiment on one prime cycle](the-annulus-test-from-subset-counts-on-one-prime-cycle.md#a-finite-experiment), with either the nine-bit base or the capped ordinary binary base. At index $m$ it selects a prime $p$ and a multiplier $x$ minimizing the product of the counts $`Y_k`$ for $1\le k\le K=m^5$. The word uses exponents $-n$ through $n$, with $n=m^6$, and $k$ extra binary digits at each of the middle $4m$ positions. Keep the selected pair at each index and put

~~~math
   s=s_m,\qquad H_m=\frac{\ln Y_0}{2n},\qquad
   \Lambda_m=1-\frac{\ln Y_0}{\ln Y_K},\qquad
   A_m(v)=\ln\left|\sum_{j=0}^{v-1}\{0,x^j\}\right|.
~~~

Here $`s_m`$ is the selected average of $`\ln Y_k/(2n)`$ for $1\le k\le K$, capped if applicable. Set $`\Lambda_m=0`$ whenever the cap is active. All the early counts $`A_m(v)`$ use ordinary bits, also for the nine-bit version.

**Theorem.** For all large $m$ with $`s_m`$ sufficiently small and **every** integer $v$ in the indicated range,

~~~math
  \boxed{\displaystyle
    \Lambda_m\ll
       \left(\frac{r}{1+\ln r}\right)^{3/4}
            \left(\frac{A_m(v)}v-H_m\right)_+ +\frac1m,
       \qquad r=\frac{v}{m s},\quad m s\le v\le m s^{-1/3}.}          \tag{1}
~~~

In particular at the single width $v=m$,

~~~math
       \Lambda_m\ll
           \frac{s^{1/4}}{(\ln(1/s))^{3/4}}
                  \frac{(A_m(m)/m-H_m)_+}{s}+\frac1m .               \tag{2}
~~~

The implied constants are absolute and uniform over ties. The positive part takes the maximum with zero.

Here is a summable part of the loss. Fix $`0<\beta<\gamma<1/4`$ and $C>0$. Let

~~~math
   l_m=\max\{8,\lfloor m\exp(-s_m^{-\beta})\rfloor\},
        \qquad
   D_m=\max_{l_m\le i\le m}\ln(s_i/s_m).
~~~

Select all $m$ at which **at least one** of the widths in (1) satisfies

~~~math
             \left(\frac{r}{1+\ln r}\right)^{3/4}
                  \left(\frac{A_m(v)}v-H_m\right)_+
                                  \le C s_m^\gamma D_m .             \tag{3}
~~~

Then unconditionally

~~~math
                 \boxed{\displaystyle
                   \sum_{m\ \mathrm{selected}}\frac{\Lambda_m}{m}
                              <\infty.}                              \tag{4}
~~~

For example, with any fixed $`0<a<1/8`$, the following test at $v=m$ alone also gives a summable contribution,

~~~math
         A_m(m)/m-H_m
            \le C s_m^{-a}(s_{\lfloor m s_m^a\rfloor}-s_m)_+ .        \tag{5}
~~~

Use (5) only once its earlier index is at least eight. Consequently, any divergence in the annulus experiment persists after discarding all indices passing (3), even with the long comparison interval and the freedom to choose the early width. The estimates do not show summability on the complementary indices.

## The radial information and a possible loss of degree

We work with $m$ large and $`s_m`$ small enough that the cap is inactive. By the [transfer and approximation (7)](the-annulus-test-from-subset-counts-on-one-prime-cycle.md#the-radial-quantity-read-by-the-central-positions), the chosen pair lifts to a nontorsion unit $\alpha$ of degree $d$ with monic minimal polynomial $P$, log measure $h$ and conjugates $`z_i`$. Write $T=(\ln2)/m$, $`u_i=|\ln|z_i||`$ and

~~~math
     G_P(m)=h+\sum_{i=1}^d\frac{(T-u_i)_+^2}{4T},\qquad
     L_P(T)=h+\tfrac12\sum_i(T-u_i)_+ .
~~~

With $`g_m`$ the minimum of $`G_P(m)`$ over all such polynomials, including the constant competitor in the capped version, we have

~~~math
        H_m=h+O(m^{-3}),\quad s_m=g_m+O(m^{-3})=G_P(m)+O(m^{-3}),
        \quad \ln Y_K/(2n)=L_P(T)+O(m^{-3}).
~~~

In particular $d\ll ms$, $h\ll s$, and $s\gg1/m$, since $`L_P(T)\ge G_P(m)\ge dT/4`$. The transfer preserves the whole equality partition at the base width. Since $`m s^{-1/3}\ll m^{4/3}<n`$, each $`A_m(v)`$ in (1) equals the native log count at $\alpha$. We have

~~~math
                     \Lambda_m\ll\frac{d}{ms}+m^{-2}.                 \tag{6}
~~~

Suppose for some prime $q$ the relative degree $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ exceeds one. If $`e<q`$, the norm $\delta$ of $\alpha$ to $\mathbb Q(\alpha^q)$ satisfies $\delta^q=(\alpha^q)^e$. By Bézout there is a unit $\theta$ in that subfield with $\theta^q=\alpha^q$. It generates the subfield. Its list of log radii is that of $\alpha$ with the multiplicity of each entry divided by $e$, since each embedding has $e$ extensions. Its score $`G_P(m)/e`$ contradicts $`G_P(m)=g_m+O(m^{-3})`$ and $`g_m\gg1/m`$.

The only remaining possibility is $e=q$, because $\alpha$ solves a degree-$`q`$ equation over the subfield. Then the score of $\alpha^q$ is $`G_P(qm)`$, so

~~~math
     O(m^{-3})\ge G_P(m)-G_P(qm)
                 \ge (1-1/q)(G_P(m)-h).
~~~

For the last inequality each squared positive-part contribution at $T/q$ is at most $1/q$ times its value at $T$. Cauchy–Schwarz gives

~~~math
       (L_P(T)-h)^2\le dT(G_P(m)-h)\ll s m^{-3},
~~~

so $`\Lambda_m\ll m^{-1}`$ by $s\gg1/m$. This proves (1) on all indices with such a degree loss. We may henceforth assume $[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]=1$ for every prime $q$.

## The excess forced at a shorter width

Fix $v$ in (1), let $`S=A_m(v)`$ and write $X=S-vh$. We show

~~~math
                  X\gg d\, r^{1/4}(1+\ln r)^{3/4}.                 \tag{7}
~~~

If $S/v$ exceeds a sufficiently small fixed constant, decrease the cutoff on $s$ to ensure $X\gg v$. Then (7) follows from $d\ll ms$, $v=msr$ and $1+\ln r\le r$.

Otherwise apply the [full gcd comparison (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) to ordinary binary sums at $\alpha$. It gives a monic integer multiple $F$ of $P$ with unit constant term, degree $D$ and log measure $H$, with $h\le H\le S/v$. Let $`f_F(w)`$ be the log volume of its first $w$ coefficient shifts and $`E_F(w)=f_F(w)-wH`$. The comparison gives

~~~math
       d\le D\ll S-vH\le X,\qquad E_F(v)\ll S-vH\le X .
~~~

Consequently, at every $1\le w\le v$,

~~~math
               D+f_F(w)\ll X+wh .                                    \tag{8}
~~~

Indeed $`E_F`$ is nondecreasing by monicity and Jensen, and $w(H-h)\le v(H-h)\le X$.

For bounded $r$, (7) follows already from $d\le D\ll X$. For large $r$ choose $w=\lfloor c d r\rfloor$ with a sufficiently small fixed $c>0$, so $w\le v$. At this width the [successive resultant inequality (8)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) gives

~~~math
                 D+f_F(w)\gg d r^{1/4}(\ln r)^{3/4}.                 \tag{9}
~~~

For clarity put $R=w/d\asymp r$, $Q=c'\sqrt{R\ln R}$, and take all $j\asymp Q/\ln Q$ primes in $[Q,4Q]$. With $c'$ sufficiently small, $jQ\le R$. Each relative degree at these primes is one, so the cited inequality bounds the left side below by a constant times $d\sqrt j\ln Q$, giving (9). There is no restriction on the other factors of $F$.

Since $r\le s^{-4/3}$, the term $wh$ in (8) is $O(drs)=O(d r^{1/4})$. It is absorbed into (9) for sufficiently large $r$. This proves (7). Dividing (7) by $v=msr$ and applying (6) proves (1), since replacing $h$ by $`H_m`$ costs at most $O(m^{-3} r^{3/4})=O(m^{-2})$. Substitution of $v=m$ gives (2).

## Summing over the comparison intervals

If $`s_m`$ has a positive limit, the [annulus theorem](the-annulus-test-from-subset-counts-on-one-prime-cycle.md#a-finite-experiment) gives summability over all indices. Otherwise $`s_m\to0`$, since $`s_m=g_m+O(m^{-3})`$ and the exact minima $`g_m`$ are nonincreasing. The [degree lower bound used there](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives $`s_m\gg(\ln\ln m/\ln m)^3`$. In particular $`s_m^{-\beta}=o(\ln m)`$, so $`l_m\ge\sqrt m`$ eventually.

For each large $j$ group the indices with $`2^{-j-1}<g_m\le2^{-j}`$. Such indices form a finite interval, possibly empty. On this interval $`s_m\asymp 2^{-j}`$ and $`\ln s_i=\ln g_i+O(i^{-2})`$ for $`i\ge l_m`$. Hence

~~~math
        D_m\le \ln(g_{l_m}/g_m)+O(m^{-1}),
        \qquad  \ln(m/l_m)\ll 2^{\beta j}.
~~~

Write $`a_i=\ln(g_i/g_{i+1})\ge0`$. The term $`a_i`$ in the telescoping sum from $`l_m`$ through $m-1$ can occur only when $`i<m\le i\exp(C_1 2^{\beta j})`$. The sum of $1/m$ on those indices is $O(2^{\beta j})$. The sum of all $`a_i`$ up to the end of the interval is $O(j+1)$ by telescoping, using only $i$ strictly below its last index. Therefore

~~~math
    \sum_{2^{-j-1}\lt g_m\le2^{-j}}\frac{s_m^\gamma D_m}{m}
       \ll (j+1)\,2^{-(\gamma-\beta)j}+2^{-\gamma j}.
~~~

This is summable. Equations (1) and (3) prove (4).

Finally let $`0<a<1/8`$ and put $`i=\lfloor m s_m^a\rfloor`$. Then $`i\ge l_m`$ eventually in the case $`s_m\to0`$. Testing the same polynomial at the two indices gives $`g_i/g_m\le m/i`$, since $`tG_P(t)`$ is nondecreasing by (5) of the annulus test. The constant competitor also has this property. Consequently $`s_i/s_m\ll s_m^{-a}`$. By $y-1\le y\ln y$ for $y\ge1$ we obtain

~~~math
       s_m^{-a}(s_i-s_m)_+\ll s_m^{1-2a} D_m .
~~~

At $v=m$ the left side of (3) under hypothesis (5) is therefore $`O_C(s_m^{1/4-2a}D_m)`$. Choose $`0<\beta<\gamma<1/4-2a`$ to apply (4).
