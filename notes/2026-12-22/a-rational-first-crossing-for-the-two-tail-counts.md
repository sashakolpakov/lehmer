# A rational first crossing for the two tail counts

Here is a version of the [two-tail inequality](one-doubling-inequality-for-two-ordinary-tail-counts.md#the-finite-inequality) with a rational stopping rule. It needs only integer comparisons. We also shorten the interval needed when the width is fixed in advance.

## The integer test

Fix an integer $D\ge2$. At an $n$-bit prime $p$ take a multiplier $x$ of order at least $n$. Put $`m=\lfloor\log_2 n\rfloor`$, $k=2m$, $\ell=\lfloor k/128\rfloor$. Let $`Y_A`$ count the distinct subset sums modulo $p$ of the powers $x^i$ at positions $i\in A$. Write $`Y(W)=Y_{[0,W)}`$.

Take the first integer $W$ in $[Dk,2Dk]$ with

~~~math
                          Y(W)^{625}\ge 2^{626m}.
~~~

Skip the input if there is no such width or if the first width is $Dk$. At the chosen width let $N=\binom Wk$ and for $j=\ell,2\ell$ take

~~~math
       N_j=\#\left\{T\subseteq[0,W): |T|=k,
                \ \sum_{A\subseteq T,\ |A|=m}Y_A
                          \le 2^{m-j}\binom km\right\}.
~~~

**Open inequality.** For arbitrarily large fixed $D$ and infinitely many bit lengths $n$ for each such $D$, prove simultaneously at every input that was not skipped

~~~math
            \boxed{\displaystyle
                      2^k N N_{2\ell}\le 2^k N_\ell^2+N^2.}           \tag{1}
~~~

One may further restrict to order greater than $p^{1/3}$ and a binary collision among the first $\lfloor\sqrt m\rfloor$ positions. The assertion is equivalent to uniform exponential growth. Each finite input uses one width and two counts. The parameters $D,n$ still run through unbounded sets.

For a version using the prescribed width $W=Dk$, it suffices to test (1) only when

~~~math
                     2^{1.0014m}\lt Y(W)<2^{1.0016m}.                  \tag{2}
~~~

With the short collision condition and sufficiently large $D$ followed by sufficiently large $n$, the [positive estimate](one-doubling-inequality-for-two-ordinary-tail-counts.md#rational-bounds-for-the-critical-ratios) gives $`NN_{2\ell}\le N_\ell^2`$ through the lower endpoint.

## The estimates at ratio 626 over 625

Use the [moving width setting](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width) at a nontorsion algebraic unit, or a prime reduction preserving binary equalities. Assume $H=\ln M(\beta)\to0$, $k=2m\to\infty$, $d\ln(6W)=o(k)$ for the degree $d$, and

~~~math
     L=\ln2,\qquad h=L/2,\qquad \tau=L/128,\qquad
     WH/(kh)\to\alpha=1+\delta,\qquad \delta=1/625 .
~~~

For uniform $T$ put $Z(T)$ equal to the mean of $`Y_A`$ over the halves of $T$, and $X(T)=k^{-1}\ln(2^m/Z(T))$. Set $`P_j=N_j/N`$. We prove

~~~math
   \boxed{\displaystyle
       \limsup\frac1k\ln P_\ell\le-0.00490,\qquad
       \liminf\frac1k\ln P_{2\ell}\ge-0.009780.}                    \tag{3}
~~~

In particular $`P_{2\ell}/(P_\ell^2+2^{-k})`$ has lower log rate at least $0.000020$. The two inequalities require different methods. The first uses a choice of moment exponent depending on the parameter of a deterministic vector of weights. The second uses one initial interval of positions.

### The larger loss

Use the [prefix product bound (8)](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width). Take a prefix of fraction $z=0.784478$ and prescribe fraction $r=0.84$ of the sample there, with nearest integer rounding. Put $t=\tanh v=0.2843$ and $s=\tanh(h-v)=(1-3t)/(3-t)$. Then

~~~math
   X(T)\ge h(r-\alpha z)
       +\tfrac12\big((1-r)\ln(1-t^2)+r\ln(1-s^2)\big)-o(1).
~~~

The constant is greater than $0.01083092>2\tau$. The event has log probability $-kD(r\Vert z)+o(k)$ with $`D(r\Vert z)=r\ln(r/z)+(1-r)\ln((1-r)/(1-z))<0.009780`$. This proves the second part of (3).

The [exact arithmetic check](verify_rational_crossing.py) verifies the decimal bounds here and in the extension through $1.0014$. For $b=(a-1)/(a+1)$ use

~~~math
          \left|\ln a-2\sum_{l=0}^8\frac{b^{2l+1}}{2l+1}\right|
             \le \frac{2|b|^{19}}{19(1-b^2)}
~~~

and write $`\mathop{\mathrm{atanh}} t=\tfrac12\ln((1+t)/(1-t))`$.

### The smaller loss

Let $g(y)=y-\ln\cosh y$ and $`G_q(y)=e^{qg(y)}=(1+\tanh y)^q`$. By [the deterministic list estimate (5)](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width), except on an event of superexponentially small probability, $X(T)$ is bounded above up to $o(1)$ by the maximum of $\exp(o(k))$ scores

~~~math
      k^{-1}\sum_{i\in T}g(y_i)+v-\alpha\int(y+v)\,d\rho(y).
~~~

Here $0\le v\le h$, all $`y_i`$ lie in $[-v,h-v]$, and $\rho$ is the population distribution of the $`y_i`$. Write

~~~math
        B_q(v,\rho)=\ln\int G_q\,d\rho+qv-q\alpha\int(y+v)\,d\rho(y).
~~~

It suffices to assign to each vector one of three positive exponents $q$ such that

~~~math
                         q\tau-B_q(v,\rho)>0.00490 .                \tag{4}
~~~

Indeed the log moment of the score times $qk$ is at most $`k B_q+o(k)`$, by independent sampling and conditioning on distinct draws. The threshold for $`P_\ell`$ is $\ell L/k=\tau+O(1/k)$. Use Markov separately on each vector and sum over the list.

Put $`a=\mathop{\mathrm{atanh}}(0.139)`$ and $`b=\mathop{\mathrm{atanh}}(0.202)`$. For $v\in[l,u]$ use the following bounds. The last two columns are strict lower bounds.

| $l$ | $u$ | $q$ | $\ln(1-qu)-q\ln(1-\tanh u)$ | $q(\tau+\delta l)-\delta^2/2$ |
| --- | --- | --- | --- | --- |
| $0$ | $a$ | 0.91 | 0.000011 | 0.004926 |
| $a$ | $b$ | 0.87 | 0.000065 | 0.004904 |
| $b$ | $b$ | 0.86 | 0.000298 | 0.004937 |

The fourth column gives $`G_q(-u)\le1-qu`$. Thus $`G_q(y)\le1+qy`$ on $[-u,h]$, since the second derivative changes sign at most once from positive to negative and the function is concave near zero. With $`w=q\int y\,d\rho`$,

~~~math
      B_q\le\ln(1+w)-\alpha w-q\delta v
              \le \delta-\ln(1+\delta)-q\delta v
              \le \delta^2/2-q\delta v .
~~~

This proves (4) up to $b$, including a bound at $b$ for use with $q=0.86$.

### The last interval

On $b\le v\le h$ use $q=0.86$ and maximize $`B_q`$. The boundary $v=b$ was handled above. At a point mass the value is at most $`q(\delta^2-\delta b)<-0.000279`$, using $\ln\cosh y\ge y^2/4$ on $[-h,h]$ by its second derivative. These bounds suffice for (4).

By the [two-point support argument](the-two-maximizers-at-the-critical-width.md#the-pressure-at-a-moving-width), any other maximizing law has masses $1-z,z$ at $-v,w$. Write $`d_0=v+w\le h`$. If $v>b$, we must have $w>0$, since otherwise decreasing $v$ at fixed $`d_0,z`$ strictly increases the objective by $g'(y)>1$ for $`y<0`$. This also excludes $v=h$. Set $t=\tanh v$, $s=\tanh w$. Varying the split at fixed $`d_0,z`$ gives

~~~math
        (1-z)t(1-t)^q=zs(1+s)^q .
~~~

We show $`d_0=h`$. Otherwise vary $`d_0`$ locally with $z$ fixed, maintaining the split equation. Its two sides have positive logarithmic derivatives in $v,w$ respectively,

~~~math
     f=1/t-q-(q+1)t,\qquad g_1=1/s+q-(q+1)s.
~~~

Indeed $`0<s,t\le1/3`$. Thus $`v'=g_1/(f+g_1)`$ and $`w'=f/(f+g_1)`$ along this curve. Put

~~~math
         F=\frac1q\ln((1-z)G_q(-v)+zG_q(w))+v .
~~~

Then $`B_q/q=F-\alpha zd_0`$. The split equation gives upper tilted mass $t/(s+t)$. Differentiation yields

~~~math
   F'=\frac{t(1-s)}{s+t},\qquad
   F''=\frac{st(1-s)(1+t)((q+1)(t-s+st)-(1-q))}
                {(s+t)^2(1-(q+1)st)} .
~~~

Here $t>0.202$ and $`s\le(1-3t)/(3-t)<0.142`$, so $(q+1)(t-s+st)-(1-q)>0.024$. Thus the second derivative is positive, impossible at an interior maximum.

For $`d_0=h`$ the [one-variable calculation](the-two-maximizers-at-the-critical-width.md#the-transition-and-uniqueness) gives

~~~math
      M(r)=q(hr-C(r))-F_{p_0}(r),\qquad p_0=q\alpha h,
~~~

with at most one interior local maximum. Every maximizing pair with $v>b$ gives such a local maximum. Indeed after introducing the tilted mass $r$ as in that calculation, fixing $r$ optimizes $z$ and the split separately. The optimizing choices are continuous in $r$ and the split constraint stays strict near this pair.

Here is the rational check using the [derivative formulas](one-doubling-inequality-for-two-ordinary-tail-counts.md#a-lower-bound-for-the-jump-at-exponent-one), with $`M'=qJ-F_{p_0}'`$. Use $`0.34657359<h<0.34657360`$ and bracket $`z+p_0z(1-z)=r`$, $t(3-(1-r)t)=r$ by substitution.

| $r$ | $z$ | $t$ | $M'$ |
| --- | --- | --- | --- |
| 0.914 | (0.883205,0.883206) | (0.307375,0.307376) | (0.000028,0.000029) |
| 0.915 | (0.884502,0.884503) | (0.307682,0.307683) | (-0.000026,-0.000025) |

The same bounds give $`M(0.914)<-0.0002447`$ and $`qJ(0.915)-F_{p_0}'(0.914)<0.00013`$. As $J$ and $`F_{p_0}'`$ are increasing, the maximum on the bracket is below $-0.0002445$. This gives $`q\tau-B_q>0.004901`$ in the remaining case, proving (4) and (3).

## From the ratio to the integer test

Under failure of uniform growth take $D\to\infty$ and the [attaining reductions](one-doubling-inequality-for-two-ordinary-tail-counts.md#why-the-two-probabilities-separate) with $DH\to 2\alpha h/3$. Take bit lengths arbitrarily large at each fixed $D$ to preserve all equalities through $2Dk$, make $d\ln(12Dk)=o(k)$, and ensure the short collision and order conditions. The [full count law](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) gives $`\log_2 Y(W)/m`$ tending to $2\alpha/3$ and $4\alpha/3$ at the two endpoint widths. Thus the first crossing exists and is strictly past the left endpoint. At that crossing

~~~math
                        2^{\alpha m}\le Y(W)<2^{\alpha m+1}
~~~

since one position increases the count by at most a factor of two. Applying the full count law there gives $WH/(kh)\to\alpha$. Estimate (3) now contradicts (1) on any proposed sequence of good widths and bit lengths.

For (2) keep $W=Dk$. Before choosing the bit length round the power of the starting unit to target $DH/h=\alpha-D^{-1/2}$ with error $O(1/D)$, using starting log measure below $D^{-2}$ as in the cited construction. Choose the bit length large enough for $`d\ln(6W)/(mL)<1/(3\sqrt D)`$. The embedding bound forces $`\log_2 Y(W)/m<\alpha`$, while the full count law still gives limit $\alpha$, hence eventually the strict lower bound in (2). Estimate (3) applies again.

Conversely, under uniform growth the [above-critical estimate](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) at exponent $128$ gives $`P_{2\ell}\le2^{-k}`$ eventually, uniformly in these widths by Markov's inequality. This proves both reductions. The inequality at the rational crossing remains open.
