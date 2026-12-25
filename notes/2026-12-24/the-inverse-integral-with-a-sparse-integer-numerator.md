# The inverse integral with a sparse integer numerator

## A bound independent of the exponent span

Let $P$ be a monic irreducible reciprocal polynomial in $\mathbb Z[T]$ with $`0<H=\ln M(P)\le1`$. Let $F$ be an integer Laurent polynomial with $k\ge1$ nonzero terms and $P\nmid F$. Write $dm=dt/(2\pi)$ for normalized angular measure. For an absolute $C$ we have

~~~math
     \boxed{\displaystyle
       \int \left|\frac{F(e^{it})}{P(e^{it})}\right|^2 dm(t)
                  \ge H^{-3}\exp(-C k).}                              \tag{1}
~~~

In particular an integral at most $`C_0/H`$ would require $k\gg\ln(1/H)$ as $H\to0$, even with arbitrary coefficient sizes and arbitrary gaps. The [resultant estimate (3)](a-derivative-obstruction-from-the-integral-of-the-reciprocal.md#an-inverse-gram-bound) instead charges the degree. The [quarter-period test](quarter-period-checks-on-a-returning-list.md#the-cost-of-a-nonzero-polynomial-remainder) gives a qualitative obstruction for unrestricted numerators.

A unit-circle root makes the integral infinite by irreducibility. Otherwise write $\deg P=2s$, let $`z_1,\ldots,z_s`$ be the roots inside the circle and put $h=H/s$. The outside roots are their reciprocals. As $P$ is real,

~~~math
       |P(e^{it})|=e^H\prod_{i=1}^s |1-\overline{z_i}e^{it}|^2 .
~~~

## Extracting one block by translations

List the exponents $`n_1\lt\cdots\lt n_k`$ of $F$ and put $`t_i=h n_i`$. Mark all intervals $`[t_i,t_j]`$ with $i\lt j$ and $`t_j-t_i\lt j-i`$. Their union has length at most $3k$. Indeed greedily select disjoint marked intervals in decreasing order of length. Their lengths sum to at most $k$ by disjointness of the index intervals, and their concentric triples cover the union.

Split the list at every gap containing an unmarked point. Each resulting block has scaled span at most $3k$. Indices $i\lt j$ in different blocks satisfy $`h(n_j-n_i)\ge j-i`$. Choose a block whose terms sum to a Laurent polynomial not divisible by $P$, and translate its exponents to start at zero. The resulting polynomial $A$ has degree $a\le3k/h$.

Fix a small absolute $0\lt\epsilon\lt1$ to be chosen below. For a set $V\subseteq[0,\epsilon h]$ of at most $4^k$ shifts we have

~~~math
       |A(e^{it})|^2\le\exp(C_\epsilon k)
               \int|F(e^{i(t+v)})|^2\,d\lambda(v)                       \tag{2}
~~~

for a probability measure $\lambda$ supported on $V$.

To prove this let $`S_\delta`$ translate an angle by $\delta$. Build a linear combination $`B_{ij}`$ of translations acting on the frequencies $`n_i,\ldots,n_j`$ by the indicator of the selected block. On constant runs use zero or the identity. Otherwise the endpoints are in different blocks. Choose

~~~math
     \delta=\min\{\epsilon h/k,\pi/(n_j-n_i)\},
     \qquad a_l=e^{\mathrm i n_l\delta}\quad(l=i,j).
~~~

Then $`|a_j-a_i|\ge c\epsilon(j-i)/k`$. Use

~~~math
  B_{ij}=\frac{a_j I-S_\delta}{a_j-a_i} B_{i,j-1}
              +\frac{S_\delta-a_i I}{a_j-a_i} B_{i+1,j}.
~~~

The two multipliers sum to one, and at each endpoint the unwanted term vanishes. By induction with $l=j-i$, there are at most $4^l$ translations of size at most $l\epsilon h/k$, with sum of absolute coefficients at most $(Ck/\epsilon)^l/l!$. Apply $`B_{1k}`$ to $F$, giving the chosen block up to a factor of modulus one. Take probabilities proportional to the absolute coefficients of these translations. Cauchy–Schwarz and the factorial bound give (2).

## The Poisson measure and its displacement

Put $`u_i=e^{-h}z_i`$. Let $\mu$ be the average of the Poisson measures at $`u_i`$ and write $p=d\mu/dm$. Divide the circle into $s$ equal arcs and put $`Q=s\sum_J\mu(J)^2`$. The [crowded arc estimate (5)](a-derivative-obstruction-from-the-integral-of-the-reciprocal.md#crowded-arcs-and-poisson-averages) applied to these $s$ points gives

~~~math
     \frac1s\sum_{i\ne j}\ln|1-\overline{u_i}u_j|
                        \le\ln s+C-cQ ,
~~~

where $c>0$ is absolute. On the diagonal the mean of $`1-|u_i|^2`$ is at most $4H/s$, since $`\sum_i -\ln|z_i|=H`$. Define the smoothed logarithm

~~~math
       L(t)=H+2\sum_i\ln|1-\overline{u_i}e^{it}|.
~~~

By Poisson integration and Jensen,

~~~math
        \int L\,d\mu
           = H+\frac2s\sum_{i,j}\ln|1-\overline{u_i}u_j|
           \le 2\ln H+C-2cQ .                                      \tag{3}
~~~

Also $`\ln|P(e^{it})|\le L(t)+H`$ since
$`|1-e^{-h}v|^2\ge e^{-h}|1-v|^2`$ for $`|v|\le1`$.

Two useful norm estimates are

~~~math
             \|p\|_2^2\ll Q/H,\qquad
             \|L'\|_2=s\|p-1\|_2 .                                  \tag{4}
~~~

Each Poisson density has logarithmic derivative $O(1/h)$ since $`|u_i|\le e^{-h}`$. Thus $p(t)$ is at most $C/h$ times the mass within angular distance $h$ of $t$. Integrate against $d\mu(t)$ and use that this neighborhood meets only the containing arc and its neighbors. This gives $`\|p\|_2^2\ll h^{-1}\sum_J\mu(J)^2`$. For the second equality $s(p-1)$ and $L'$ are the real and imaginary parts of $`2\sum_i\overline{u_i}e^{it}/(1-\overline{u_i}e^{it})`$, whose frequencies are strictly positive.

By Jensen, $`D(\mu\Vert m)\le\ln\|p\|_2^2\le\ln(1/H)+\ln Q+C`$. For the denominator use the largest value over the displacement interval. Its increase in the mean of $L$ is at most

~~~math
   \int p(t)\int_0^{\epsilon h}|L'(t+v)|\,dv\,dm(t)
            \le \epsilon h\|p\|_2\|L'\|_2\ll\epsilon Q
~~~

by (4). Fixing $\epsilon$ small enough in terms of (3) now gives

~~~math
       \int\sup_{0\le v\le\epsilon h}\ln|P(e^{i(t+v)})|\,d\mu(t)
                                      \le 2\ln H+C-cQ .
~~~

For any probability $\lambda$ on $[0,\epsilon h]$ put $`R(t)=\int|F(e^{i(t+v)})|^2\,d\lambda(v)`$. By translation invariance the integral in (1) equals the $m$-mean of $`\int |(F/P)(e^{i(t+v)})|^2\,d\lambda(v)`$. Bound the denominator by its local maximum and use Jensen under $\mu$, paying $D(\mu\Vert m)$. Since $2cQ-\ln Q$ is bounded below, this gives

~~~math
       \int|F/P|^2\,dm\gg H^{-3}\exp\left(\int\ln R\,d\mu\right).    \tag{5}
~~~

## The integer contribution

Let $`\mu_0`$ denote the original Poisson mixture at $`z_i`$. Subharmonicity for $A(T)$ and $T^a A(1/T)$ gives

~~~math
       2s\int\ln|A|\,d\mu_0\ge
                      \ln|\mathop{\mathrm{Res}}(P,A)|-aH\ge-aH .
~~~

The last inequality uses the nonzero integer resultant. Moving the points to $`u_i`$ decreases this mean of $`\ln|A|`$ by at most $ah/2$. Indeed each linear factor has boundary log modulus of the form $`b+\ln|1-v e^{it}|`$ with $`|v|\le1`$. Its Poisson integral at $z$ is $`b+\ln|1-vz|`$, so the same radial inequality used after (3) applies. As $ah\le3k$, (2) implies

~~~math
             \int\ln R\,d\mu
                    \ge 2\int\ln|A|\,d\mu-O(k)
                    \ge-O(k).
~~~

This proves (1) by (5).

## No loss for separated exponents

Write $`F(T)=\sum_j c_j T^{n_j}`$. The following two consequences of (5) hold with absolute constants, independently of $k$.

First suppose one exponent satisfies $`\sum_{j\ne l}|n_j-n_l|^{-1}\le\epsilon h/\pi`$. Take $\lambda$ to be the law of a sum of independent fair choices between zero and $`\pi/|n_j-n_l|`$ for $j\ne l$. These shifts lie in $[0,\epsilon h]$. Averaging $`F(e^{i(t+v)})e^{-\mathrm i n_l v}`$ over $v$ leaves only $`c_l e^{\mathrm i n_l t}`$. Thus $`R(t)\ge |c_l|^2`$ and

~~~math
                 \int|F/P|^2\,dm\gg H^{-3}|c_l|^2 .
~~~

Second suppose consecutive exponents differ by at least $`D\ge C_1/h`$ for a sufficiently large absolute $`C_1`$. Then

~~~math
                 \int|F/P|^2\,dm\gg H^{-3}\sum_j|c_j|^2.              \tag{6}
~~~

Take $\lambda$ to be the sum law of two independent uniforms on $[0,\epsilon h/2]$. In $R(t)$ the coefficient multiplying $`c_j\overline{c_l}`$ for $j\ne l$ has modulus at most $`16/(\epsilon h D|j-l|)^2`$ by integrating each exponential. Each off-diagonal row sum in absolute value is at most $1/2$ for large enough $`C_1`$. Using $`2|c_jc_l|\le |c_j|^2+|c_l|^2`$ gives $`R(t)\ge\tfrac12\sum_j |c_j|^2`$ everywhere. Apply (5) to get (6).
