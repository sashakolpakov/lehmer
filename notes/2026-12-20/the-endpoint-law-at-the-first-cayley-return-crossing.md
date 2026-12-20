# The endpoint law at the first Cayley return crossing

## A test at the specified integer

At an $n$-bit prime $p$ let $x$ have order at least $n$. Take independent steps $x^I-x^J$ with $I,J$ independent uniform positions in $[0,n)$. Write $M_h(y)$ for the probability of ending at $y$ at time $h$, $M_h=M_h(0)$, and

~~~math
   r=\min\{h\ge1:4^h M_h\ge1\},\qquad
   S=\ln\left|\left\{\sum_{i\in A}x^i:A\subseteq[0,n)\right\}\right|,
   \qquad s=S/n .
~~~

If uniform exponential growth of the ordinary sums fails, there is a sequence with $S\to\infty$, $s\to0$, $r\sim S/\ln4$ on which, at **exactly** $h=r$,

~~~math
       \boxed{\displaystyle
        \frac{M_r(1-x^{\lfloor n/2\rfloor})}{M_r}\longrightarrow1-\ln2,
              \qquad \frac{M_{r+1}}{M_r}\longrightarrow1.}            \tag{1}
~~~

Thus among ordered lists of $2r$ positions with equal sums on the two sides, the chance that a specified positive slot is the first position is $(1-\ln2+o(1))/n$. For a specified interior position at proportional distance from the ends it is $(1+o(1))/n$.

The same conclusion holds with the two end positions exchanged. More generally let $2h/S=\lambda$ range in **any** compact interval inside $(1,\infty)$, and put $\partial i=\min(i,n-1-i)$. Uniformly over every such integer time and $\partial j\ge\delta n$ for fixed $0<\delta<1/2$,

~~~math
    \frac{M_h(x^i-x^j)}{M_h}=
     \begin{cases}
        1-\lambda^{-1}+o(1) & s\partial i=o(1),
        \\ 1+o(1) & \partial i\ge\delta n .
     \end{cases}                                                       \tag{2}
~~~

The condition $s\partial i=o(1)$ allows any bound tending to zero. There is no exceptional set of times in (2). The [earlier argument using a mixture](the-two-endpoints-of-a-positive-cayley-return.md#a-law-at-exact-times-in-the-prime-cycle) allowed $o(S)$ exceptions. We use the [comparison between separated moments](an-order-comparison-for-exact-cayley-return-times.md#a-finite-inequality) to remove them.

## Comparison with two exponential integrals

Use the sequence in the [balanced exponential estimate (3)](the-two-endpoints-of-a-positive-cayley-return.md#a-balanced-exponential-integral). We will also need uniformity after removing up to $o(n)$ end sites. For width $m\sim n$ starting at zero write $M_{m,h}(y)$ and $M_{m,h}$ for the corresponding probabilities. Translation of the positions just multiplies the whole sum by a power of $x$. Put

~~~math
     A_m(\xi)=\frac1m\sum_{i\lt m}e^{2\pi\mathrm i\xi x^i/p},
     \quad X_m=\mathop{\mathrm{Re}}(e^{\mathrm i\phi} A_m(\xi)),
     \quad S'=ms ,
~~~

with $\xi,\phi$ independent uniform on the prime cycle and the circle. The absolute exponential mean satisfies $\ln\mathbb E e^{S'|X_m|}=o(S)$ as in the [prime application](an-order-comparison-for-exact-cayley-return-times.md#applying-the-comparison-at-the-prime). For even $k$ with $k/S'$ in a compact subinterval of $(1,\infty)$ we have

~~~math
                  \ln\mathbb E X_m^k=-S'+o(S).                       \tag{3}
~~~

For the upper bound use $|X_m|^k\le e^{-S'(1-|X_m|)}$. For the lower bound use $\mathbb E X_m^k=2^{-k}\binom k{k/2} M_{m,k/2}$. The positive list of $k/2$ positions has at most $e^{mH}(6n)^d$ possible sums by the same algebraic norm packing as in the balanced estimate, where $H\sim s$ and $d\ln(6n)=o(S)$. Apply Cauchy–Schwarz to its collision probability. Likewise for every fixed $\epsilon>0$, the contribution from $|X_m|\le1-\epsilon$ is exponentially smaller than (3), using $k\ge(1+\kappa)S'$ for some $\kappa>0$. In particular $\mathbb E_{\nu_{m,h}}(1-|A_m|^2)=o(1)$, where $\nu_{m,h}$ has density $|A_m|^{2h}/M_{m,h}$ on $\xi$.

For $t/s$ in the same type of compact interval let $B_{m,t}(y)$ be the mean of $\cos(2\pi\xi y/p)$ under the weight $e^{mtX_m}$. Integrating in $\phi$ gives a positive mixture of the ratios $M_{m,j}(y)/M_{m,j}$ with weights proportional to

~~~math
                      \frac{(mt/2)^{2j}}{(j!)^2}\, M_{m,j}.
~~~

For fixed $\eta>0$ the mixture puts exponentially small mass on $|2j-mt|>\eta S'$. Indeed the log moment generating function of $2j$ at $v$ near zero is $mt(e^v-1)+o(S)$ by the balanced estimate, so the exponential Markov bound applies.

Take $\lambda'=2h/S'$ and $t_\pm=s(\lambda'\pm 2\eta)$ with $\eta$ sufficiently small. On the main part of each mixture the times are separated from $h$ by at least $\eta S'/2$. Equations (2) of the order comparison and (3) here give, simultaneously for every $y$,

~~~math
     \boxed{\displaystyle
       B_{m,t_-}(y)-e^{-c_\eta S}
            \le \frac{M_{m,h}(y)}{M_{m,h}}
            \le B_{m,t_+}(y)+e^{-c_\eta S}.}                          \tag{4}
~~~

Here the constant can be decreased to absorb the tails. At endpoint and interior differences use the [exponential estimates (4)–(5)](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights) on this width. They apply since $m/n\to1$, with distances measured from the ends of that width. For one endpoint and an interior site the bounding limits are $1-1/(\lambda'\pm2\eta)$ up to $o(1)$. For two interior sites both sides tend to one. Let $\eta$ decrease to zero to prove (2) on every such width. Equation (1) follows since $2r/S\to1/\ln2$, and $M_{r+1}/M_r$ is the average of these ratios over all ordered pairs of positions.

## A specified slot and the gaps at both ends

Write $U$ for the smallest of all $2h$ positions and $V$ for $n-1$ minus the largest. Uniformly on the same compact intervals and at every integer time, for $L,R\ge0$ integral with $s(L+R)$ bounded,

~~~math
     \boxed{\displaystyle
      \Pr(U\ge L,\ V\ge R\mid\text{return at }h)
                    = e^{-(\lambda-1)s(L+R)}+o(1).}                   \tag{5}
~~~

In particular at the first crossing, $sU$ and $sV$ given return converge jointly to independent exponentials of rate $1/\ln2-1$.

At width $m\sim n$ fix the first positive slot at position $i$ and sum over the position of the first negative slot. The conditional probability at $i$, multiplied by $m$, is exactly

~~~math
    \frac{M_{m,h-1}}{M_{m,h}}\,
      \frac1m\sum_{j\lt m}
          \frac{M_{m,h-1}(x^j-x^i)}{M_{m,h-1}} .
~~~

The first factor tends to one by concentration in (3). All summands are between zero and one since the spectral weights are nonnegative. Thus (2) at $h-1$, followed by letting the interior margin $\delta$ decrease to zero, proves the slot assertions. The same holds for every slot by symmetry.

For any two distinct slots the chance that both equal a prescribed endpoint given return is at most $O(m^{-2})$. Indeed the absolute Fourier integral after fixing them is at most $M_{m,h-1}$ times $m^{-2}$, irrespective of their signs. Summing the individual probabilities and bounding pair intersections, the conditional probability that a specified endpoint is used at least once equals

~~~math
         \frac{2h}{m}(1-1/\lambda+o(1))+O(h^2/m^2)
                            =(\lambda-1)s+o(s).
~~~

Given that an endpoint is unused, the law is the uniform experiment on the shorter interval conditioned on return. Remove $L+R$ endpoints successively in the desired order. All intermediate lengths are asymptotic to $n$ and multiplying the avoidance probabilities gives (5). The same calculation works when $L+R=o(n)$ with log probability $-(\lambda-1+o(1))s(L+R)$, including when the product tends to zero.

For any given set $I$ of interior sites at distance at least $\delta n$ from both ends with $s|I|$ bounded, conditional on return and on these end gaps, the signed counts of visits on $I$ together have total variation distance $o(1)$ from independent Poisson variables of mean $h/n$ for each site and each sign. Indeed after deleting the endpoints, apply the [coefficient norm argument for the interior counts](the-two-endpoints-of-a-positive-cayley-return.md#all-visits-on-a-prescribed-interior-set) with zero additional gaps. It needs only concentration of the modulus and the interior case of (2). To see this directly, write $z_i=e^{2\pi\mathrm i\xi x^i/p}$ on the reindexed interval. On $|A_m|\ge1/8$ the quantities $z_i/A_m$ tend to one in mean absolute error under $\nu_{m,h}$, uniformly over the indicated sites. This follows by averaging $\mathbb E_{\nu_{m,h}}|z_i-z_j|^2$ over $j$ using (2). The generating function with variables $w_i^+,w_i^-$, after factoring out $|A_m|^{2h}$, is within $O(1/S)$ in coefficient norm of

~~~math
       \exp\left(\frac hm\sum_{i\in I}
        \left((w_i^+-1)\frac{z_i}{A_m}
                    +(w_i^--1)\frac{\overline z_i}{\overline A_m}\right)\right).
~~~

Each factor before raising to the $h$-th power is within $O(1/S)$ of one in this norm, giving the estimate by the log series. The coefficient norm of the omitted region before division by $M_{m,h}$ is at most $(1/8+2|I|/m)^{2h}$, negligible by (3). Since the displayed exponent has bounded norm, replacing the ratios by one and $m$ by $n$ costs $o(1)$ in expected coefficient norm. This gives the claimed product law.

## What would suffice for a gap

The number $1-\ln2$ in (1) is a specific target quite far from either zero or one. For any fixed $\epsilon>0$, ruling out

~~~math
       \left| M_r(1-x^{\lfloor n/2\rfloor})/M_r-(1-\ln2)\right|
                                                        <\epsilon
~~~

at every sufficiently large eligible input with $r\le\delta n$ for some fixed $\delta>0$ would prove uniform exponential growth. The proof establishes the value forced by failure. It does not exclude it.
