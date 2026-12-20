# Mixing ordinary words on a geometric list of dilates

The [ordered dilate test](a-bounded-ratio-of-three-counts-of-ordered-dilates.md#three-integer-counts) asks how long a geometric list of copies of an ordinary binary set can stay independent. Along any sequence where this length tends to infinity, typical lists have a sharp transition. Below the counting threshold almost every list is injective. Just above it almost every list covers almost the whole prime field. There is a second sharp transition for the actual fair bits, at their collision threshold. Both upper bounds use the consecutive powers inside a word.

## Two thresholds

At an odd prime $p$ put $n=\lceil\log_2 p\rceil$ and fix $x$ of order at least $n$ in $\mathbb F_p^\times$. Let $\mu_m$ be the law of the ordinary sum of independent fair bits against $1,x,\ldots,x^{m-1}$ and $S_m$ its support. Write

~~~math
 \begin{aligned}
   S&=S_n, & u&=\ln |S|, & a&=-\ln\sum_z\mu_n(z)^2,
   \\ T_S&=\frac{\ln p}u, & T_2&=\frac{\ln p}a, & 1&\le T_S\le T_2 .
 \end{aligned}
~~~

Choose $y$ uniformly in $\mathbb F_p^\times$. For a finite nonempty index set $I$ of nonnegative integers let $A_I(y)=\sum_{j\in I}y^j S$. Write $\nu_{I,y}$ for the law of $\sum_{j\in I}y^j X_j$ with independent $X_j$ of law $\mu_n$. Use the squared relative error

~~~math
       \chi^2(\nu)=p\sum_z(\nu(z)-1/p)^2=p\sum_z\nu(z)^2-1 .
~~~

First take $I=[0,t)\cap\mathbb Z$, omitting $I$ in favor of $t$. As $n\to\infty$, for fixed $0<\epsilon<1$, the following assertions hold.

* If $T_S\to\infty$, at $t\le(1-\epsilon)T_S$ the map from $S^t$ to $A_t(y)$ is injective outside a proportion $O(p^{-\epsilon/2})$ of the $y$. For **every** $y$ in this range the image has density at most $p^{-\epsilon}$.
* If $T_2\to\infty$, at $t\le(1-\epsilon)T_2$ we have $\chi^2(\nu_{t,y})\ge p^\epsilon-1$ for **every** $y$.
* For $T=T_S$ or $T=T_2$ tending to infinity and $t\ge(1+\epsilon)T$, the corresponding upper estimate holds outside a proportion at most $n^{-c\epsilon}$ of the $y$, with an absolute $c>0$.

~~~math
 \boxed{\begin{aligned}
           T=T_S &: \quad 1-|A_t(y)|/p\le n^{-c\epsilon},
           \\ T=T_2 &: \quad \chi^2(\nu_{t,y})\le n^{-c\epsilon}.
 \end{aligned}}                                                        \tag{1}
~~~

All the statements for initial intervals hold simultaneously in the indicated ranges of $t$, by monotonicity. At any $t$ giving $|A_t(y)|>p/2$ we also have $A_{2t}(y)=\mathbb F_p$, since $A_t(y)$ and every translate of $-y^t A_t(y)$ intersect. The support bound uses an auxiliary probability on $S$. It need not give the same bound for the fair bits at $T_S$. We give a finite estimate, the window size and the bounded threshold cases below. A [separate argument using disjoint sets of positions](exact-coverage-just-above-the-counting-limit-for-geometric-dilates.md#the-transition) gives exact coverage and pointwise mixing with a wider window.

## A finite estimate on any set of columns

Let $t=|I|$, $D=\max I-\min I$, $1\le k\le t$, $0\le r<n$, and

~~~math
       b=1-k/t,\qquad B(v)=\frac{pD}{p-1}+p\exp(-k(v-r\ln2)).
~~~

Then

~~~math
 \boxed{\begin{aligned}
   \mathbb E_y\big[\chi^2(\nu_{I,y})^{k/t}\big]
                      &\le B(a)(r+1)^{-b},
   \\ \mathbb E_y\big[(p/|A_I(y)|-1)^{k/t}\big]
                      &\le B(u)\left(\frac{e k}{r+1}\right)^b .
 \end{aligned}}                                                        \tag{2}
~~~

The polynomial root count by itself gives an error of order $D$ even when the second term in $B$ is negligible. The denominators in (2) come from an orbit of distinct frequencies inside each word.

### Counting collisions in selected columns

Use $\widehat\mu(\xi)=\sum_z\mu(z)e^{2\pi\mathrm i\xi z/p}$. For a probability $\sigma$ on the field let $f=|\widehat\sigma|^2$. For each $k$-element subset $J\subset I$ put

~~~math
    P_J(\xi)=\prod_{j\in J} f(y^j\xi),\qquad
    W=\mathbb E_J\sum_{\xi\ne0}P_J(\xi)
~~~

where the average is uniform. Then

~~~math
        \mathbb E_y W\le \frac{pD}{p-1}
                             +p\left(\sum_z\sigma(z)^2\right)^k.      \tag{3}
~~~

Indeed the sum over all frequencies is $p$ times the probability that two independent lists with column law $\sigma$ give equal totals at $y$. Equal lists contribute the second term. For unequal lists divide the difference polynomial by $Y^{\min I}$. Its degree is at most $D$, so at most $D$ nonzero scalars are roots. This proves (3), even dropping the subtraction of the zero frequency. The same proof works with independent, possibly different column laws with the same collision upper bound.

For any function $F\ge0$ on the nonzero frequencies put $Z=\sum_{\xi\ne0}F(\xi)$. If

~~~math
       \sum_{\xi\ne0}F(\xi)^{k/t}\le W,\qquad
                       \sup_{\xi\ne0}F(\xi)^{k/t}\le U W ,
~~~

then

~~~math
                   Z^{k/t}\le U^{1-k/t}W .                            \tag{4}
~~~

This follows by bounding $F^{1-k/t}$ by its maximum before summing. For $k=t$ only the first bound is needed.

### Fair bits

Take $\sigma=\mu_{n-r}$. The $r$ additional bits cost at most $r\ln2$ in negative log collision probability, by requiring agreement of those bits. Thus (3) gives $\mathbb E_y W\le B(a)$. Set

~~~math
              F(\xi)=\prod_{j\in I}|\widehat\mu_n(y^j\xi)|^2 ,
                 \qquad Z=\chi^2(\nu_{I,y}).
~~~

For every $0\le l\le r$, discarding all bits outside the window starting at $l$ of length $n-r$ gives $|\widehat\mu_n(\eta)|^2\le f(x^l\eta)$. Therefore

~~~math
         F(\xi)^{k/t}\le\mathbb E_J P_J(x^l\xi).
~~~

Indeed the geometric mean over $J$ uses each factor with exponent $k/t$. Sum over $\xi\ne0$ at $l=0$ to get the first bound for (4). For the second bound, sum over $l$ while keeping $\xi\ne0$ fixed. The $r+1$ arguments are distinct, so (4) applies with $U=1/(r+1)$.

### A probability supported on the original set

Write $\sigma_0$ for the uniform law on $S_{n-r}$. Let $\omega$ be the law of $x^l V$ with $V$ of law $\sigma_0$ and $l$ independent uniform on $[0,r]\cap\mathbb Z$. It is supported on $S$. Put $h=\lfloor r/k\rfloor$ and define $g$ by

~~~math
          g(\eta)=\frac1{r+h+1}\sum_{l=0}^{r+h}
                            |\widehat\sigma_0(x^l\eta)|^2 .
~~~

Use $g$ in place of $f$ in $P_J,W$. Inequality (3) still holds with collision bound $1/|S_{n-r}|$ by expanding the product into independently chosen column shifts. Also $|S|\le 2^r |S_{n-r}|$, so $\mathbb E_y W\le B(u)$.

For every $0\le i\le h$, Cauchy–Schwarz gives

~~~math
      |\widehat\omega(\eta)|^2
           \le \frac1{r+1}\sum_{l=0}^r|\widehat\sigma_0(x^l\eta)|^2
           \le \left(1+\frac h{r+1}\right)g(x^{-i}\eta).
~~~

Take $F(\xi)=\prod_{j\in I}|\widehat\omega(y^j\xi)|^2$. As before,

~~~math
           F(\xi)^{k/t}\le e\,\mathbb E_J P_J(x^{-i}\xi)
~~~

since $(1+h/(r+1))^k\le e$. For the sum bound without the factor $e$, keep only the first average in the preceding Cauchy–Schwarz estimate. The resulting $W_0$ uses $g_0$ with the shorter interval $0\le l\le r$, and has $\mathbb E_y W_0\le B(u)$. In particular $\sum_{\xi\ne0} F(\xi)^{k/t}\le W_0$. The maximum bound follows by summing over the $h+1$ distinct arguments, giving $\sup F^{k/t}\le e W/(h+1)$. Combining the two bounds as in (4) yields

~~~math
        \mathbb E_y Z^{k/t}\le
         \left(\frac e{h+1}\right)^b\mathbb E_y[W^b W_0^{1-b}]
                   \le \left(\frac{e k}{r+1}\right)^b B(u)
~~~

by Hölder and $h+1\ge(r+1)/k$. The sum with column law $\omega$ is supported on $A_I(y)$. Its squared relative error $Z$ is at least $p/|A_I(y)|-1$ by Cauchy–Schwarz. This completes (2).

## The two sides of the threshold

For the fair bits, agreement in each of the $t$ column values forces agreement of totals. Thus $\chi^2(\nu_{I,y})\ge pe^{-ta}-1$. Also $|A_I(y)|\le e^{tu}$.

For injectivity the difference of two distinct input lists gives a nonzero polynomial with coefficients in $S-S$. As in (3),

~~~math
      \Pr_y(\text{failure of injectivity on }S^I)
                                  \le \frac{D}{p-1}|S-S|^t .         \tag{5}
~~~

The [difference-set estimate (1)](independent-geometric-dilates-near-the-counting-limit.md#an-estimate-at-the-original-binary-alphabet) gives $\ln|S-S|=(1+o(1))u$ whenever $T_S\to\infty$. For $D<n$ and $t\le(1-\epsilon)T_S$, (5) is therefore $O(p^{-\epsilon/2})$. In particular this holds on initial intervals since $T_S\le n$.

For either $v=a$ or $v=u$, put $T=\ln p/v$. The [ordinary atom estimate (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) and [the degree bound](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed) imply

~~~math
         1\le T\ll(\ln n/\ln\ln n)^3.                               \tag{6}
~~~

Indeed $a$ is at least minus the log of the largest atom. In particular $a$ itself cannot stay bounded. Take $T\to\infty$, $t=\lceil(1+\epsilon)T\rceil$, $k=\lceil(1+\epsilon/2)T\rceil$ and $r=\lfloor\epsilon v/10\rfloor$. Then $k(v-r\ln2)\ge\ln p$, $b\ge\epsilon/6$ eventually, and both $k,t$ are at most a power of $\ln n$. Since $r=n^{1-o(1)}$, the right sides of (2) for the initial interval are at most $n^{-\epsilon/7}$ eventually. Markov's inequality gives (1), for example with $c=1/20$. Enlarging the index set can only increase the sumset and decrease the squared relative error by convolution. Injectivity passes to smaller sets of indices.

Consequently if the maximum number of independent geometric dilates at a pair tends to infinity, it is asymptotic to $T_S$ there, and a uniform random scalar achieves $(1-o(1))T_S$ independent slots with probability tending to one. The deterministic upper bound is the counting bound $|S|^t\le p$. The first $t$ for which a random list covers half the field is also asymptotic to $T_S$ in probability. Neither conclusion bounds $T_S$ itself.

## A window for growing or bounded thresholds

The following choices work for either estimate in (2). Let

~~~math
       k=\lceil T\rceil+1,\qquad
       r=\left\lfloor\frac{v}{2k\ln2}\right\rfloor .
~~~

Then $kv\ge\ln p+v$, $B(v)\le 2D+1$, and $\ln((r+1)/(ek))\ge\ln n-O(\ln\ln n)$ by (6). Denote the relevant nonnegative error by $E$, either $\chi^2(\nu_{I,y})$ or $p/|A_I(y)|-1$. For all sufficiently large $n$ and $t\ge k$,

~~~math
     \Pr_y(E>\delta)\le (2D+1)\delta^{-k/t}
                   \exp\left(-\frac{t-k}{2t}\ln n\right)
                               \qquad(0<\delta\le1).                  \tag{7}
~~~

For example take an initial interval of length

~~~math
            t=k+\left\lceil\frac{24k\ln\ln n}{\ln n}\right\rceil.
~~~

Here $t\le 2k$ eventually, so the exponential in (7) is at most $(\ln n)^{-6}$. With $\delta=1/\ln n$ the exception probability tends to zero. This places the first mixing time at this tolerance between $T-o(1)$ and $T+O(1+T\ln\ln n/\ln n)$ with probability tending to one. Indeed $E\ge pe^{-tv}-1$ at every input.

If $T$ stays bounded, $t=\lceil T\rceil+2$ already gives a power saving in (7) for initial intervals. More precisely, if $T\to T_0<\infty$ and an integer $k>T_0$ is fixed, take $r=\lfloor c_0 n\rfloor$ for a sufficiently small $c_0>0$ depending on the margin. Then $B(v)\le2D+1$ eventually. At any fixed $t>k$ and bounded diameter, (2) gives $\mathbb E_y E^{k/t}\ll n^{-(1-k/t)}$. This includes $a/n$ tending to a fixed positive constant. For each fixed $t\lt T_0$ the lower bound on $E$ is exponential in $n$.

For two consecutive columns there is a refinement. In (3) the nonzero-frequency sum subtracts one, leaving $p/(p-1)-1=1/(p-1)$ for the unequal lists. Directly with the original word law, or with the uniform law on $S$, this gives $\mathbb E_y E\le pe^{-2v}+1/(p-1)$ at $t=2$. In particular if $T_0<2$ this already proves mixing at two. The argument in general leaves a gap of up to two integer steps at bounded thresholds.

## Simultaneous choices of columns

In (2), the expectations of $W$ and $W_0$ come from nonnegative sums indexed by $k$-element sets. Fix a pool of $M\ge t$ distinct indices of diameter $D$ before sampling $y$. For a subset $I$ of size $t$, either average over $J\subset I$ is bounded above pointwise by the corresponding average over the whole pool times

~~~math
                         C=\frac{\binom M k}{\binom t k}.
~~~

Thus (2) holds for the **maximum** of each error over all these $I$ after multiplying the corresponding right side by $C$. In the support proof the two powers of $C$ add to one. This also controls every larger subset by monotonicity. For example at the fixed relative margin in (1) one can delete any $h=o(\ln n)$ columns from the initial pool of size $t+h$ with $t=\lceil(1+\epsilon)T\rceil$. Indeed $D$ is still at most a power of $\ln n$, and

~~~math
             C=\prod_{i=1}^h\frac{t+i}{t+i-k}
                     \le (1-k/t)^{-h}=n^{o(1)}
~~~

with the $k$ chosen for (1). A uniform bound on the number of independent dilates in the [three-count test](a-bounded-ratio-of-three-counts-of-ordered-dilates.md#a-single-ratio-with-step-two) remains open.
