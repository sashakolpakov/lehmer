# A sharp Tauberian test at dyadic angles for the record series

Use the [finite record test](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-single-test-on-geometric-records) with $\rho=4/3$ and any fixed tolerance in $(0,1)$. At $n=2^j$ let $S_j=\ln Y_n(x_j)$ be the minimum log count of sums of subsets of the first $n$ powers over primes of bit length $n^2$ and multipliers of order at least $n^2$. Use any minimizing choices. Write

~~~math
 \begin{aligned}
    s_j&=S_j/2^j,\qquad
    \delta_j=\ln(s_{j-1}/s_j),\qquad b_j=1-\frac{\ln Y_{2n}(x_j)}{2S_j},
    \\ c_j&=\mathbf 1_{\mathcal D}(j)b_j,\qquad
    A(N)=\sum_{j_0\le j\le N}c_j,\qquad t_N=\sum_{j_0\le j\le N}\delta_j,
    \\ B(z)&=\sum_{j\ge j_0} c_j z^j,\qquad T(z)=\sum_{j\ge j_0}\delta_j z^j .
 \end{aligned}
~~~

Here $\mathcal D$ consists of the positive records of $(3/2)^j b_j$ that survive the three tests, including the automatic allowance for large individual losses. Start at a sufficiently large fixed $j_0$. Uniform growth means that at every sufficiently large prime of bit length $m$, for every multiplier of order at least $m$, the number of sums of subsets of its first $m$ powers is at least $\exp(cm)$ for some absolute $c>0$.

## One prescribed complex value per scale

**Theorem 1.** Fix $1<\alpha<3$. For $M=2^k$ set

~~~math
                      z_k=\exp(-M^{-\alpha}+2\pi i/M).
~~~

Uniform growth is equivalent to boundedness **above** of $`\mathop{\mathrm{Re}}B(z_k)`$ as $k\to\infty$. The same equivalence holds for the real part of the finite polynomial at the root of unity

~~~math
                 \sum_{j_0\le j\le M^\alpha}c_j \exp(2\pi i j/M).
~~~

More precisely, if uniform growth fails, $A(N)\to\infty$ and for either evaluation $V_k$,

~~~math
 \boxed{\displaystyle
       \limsup_{k\to\infty}\frac{\mathop{\mathrm{Re}} V_k}
                                      {A(\lfloor 2^k/k\rfloor)}
                     \ge \frac{3-\alpha}{2}.}                         \tag{1}
~~~

For instance a quadratic approach needs just one reading at each dyadic angle. The real part must recover at least half the earlier partial sum along a subsequence in the sense of (1). The angular scale is $1/M$, while the series still sees indices on scale $M^2$.

The radial lower bound in the record theorem is obtained by Abel summation. The converse here must account for cancellation by later terms. We use the [minimum and degree bounds](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), which give $s_j\gg(\ln j/j)^3$ and $0\le b_j\le\delta_{j+1}$. Thus

~~~math
          A(N)\le t_{N+1}\ll\ln(2N),\qquad
          s_j\to0\ \Longrightarrow
                \ A(N)\ge(1/6-o(1))t_N\to\infty.                        \tag{2}
~~~

If uniform growth holds, $\sum c_j<\infty$ immediately gives both upper bounds. We prove (1) for every nonnegative sequence with $A(N)\to\infty$ and $A(N)\ll\ln(2N)$.

### Keeping the later terms under control

Fix a positive integer $L$. For each $j$ average its contribution over $k,k+1,\ldots,k+L-1$. Write $x_r=2\pi j/2^r$. For each included $r$ the multiplier of $\cos x_r$ is either $\exp(-j/2^{\alpha r})$ or $\mathbf 1_{j\le2^{\alpha r}}$. Both are nondecreasing in $r$ with values in $[0,1]$.

Since $x_{r-1}=2x_r$,

~~~math
           2\cos x_r+\cos x_{r-1}
                       =2(\cos x_r+1/2)^2-3/2\ge-3/2 .
~~~

Summing over adjacent pairs bounds the sum of the cosines on any suffix of length $l$ below by $-l/2-O(1)$. A nondecreasing multiplier in $[0,1]$ is a nonnegative combination of suffix indicators with total weight at most one. The average coefficient of $c_j$ is therefore at least $-1/2-O(1/L)$.

Take $\beta>\alpha$ and put $D_k=\lfloor 2^k/\sqrt{k}\rfloor$. The average coefficient for $j\le D_k$ is $1-o(1)$ uniformly for fixed $L$. Beyond $2^{\beta k}$ the total contribution is $o(1)$, by the cutoff or by summing the exponential tail using $c_j\ll\ln(2j)$. Hence

~~~math
  \frac1L\sum_{r=k}^{k+L-1}\mathop{\mathrm{Re}} V_r
     \ge (1-o(1))A(D_k)
          -(1/2+O(1/L))\big(A(\lfloor2^{\beta k}\rfloor)-A(D_k)\big)
          -o(1).                                                      \tag{3}
~~~

For every $\gamma>\beta$ there are arbitrarily large $k$ such that $A(\lfloor2^{\beta k}\rfloor)\le\gamma A(D_k)$. Otherwise iterate $k'=\lceil\beta k+\log_2 k\rceil$, for which $D_{k'}\ge 2^{\beta k}$ eventually. The quantity $A(D_k)$ would multiply by more than $\gamma$ at each step while $k'/k\to\beta$ and $A(D_k)=O(k)$.

Choose $\alpha<\beta<\gamma<3$. On this subsequence at least one summand in (3) is at least

~~~math
                   \big(1-(1/2+O(1/L))(\gamma-1)-o(1)\big)A(D_k).
~~~

Take $L$ large enough to make the coefficient positive. For each $r$ in the block we have $\lfloor2^r/r\rfloor\le D_k$ eventually. Let $L\to\infty$, then $\gamma,\beta\downarrow\alpha$. This proves (1).

### Why the exponent three occurs

For the abstract coefficient hypotheses this is sharp. Put a unit mass at each integer $j_l=(2^l-(-1)^l)/3$ for $l\ge2$, with zero elsewhere. Then $A(N)=\log_2 N+O(1)$. Terms with $l<k$ have total real contribution $k+O(1)$ by the geometric sum of the phase errors. For $k\le l\le\alpha k$,

~~~math
              \cos(2\pi j_l/2^k)=-1/2+O(2^{-k}),
~~~

since $2^{l-k}$ is prime to three. Replacing the damping by the cutoff at $l=\lfloor\alpha k\rfloor$ costs $O(1)$ by geometric decay of the error below the cutoff and doubly exponential decay above it. For the finite polynomial only $O(1)$ terms change. Thus $`\mathop{\mathrm{Re}} V_k=(3-\alpha)k/2+O(1)`$, including at $\alpha=3$. This example concerns the sharpness of the analytic lemma. It makes no assertion about which sequences the minimizing counts can realize.

## A weighted inequality for the signed series

The record argument controls cancellation between two different series too. Assume $s_j\to0$ and put $F=B-\theta T$ for $0\le\theta<1/6$.

**Theorem 2.** For each $\theta<\xi<1/6$ there are $\tau>0$ and $C<\infty$ such that for all $N$ and all positive weights with $|\ln(W_{j+1}/W_j)|\le\tau$,

~~~math
 \boxed{\displaystyle
    \sum_{j=j_0}^N W_j(c_j-\theta\delta_j)
       \ge(\xi-\theta)\sum_{j=j_0}^N W_j\delta_j
                                -C(W_{j_0}+W_N).}                     \tag{4}
~~~

The constants can depend on the fixed experiment and tolerance. The error involves just the two endpoints even if the weights peak far inside the interval.

Use the recurrence for $M_j$ in the [proof of the record theorem](the-loss-at-many-strides-of-the-same-minimizing-word.md#proof-of-the-record-theorem) with $\lambda=3/2$. Before the tests we have

~~~math
  \sum_{\substack{j_0\le j\le N\\j\text{ a record}}} W_j b_j
   \ge(1-e^\tau/\lambda)\sum_{j=j_0}^N W_j b_j .
~~~

Indeed $M_j$ is bounded above by the record contribution plus $M_{j-1}/\lambda$. Multiply by $W_j$ and sum, using $M_j\ge b_j$ and $M_{j_0-1}=0$. As $\delta_j\le(2+o(1))b_j$, for any fixed $\varepsilon>0$ the right side is at least

~~~math
         (1-e^\tau/\lambda)(1/2-\varepsilon)\sum_{j=j_0}^N W_j\delta_j
                         -O_\varepsilon(W_{j_0})
~~~

for small $\tau$. Any fixed initial segment costs only $O(W_{j_0})$ by the ratio condition.

All sufficiently late discarded records lie in the [exceptional set (4)](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-polynomial-valid-over-the-whole-range-of-widths). Each such $j$ has a length parameter $l=l_j\to\infty$ with

~~~math
              b_j\le2^{1-l},\qquad
                   1\ll\sum_{i=j+1}^{j+l+1}\delta_i .
~~~

Restrict to $l\ge L$, again at a fixed initial cost. For $i\le N$ use $W_j\le e^{\tau(l+1)}W_i$. Each $i$ occurs for at most $l+1$ indices $j$ at a given $l$. For $i>N$ use $W_j\le e^{\tau(l+1)}W_N$ and $\delta_i\le\ln2$. There are at most $(l+1)^2$ crossing pairs. Thus the discarded part is bounded by

~~~math
    O_L(W_{j_0})+
       C_1\sum_{l\ge L} 2^{-l} e^{\tau(l+1)}
        \left((l+1)\sum_{i=j_0}^N W_i\delta_i+(l+1)^2 W_N\right).
~~~

Choose $\tau,\varepsilon$ small enough for the first coefficient before discarding to exceed $\xi$, then $L$ large enough to keep at least $\xi$. Subtraction proves (4).

## A boundary test along any sequence of angles

Form the second primitive for the operator $`z\,d/dz`$,

~~~math
        G(z)=\sum_{j\ge j_0}\frac{c_j-\theta\delta_j}{j^2}z^j .
~~~

Equation (2) and dyadic summation give $\sum_j |c_j-\theta\delta_j|/j<\infty$, so $G$ and its first derivative are continuous on the closed disk. Write $G_N$ for the truncation at $N$, including $N=\infty$.

**Corollary.** Under failure of uniform growth, as $t\downarrow0$, for each fixed $C_0>0$ and uniformly over $0\le h\le C_0t$ and $N\ge1/t$,

~~~math
  \boxed{\displaystyle
    \frac{2\mathop{\mathrm{Re}}\big(G_N(e^{-h})-G_N(e^{-h+it})\big)}{t^2}
          \ge(1/6-\theta-o(1))\, t_{\lfloor1/(t\ln(1/t))\rfloor}
                        \ \longrightarrow\ \infty .}                 \tag{5}
~~~

In particular a bounded upper estimate along even one sequence of angles going to zero, including on the unit circle itself, would suffice. In the positive growth case $\sum_j(c_j+\delta_j)<\infty$ gives a uniform absolute bound.

To prove (5) put $K(x)=2(1-\cos x)/x^2$ with $K(0)=1$. The left side is exactly the sum with weights $e^{-hj} K(jt)$. To apply (4) use instead

~~~math
             W_j=e^{-hj}\left(K(jt)+\frac{\sqrt t}{1+(jt)^2}\right).
~~~

Since $|K'(x)|\ll1/(1+x^2)$, the logarithmic derivative of the parenthesis as a function of $x=jt$ is $O(1/\sqrt t)$. Hence neighboring log weights differ by $O_{C_0}(\sqrt t)$. The extra summand costs at most $O(\sqrt t\ln(2/t))$ by (2), splitting above $1/t$ into dyadic intervals. The two endpoint weights are bounded, and $W_j=1+o(1)$ uniformly through $1/(t\ln(1/t))$. Apply (4), pass to infinite $N$ if needed by absolute convergence for fixed $t$, and take $\xi$ arbitrarily close to $1/6$. This proves (5).

The upper bounds required to deduce uniform growth are open. The first test uses one value of the original series on each of a prescribed sequence of radii and angles. The second allows arbitrary sequences tending to the boundary point but uses a second difference of the integrated series.
