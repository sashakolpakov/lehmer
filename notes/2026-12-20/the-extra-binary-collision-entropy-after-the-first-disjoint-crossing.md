# The extra binary collision entropy after the first disjoint crossing

## Accumulating the decrease

At an $n$-bit prime $p$ let $x$ have order at least $n$. On the first $n$ powers let $D_h$ be the fraction of ordered pairs of disjoint $h$-sets with equal sums. Let $l$ be the least positive $h$ with $D_h\ge 4^{-h}$ and put $l=\infty$ if absent.

For independent uniform subsets $A,B$ of $[0,n)$ let $Z_A=\sum_{i\in A}x^i$ in the prime cycle. Put

~~~math
        C=-\ln\Pr(Z_A=Z_B),\qquad S=\ln|\{Z_A:A\subseteq[0,n)\}|.
~~~

At every sequence of sparse first crossings $l=o(n)$, with $r$ the degree selected in the [strict drop theorem](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#the-upper-bound-on-the-next-size), we have

~~~math
     \boxed{\displaystyle
           S\ge C\ge l\ln4+
                       \left(\frac12-o(1)\right)r\ln(n/l).}            \tag{1}
~~~

In particular failure of uniform growth would force examples with

~~~math
          C\sim S\sim l\ln4,\qquad r=o\left(\frac l{\ln(n/l)}\right).  \tag{2}
~~~

The logarithm in the extra term of (1) comes from using the **same** dimension at every doubling of the size. No assumption on the first crossing in any other width is needed.

## Balancing at a cost of a square root

For every list in the prime cycle, write $W=|A|-|B|$ and $`E=\{Z_A=Z_B\}`$. Then

~~~math
              \Pr(W=0,E)\gg n^{-1/2}\Pr(E).                           \tag{3}
~~~

Here it is important to use the collision probability itself, which can exceed the reciprocal of the number of distinct sums.

For $t$ in radians, Fourier inversion gives

~~~math
    F(t)=\mathbb E[{\bf1}_E e^{\mathrm i tW}]
        =\mathbb E_a\prod_{i\lt n}\cos^2((\theta_i+t)/2),
         \qquad \theta_i=2\pi a x^i/p,
~~~

with uniform $a$ modulo $p$. In particular every Fourier coefficient of $F$ is bounded by its constant coefficient in absolute value, since $F$ is nonnegative. Also $-F''(0)\le n F(0)$. To see this let $f_i(t)=\cos^2((\theta_i+t)/2)$ and $f=\prod_i f_i$. The decomposition $f''=f((\ln f)''+((\ln f)')^2)$ gives

~~~math
                -f''(0)\le\frac12\sum_i\prod_{j\ne i} f_j(0)
~~~

by $(\ln f_i)''=-1/(2 f_i)$, with extension at zeros by continuity. The average of each product omitting a factor is at most $2F(0)$ since each restored factor has constant term at least $1/2$ and nonnegative Fourier coefficients in $a$. This proves the second derivative bound. Thus $\mathbb E[W^2\mid E]\le n$, so at least three quarters of the conditional mass lies at $|W|\le2\sqrt n$. The mass at zero is largest, proving (3).

## A lower bound at the last distance

For even $j$, put $q_j=2^{-j}\binom j{j/2}D_{j/2}$. It is the probability that flipping exactly $j$ uniformly chosen bits of a fair word preserves both its sum and its cardinality. Coloring the cube by those two quantities, apply the [negative eigenvalue estimate at even distances](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) to the indicator of each class. The constant components contribute precisely $\Pr(W=0,E)$, and the total squared norm of all other components is at most one. Thus with an absolute $C_0$,

~~~math
                  q_j\gg n^{-1/2}e^{-C}
                          \quad\text{if}\quad
              (C_0 j/n)^{j/2}=o(n^{-1/2}e^{-C}).                     \tag{4}
~~~

Set $k=2l$, $L=\ln(n/k)$. The [crossing estimates](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting) give $k\to\infty$, $r\to\infty$, $r=O(k)$ and $C\le S=O(kL)$, where $C\le S$ follows from Cauchy–Schwarz. Also $\ln n=L+\ln k=O(kL)$. Take $j_0$ to be the least even integer at least $kL^2$. Double from $j_0$ through $j_b=2^b j_0\in(n/(2L),n/L]$. Then $b\sim L/\ln2$. Estimate (4) applies throughout these distances since $j\gg kL^2$ and $j/n\le1/L\to0$.

## The drop at all intervening distances

Use the polynomial $G$ and threshold $T$ from the strict drop theorem at $k$. Its [projection estimate (4)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting) gives $\ln N=o(r)$ for the number of possible readings modulo $G$ of all signed modular returns. This includes the longer supports through $j_b$.

In the [two-character comparison (11)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#saving-dimension-by-adding-and-subtracting-two-characters), replace the weight $k$ by each $j=j_0,\ldots,j_{b-1}$ along the doublings. The proof of that comparison uses only $j=o(n)$, $r=o(j)$, the basis property of $G$ and the lower bound $q_j^G\ge e^{-j}$ for the balanced probability at $G$. The last bound follows here from (4) and the [transfer (9)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#two-character-integrals), since $kL=o(j)$ and $\ln N=o(r)$. The same comparison and transfer back to the prime give

~~~math
                  q_{2j}\le q_j\exp(-(\tfrac12\ln2-o(1))r).           \tag{5}
~~~

All errors are uniform in the chosen doublings since $\max j/n\to0$, $\max r/j\to0$ and $r\to\infty$. In particular we never require $D_{j/2}\ge 4^{-j/2}$ to choose a new polynomial.

At the starting end,

~~~math
                  q_{j_0}\le q_{k-2}+O(e^{-8k})
                                    \ll k^{-1/2}4^{-l}.              \tag{6}
~~~

Indeed at every character whose absolute cosine mean is at least $\gamma=e^{-12}$ the oriented elementary symmetric means are positive and nonincreasing through $j_0$ by the [deletion identity (6)](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#an-elementary-symmetric-polynomial-at-adjacent-degrees) with upper index $j_0=o(n)$. Elsewhere their absolute values at $k-2$ and $j_0$ are at most $e^{-9(k-2)}$ by the same circle estimate. Integrate and use $D_{l-1}<4^{-(l-1)}$ and the central binomial coefficient estimate.

Combining (4) at $j_b$ with (5) and (6),

~~~math
        n^{-1/2}e^{-C}\ll k^{-1/2}4^{-l}
                             \exp\big(-(\tfrac12-o(1))rL\big).
~~~

The normalization costs only $L/2=o(rL)$ after taking logs. This proves (1), since $L\sim\ln(n/l)$. Using the [first-crossing sequence (4)](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing) proves (2). Excluding (2) is still open.
