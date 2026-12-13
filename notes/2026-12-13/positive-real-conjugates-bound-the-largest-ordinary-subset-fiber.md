# Positive real conjugates bound the largest ordinary subset fiber

Let $J$ be any finite set of integer exponents. Write $R_t(J,y)$ for the number of ordinary $t$-element subsets $I$ of $J$ with $\sum_{i\in I}\alpha^i=y$. Suppose the nonzero algebraic number $\alpha$ has a positive real conjugate $\beta>1$, and put $C=\beta/(\beta-1)$. Then, uniformly in the width, mask and target,
```math
                        R_t(J,y)\le C^{t-1}\qquad(t\ge1).                     \tag{1}
```
For $t> |J|$ the count is zero. Every representation is counted once, and the estimate allows negative exponents. A positive real conjugate in $(0,1)$ gives the same statement with its reciprocal in the formula for $C$, by negating all exponents. The estimates below also apply directly to the powers of a positive transcendental real number.

## Removing a site with probability proportional to its contribution

Apply the embedding taking $\alpha$ to $\beta$. It preserves all equalities among subsets and takes every represented target to a positive real $Y$ when $t\ge1$. It suffices to count the real representations. In each representation of $Y$, give site $i$ probability $\beta^i/Y$. These probabilities sum to one. Grouping by the site removed gives the exact identity, for $t\ge2$,
```math
 R_t(J,Y)=\sum_{i\in J:\,\beta^i\lt Y}
       \frac{\beta^i}{Y}\,R_{t-1}(J\setminus\{i\},Y-\beta^i).              \tag{2}
```
If $J$ has $N$ elements, the sum of the displayed weights over all eligible sites is at most $C_N=1+\beta^{-1}+\cdots+\beta^{-(N-1)}$. Indeed the largest eligible power is less than $Y$, and the preceding eligible powers decrease at least geometrically. As $R_1\le1$, induction gives the finite bound
```math
 R_t(J,Y)\le\prod_{s=N-t+2}^N C_s\le C^{t-1}\qquad(1\le t\le N).
```
Taking the complement changes $t$ to $N-t$ and the target to $\sum_{i\in J}\beta^i-Y$, so either layer can be used. At $\beta\ge2$ every power exceeds the sum of all smaller powers in a finite mask, hence in this regime even the full binary subset sums are distinct.

Tracking the next deletion improves the asymptotic base. Let $M_t$ be the supremum over all finite masks and all targets at this fixed $\beta$, and put
```math
      D=\sqrt{C^2-\frac{1}{4(\beta^2-1)}}\lt C .
```
Then $M_t\le D^2 M_{t-2}$ for $t\ge3$, and $\limsup_{t\to\infty} M_t^{1/t}\le D$. For a target $Y$ write $v_i=\beta^i/Y$. In two applications of (2), the sum of all possible weights on ordered distinct pairs can be bounded by allowing all integer sites. With $v_i<1$ fixed, allowing all second sites gives total second-step weight at most $C$. If $v_i<1/2$, this overcount includes a second use of $i$ with weight $v_i/(1-v_i)$. Consequently the total pair weight is at most
```math
 C\sum_{i:\,v_i<1}v_i-
      \sum_{i:\,v_i<1/2}\frac{v_i^2}{1-v_i}
 \le C^2-\frac{1}{4(\beta^2-1)} .
```
For the last inequality, the largest $v_i$ strictly below $1/2$ is at least $1/(2\beta)$, and its predecessors form a geometric sequence with ratio $1/\beta$. Even the sum of their squares is at least $1/(4(\beta^2-1))$. Multiplication by $M_{t-2}$ proves the bound.

## How close the bound is at a Salem number

For a Salem number $1<\beta<2$ the same supremum satisfies
```math
     \frac{1}{\beta-1}\le \liminf_{t\to\infty}M_t^{1/t}
                   \le \limsup_{t\to\infty}M_t^{1/t}\le D .                  \tag{3}
```
To prove the lower bound use all $n$ consecutive nonnegative exponents. The number $Y_n$ of distinct binary endpoints is at most $O_\beta((1+n)^d\beta^n)$, where $d$ is the degree. Indeed the endpoints form algebraic integers. In the real and complex embedding coordinates of the number field they lie in a box with size $O_\beta(\beta^n)$ at the expanding place, bounded size at the contracting place and size $O(n)$ in each of the remaining real coordinates. Lattice discreteness, or covering the box with unit cubes, bounds the number of lattice points as asserted. Since every $t$-subset maps into that box, $M_t\ge\binom nt/Y_n$. Set $q=1-1/\beta$ and $n=\lceil t/q\rceil$. Stirling's formula gives
```math
 \liminf_{t\to\infty}\frac{\ln M_t}{t}
 \ge\frac{-q\ln q-(1-q)\ln(1-q)-\ln\beta}{q}
 =-\ln(\beta-1).
```
In particular along any Salem numbers tending to one the two bounds agree to relative error $o(1)$. For general algebraic units the same box uses the product of all expanding conjugate moduli, counted with multiplicity, in place of $\beta$. A single positive conjugate still proves the upper bound (1). When all positive expanding conjugates approach one, that upper bound alone does not give a universal constant.

## Reduction at the original prime-field width

For a fixed algebraic unit with positive real conjugate $\beta>1$ and Mahler measure $M<2$, every sufficiently large prime $p$ at which the minimal polynomial has a root $x$ preserves every binary endpoint equality on $0,\ldots,n-1$, where $n=\lceil\log_2p\rceil$. Indeed a nonzero native difference $W(\alpha)$ of two binary words is an algebraic integer with absolute norm at most $n^d M^{n-1}$. This follows by bounding each conjugate by $n\max(1,|\sigma\alpha|)^{n-1}$. For fixed $d,M$ the norm is then less than $p$. A modular equality would force $p$ to divide this norm by the resultant identity. Native equalities always reduce. Consequently (1) applies to every $t$-subset fiber at that root $x$, even when the mask and target are chosen after reduction. The threshold on $p$ depends on the unit.

## An exact finite example

For $\beta=(1+\sqrt5)/2$, encode $a+b\beta$ by the integer pair $(a,b)$. Multiplication by $\beta$ sends $(a,b)$ to $(b,a+b)$. On sites $0,\ldots,11$ the maxima for layers $t=0,\ldots,12$ are
```math
                   1,1,1,2,3,4,6,4,3,2,1,1,1.
```
The following Python code obtains the counts with integer arithmetic. Descending through the layers keeps each site available exactly once.

```python
from collections import Counter

layers = [Counter({(0, 0): 1})] + [Counter() for _ in range(12)]
a, b = 1, 0
for i in range(12):
    for t in range(i + 1, 0, -1):
        for (c, d), count in layers[t - 1].items():
            layers[t][c + a, d + b] += count
    a, b = b, a + b
assert [max(layer.values()) for layer in layers] == [
    1, 1, 1, 2, 3, 4, 6, 4, 3, 2, 1, 1, 1
]
assert layers[6][72, 116] == 6
```
