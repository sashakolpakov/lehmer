# Testing the switch series on a single multiplicative orbit

## At the prime and word length of the original problem

Take $`n_j=2^{j^2}`$ and $`X_j=2^{j^2+j}`$. Use the rational coefficients from the [ordinary subset counts](a-tauberian-test-from-changes-of-the-winning-word-length.md#the-finite-counts). To recall the rule, $`t_i`$ is $`\lceil\log_2 W_i\rceil/n_i`$ for the minimum ordinary count at bit length $`n_i`$, starting with $i=2$. Write $`d_m`$ for the shortest length minimizing $`2^{n_i}t_i^m`$ and $`a_m=(d_{m+1}-d_m)/m`$. For all sufficiently large $j$, the counts through $i=j$ suffice for every $`m\le X_j`$, by [the cutoff between lengths](a-tauberian-test-from-changes-of-the-winning-word-length.md#precision-between-two-lengths).

At **any** $`n_j`$-bit prime $p$ consider the real function

~~~math
              B(b)=\sum_{m\le X_j}a_m\sin(2\pi mb/p)
                         \qquad(b\in\mathbb F_p).
~~~

Let $x$ have order at least $`n_j`$. One can use a minimizing pair $(p,x)$ for $`W_j`$ itself. Fix a threshold $C$ and an open arc $I$ of positive length, possibly the whole circle. Use $e(t)=\exp(2\pi\mathrm i t)$.

**Theorem.** Suppose uniform exponential growth fails. There is a $\delta>0$ depending only on $C,I$ such that, for every sufficiently large $j$ and every such pair,

~~~math
 \boxed{\displaystyle
  \frac1{n_j}\#\{0\le v\lt n_j:e(yx^v/p)\in I,\ B(yx^v)>C\}
        \ge\delta}                                                    \tag{1}
~~~

for all but $`O_{C,I}(p(\ln j)^8/n_j)`$ common multipliers $y\bmod p$. Thus even a fraction $`n_j^{-1/2}`$ of the multipliers with an $o(1)$ fraction of hits, for some fixed $C,I$ along a subsequence, would prove the growth assertion. Conversely uniform growth bounds $B$ everywhere by the [positive series criterion](a-tauberian-test-from-changes-of-the-winning-word-length.md#the-cost-of-a-change).

The same conclusion holds with the initial powers replaced by **any** prescribed set $`R\subset\mathbb F_p`$ of $L$ distinct residues, replacing $`n_j`$ by $L$ in the two counting bounds. In particular the exceptional fraction still tends to zero for $L/(\ln j)^8\to\infty$. The set must be fixed before testing the scalar $y$. For $R$ a multiplicative subgroup of size $L$ with $L/(\sqrt p(\ln j)^4)\to\infty$, **every nonzero scalar** works. Indeed one exception forces $L$ exceptions in its coset, which exceeds the bound.

The proof needs only $`p\ge X_j^2`$ for the test function. The bit length condition above allows the test to be made on the original powers themselves.

## A short interval with a large initial sum

Use the [retained switches (7)](a-tauberian-test-from-changes-of-the-winning-word-length.md#which-changes-matter) from a sufficiently large starting index. Write $m(i)$ for their frequencies, $`c_i=a_{m(i)}`$ for their coefficients, omitting empty indices in sums. The remaining terms have total weight at most a constant $D$. The retained frequencies eventually have successive ratios exceeding ten. At a cutoff $`X_j`$ exactly the retained indices through $j$ are present for large $j$. We have

~~~math
                 \sum_{i\le j}c_i\ll\ln j,\qquad
                 \sum_{i\le k}m(i)c_i\le n_k                         \tag{2}
~~~

for large $k,j$, by [the cost and telescoping estimates](a-tauberian-test-from-changes-of-the-winning-word-length.md#the-cost-of-a-change).

Under failure, take the angle $`\theta_0`$ constructed by [aligning the phases](a-tauberian-test-from-changes-of-the-winning-word-length.md#aligning-the-phases-away-from-one) inside a closed subarc of $I$ in its interior. Thus the retained sums at $`\theta_0`$ diverge to positive infinity. Choose a sufficiently large **fixed** $k$ so that

~~~math
       \sum_{i\le k} c_i\sin(2\pi m(i)\theta)>C+D+2
           \quad\text{for}\quad
                     \|\theta-\theta_0\|\le 1/(10 n_k),              \tag{3}
~~~

and this interval lies in $I$ in turns. Indeed the derivative is at most $`2\pi n_k`$ by (2).

Let $`M=10^5 n_k`$. Use the Fejér kernel and its normalized square, translated to the prescribed angle,

~~~math
   F(\theta)=\frac1M\left|\sum_{s=0}^{M-1}e(s(\theta-\theta_0))\right|^2,
     \qquad K=\frac{F^2}{\int_0^1 F^2},\qquad
     K_1(\theta)=25 n_k^2\sin^2(\pi(\theta-\theta_0))K(\theta).
~~~

Here $\int F=1$ and $\int F^2=(2M^2+1)/(3M)$ by summing squares of the triangular Fourier coefficients. Thus $K$ is nonnegative with mean one and maximum at most $2M$. Outside (3), $`K_1\ge K`$ since $\sin(\pi u)\ge2u$ for $0\le u\le1/2$. Also $`\sin^2(\pi(\theta-\theta_0))F(\theta)\le1/M`$, so

~~~math
                      \int_0^1 K_1\le\frac{75 n_k^2}{2M^2}<10^{-6}.
~~~

## Moments of the remaining terms

For $j\ge k$ put

~~~math
       T(\theta)=\sum_{k\lt i\le j}c_i\sin(2\pi m(i)\theta),\qquad
          \sigma^2=\tfrac12\sum_{k\lt i\le j}c_i^2.
~~~

Write $\mathbb E$ for the uniform grid average at $\theta=b/p$. Then

~~~math
 \mathbb E K=1,\quad\mathbb E K_1<10^{-6},\quad
 \mathbb E KT=0,\quad
 \mathbb E KT^2=\sigma^2,\quad
 \mathbb E KT^4\le 3\sigma^4 .                                       \tag{4}
~~~

Indeed each of $`K,K_1`$ has degree at most $2M$. The first possible retained frequency past $k$ is at least $`n_{k+1}/(2(k+1)^2)`$, exceeding $10M$ after increasing the fixed $k$. In any signed sum of at most four tail frequencies, cancel equal opposite terms. If any terms remain, the largest remaining frequency dominates the sum of the smaller ones by the ratio bound. The absolute value then exceeds $2M$. There is no wrap since $`4X_j+2M<p`$. Thus in these moments only the constant term of $K$ matters, and the sines have the same moments through order four as independent uniform-angle sines. These have second moment $1/2$ and fourth moment $3/8$, which proves (4).

## Sampling after one common multiplication

For a function $f$ on the grid write $`A_y f=L^{-1}\sum_{b\in R}f(yb/p)`$ and $`\|\widehat f\|_1`$ for the sum of the absolute values of its Fourier coefficients with normalized averaging. The second moment over the common multiplier satisfies

~~~math
       \left(\frac1p\sum_y|A_y f-\mathbb E f|^2\right)^{1/2}
                                    \le\frac{\|\widehat f\|_1}{\sqrt L}.
                                                                         \tag{5}
~~~

Indeed for each nonconstant character the left side is exactly $1/\sqrt L$ by orthogonality since the elements of $R$ are distinct. Sum using the triangle inequality.

Put $U=T/\max(1,\sigma)$. The functions $`K,K_1,KU,KU^2,KU^4`$ have Fourier norms at most $`O_{C,I}((\ln j)^4)`$ by (2) and convolution, since $k,M$ are fixed. By (5), except for $`O_{C,I}(p(\ln j)^8/L)`$ multipliers, the five averages differ from their means by at most $10^{-5}$ each.

Fix any other $y$ and weight the uniform probability on $R$ by $`K(yb/p)/(A_y K)`$. Write $`\mathbb E_y`$ and $`\mathbb P_y`$ for this probability. It gives mass less than $10^{-4}$ outside (3), by the estimate on $`K_1`$. If $`\sigma<1`$, the first two moments give

~~~math
     |\mathbb E_y T|\le 10^{-4},\qquad
                   \mathbb E_y T^2\le 1.001 .
~~~

Thus $`\mathbb P_y(T\le-2)<0.26`$. If $\sigma\ge1$, we have

~~~math
  |\mathbb E_y U|<10^{-4},\qquad
  0.99<\mathbb E_y U^2<1.01,\qquad \mathbb E_y U^4<3.01 .
~~~

By Hölder, $`\mathbb E_y |U|\ge(\mathbb E_y U^2)^{3/2}/(\mathbb E_y U^4)^{1/2}>1/2`$. Hence $`\mathbb E_y U_+>0.24`$ and Cauchy–Schwarz gives $`\mathbb P_y(U>0)>0.05`$.

In either case a weighted fraction at least $0.04$ lies in (3) with $T>-2$. At every one of these points $B(yb)>C$, since all the omitted terms cost at most $D$. As $K\le 2M$ and $`A_y K>0.99`$, the ordinary fraction is at least $0.01/M$. Taking $R$ to be the stated power list proves (1).

This leaves a specific upper bound to prove. It suffices to find one fixed threshold and one arc for which, at arbitrarily large test sizes, some eligible power list has at least $`p/\sqrt{n_j}`$ common multipliers with a fraction of hits tending to zero. The estimates above prove the implication and the reverse necessity. They give no such upper bound.
