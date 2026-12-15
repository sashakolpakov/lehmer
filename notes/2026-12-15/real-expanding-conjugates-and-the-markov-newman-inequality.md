# All real expanding conjugates from the Markov–Newman inequality

Let $g_1,\ldots,g_s$ be distinct real numbers with $|g_i|>1$ and $H=\sum_i\log|g_i|$. If $H\le1/96$, there is a real polynomial $Q$ with

~~~math
 Q(0)=1,\qquad Q(1/g_i)=0\quad(1\le i\le s),\qquad Q(1)=Q(-1)=0,
 \qquad \sum_{j\ge1}|[z^j]Q|\le4/3,\qquad \deg Q\le16384(s+1)^2 .
~~~

The hypothesis concerns the total logarithmic expansion and allows any number of real exterior roots, either sign and arbitrarily close absolute values. More generally, the coefficient tail can be made strictly less than two throughout $H<1/44$. If $x$ is an algebraic unit all of whose expanding conjugates are real and $\log M(x)<1/44$, then for the number $Y_n(x)$ of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ we obtain

~~~math
             \lim_{n\to\infty}Y_n(x)^{1/n}=M(x),\qquad
             Y_n(x)\ge M(x)^n\quad(n\ge1).
~~~

## A sampling functional with bounded coefficient sum

The construction also works for complex numbers on finitely many prescribed rays. Suppose an integer $q\ge1$ makes $g_i^q=|g_i|^q$ for every $i$, with $|g_i|>1$ as before. Form the set $\Lambda$ consisting of zero and the distinct numbers $q\log|g_i|$. Write $m=|\Lambda|$ and $S=\sum_{\lambda\in\Lambda}\lambda$. This set counts a shared modulus only once. Given an integer $N$ with

~~~math
                     \gamma=11 S+\frac{128m^2}{N}<\tfrac12 ,
~~~

the resulting filter has degree at most $qN$, vanishes at all $1/g_i$ and all $`q`$th roots of unity, and has coefficient tail at most $1/(1-\gamma)$.

Indeed, for $f(t)=\sum_{\lambda\in\Lambda} a_\lambda e^{-\lambda t}$ with real coefficients, the finite-interval Markov–Newman inequality gives

~~~math
              \|f'\|_{[0,N]}\le
                 \left(11 S+128m^2/N\right)\|f\|_{[0,N]} .
~~~

To obtain these constants, apply Theorem 2.1 of Benkő, Erdélyi and Szabados to $P(y)=\sum a_\lambda y^\lambda$ on $[e^{-N},1]$. Their derivative is $yP'(y)$ and their interval parameter is $\log(1/e^{-N})=N$. Their exponent count $n+1$ is $m$. The constants are independent of $m$ and of the gaps between the exponents. [Benkő, Erdélyi and Szabados, *The full Markov–Newman inequality for Müntz polynomials on positive intervals*, Theorem 2.1](https://people.tamu.edu/~terdelyi/papers-online/newman3.pdf)

Every point of $[0,N]$ is within distance one of an integer in $`\{1,\ldots,N\}`$. Applying the derivative bound at a point of maximum absolute value yields

~~~math
        |f(0)|\le\|f\|_{[0,N]}\le(1-\gamma)^{-1}
                                      \max_{1\le j\le N}|f(j)|.
~~~

Thus the linear functional $(f(1),\ldots,f(N))\mapsto f(0)$ on the sample subspace of $\mathbb R^N$ is well defined and bounded in the maximum norm. The real Hahn–Banach extension theorem gives coefficients $b_1,\ldots,b_N$ with $\sum|b_j|\le(1-\gamma)^{-1}$ and $f(0)=\sum_j b_j f(j)$ for every $f$ in the span. Testing one exponent at a time gives $\sum_j b_j e^{-j\lambda}=1$ for every $\lambda\in\Lambda$, including zero. Therefore

~~~math
                         Q(z)=1-\sum_{j=1}^N b_j z^{qj}
~~~

has precisely the asserted constraints. The coefficients can also be found by a finite linear program minimizing $\sum_j|b_j|$ under these sample equations.

For real inputs use $q=2$, giving $m\le s+1$ and $S\le2H$. At $H\le1/96$ take $N=8192(s+1)^2$. Then $\gamma\le22/96+1/64=47/192<1/4$. This proves the first display. Whenever $H<1/44$, taking $N>128m^2/(1/2-22H)$ gives a strict tail below two. For positive real inputs $q=1$ suffices, and the last threshold becomes $H<1/22$.

## Counting the native binary words

Suppose the selected conjugates are closed under complex conjugation and are all the exterior conjugates of an algebraic unit $x$. Their product of moduli is $M(x)$. The real filter constructed above has a positive rounding margin. The companion-block volume estimate applied in the $s$ selected dimensions gives $Y_n(x)\ge c_x M(x)^n$ at all sufficiently large $n$. Indeed, in each geometric sum its last term contributes at least $|g_i|^{n-2s}$. The constant $c_x>0$ can depend on the root list and the filter. In the real case $H\le1/96$ the explicit filter length and margin also give a finite-width geometric-sum bound with multiplicative coefficient at least $\exp(-C s^2\log(s+1))$ for an absolute $C$, by the inverse-basis error estimate. [Uniform geometric-sum bound and polynomial cost in filter length](uniform-binary-rounding-and-volume-for-companion-blocks.md#a-polynomial-cost-at-every-filter-length-for-exterior-roots)

At each fixed width $n$, concatenating $v$ words gives $Y_{vn}(x)\le Y_n(x)^v$. Combining this with the exponential lower bound and taking $`v`$th roots yields $Y_n(x)\ge M(x)^n$ even at the small widths.

For the upper bound, the binary sums lie in the lattice image of $\mathbb Z[x]$ in the real and complex embedding space. At a contracting embedding they stay in a bounded disk or interval. At a unit-modulus embedding they lie within radius $n$, and at an expanding embedding $g$ their moduli are at most $|g|^n/(|g|-1)$. Enlarge each box by a bounded fundamental parallelepiped for this fixed lattice. The enlarged volume bounds the number of lattice points times the covolume, giving $Y_n(x)\le C_x(1+n)^d M(x)^n$. This proves equality of the exponential rates. The same argument applies to the prescribed-ray version whenever $S<1/22$. Its lower bound still depends on $M(x)$ and hence allows rates tending to one if such algebraic units exist.
