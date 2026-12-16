# A weighted modular discriminant for the unrestricted dyadic scores

Let $G_w$ be the minimum of $2^{\deg P}\|P^{[w]}\|_1$ over the monic minimal polynomials of nontorsion algebraic units. The roots of $P^{[w]}$ are the $w$th powers of those of $P$, with multiplicity, and the norm sums absolute coefficient values. Write $h=\inf_P\ln M(P)$, where $M$ is Mahler measure. For every $m=2^j$, put $w=64m$, and let $T_w$ be the score of the degree-ten Lehmer polynomial, of measure $\tau$. The score inequalities give $w^{-1}\ln G_w\to h$. The first-drop theorem says that $G_w=T_w$ on this whole grid precisely when $h=\ln\tau$. [Score inequalities and first-drop theorem](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A level-one modular form or a natural boundary inside the disk

For positive weights $s_j$ define the germ at zero by

~~~math
 L(q)=\sum_{j\ge0}s_j\sum_{u\ge1,\ u\ \mathrm{odd}}
                     \sum_{v\ge1}\frac{q^{2^j u v}}v,
 \qquad P(q)=q\exp(-24 L(q)).
~~~

Thus $P(q)=q\prod_{b\ge1}(1-q^b)^{24s_{v_2(b)}}$, using the branch with constant term one in every factor. Take the unthresholded rational weights $s_j=T_{64\cdot2^j}/G_{64\cdot2^j}$. If the benchmark persists, $P(e^{2\pi iz})=\Delta(z)$, the weight-twelve modular discriminant on the full modular group. At a first drop the Taylor series of $P$ has radius

~~~math
              R=\exp[-64(\ln\tau-h)]<1 .
~~~

Every point of $|q|=R$ is singular, even for meromorphic continuation. Only the first harmonic of each dyadic weight is needed to produce this boundary. [Classical discriminant product](https://mathworld.wolfram.com/ModularDiscriminant.html)

Indeed $\lim_j s_j^{1/2^j}=1/R$ follows from the score limit and $2^{10}\tau^w\le T_w\le 2^{20}\tau^w$. For any choice of positive $s_j$ with this root limit and $0<R<1$, write $L=H+E$, where $H(q)=\sum_j s_jq^{2^j}$. The remainder $E$ is holomorphic for $|q|<\sqrt R$. On $|q|\le r<\sqrt R$ the sum for a fixed $j$ with $uv\ge2$ is in absolute value at most

~~~math
   s_j\sum_{d\ge2}d(r^{2^j})^d\le C_r s_jr^{2\cdot2^j}.
~~~

These bounds sum over $j$. The series $H$ has a singularity at the positive point $R$ by Pringsheim's theorem. For every root of unity $\xi$ of power-of-two order, $H(\xi q)-H(q)$ is a polynomial. Thus the points $\xi R$ are all singular and dense on the circle. If $P$ continued meromorphically across any boundary arc, a smaller open disk crossing that arc would avoid its zeros and poles and admit a logarithm of $P/q$. Adjusting the additive constant would continue $L$ there, contradicting the dense singularities. [Pringsheim's theorem, Flajolet and Sedgewick, Theorem IV.6](https://ac.cs.princeton.edu/home/AC.pdf)

## Detecting a positive gap at a fixed interior point

Set $b=2^{1/64}$ and take the weights

~~~math
       s_j=\max\{1,\ 2^{2^j}/G_{64\cdot2^j}\} .
~~~

These are computed from the actual minimum without a degree-ten comparison. The radius for $L$ is now

~~~math
                     R=\min\{1,e^{64h}/2\}.
~~~

When $h\ge\ln b$, the elementary lower score bound $G_w\ge e^{wh}$ gives $s_j=1$ for every $j$ and hence $P=\Delta$. Its product converges in the unit disk, and $L$ has radius one by positivity. When $h<\ln b$, the root limit follows as before and both $P$ and $L$ have the natural boundary $|q|=R$. In particular $h>0$ if and only if the germ extends meromorphically through even one point of $|q|=1/2$. Here extension through a point means a continuation from the open half-radius disk agreeing there. For $h>0$ the product is already holomorphic on an open neighborhood of the whole closed half-radius disk. This criterion requires no finite prefix computation.

At $q_0=1/2$, define the real numbers $a_k=L^{(k)}(q_0)/k!$ using radial limits. All of them are finite, whether or not a positive gap holds. The precise derivative criterion is

~~~math
 h>0\quad\Longleftrightarrow\quad
       \liminf_{k\to\infty}a_k^{1/k}<\infty,
 \qquad
 \frac1{\limsup_{k\to\infty}a_k^{1/k}}=R-\frac12 .
~~~

Use $1/\infty=0$. Thus a bound $L^{(k)}(1/2)\le k! C^k$ for one sequence of orders tending to infinity, with one finite constant $C$, would prove a positive gap. If $h=0$ the $k$th roots tend to infinity along every such sequence, even though the functions are smooth on the closed half-radius disk.

To prove smoothness when $h=0$, put $m=2^j$. At radius $1/2$, the magnitude of the $j$th term of $H$ is $s_j2^{-m}=\max(2^{-m},1/G_{64m})$. The unconditional degree-height estimate gives $\ln G_{64m}\gg m(\ln j/j)^3$ for large $j$. Multiplication by any fixed power of $m$ still leaves a summable majorant, proving uniform convergence of each differentiated series on the closed disk. The remaining series $E$ is holomorphic in the larger disk of radius $1/\sqrt2$. [Unconditional degree-height estimate for the dyadic scores](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity)

Let $c_l=[q^l]L\ge0$. Then $a_k=\sum_{l\ge k}c_l\binom lk 2^{k-l}$. For $t\ge0$ Tonelli's theorem gives $\sum_k a_kt^k=\sum_l c_l(1/2+t)^l$, allowing either side to be infinite. This proves the radius identity. If $h>0$, the Taylor series has positive radius, which bounds the $k$th roots for all sufficiently large $k$.

If $h=0$, fix $A>1$ and for each $k$ choose a power of two $Ak\le m<2Ak$. The first harmonic at this index contributes $c_m\ge 2^m/G_{64m}$. Therefore

~~~math
      a_k^{1/k}\ge 2\binom mk^{1/k}G_{64m}^{-1/k}
          \ge 2(m/k)G_{64m}^{-1/k}.
~~~

The binomial inequality follows by comparing each factor $(m-i)/(k-i)$ to $m/k$. For fixed $A$, $\ln G_{64m}=o(m)$ makes the last factor tend to one. The lower limit is at least $2A$ for every $A$, proving divergence on all subsequences.

In fact a factorial bound on any such subsequence yields an explicit gap. Write $C=\liminf_k a_k^{1/k}$. For $C<\infty$ one has

~~~math
                          h\ge\frac{\ln2}{64 C}.
~~~

To see this put $\delta=64h$, now positive. For $\delta\le\ln2$ use $A=(\ln2)/\delta\ge1$ in the same dyadic selection. Uniformly for $t=m/k\in[A,2A]$, the lower bound gives $a_k^{1/k}\ge 2t\exp(-\delta t+o(1))$ by $m^{-1}\ln G_{64m}\to\delta$. The function $t\exp(-\delta t)$ has its minimum on this interval at the endpoints, both of value $A/2$. Thus $C\ge A$. For $\delta>\ln2$ it suffices that $C\ge1$, which follows from $a_k\ge c_k\ge1$ using the term $u=k/2^{v_2(k)}$, $j=v_2(k)$, $v=1$. An arithmetic upper bound at factorial scale for the derivatives of the unrestricted score product remains open.
