# Exponentially small loss for separated common returns

The gain from additional spacing is exponential in the added distance times the log measure divided by the degree. The count below works up to the last position the field size permits.

## The two alphabets

Assume failure of uniform exponential growth. Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion), $n=2^j$, the $n$-bit prime $p$, and the multiplier $y$. Write $B_m$ for the ordinary subset sums on $1,y,\ldots,y^{m-1}$. Take

~~~math
 \rho=\frac{\ln|B_n|}{n},\quad
 v=\max\{1\le m\le n/2:\ln|B_{2m}|\ge3m\rho\},\quad
 B=B_v,\quad U=(B-B)\cap y^v\cdot(B-B).
~~~

Write $W$ for the first coordinates of any largest fiber of $(x,z)\mapsto x+y^v z$ on $B^2$. Take $D=U$ or $W$, and use the lifting unit $\beta$ of degree $d$ with log measure $H$. Put $A=vH$. The [adjacent block estimates](one-and-three-for-the-shifts-of-two-common-return-sets.md#a-shorter-test-with-two-adjacent-ordinary-blocks) and [prefix scales (5)–(8)](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#locating-the-scale-before-counting) give

~~~math
 \begin{gathered}
       \ln |W|\sim\ln |U|\sim A,\quad W-W\subseteq U,\quad
       \ln|B|\sim2A,
       \\ H\sim\rho\to0,\quad A/d\gg H^{-1/3}\ln(1/H),\quad
       n/j^2\le v\ll n/j .
 \end{gathered}                                                        \tag{1}
~~~

## Counting the differences

Take integer starts $0=t_1\le\cdots\le t_k$. Write $Z$ for the sumset of the $y^{t_i}\cdot D$ and $N$ for its largest multiplicity. Put

~~~math
 \begin{gathered}
 C=\#\left\{(z_i)\in(D-D)^k:\sum_{i=1}^k y^{t_i}z_i=0\right\},
 \qquad N\le C,
 \\ q_i=(t_{i+1}-t_i)H\quad(i\lt k),\quad q_k=\ln p-t_kH .
 \end{gathered}
~~~

Subtract a fixed tuple in a largest fiber for the inequality. There is a number $a=A+o(A)$, independent of all choices of starts and of $D$, for which

~~~math
 \boxed{\begin{aligned}
       \ln C&\le\sum_{i=1}^k(a-q_i)_++O(kd),
       \\ \ln C&\ll\sum_{i=1}^k(a+d\lambda-q_i)_++kd e^{-\lambda}
                                                   \quad(\lambda\ge0).
 \end{aligned}}                                                       \tag{2}
~~~

If $q_i\ge A$ for every $i$, then $\ln C=o(kA)$ and $\ln|Z|=kA+o(kA)$. No fixed fractional margin is necessary in the final condition $(t_k+v)H\le\ln p$. If $q_i\ge(1+\delta)A$ for every $i$ with $\delta\ge2|a-A|/A$, then

~~~math
                   \ln C\ll kd\exp(-\delta A/(2d)).                   \tag{3}
~~~

One can take $\delta\to0$ with $\delta A/d\to\infty$. The estimate on the log count gives injectivity when the right hand side with its constant falls below $\ln2$.


### A metric that uses both blocks

Use the order $O=\mathbb Z[\beta]$ with the [Lewis norms](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word). At width $m$ define

~~~math
            G_m(x)^2=\|x\|_m^2+\|\beta^{-v}x\|_m^2 .
~~~

Individual members of $U$ have consistent lifts to the two blocks by the [norm test at the adjacent blocks](one-and-three-for-the-shifts-of-two-common-return-sets.md#the-two-lattices-for-the-four-sets). These lifts have $G_v$ norm at most $\sqrt{2d}$. Each member of $D-D$ thus has a lift of norm at most $2\sqrt{2d}$, including when $D=W$. Choose one lift per difference. The resulting tuple map is injective, and a vanishing sum in the prime lies in the ideal of index $p$ at $y$.

Take $M=G_v$ and $N'=G_{v+d}$, keeping the shift $v$ in both. Multiplication by $\beta^i$ for $0\le i<d$ is a contraction from $M$ to $N'$. The [doubled metric calculation (4)–(6)](one-and-three-for-the-shifts-of-two-common-return-sets.md#counting-two-representations-at-a-distance) at the adjacent block endpoint gives

~~~math
              -\ln\det_{N'} O
                   \le (v+d)H+A+o(A)-vH=A+o(A).
~~~

Indeed the single norm has negative log covolume $(v+d)H+A+o(A)$ there. Passing to the graph of multiplication by $\beta^{-v}$ increases covolume by at least the product $e^{vH}$ of its expanding eigenvalue moduli. Use $a=\max(A,-\ln\det_{N'}O)$.

Apply the [two fiber bounds (8)–(9)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#a-bound-for-the-largest-fiber) to the lifts of $D-D$, taking the fiber of zero. This proves (2). Take $\lambda=\delta A/(2d)$ to obtain (3).

## Overlapping positions

Uniformly in all lists with $(t_k+v)H\le\ln p$,

~~~math
 \boxed{\displaystyle
   \ln|Z|=A+\sum_{i\lt k}\min(A,q_i)+o(kA).}                             \tag{4}
~~~

The lower bound follows by dividing $|D|^k$ by the bound on $N$ in (2). For the upper bound, cut at every gap of at least $v$. For a part of bounded length $l$ and span $s$, translate $W$ into $U$ if necessary. After removing the initial shift, every sum has two representations of width $v+s$ at distance $v$, with coefficients bounded by $l$. The [two-representation count (6)](one-and-three-for-the-shifts-of-two-common-return-sets.md#counting-two-representations-at-a-distance) applies at this fixed multiple of $v$ and gives a log upper bound $A+sH+o(A)$. Counting native sums always bounds the reduced count from above.

Fix an arbitrary integer $b\ge1$ and split longer parts into pieces of at most $b$ terms. The extra cuts cost at most $A$ each, at most $kA/b$ in total. The total remaining error for fixed $b$ is $o_b(kA)$. First let $j$ grow and then $b$ grow. This proves the uniform statement without estimating growing digit bounds.

For separated positions, [one common subalphabet](one-alphabet-of-common-returns-for-arbitrarily-many-blocks.md) gives exact recovery on a range approaching the field size. The [accumulation estimate](the-accumulation-of-collisions-in-repeated-largest-fibers.md) treats the smaller losses on consecutive blocks.
