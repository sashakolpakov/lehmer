# The entropy cost of giving every binary sum equal mass

A uniform choice of a distinct sum and a uniform choice of a binary word can put very different masses on the same events. In a sequence with log Mahler measure $H$ tending to zero, two tests of the endpoint digits force a relative entropy cost of at least $(2/3-o(1))/H$. Even after keeping just **two bits of information** about the sum, the cost is at least $(1/4-o(1))/H$. The estimates take the width limit at each fixed unit first.

## A finite calculation from the binary fibers

Let $p$ be an odd prime and $x\in\mathbb F_p^\times$. For $n\ge2$ write

~~~math
      S_j=\left\{\sum_{i=0}^{j-1}e_i x^i:e_i\in\{0,1\}\right\},
      \qquad s_j=|S_j|,\quad S=S_n,\quad D=1-s_{n-1}/s_n.
~~~

Take $D>0$. Write $U$ for uniform probability on $S$ and $P$ for the law of the sum of a uniform binary word. If $N_y$ counts the words giving $y$, then $P(y)=N_y/2^n$. Use natural logarithms throughout. Our relative entropy is

~~~math
       \mathcal D(U\Vert P)
          =\sum_{y\in S}U(y)\ln\frac{U(y)}{P(y)}
          =n\ln2-\ln s_n-\frac1{s_n}\sum_{y\in S}\ln N_y .
~~~

It is the minimum of $n\ln2-\mathsf H(\nu)$ over word laws $\nu$ giving every distinct sum equal probability. Indeed conditional on a sum, entropy is maximized by uniform sampling within its fiber.

Consider real row vectors $c$ of length $n$ satisfying

~~~math
         \sum_i c_i(e_i-e_i')=0
             \quad\text{whenever}\quad
          \sum_i(e_i-e_i')x^i=0\quad\text{in }\mathbb F_p
~~~

for binary words $e,e'$. Choose one such vector with $(c_0,c_{n-1})=(1,0)$ and one with $(c_0,c_{n-1})=(0,1)$, in each case minimizing the squared Euclidean norm. We assume that both exist. They are determined by rational linear equations and orthogonal projection. Let $C$ have these two rows and put

~~~math
      F(y)=C(e-\tfrac12\mathbf1),\qquad
      \lambda=\frac{1}{\|CC^{\mathsf T}\|_{\rm op}},
              \qquad y=\sum_{i=0}^{n-1}e_i x^i .
~~~

The two coordinates $F_1,F_2$ are well-defined on sums. This calculation needs only the partition of binary words by equality of sums.

For an integer $M\ge2$ use the pair of labels

~~~math
           J_i(y)=\min(M-1,\lfloor 2MD |F_i(y)|\rfloor),
                \qquad i=1,2 .
~~~

Let $U_M,P_M$ be the two laws of the pair. Set

~~~math
   \begin{aligned}
       \Psi(t)&=\begin{cases}0&t\le1,\\ t-1-\ln t&t>1,\end{cases}
       \\ c_M&=\frac{(M-1)(2M-1)}{6M^2},
       \\ Z&=\frac{\lambda}{3}(D^{-2}-1),\qquad
       Z_M=\frac{\lambda}{D^2}
                      \left(c_M-D(1-1/M)^2\right).
   \end{aligned}
~~~

**Theorem.** At every such prime and width,

~~~math
      \boxed{\begin{aligned}
         \mathcal D(U\Vert P)&\ge\Psi(Z),
         \\ \mathcal D(U\Vert P)&\ge\mathcal D(U_M\Vert P_M)
                                      \ge\Psi(Z_M).
      \end{aligned}}                                                   \tag{1}
~~~

Also, for either $i$ and $0<\tau<1$, the event $`E_i=\{|F_i|>\tau/(2D)\}`$ satisfies

~~~math
      \boxed{\displaystyle
          U(E_i)\ge1-\tau-D,\qquad
          P(E_i)\le2\exp\left(-\frac{\lambda\tau^2}{2D^2}\right).}     \tag{2}
~~~

### Consecutive values on disjoint paths

Use the two decompositions

~~~math
             S=xS_{n-1}+\{0,1\}=S_{n-1}+\{0,x^{n-1}\}.
~~~

For the first, draw an edge $a\to a+1$ at every $a\in xS_{n-1}$. For the second use $a\to a+x^{n-1}$ at every $a\in S_{n-1}$. In either case the vertices are exactly $S$. All indegrees and outdegrees are at most one. A cycle would require every residue as a starting point, impossible since $D>0$. Thus each decomposition gives disjoint directed paths, with $s_n-s_{n-1}=D s_n$ paths. The corresponding statistic $F_i$ increases by one at each edge, by taking the two words that differ at that endpoint digit.

Each path therefore has at most $2t+1$ vertices in $`\{|F_i|\le t\}`$ for $t\ge0$. Consequently

~~~math
                  U\{|F_i|\le t\}\le D(2t+1).                          \tag{3}
~~~

If the numbers of vertices in the paths are $l_j$, the conditional variance on path $j$ is $(l_j^2-1)/12$. Averaging and applying convexity to the cubes gives

~~~math
       \mathbb E_U F_i^2
           \ge\frac1{12}\left(\frac{\sum_j l_j^3}{s_n}-1\right)
           \ge\frac{D^{-2}-1}{12}.
~~~

The coarser labels satisfy $`U\{J_i\ge j\}\ge1-j/M-D`$ for $1\le j<M$ by (3). Multiplying by $2j-1$ and summing yields

~~~math
       \mathbb E_U\left(\frac{J_i}{2MD}\right)^2
            \ge \frac{c_M-D(1-1/M)^2}{4D^2}.
~~~

### Concentration with fair digits

Independence and $\cosh t\le e^{t^2/2}$ give for $u\in\mathbb R^2$

~~~math
       \mathbb E_P e^{\langle u,F\rangle}
          \le \exp\left(\frac{\|C^{\mathsf T}u\|^2}{8}\right)
          \le \exp\left(\frac{\|u\|^2}{8\lambda}\right).
~~~

The two one-sided exponential bounds give $`P\{|F_i|>t\}\le2e^{-2\lambda t^2}`$. Together with (3) this proves (2). Integrate the displayed bound at $`u=\sqrt{2v}\,G`$ with $G$ a standard two-dimensional Gaussian. For $0<v<2\lambda$ this gives

~~~math
            \mathbb E_P e^{v\|F\|^2}
                             \le(1-v/(2\lambda))^{-1}.
~~~

The same inequality holds with $F$ replaced by $J/(2MD)$ because its coordinate magnitudes can only decrease. For either squared norm $T$, relative entropy of the corresponding laws is at least $v\mathbb E_U T+\ln(1-v/(2\lambda))$, by nonnegativity of relative entropy against the exponentially tilted law. The two lower bounds above give $2\lambda\mathbb E_U T\ge Z$ and $\ge Z_M$, respectively. Maximizing over $v$ gives (1), with the comparison under taking labels following by the log-sum inequality.

## Uniform leverage from the two ends

Fix a nontorsion algebraic unit $\beta$ with $H=\ln M(\beta)<u_0=(\ln2)/68$. Take any scalar reduction $\beta\mapsto x$ at an $n$-bit prime. For this fixed unit, at all sufficiently large widths the finite calculation applies and

~~~math
 \boxed{\displaystyle
      D=1-e^{-H}+o_\beta(1),\qquad
      \lambda\ge 1-e^{-2H}-o_\beta(1).}                                \tag{4}
~~~

All errors are uniform over such reductions. A nonzero difference of two native sums has nonzero integral norm at most $n^d e^{nH}$, $d=\deg\beta$, below the prime for large $n$. The native and reduced partitions therefore agree. The formula for $D$ follows from the [pointwise ratio (1)](pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate), using the [enlarged central box](a-larger-determinant-range-for-triangular-rounding.md#the-exact-central-box) with neutral conjugates and the [hyperbolic estimate](a-larger-determinant-range-for-triangular-rounding.md#hyperbolic-overlaps-without-an-exact-central-box) otherwise. These ranges apply since $u_0<\tfrac12\ln(49/48)$.

To prove the estimate on $\lambda$, first use the contracting embeddings, with one real plane for each complex pair. Let $T$ act by multiplication by the corresponding conjugates and let $b$ be the vector of ones in these embedding coordinates. The second construction uses the expanding embeddings with multiplication by the inverse conjugates. Each space is nonempty by the unit property and $H>0$. In either space $|\det T|=e^{-H}$ and $b$ is cyclic by the Vandermonde determinant after complexification. Define

~~~math
           G=\sum_{j\ge0}T^j b b^{\mathsf T}(T^{\mathsf T})^j,\qquad
           \lambda_0=b^{\mathsf T}G^{-1}b .
~~~

The sum converges and $G$ is positive definite. Taking determinants in $G-bb^{\mathsf T}=TGT^{\mathsf T}$ gives the same number in both spaces,

~~~math
                1-\lambda_0=(\det T)^2=e^{-2H}.
~~~

The sequence $a_j=b^{\mathsf T}G^{-1}T^j b/\lambda_0$ has $a_0=1$, decays exponentially for the fixed unit and satisfies

~~~math
                       \sum_{j\ge0} a_j^2=1/\lambda_0 .               \tag{5}
~~~

Use its first $n$ terms at the contracting end and the reversed first $n$ terms of the second sequence at the expanding end. Both rows are constant on the binary fibers when applied to words. In fact they apply linear functionals to the contracting coordinates of the sum and to the expanding coordinates multiplied by $\beta_+^{1-n}$, respectively. The latter notation denotes coordinatewise scaling at the expanding embeddings.

The matrix of their first and last columns tends to the identity. Left multiply by its inverse to impose the exact two endpoint prescriptions. By exponential decay and (5) the resulting Gram matrix tends to $\lambda_0^{-1} I_2$, since the inner product of the opposite rows tends to zero. Finally the minimum-norm rows defining $C$ are the orthogonal projections of these two rows onto the orthogonal complement of the common space of fiber-constant vectors with both endpoint coefficients zero. This contraction applies also to every linear combination of the rows. Thus $`\|CC^{\mathsf T}\|_{\rm op}\le\lambda_0^{-1}+o_\beta(1)`$, proving (4).

## Consequences for a possible zero gap

Let $H$ tend to zero along any sequence of nontorsion units, taking the lower width limit at each fixed unit first. At each sufficiently large bit length one may take any scalar reduction, which exists by the [prime ideal estimate](prime-ideal-counts-at-exponential-degrees.md) in the fixed field, ignoring the finite set of bad primes of the power order. Then

~~~math
 \boxed{\begin{aligned}
      \liminf_{H\to0}\liminf_{n\to\infty}H\,\mathcal D(U\Vert P)
                  &\ge\frac23,
      \\ \liminf_{H\to0}\liminf_{n\to\infty}H\,\mathcal D(U_M\Vert P_M)
                  &\ge\frac{(M-1)(2M-1)}{3M^2}.
 \end{aligned}}                                                       \tag{6}
~~~

Indeed $1-e^{-H}\sim H$ and $1-e^{-2H}\sim2H$, so the bounds follow from (1), (4) and $\Psi(t)\sim t$ at infinity. Already $M=2$ gives $1/4$ on four labels. For each fixed $\tau\in(0,1)$, (2) and (4) also exhibit a set of at least a $1-\tau-o(1)$ fraction of all distinct sums carrying at most $\exp(-(\tau^2-o(1))/H)$ of the binary words, with the same order of limits.

There is a direct sufficient condition involving just the finite tests and [the fraction of vertices of outdegree zero](the-last-binary-step-that-can-return.md#a-criterion-using-just-the-vertices-of-outdegree-zero), denoted by $D_0$. For each fixed doubling cap $B\ge1$ take the maximum

~~~math
       T_{n,B}=\max_{p,x} D_0(p,x)\,\mathcal D(U_2\Vert P_2)
~~~

over $n$-bit primes and multipliers of order at least $n$ with $s_n^{68}\le2^n$, $|S+S|\le B s_n$, $D>0$ and both endpoint rows feasible. Take zero for an empty maximum. A bound

~~~math
          \lim_{B\to\infty}\liminf_{n\to\infty}T_{n,B}<1/4             \tag{7}
~~~

would give a positive uniform lower bound on $H$. Indeed for every fixed unit above, eventually its reductions meet the conditions for some fixed $B$ by the [fixed-unit argument for (6)](the-last-binary-step-that-can-return.md#a-criterion-using-just-the-vertices-of-outdegree-zero) and (4) here. At those reductions $D_0=1-e^{-H}+o_\beta(1)$. The outer limit exists by monotonicity. If the gap were zero, the second line of (6) at $M=2$ would force this outer limit to be at least $1/4$.

The lower bounds quantify the required discrepancy between equally weighted sums and equally weighted words. They leave the upper bound in (7) open.
