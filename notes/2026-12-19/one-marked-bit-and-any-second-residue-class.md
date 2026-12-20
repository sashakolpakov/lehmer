# One marked bit and any second residue class

Consider the binary sum of a randomly retained list of powers in a prime cycle. Mark the bit at exponent zero. A second list in **any prescribed different residue class** can change the best guess for this bit from almost certain to almost a coin toss. We locate when such a change is necessary and count the dyadic scales on which it occurs.

## The finite test

Let $n=\lceil\log_2 p\rceil$ for an odd prime $p$, and let $x$ have order at least $n$. Denote by $A_m$ the set of binary sums on powers $0,\ldots,m-1$ and put

~~~math
 R=\frac{\ln|A_n|}{n},\qquad D=\lfloor n^{1/3}\rfloor .
~~~

Use the [two short tests](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#the-finite-experiment) at an integer stride $2\le r\le(\ln n)^5$. Thus $\ln|A_D|\le D(\ln2)/128$ and $d_D(x^r)=d_D(x)<\infty$, where $d_D(y)$ is the least degree through $D$ of a monic integer polynomial vanishing at $y$ modulo $p$, of constant coefficient $\pm1$ and coefficient maximum at most $2^{2D}$. Fix **any** $1\le a<r$ and set

~~~math
 B=\left\lfloor\frac n{8r}\right\rfloor,\qquad
 C=\{ri:-B\le i\le B\},\qquad E=\{a+ri:-B\le i\le B\}.
~~~

Negative exponents can be removed by translating all sites and scaling the target. Retain the site zero. Independently retain every other site in $C$ with probability $u$ and each site in $E$ with probability $v$. The observer knows the retained set and sees the sum of independent fair bits times the corresponding powers.

Let $T(u,v)$ be **twice the optimal error probability** for guessing the bit at zero. It ranges from zero to one. For a realized mask let $h_y$ count the words of sum $y$ on the retained sites other than zero, and put $M=\sum_y h_y$. Then

~~~math
 T(u,v)=\mathbb E_{\rm mask}\frac1M\sum_{y\in\mathbb F_p}\min(h_y,h_{y-1}).
                                                                    \tag{1}
~~~

Equivalently this is the mean overlap of the masked sum law with its unit translate. It increases in each parameter by convolution and coupling nested masks.

For $t_j=2^{-j}$ compute the nonnegative numbers

~~~math
 F_j=T(t_j^2,t_j)-T(t_j^2,0),\qquad
 \mathcal A(z)=\sum_{j\ge1} F_j z^j,\qquad 0\le z\le1 .
~~~

**Theorem.** Write $w=rR$. For $0<w\le1/2$ let $L=\log_2(1/w)$. Uniformly in the finite inputs for sufficiently large $n$,

~~~math
 \boxed{\displaystyle
 \sum_{j\ge1}\left|F_j-\mathbf1_{\{L/2\lt j\le L\}}\right|
                      \le C_1\log(2+L).}                            \tag{2}
~~~

For $w>1/2$ the sum of the $F_j$ is bounded absolutely. In particular as $w\to0$,

~~~math
 \mathcal A(1)=\tfrac12 L+O(\ln(2+L)),\qquad
 \frac{\mathcal A(e^{-s/L})}{L}\longrightarrow
                  \int_{1/2}^{1} e^{-sy}\,dy \quad(s\ge0).
                                                                    \tag{3}
~~~

The estimate also works if all sums are stopped at $\lfloor\log_2 n\rfloor$. Even the infinite version is rational in $z$ for a fixed input. Expand the polynomial $T(t^2,t)-T(t^2,0)=\sum_{k\ge1}c_k t^k$ and sum the finitely many terms $c_k z/(2^k-z)$.

Uniform exponential growth of ordinary binary sums is equivalent to **uniform boundedness of these Abel sums at stride two**, jointly over the indicated inputs and $0\le z<1$, or equivalently at $z=1$ by nonnegativity. It is also equivalent to the following weaker-looking assertion with no infinite sums.

> At stride two there exists an absolute $j_0$ such that $F_j\le1/2$ for all $j_0\le j\le\lfloor\log_2 n\rfloor$ at every sufficiently large eligible input.

The proof below gives more information on the separate rows. As $w\to0$, at any scale $\sqrt w\gg t\gg w\ln(1/w)$ with both ratios tending to infinity, $T(t^2,0)\to0$ and $T(t^2,t)\to1$.

## The information in the marked bit

Let $V(u,v)$ be four times the expected conditional variance of the marked bit given the mask and sum. For a posterior probability $p_0$ the two losses are $2\min(p_0,1-p_0)$ and $4p_0(1-p_0)$. Thus

~~~math
                 T\le V,\qquad 1-T\le\sqrt{1-V}.
~~~

The second bound follows by Cauchy–Schwarz. The variance increases under adding independent noise. There is an exact nonnegative derivative formula. Force site $j\in E$ to be present and write $Z_j$ for the resulting mask and sum. With bits $X_i$,

~~~math
 \partial_v V(u,v)=
 4\sum_{j\in E}\mathbb E
   \frac{\mathop{\mathrm{Cov}}(X_0,X_j\mid Z_j)^2}
        {\mathop{\mathrm{Var}}(X_j\mid Z_j)} .                         \tag{4}
~~~

Zero denominators contribute zero. Differentiating the finite mask average toggles one site at a time. Revealing its bit when present gives the same expected variance as deleting the site. Apply total variance, observing that the conditional mean given a binary variable is affine in it. The covariance is the determinant of the two-by-two conditional probability table, so each term uses only four counts per sum.

We prove, with absolute positive constants, for $0\le u,v\le1$,

~~~math
 \begin{aligned}
 V(u,v)&\le C_2\frac{\max(u,v)}{\min(w,1)},
 \\ 1-V(u,v)&\le \frac{C_2}{u}
                \left(w e^{-c v/w}+\frac{d\ln n}B\right)
                                      &&(u>0,\ w\le1/2),
 \\ 1-V(u,0)&\le \frac{C_2}{u}
                \left(w e^{-c u/w}+\frac{d\ln n}B\right)
                                      &&(u>0,\ w\le1/2).
 \end{aligned}                                                       \tag{5}
~~~

Here $d<D$ is the degree in the short test. The bound in the second line permits a much smaller sampling probability on the marked row than on the other row.

## Entropy estimates on translated intervals

The [lift and degree comparison (7)](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#recovering-the-unit-and-its-rate) give a unit $\beta$ reducing to $x$, of degree $d$ and log Mahler measure $H$ with

~~~math
 H\le R\le H+O(d\ln n/n),\qquad H\gg(\ln n)^{-3},\qquad
 \ln M(\beta^r)=rH .
~~~

All equality partitions on intervals of length at most $n$ agree at $\beta$ and $x$. This applies after translating any list in such an interval. All lists below fit. For $m$ consecutive row indices consider the two rows $ri,a+ri$ on those indices, with independent retention probabilities $u,v$. Let $g_m(u,v)$ be the expected Shannon entropy of the sum given its mask, in nats.

For $m=B$ the [native peak bound (7)](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure) at $\beta^r$ and the embedding box bound give, when $w\le1/2$,

~~~math
  g_B(0,v)\ge BrH(1-C e^{-c v/w}),\qquad
  g_B(u,v)\le BrH+O(d\ln n).
                                                                    \tag{6}
~~~

For the lower bound, mean entropy dominates minus the log of the mean peak by Jensen. Use the prescribed lower measure $rH$ when sufficiently small and enlarge $C$ for the remaining bounded range of $v/w$. For the upper bound the full list lies in a word of length $rB$ after translation. Its distinct readings are separated by one in the maximum norm on the embedding space by integrality of the norm. Packing in the box of radii $rB\max(1,|\sigma\beta|)^{rB}$ gives the stated bound. The first estimate applies equally to $g_B(v,0)$.

For $m=4B+1$ we need the other end of the same entropy estimate. With $w_0=\min(w,1)$ and both probabilities equal to $t$,

~~~math
             2mt\ln2-g_m(t,t)\le C mt^2/w_0 .                        \tag{7}
~~~

We give the details for two rows. Each single row contains a dissociated subset of size $b\gg m w_0$, meaning all its binary readings are distinct. Indeed take $h=c_0 w_0\le rH$ with a sufficiently small absolute $c_0>0$ and apply the same native peak bound at retention $K h\le1$ with $K$ a sufficiently large absolute constant. The expected log support is at least $mh/2$. If $b$ is the maximum dissociated size, the support on any $l$ sites is at most $\sum_{j=0}^b\binom lj$. Take the lexicographically first representative of each sum. A shattered set must be dissociated, so the bound follows by Sauer–Shelah as in the [sparse sample argument](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations). Averaging the log upper bound $C b\ln(1+l/b)$ and using concavity yields $mh/2\le C b\ln(1+Kmh/b)$, proving the claim.

For a fixed mask $I$ and sum law $\mu_I$, the deficit from $|I|\ln2$ is at most $\ln(2^{|I|}\sum_y\mu_I(y)^2)$ by Jensen. Averaging and using Jensen again bounds the left side of (7) by the log of the Fourier average

~~~math
  \mathbb E_{\xi\in\mathbb F_p}
        \prod_{j\text{ on either row}}(1+t\cos(2\pi\xi x^j/p)).
~~~

On each row translate a dissociated set of $b$ indices by every integer between $1-m$ and $m-1$ in row coordinates and truncate to the row. The $J=2(2m-1)$ lists remain dissociated. Each site occurs exactly $b$ times. Use Hölder on the products over these lists, taking each factor to power $1/b$ before Hölder. On a list of length $l$ the average of the resulting product of powers $J/b$ is at most $\cosh(tJ/b)^l$. Indeed bound each powered factor by $\exp((tJ/b)\cos\theta)$ and then by the chord as a function of $\cos\theta$. Every nonconstant term integrates to zero by dissociation. The list lengths sum to $2mb$, so $\ln\cosh y\le y^2/2$ gives (7).

## From mean entropy to a fixed site

The derivative $\partial_u g_m$ is the sum over the first row of the information in the total about each bit when forced present, averaging the other masks. This follows by subtracting the entropy when absent, equivalently when the forced bit is revealed. Each summand decreases in either parameter by data processing.

For the information $I_i$ in nats and normalized posterior variance $V_i$ at a forced site we have

~~~math
          1-V_i\le 2I_i,\qquad V_i\le 2(\ln2-I_i).
~~~

For the first inequality use the binary relative entropy to a fair coin, bounded below by twice the squared deviation from $1/2$. For the second use $-\ln x\ge1-x$ on the two posterior probabilities.

At $m=B$ every interval translated to put its forced first-row site at zero is contained in the list of the test. Thus $V(u,v)\ge V_i$ for each of these sites. Concavity in $u$ gives

~~~math
 1-V(u,v)\le\frac2B\partial_u g_B(u,v)
        \le\frac{2}{Bu}\big(g_B(u,v)-g_B(0,v)\big).
~~~

Apply (6). At $v=0$ instead bound the derivative by $2(g_B(u,0)-g_B(u/2,0))/u$ and use (6) again. These are the last two estimates in (5).

At $m=4B+1$ with indices $-2B,\ldots,2B$, each forced first-row site in the middle $2B+1$ indices sees **at least** the test list after translation. Therefore with $t=\max(u,v)$,

~~~math
 (2B+1)V(u,v)\le 2\frac{d}{dt}\big(2mt\ln2-g_m(t,t)\big).
~~~

The deficit is convex since every entropy increment decreases as the other retention probabilities increase. For $0<t\le1/2$ bound its derivative by the deficit at $2t$ divided by $t$ and apply (7). For $t>1/2$ use $V\le1$, and at $t=0$ the bit is known. This proves (5).

## Counting the active scales

For $w\le1/2$ we have $d\ln n/B=o(w^A)$ for any fixed $A>0$ by the degree and stride bounds. Applying (5) with $u=t^2,v=t$ yields, at $t=t_j$,

~~~math
 \begin{aligned}
 F_j&\le C\min\{t/w,\sqrt w/t\},
 \\ 1-F_j&\le C\left(
       t^2/w+(\sqrt w/t)e^{-ct/w}+\sqrt{d\ln n/B}/t
                       \right).
 \end{aligned}                                                       \tag{8}
~~~

Indeed for the upper bound use $T(t^2,t)$ or $1-T(t^2,0)$. For the lower bound subtract $T(t^2,0)$ from $T(t^2,t)$. These separate estimates give the stated limits for the two rows.

The first bound is summable with bounded total outside $L/2<j\le L$. Within the interval the sum of $t^2/w$ is bounded, as is that of the last error. Where $t/w\ge K(1+L)$ the exponential term has bounded total for a sufficiently large absolute $K$. At most $O(\ln(2+L))$ indices remain. This proves (2), and the Riemann sum gives (3). For $w>1/2$ simply use $F_j\le C t_j$ from (5). Stopping at $\lfloor\log_2 n\rfloor$ loses $O(1/(n\min(w,1)))$.

If $R$ has a positive lower bound, $F_j\ll 2^{-j}$ uniformly. If uniform growth fails, the [strict record trials](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#proof-of-the-fixed-stride-criterion) supply inputs passing both short tests at stride two with $R\to0$. By (8), for example, $F_{\lfloor 3L/4\rfloor}\to1$. This proves both equivalences. The uniform upper bound remains open.

The [restriction on primitive returns](many-independent-primitive-returns-in-the-same-residue-pattern.md) uses a second choice of the two probabilities. It shows what kinds of signed relations would have to produce the change in prediction.
