# A logarithmic bound for capped losses at odd prime strides

## A test using only one word at each bit length

At $n=2^j$ minimize the number of binary sums on the first $n$ powers over $n$-bit primes $p$ and multipliers $x$ of order at least $n$. Put

~~~math
    Y_m(x)=\left\{\sum_{i=0}^{m-1}b_ix^i\bmod p:b_i\in\{0,1\}\right\},
    \qquad S_j=\ln|Y_n(x)|,\qquad s_j=S_j/n .
~~~

At each minimizing pair keep just the positions divisible by an odd prime $q$. Define

~~~math
    L_j(q)=1-\frac{\ln |Y_{\lceil n/q\rceil}(x^q)|}{S_j},
    \qquad B_j=\max L_j(q),\qquad
    C_j=\min\left\{B_j,\frac{\ln j}{j}\right\}.
~~~

In the maximum take all ties and all odd primes $`q\le\max(K,c/s_j)`$ for an arbitrary fixed $K\ge3$ and a sufficiently small absolute $c>0$. One may also fix any one allowed odd prime and any one tie for upper bounds.

**Theorem.** If uniform exponential growth fails, then

~~~math
 \boxed{\displaystyle
       \sum_{2\le j\le T} C_j\ll\ln(2+T),
       \qquad \sum_{j\ge2} C_j z^j\ll\ln\frac{2}{1-z}
                              \quad(0\lt z<1).}                          \tag{1}
~~~

If uniform growth holds and $K$ is sufficiently large, then $`C_j=(\ln j)/j`$ eventually, and the partial sums are asymptotic to $(\ln T)^2/2$. Indeed $`s_j`$ is then bounded below and the stride count is at most $2^{n/q+1}$ for every $q$.

The [previous logarithmic square](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#the-two-possible-growth-rates) applies without the cap. Here the cap keeps every loss of order $1/j$ and even allows a growing multiple. In particular the following **suffices for uniform exponential growth**.

* On a set of indices of positive upper logarithmic density, $`j B_j`$ tends to infinity.

Indeed on that set $`j C_j`$ also tends to infinity. Summing with weights $1/j$ contradicts (1). Under failure we will in fact prove

~~~math
       \sum_{\substack{j\le T\\j\notin\mathcal E}} B_j
             \ll 1+\ln(1/t_{\lfloor T\rfloor+1}),\qquad
       \sum_{j\in\mathcal E}\frac1j<\infty,                          \tag{2}
~~~

where $`t_j`$ is the minimum log count per site at width $2^j$ over nontorsion algebraic units. The cap avoids needing to find $\mathcal E$.

For example there is one convergence test. Uniform growth is equivalent to divergence for some fixed $K$ of

~~~math
         \sum_{j\ge3}\frac{C_j}{\ln j\,(1+\ln\ln j)^2}.
~~~

In the vanishing case use (1) on groups $`2^a\le\ln j<2^{a+1}`$, contributing $O((1+a)^{-2})$ each. Under uniform growth the summands for sufficiently large $K$ eventually equal $1/(j(1+\ln\ln j)^2)$, whose sum diverges.

## The estimate at a single minimum

Use now **any width** $n$ and any unit $\alpha$ attaining the native minimum $t$ of the ordinary log count divided by $n$. Suppose $t\to0$. In its relation lattice at width $n$ take the greatest-rank minimizer of log covolume plus $u=\ln\sqrt2$ times codimension, and let $G$ be the primitive positive-leading gcd of its rows. Write

~~~math
     S=nt,\qquad H=\ln M(G),\qquad X=S-nH,\qquad D=\deg G.
~~~

Use $`S_m(y)`$ for the log binary count at an algebraic unit $y$. We prove with absolute constants

~~~math
  \boxed{\displaystyle
    0\le S-S_{\lceil n/q\rceil}(\alpha^q)
        \ll X\ll 2S-S_{2n}(\alpha)
       \qquad(3\le q\le c/t,\ q\text{ prime}).}                      \tag{3}
~~~

There is no hypothesis on $`t/h_n`$, where $`h_n`$ is the least positive log measure of a unit of degree at most $n$. In particular, $H$ includes all factors with their multiplicities.

Write $`H_R=\ln M(R)`$ and let $`E_R(v)`$ be the log Euclidean volume of the first $v$ shifts of $R$ minus $`vH_R`$. Use zero for the unit polynomial one. The [two-block estimates (1), (3), (4)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give the last inequality in (3), monicity and unit ends of $G$, and

~~~math
             X>0,\quad D\ln(1/t)\ll X,\quad E_G(n)\le X+o(X).         \tag{4}
~~~

For the coefficient one here, the projected cube modulo the remaining relations has log volume at least minus a constant times the minimizing codimension by the [central body bound in the proof of (16)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#doubling-the-width). That codimension is $O(X/\ln(1/t))$. Thus (4) of that proof gives $`S\ge(n-D)H+E_G(n-D)-o(X)`$. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $`E_G(n)-E_G(n-D)=o(X)`$ and, throughout the prime range,

~~~math
       E_G(4q^2 n)\ll X,\qquad
       E_G(4q^2 n)\le X+o(X)\quad\text{for bounded }q.
~~~

Here $\ln(n/D)\ge\ln(1/t)-O(1)$, so the logarithmic width ratio in that comparison is bounded.

For a monic integral polynomial $R$ with unit ends, degree $`d_R\le D`$, $`H_R=O(1)`$ and a nontorsion root, minimality tested at this root and the [recurrence estimate (8)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) give

~~~math
     S\le nH_R+2E_R(n)
        +O\left(d_R(1+\ln(1+E_R(n)/d_R))\right).                    \tag{5}
~~~

In particular the error is uniformly $o(X)$ if $`E_R(n)=O(X)`$ since $D=o(X)$.

## Excluding a full fiber

Let $`G_i`$ place at each $y\ne0$ the $i$-th largest multiplicity in $G$ among all $q$ preimages under powering by $q$, zeros included. The $`G_i`$ are monic integral with unit ends by Galois invariance. Write $`d_i=\deg G_i`$ and $`H_i=H_{G_i}`$. The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives

~~~math
 \begin{aligned}
  \sum_i d_i&=D,\quad \sum_i H_i=qH,
  \\ \sum_i E_{G_i}(2qn)&\le E_G(4q^2n)+DqH\ll X .
 \end{aligned}                                                         \tag{6}
~~~

Indeed $DqH\le cD=o(X)$. Let $r$ be the largest number of distinct nontorsion roots of $G$ in one fiber. If $r=q$, every layer has a nontorsion root. Sum (5) over **all** layers and use monotonicity of excess. The linear terms sum to $nqH$ exactly. Therefore

~~~math
                qX\le 2E_G(4q^2 n)+o(qX).
~~~

First $q$ is bounded. Now (4) and the bounded-stride width comparison give $q\le2+o(1)$, impossible. This is the reason for the odd prime restriction.

## A partial fiber gives a smaller competitor

Suppose $`2\le r<q`$. We claim that there is a monic integral $R$ with unit ends, a nontorsion root, and

~~~math
                 d_R\le D/r,\quad H_R\le H/r,\quad E_R(n)\ll X.      \tag{7}
~~~

Then (5) gives $S\le nH/2+O(X)$, so $S\ll X$, more than needed for (3).

We detail the uniformity of (7). Use the [centering construction and density splitting (8)–(10)](../2026-12-21/the-global-minimum-and-collisions-at-small-primes.md#centering-one-multiplicity-level), whose algebraic and quadratic comparisons precede the estimates using a degree hypothesis. There are two points to check here. We need only $O(X)$ on the last term in (7), and $q$ can be as large as $c/t$.

In each fiber label the preimages by positions in $\mathbb Z/q$ using a primitive $q$-th root of unity. Write $f$ for the vector of multiplicities in $G$, $`s_i(f)`$ for the sorted entries and $`\delta_f=s_r(f)-s_{r+1}(f)`$. If positive, put multiplicity $`\delta_f`$ at the mean position of the top $r$ entries and zero elsewhere, calling this vector $`c_f`$. Use zero throughout otherwise. These are the multiplicities of $R$. The mean exists since $r$ is invertible, and the rule commutes with the affine permutations arising from choice of origin and Galois action. The fiber attaining $r$ supplies a nontorsion root. Counting the top $r$ positions gives the degree and measure bounds in (7).

Put $`U_i=G_i(T^q)`$, $b=q^2 n+D$ and split the density of $`U_1`$ at cap $b$ over the labels as in that calculation. The distinct-root factor with label $f$ is $`V_f`$, of multiplicity $`m_f=s_1(f)`$ in $`U_1`$. Write $`\nu_f`$ and $`\bar h_f`$ for the split density and mean potential error divided by $`m_f`$. Thus

~~~math
     \omega_i=\sum_f s_i(f)\nu_f,\qquad
     \bar h=\sum_f m_f\bar h_f .
~~~

The labels use each root in turn as origin. All statements about the split densities are in the limit of removing the common smoothing at fixed input, as there. Since $qD=o(n)$, $`b-\deg U_1\asymp q^2 n`$. Splitting shifts by residues gives $`E_{U_i}(b-\deg U_i)\le q E_{G_i}(2qn)`$. Equations (9)–(10) of that calculation and (6) here therefore give, for the circle energy norm there,

~~~math
           \bar h\ll X/(qn),\qquad
           \|\omega_i\|_V^2\ll qX
                    \quad(i=r,r+1).
~~~

Indeed the degree terms are at most $qD$ and the mean terms at most $qD\bar h$. There is no need for an improved bound on the next layer.

For completeness, in the [comparison of quadratic forms](../2026-12-21/the-global-minimum-and-collisions-at-small-primes.md#comparing-the-two-quadratic-forms), the coefficient subtracted after averaging the rotations is

~~~math
      e_{fg}=\sum_i s_i(f)s_i(g)-\delta_f\delta_g
                       -f\cdot g+c_f\cdot c_g.
~~~

By the top-set inequality (8) there, $`e_{fg}\ge0`$ and $`e_{ff}=0`$. **Keep the sorted multiplicities** in the upper bound

~~~math
            e_{fg}\le\sum_i s_i(f)s_i(g)
~~~

which follows from $`c_f\cdot c_g\le\delta_f\delta_g`$. For distinct labels the folded resultant bound gives an upper bound for $`\langle\nu_f,\nu_g\rangle_V`$ of

~~~math
   d_{V_f}(H_{V_g}+\bar h_g)+d_{V_g}(H_{V_f}+\bar h_f)
                   -\ln|\mathop{\mathrm{Res}}(V_f,V_g)|.
~~~

The last term is nonpositive after averaging embeddings because the resultant is a nonzero algebraic integer. This averaging keeps the coefficients on their labeled factors, permuting rotations, and all $`U_i`$ are rational. Thus after dividing by $2q$, the subtracted contribution is at most

~~~math
  \frac1q\sum_i d_{U_i}(H_{U_i}+\bar h)
       \le D(qt+\bar h)=o(X).
~~~

Here $`H_{U_i}=H_i\le qH`$ and $`\sum_i d_{U_i}=qD`$. Replacing the coefficients by $`q m_fm_g`$ instead would lose an unnecessary factor $q$.

Consequently the lower bound on $`E_G(q^2 n)-E_R(n)`$ is

~~~math
    \frac1{2q}\left(\sum_i\|\omega_i\|_V^2
                  -\|\omega_r-\omega_{r+1}\|_V^2\right)
                -O((n+D)\bar h+D)-o(X)\ \ge -O(X).
~~~

This proves (7) since $`E_G(q^2 n)\ll X`$.

## The remaining fiber and the dyadic sum

Suppose $r=1$. Then all nontorsion multiplicities are retained in $`G_1`$ and $`H_1=qH`$. Write $m=\lceil n/q\rceil$. The stride rate is at most $qt\le c$, so we may use the [full gcd lower bound on support](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) there. The greatest-rank minimizing lattice at $u$ on the stride embeds in the original one by zero padding at the other positions, by [variational inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Each row $A$ therefore satisfies $G(T)\mid A(T^q)$, which forces $`G_1\mid A`$ including multiplicities. The stride gcd has log measure at least $qH$. The log count is at least $mqH\ge nH$, giving (3).

Under failure use the [original bit length theorem (1)–(2)](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments). Outside $\mathcal E$ of finite reciprocal sum, every minimizing labeled partition is a native minimizing partition and $`s_j=t_j\to0`$. Restriction by fixing omitted bits to zero preserves this equality. By (3), testing the doubled word at the same unit gives

~~~math
       B_j\ll \frac{t_j-t_{j+1}}{t_j}
                        \le\ln(t_j/t_{j+1}).
~~~

Summing proves (2). By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) and $`t_j\ge h_{2^j}`$ eventually, this is $O(\ln(2+T))$ in total. On the remaining indices the cap contributes at most $`\ln T\sum_{j\in\mathcal E}1/j`$, in fact $o(\ln T)$ by first removing any fixed initial segment. This proves the first bound in (1). For the second, multiply the partial sums by $(1-z)z^m$ and sum over $m\ge0$. Concavity of the logarithm at the mean index of the geometric distribution $z/(1-z)$ gives the stated upper bound.

The missing inequality is a lower bound on the losses. Neither the comparison with the next width nor the cap proves that $`jB_j`$ grows on a set of positive upper logarithmic density.

## Including two, fixed composite strides and order indices

There is a second proof of the capped estimate that includes stride two. It gives up the single-width statement (3) and enlarges the exceptional set in (2). Allow every integer $2\le k\le K$ and also all strides up to $`(\ln2)/(68s_j)`$ in the [earlier range](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#uniformity-in-the-stride-and-the-width). Thus the latter are two or odd with no two distinct prime factors $l,r$ satisfying $l\mid r-1$. Write $`B'_j`$ for the maximum loss over this list and all ties.

Under failure remove the indices of $\mathcal E$ and those where $`s_j/h_{2^j}>1+j^{-1/2}`$. The additional indices have finite reciprocal sum by the [regular indices estimate](../2026-12-21/the-first-binary-prefix-at-three-halves-of-the-final-rate.md#the-regular-indices), using the log ratio there with threshold $j^{-1/2}/2$ and the negligible additive error. On the remaining indices $`s_j=t_j\sim h_{2^j}`$. For each minimizing pair use its [full-width lift](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) $z$, with parameter $`\lfloor(\ln2)/(2s_j)\rfloor`$. Its minimal polynomial accounts for the entire log measure $H$ of the initial gcd. Write $`X_j=S_j-nH`$. The native minimizing lattice of the lift is identical at $u$ and $`S_n(z)=S_j+o(X_j)`$. The lifted unit need not attain the minimum. The two-block theorem still gives

~~~math
    X_j\ll 2 S_n(z)-S_{2n}(z)
        \le 2n(t_j-t_{j+1})+o(X_j).                                  \tag{8}
~~~

For the earlier range, the proof of [the pointwise estimate](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime) gives $`S_j L_j(k)\le X_j+o(X_j)`$. For all fixed $k\le K$ use the [comparison for several strides](loss-on-iterating-several-strides.md) giving the same upper bound. Hence $`B'_j\ll_K(t_j-t_{j+1})/t_j`$ off this enlarged exceptional set. This proves (1) for $`B'_j`$ in place of $`B_j`$.

One may also use an arithmetic quantity directly. At the indices satisfying [condition (4) of the subgroup estimate](a-lower-bound-from-the-even-position-subgroup.md#at-the-original-minimizing-multipliers), define $`R_j`$ as the maximum over the indicated lifts and the earlier range of

~~~math
   \frac{I_k+d\ln k+\sup_{r_a\ge0}(B_k(r)-n^2\sum_a r_a^2)}{S_j}.
~~~

Here $`I_k`$ is the log index of the order generated by $z^k$ in the one generated by $z$, $d$ is the degree of $z$, and $`B_k(r)`$ counts close rotated pairs with logarithmic weights as defined there. Use zero elsewhere. Equations (5) there and (8) here show $`R_j\ll(t_j-t_{j+1})/t_j`$ off the enlarged exceptional set for late indices. Thus (1) holds with $`R_j`$ in place of $`B_j`$ as well. In particular it would suffice to force $`jR_j\to\infty`$ on a set of positive upper logarithmic density. This lower bound remains open.

## A single fixed stride and the Abel limit

Here is a version with no unspecified cutoff constant. Fix an integer $k\ge2$, choose any minimizing pair at each index, and put

~~~math
        a_j=\min\{L_j(k),(\ln j)/j\},\qquad
        A_k(z)=\sum_{j\ge2}a_j z^j.
~~~

The cap gives a quantitative comparison in both directions, for real $T\ge3$,

~~~math
       \left|A_k(e^{-1/T})-\sum_{2\le j\le T}a_j\right|\ll\ln T .     \tag{9}
~~~

Indeed, at $j\le T$ the total error is bounded by $`T^{-1}\sum_{j\le T}\ln j`$. For $`2^lT<j\le 2^{l+1}T`$ the contribution is $O(e^{-2^l}(\ln T+l+1))$. Summing proves (9) for any sequence between zero and the cap. Nonnegativity alone also gives the Tauberian bound $`\sum_{j\le T}a_j\le e A_k(e^{-1/T})`$.

If uniform growth fails, $`A_k(e^{-1/T})=O_k(\ln T)`$ for **every** fixed $k$. If it holds, then for **every sufficiently large** fixed $k$ we have

~~~math
              A_k(e^{-1/T})=\tfrac12(\ln T)^2+O_k(\ln T).
~~~

For the latter use the site count at this stride and sum the cap by integral comparison. Thus even an unbounded ratio $`A_k(e^{-1/T})/\ln T`$ along a subsequence for one fixed $k$ would suffice. This assertion concerns cumulative growth. It does not presume a monotone sequence of individual losses.
