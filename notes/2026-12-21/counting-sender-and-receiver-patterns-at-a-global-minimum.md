# Counting sender and receiver patterns at a global minimum

## Recording every alternative at a sender

Use the [global first-slope minimum](the-global-minimum-and-collisions-at-small-primes.md#a-bound-at-the-minimizing-width) over nontorsion algebraic units in width $n$. At any attaining unit take the greatest-rank minimizing lattice and its polynomial gcd $G$. As the minimum $t$ tends to zero put

~~~math
   D=\deg G,\quad h=\ln M(G),\quad Y=n(t-h),\quad L=\ln(1/t).
~~~

Take a list of $m$ distinct primes $q_i\in[Q,2Q)$ with $Q\to\infty$ and $2Q\le t^{-1/8}$. Write $Z$ for the distinct nontorsion roots of $G$. Consider the following sets of indices at nonzero complex numbers which are not roots of unity.

~~~math
 \begin{aligned}
 R(y)&=\{i:y=z^{q_i}\text{ for some }z\in Z\},
 \\ R^-(y)&=\{i:y^{q_i}\in Z\},
 \\ P(x)&=\{(i,j):x^{q_i}=z^{q_j}\text{ for some }z\in Z\}.
 \end{aligned}
~~~

At $x\in Z$, $P(x)$ records the whole list of receiver sets $R(x^{q_i})$, including which sets are singletons. It is the sender pattern. Repeating these definitions at level $k\ge1$ means using only roots of multiplicity at least $k$ in $G$.

**Theorem.** Over all such arguments and all levels together, the numbers of different nonempty patterns satisfy

~~~math
 \boxed{\displaystyle
      \#\{R\}\ll mQ,\qquad \#\{R^-\}\ll mQ,\qquad \#\{P\}\ll m^2Q.}   \tag{1}
~~~

The implied constants are absolute. A pattern seen only once counts. These bounds do not require a degree estimate for the least positive log measure. The proof also bounds the number of different joint patterns of the three kinds by $O(m^2Q)$.

For example, in a model with coordinate translations, take $S$ to be the negatives of the nonnegative integer $m$-tuples of sum $m^2$. At each output $y$ of a move $x\mapsto x+e_i$ from $S$, the possible indices form either the full set or a singleton. But at $x=-a$, precisely the indices $i$ with $a_i>0$ give full sets when $m\ge2$. There are $2^m-1$ sender patterns. Thus a copy of this model with the indicated incidence at all its senders is excluded by (1) for $m\asymp Q/\ln Q$. No identification of arbitrary algebraic roots with integer vectors is required for the theorem.

## An inequality for all the level sets at once

For monic integer $F$ with unit constant term use $d_F=\deg F$, $H_F=\ln M(F)$ and $E_F(w)$ for the log volume of the first $w$ shifts minus $wH_F$. Use zero at $F=1$. Take any list $F_1,\ldots,F_b$ of these polynomials with

~~~math
       D_0=\sum_i d_{F_i}=o(n),\qquad H_0=\sum_i H_{F_i}.
~~~

For every nonempty $`A\subseteq\{1,\ldots,b\}`$ let $C_A$ have at $z$ the multiplicity

~~~math
       \#\{k\ge1:\{i:\mathop{\mathrm{mult}}_{F_i}(z)\ge k\}=A\}.
~~~

These are monic integer polynomials with unit constant term by Galois invariance. If $`U=\mathop{\mathrm{lcm}}_i F_i`$ then $\prod_A C_A=U$. At $W=4bn$ put

~~~math
         Z_0=\sum_i E_{F_i}(2W)+D_0(1+H_0).
~~~

We claim

~~~math
                   \boxed{\displaystyle \sum_A E_{C_A}(n)\ll Z_0.}    \tag{2}
~~~

In particular, applying the global minimum to one nontorsion root of each $C_A$ containing such a root gives

~~~math
        nt\,\#\{A:C_A\text{ has a nontorsion root}\}
                        \ll Z_0+nH_0 .                                \tag{3}
~~~

Indeed $nt\le nH_{C_A}+2E_{C_A}(n)$ by the fitting shifts at that root, since $d_{C_A}\le n/2$, and $\sum_A H_{C_A}=H_U\le H_0$.

### Comparing every multiplicity gap

For a root $z$ of $U$ let $`f=(\mathop{\mathrm{mult}}_{F_i}(z))_i`$ be its label. Write $s_i(f)$ for the entries in decreasing order, $s_{b+1}=0$, $m_f=s_1(f)$ and $\delta_i(f)=s_i(f)-s_{i+1}(f)$. Put $`c_A(f)=\mathop{\mathrm{mult}}_{C_A}(z)`$. For each $i$ there is at most one nonzero $c_A$ with $|A|=i$. It equals $\delta_i(f)$ on the unique top $i$ indices when that gap is positive.

For two labels $f,g$, with $s(f),\delta(f),c(f)$ denoting the respective vectors,

~~~math
 \begin{aligned}
 e_{fg}&=s(f)\cdot s(g)-\delta(f)\cdot\delta(g)
                      - f\cdot g+c(f)\cdot c(g),
       \\ 0&\le e_{fg}\le s(f)\cdot s(g),\qquad e_{ff}=0 .
 \end{aligned} \tag{4}
~~~

Indeed expand $f$ as the weighted sum of indicators of its top $i$ positions with weights $\delta_i(f)$, breaking ties arbitrarily, and likewise for $g$. Bounding all intersection sizes by the smaller size gives $s(f)\cdot s(g)$. At every common size where the two chosen sets differ, the upper bound can be reduced by one before weighting. These savings together are at least $\delta(f)\cdot\delta(g)-c(f)\cdot c(g)\ge0$. This is the [one-gap comparison (8)](the-global-minimum-and-collisions-at-small-primes.md#centering-one-multiplicity-level) used simultaneously at all sizes.

### Splitting the common density

Sort the $F_i$ by gcd and lcm, writing $J_i$ for the polynomial with label multiplicity $s_i(f)$, so $J_1=U$. By the [sorting inequality (4)](controlling-the-cyclotomic-degree-by-sorted-layers.md#two-operations-on-lists-of-polynomials) at width $2W$,

~~~math
                    \sum_i E_{J_i}(W)\le Z_0 .                       \tag{5}
~~~

Use the [density argument with repetitions (9)–(10)](the-global-minimum-and-collisions-at-small-primes.md#splitting-the-density-with-multiplicities) at cap $W$. Write $`\langle\, ,\,\rangle`$ for the pairing on the circle with kernel $-\ln|2\sin(\pi x)|$ in turns, and $`\|\,\|_V^2`$ for its quadratic form. Let $V_f$ be the monic polynomial on the distinct roots with label $f$. These are pairwise coprime monic integral polynomials, and $U=\prod_f V_f^{m_f}$.

Split the density for $U$ over these factors with multiplicities, then divide each piece by $m_f$. Denote the resulting densities and mean errors by $\nu_f,\bar h_f$. For $B=\prod_f V_f^{a_f}$ with $0\le a_f\le m_f$ use $\nu_B=\sum a_f\nu_f$ and $\bar h_B=\sum a_f\bar h_f\le\bar h_U$. As in the linked argument, use a common contraction in the Poisson measures and an auxiliary positive splitting error which goes to zero first. All the following bounds on the split quantities are understood up to terms tending to zero at each fixed finite input, before taking limits in $n$. The split-density inequalities are

~~~math
 \begin{aligned}
 W\bar h_U&\ll E_U(W)+d_U\ll Z_0,
 \\ \tfrac12\|\nu_B\|_V^2&\le E_B(W-d_B)+d_B\bar h_B+d_B/2,
 \\ E_B(n)&\le\tfrac12\|\nu_B\|_V^2+n\bar h_B .
 \end{aligned}                                                       \tag{6}
~~~

The first line uses $W-d_U\ge W/2$. For $f\ne g$ the [folded resultant bound (6)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#estimates-for-subproducts) gives

~~~math
 \langle\nu_f,\nu_g\rangle\le
       d_{V_f}(H_{V_g}+\bar h_g)+d_{V_g}(H_{V_f}+\bar h_f),
~~~

since the absolute resultant is at least one. Multiplying by $e_{fg}$ and bounding that coefficient on the nonnegative right side by $s(f)\cdot s(g)$ gives

~~~math
 \begin{aligned}
   \sum_{f,g} e_{fg}\langle\nu_f,\nu_g\rangle
        &\le 2\sum_i d_{J_i}(H_{J_i}+\bar h_{J_i})
        \\ &\le 2D_0(H_0+\bar h_U)\ll Z_0 ,
 \end{aligned}                                                       \tag{7}
~~~

because $\sum_i d_{J_i}=D_0$ and $\sum_i H_{J_i}=H_0$.

Put $\omega_i=\nu_{J_i}$ and $\omega_{b+1}=0$. Sum the quadratic identity (4) against $\langle\nu_f,\nu_g\rangle$ and apply (7). Then

~~~math
 \begin{aligned}
  \sum_A \|\nu_{C_A}\|_V^2
      &\le \sum_i\|\nu_{F_i}\|_V^2-\sum_i\|\omega_i\|_V^2
                        +\sum_i\|\omega_i-\omega_{i+1}\|_V^2+O(Z_0)
      \\ &\le \sum_i\|\nu_{F_i}\|_V^2+3\sum_i\|\omega_i\|_V^2+O(Z_0)
       \ll Z_0 .
 \end{aligned}
~~~

The last bound uses (5), (6) and the fact that either list has total degree $D_0$. Finally $\sum_A\bar h_{C_A}=\bar h_U$ because the multiplicities add to $m_f$ at each label. The last line of (6) proves (2) without a factor counting the number of profiles.

## Applying the bound at the original width

For each $i$ let $P_i$ put at $y$ the maximum multiplicity of a preimage in $G$ under $z\mapsto z^{q_i}$. Thus the list of $P_i$ gives the receiver sets, and the list of $G(X^{q_i})$ gives the reverse receiver sets. For sender patterns take the list of all $P_j(X^{q_i})$. At a nonzero $x$, substitution preserves multiplicities, so its level sets give precisely $P(x)$ at the corresponding levels. These statements hold whether or not the powering maps are injective on the roots of $G$.

Take also $G$ itself if membership of $x$ at the tested level is to be recorded. All three lists together with $G$ have $b\le 4m^2$ inputs. For the first list we have $D_0\le mD$ and $H_0\le2mQh$. For the second these bounds are $2mQD$ and $mh$. For the combined list we have $D_0\ll m^2QD=o(n)$ and $H_0\ll m^2Qh$. By $DL\ll Y\le nt$ and $Q\le t^{-1/8}$, the combined correction $D_0H_0\ll Q^6 Dt$ is $o(Y)$.

For all the lists the shift count $2W$ is at most $32m^2 n$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) and the [width estimate (2)](the-global-minimum-and-collisions-at-small-primes.md#what-a-collision-would-cost),

~~~math
            E_{P_i}(2W)\le E_G(4q_i W)+Dq_i h\ll Y .
~~~

Indeed $4q_iW\ll Q^3 n\le8n/t$ eventually. Also $E_G(2W)\ll Y$. On substitution $X\mapsto X^{q_i}$, splitting the shifts into orthogonal classes multiplies either upper bound by at most $2Q$. Thus $Z_0\ll mY$ for the first list, $Z_0\ll mQY$ for the second, and $Z_0\ll m^2 QY$ for the combined list. Applying (3) proves (1) and the joint version.

This counts every incidence pattern, even those of negligible frequency. For the comparison of binary minima, the [common rank argument](the-global-binary-minima-agree-to-first-order.md#a-single-rank-across-the-different-primes) avoids a lower bound for the number of types. It uses a single output unique to each prime and bounds the total cost of the other outputs.
