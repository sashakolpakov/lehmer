# How one signed relation changes the joint collision rate

Write $E_m(x)=-\log\Pr(U(x)=V(x))$ for two independent fair binary words of width $m$. Use $E_m(x,y)$ for the cost of requiring equality at both marks. The two nonzero marks can be in different fields. Suppose a nonzero signed polynomial $R$ on $s$ sites of span $b$ vanishes at $x$ and survives at $y$. Here span is the number of sites from the first occupied site through the last, inclusive. Shifting the first site to zero is harmless for nonzero marks. For every $m\ge b$,
```math
 E_m(x,y)\ \ge\ E_m(x)+c_s E_{m-b+1}(y),\qquad
 c_s=\frac{4^{1-s}}{(2-4^{1-s})(s(s-1)+1)}.                           \tag{1}
```
Thus survival of one ordinary equality at a second mark has a cost measured *relative to the primary collision probability*. No order, degree, or prime-density assumption enters (1). Only the loss of $b-1$ positions at the ends depends on the gaps in the witness. The reverse implication is also finite. A conditional survival probability strictly larger than $\exp[-c_s E_N(y)]$ forces every primary relation on at most $s$ sites of span at most $m-N+1$ to vanish at $y$.

## A comparison for independent blocks

On any finite set of sites, let $X$ and $Y$ be additive readings in discrete abelian groups. Use disjoint blocks of independent input coordinates. On block $i$ take two fresh independent copies of its input. Let $Z_i$ be their signed $Y$ difference if their block $X$ readings agree and zero otherwise. Sample all these $Z_i$ independently. Then
```math
 \Pr(Y(U)=Y(V)\mid X(U)=X(V))\le \Pr\left(\sum_i Z_i=0\right).
 \tag{2}
```
Any unused sites can be omitted on the right. The input law can differ between blocks. The two global words are still independent with the same law.

To prove (2), fix a character $\chi$ of the secondary group. Let $p_i(s,y)$ be the joint block law and set
```math
 \mu_i(s)=\sum_y p_i(s,y),\quad
 f_i(s)=\sum_y p_i(s,y)\chi(y),\quad \nu_i(s)=|f_i(s)|,\quad
 \Delta_i=\|\mu_i\|_2^2-\|\nu_i\|_2^2.
```
Thus $0\le\nu_i\le\mu_i$ pointwise, $0\le\Delta_i\le1$, and the characteristic function of $Z_i$ is $1-\Delta_i$. The conditional characteristic function of the full secondary difference is the squared two-norm of the convolution of the $f_i$, divided by the squared two-norm of the convolution of the $\mu_i$, including any unused coordinates. This follows by grouping the two independent global readings by their common primary sum. In particular it is real and nonnegative. The triangle inequality bounds its numerator by the same expression using $\nu_i$, or by using $\mu_i$ on unused coordinates.

For any nonnegative convolution remainder $h$,
```math
 \|h*\mu_i\|_2^2-\|h*\nu_i\|_2^2\ge \Delta_i\|h\|_2^2,\qquad
 \|h*\nu_i\|_2\le\|\nu_i\|_1\|h\|_2 .
```
For the first inequality expand the squared norms as inner products of translates of $h$. Every off-diagonal difference is nonnegative and the diagonal contributes the right side. Moreover $`\|\nu_i\|_1^2+\Delta_i\le1`$ by expanding the cross terms and using $`\|\mu_i\|_1=1`$. Together these inequalities give $`\|h*\nu_i\|_2^2\le(1-\Delta_i)\|h*\mu_i\|_2^2`$, including $\nu_i=0$. Applying this one block at a time bounds the conditional characteristic function pointwise by $\prod_i(1-\Delta_i)$. Integrate over the compact character group to prove (2). All input supports here are finite, so one may restrict to the finitely generated subgroup of the readings.

## Disjoint translated witnesses

Take a translate of the support of $R$ as a block. Orient its two complementary binary settings so that their difference is $R$. At shift $j$ they agree at the primary mark and have secondary difference $d_j=y^j R(y)$. Their two orders have probability $4^{-s}$ each. All pairs with equal primary reading contribute nonnegatively to $\Delta_i$ in its real expression as an average of $1-\Re\chi(Y(U)-Y(V))$. Thus if $\chi(d_j)=e^{2\pi i z_j}$,
```math
              1-\Delta_i\le 1-\theta\sin^2(\pi z_j),\qquad
              \theta=4^{1-s}.
```
For a set $A$ of disjoint translates, the integral of the product of these upper bounds is the collision probability of the sums of the $d_j$ in two binary words with coordinate correlation $1-\theta$. Indeed independently resample each bit of the first word with probability $\theta$ to obtain the second. The local difference is zero with probability $1-\theta/2$ and either sign with probability $\theta/4$.

For a Boolean fiber of mass $p_z$, the two-function hypercontractive inequality bounds the probability that both correlated words fall in that fiber by $p_z^{2/(2-\theta)}$. Sum over fibers. With $\gamma=\theta/(2-\theta)$, Jensen gives $\sum_z p_z^{1+\gamma}\le(\sum_z p_z^2)^\gamma$. Multiplication by $R(y)\ne0$ preserves equality in the secondary field, so on disjoint translates
```math
  \Pr(Y(U)=Y(V)\mid X(U)=X(V))\le e^{-\gamma E_A(y)} .                 \tag{3}
```
Here $E_A(y)$ is the ordinary independent collision cost using precisely the powers indexed by $A$. [Boolean hypercontractivity and small-set expansion, Chapter 9](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf)

The overlap graph on the $m-b+1$ possible shifts has maximum degree at most $s(s-1)$. Greedy coloring partitions it into at most $s(s-1)+1$ disjoint-translate families. Requiring independent ordinary collisions on *every* color is sufficient for a collision on their union. Hence the sum of the color costs is at least $E_{m-b+1}(y)$. Use (3) on a color of at least average cost. This proves (1). More generally the actual chromatic number can replace the displayed color count.

## Counting all distinguishing relations on the same sites

Fix a nonempty set $I$ of sites with minimum zero and span $b\le m$. Write $N=m-b+1$. Color its $N$ translates with $k$ colors so that translates of each color are disjoint. One may always take $k\le\min(b,|I|(|I|-1)+1)$. Let $X$ be one primary mark or a tuple of nonzero primary marks, and let $y$ be a nonzero secondary mark in a field. For two independent fair settings on $I$ put

```math
 D_I=\Pr(\text{the readings agree at }X\text{ and disagree at }y).
```

This probability counts all the relevant pairs with their actual multiplicities, allowing their secondary differences to have different values. It gives

```math
 E_m(X,y)-E_m(X)\ \ge\ \tanh(D_I/k)\,E_N(y)
                  \ \ge\ \frac{D_I}{k+D_I}\,E_N(y).                    \tag{6}
```

For a nonzero secondary difference $d$, write $w_d$ for the joint probability of that difference and a primary match on $I$. Thus $\sum_d w_d=D_I$. Write $u_j(d)=(1-\Re\chi(dy^j))/2$ for a secondary character $\chi$. Translating the settings on $I$ by $j$ preserves their primary equality and multiplies their secondary difference by $y^j$. The exact Fourier loss on that block is therefore $\Delta_j=2\sum_d w_du_j(d)$. Apply (2) pointwise on each color, then take the geometric mean of the resulting upper bounds and use $1-v\le e^{-v}$. The conditional characteristic function is at most

```math
           \prod_{d}\exp\left[-(2/k)w_d\sum_{j\lt N}u_j(d)\right].
```

When $D_I>0$, integrate by Hölder with weights $w_d/D_I$. For each fixed $d$, the $N$ character readings on $dy^j$ have the same Haar law as those on $y^j$, since multiplication by $d$ identifies the two additive subgroups generated by the lists. One can take characters on the finitely generated group containing all lists and restrict Haar measure to each subgroup's dual. Hence the conditional match probability is at most the integral of $\prod_{j<N}\exp[-(2D_I/k)u_j(1)]$. By convexity on $[0,1]$ each factor is at most $1-\theta u_j(1)$ for $\theta=1-\exp(-2D_I/k)$. These are the Fourier factors for resampling bits independently. The Boolean estimate from (3) gives an entropy multiplier $\theta/(2-\theta)=\tanh(D_I/k)$. The case $D_I=0$ is immediate. The rational bound follows from $e^{2v}\ge1+2v$ for $v\ge0$.

## The secondary residue distribution after a primary collision

The characteristic-function estimate also gives a local limit at growing secondary primes. Fix a prime $q$ and $r$ distinct secondary marks $y_i$ in its multiplicative group. For each $i$ suppose there is a signed primary return $R_i$ on at most $s$ sites of span at most $b$ with $R_i(y_i)\ne0$. A common witness for the different indices is unnecessary. Write $N=m-b+1$ and let $D$ be the vector of the $r$ secondary differences conditional on the primary collision. Fix $\epsilon>0$ and $r$. If $N>q^\epsilon$ and all $y_i$ and all $y_i/y_j$ for $i\ne j$ have order greater than $q^\epsilon$, then for all sufficiently large $q$,
```math
 \max_{v\in\mathbb F_q^r}|q^r\Pr(D=v)-1|
   \le(q^r-1)\exp\left[-\frac{4^{1-s}N}{4(s(s-1)+1)}\right].          \tag{4}
```
In particular the conditional law approaches uniform with exponentially small relative error for fixed $s,r$, even if the primary equality is exponentially rare.

For a nonzero frequency vector $h$ choose $i$ with $h_i\ne0$ and use $R_i$. Apply the pointwise version of (2) on each color of translated supports and take the geometric mean of its upper bounds. Writing $u_j=\sum_l h_l R_i(y_l)y_l^j$, the conditional Fourier coefficient is nonnegative and at most
```math
 \exp\left[-\frac{4^{1-s}}{s(s-1)+1}
                     \sum_{j=0}^{N-1}\sin^2(\pi u_j/q)\right].
```
The nonzero coefficients in $u_j$ include the $`i`$th. Bourgain's incomplete exponential-sum estimate gives $|\sum_{j<N}e^{2\pi i u_j/q}|\le N/2$ for sufficiently large $q$ under the stated orders and length. The sine-square sum is therefore at least $N/4$. Fourier inversion proves (4). This use of the incomplete-sum estimate requires a fixed power of the secondary prime as window length. The logarithmic-width primary prime may be much larger. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

## Adding information from successive prime reductions

Suppose each ordinary word is read first at a mark $z$ and also at marks $y_i$ in prime fields of orders $q_i$. Assume every width-$`m`$ equality at $z$ holds at every $y_i$. This applies, for instance, to reductions of a common algebraic integer $z$. Let $S_m(z)$ be the set of values at $z$. Start with a trivial primary reading. For step $i$ choose a signed polynomial $R_i$ vanishing at all the earlier marks and nonzero at $y_i$. Write $s_i$ for its number of sites, $b_i\le m$ for its span, and $N_i=m-b_i+1$. Define the following number directly in the $`i`$th cyclic group:

```math
 L_i=\min_{a\in\mathbb F_{q_i}^\times}
          \sum_{j=0}^{N_i-1}\sin^2(\pi a y_i^j/q_i),\qquad
 A_i=\frac{4^{1-s_i} L_i}{s_i(s_i-1)+1}.
```

Residue representatives do not affect the squared sines. At each step the primary reading can be the entire preceding tuple because (2) is valid in any discrete abelian group. Multiplying a nonzero frequency by $R_i(y_i)$ permutes the nonzero frequencies. The color estimate above and Fourier inversion at zero bound the next conditional collision probability by $(1+(q_i-1)e^{-A_i})/q_i$. Multiplying those conditional probabilities, then applying Cauchy–Schwarz to the native word law, gives the finite inequality

```math
 \log|S_m(z)|\ \ge\ E_m(z)\ \ge\ \sum_i
       \log\frac{q_i}{1+(q_i-1)e^{-A_i}}.                              \tag{5}
```

One can use the full measured probability $D_{I_i}$ of agreeing at all earlier marks and disagreeing at $y_i$ on a chosen shape $I_i$, in place of specifying a single witness $R_i$. With a coloring by $k_i$ colors, the Fourier proof of (6) gives $A_i=2 D_{I_i} L_i/k_i$ directly: for each $d\ne0$ and each nonzero frequency, the sum of the $u_j(d)$ is at least $L_i$. This version of (5) includes contributions from distinguishing pairs having different displacements. It only needs the frequencies of the next cyclic group.

For example, if $A_i\ge2\log q_i$ for every step, the loss from $\sum_i\log q_i$ is at most $\sum_i 1/q_i$. No independence between reductions is assumed. Inequality (5) specifies a possible way to prove exponential support by adding conditional information. Constructing a list that gives a linear lower bound for every candidate slow source remains open. A witness vanishing at its own mark and surviving at the others has the reverse incidence pattern from the one used here.

## What equality of the limiting rates determines

For a fixed native mark $z$ write $h_2(z)=\lim_m E_m(z)/m$. The limit exists since matching on two successive blocks gives subadditivity of $E_m$. The same argument works for polynomial remainder readings and tuples. At a nontorsion algebraic unit $y$, $h_2(y)>0$. For instance choose an expanding conjugate and a stride $g$ making its modulus to power $g$ at least two. Binary sums on those stride positions are distinct by leading-term dominance. Condition on the other positions to get $h_2(y)\ge(\log2)/g$.

In fact for any two nonzero marks in fields, their joint rate equals the primary rate **if and only if at least one of the following holds**:

- The secondary mark $y$ has finite multiplicative order.
- Every finite signed return at $x$ is also a return at $y$.

To see the first case, if $y$ has order $r$, a word has at most $(m+1)^r$ possible secondary values by counting its selected positions in each congruence class modulo $r$. Within each primary fiber, Cauchy–Schwarz gives $E_m(x,y)\le E_m(x)+\log|S_m(y)|$. The rate increment is therefore zero. In the second case the joint and primary partitions agree at each width. Conversely, an infinite-order mark in positive characteristic is transcendental over its prime field, so binary words at that mark have distinct values. The same conclusion holds for a transcendental mark in characteristic zero, or an algebraic mark in characteristic zero that is not an algebraic unit. Indeed a nonzero difference of distinct binary words, after removing its power of $T$, has leading and constant coefficients $\pm1$. This leaves only the infinite-order algebraic units in characteristic zero, handled above. Thus every infinite-order $y$ has $h_2(y)>0$, and (1) gives $h_2(x,y)-h_2(x)\ge c_s h_2(y)$ for every separating witness with $s$ sites. These conclusions also hold for a primary tuple. At a fixed prime all marks have finite order, so the finite-width bounds are essential when the prime varies.

There is a multiplicity version. Let $F$ be a monic integer polynomial of unit constant term and $P$ the minimal polynomial of a nontorsion unit $\beta$. Pass from remainder modulo $F$ to remainder modulo $FP$. If a signed return $R=FQ$ satisfies $P\nmid Q$, its translated displacements in the second reading lie in the subgroup $(F)/(FP)$. Multiplication by $F$ identifies this subgroup with $\mathbb Z[T]/(P)$, including when $P\mid F$. There the displacements are the powers of $\beta$ times the nonzero $Q(\beta)$. Consequently
```math
                       h_2(FP)\ge h_2(F)+c_s h_2(\beta).
```
If every signed multiple of $F$ is already divisible by $FP$, both finite readings have exactly the same binary partition at all widths and equality holds. Thus adding one copy of a nontorsion factor leaves the collision entropy rate unchanged precisely when it already divides every signed cofactor. Iterating along a chain bounds the sum of the measured increments by the fair-bit budget $\log2$.

## Screening secondary marks with one sampled primary collision

At an odd prime let $m=\lfloor\log_2p\rfloor$, let $x$ be any primary mark, and fix a nonzero signed primary return of width at most $m$ in advance. The possible secondary marks passing this first test are its at most $m-1$ roots. Fix $0<\delta<1$ and use only secondary marks of order at least $m^{4/3}$. Uniformly there, with $N=\lfloor\delta m\rfloor$, the every-prime power-list estimate and Dobrowolski's bound give
```math
                      E_N(y)\gg_\delta m(\log\log m/\log m)^3 .
```
Indeed collision entropy dominates the negative log of the largest atom. If the atom cost per site is small, the lift has degree $O_\delta(m)$ and logarithmic measure at most a constant times that cost per site. Its degree and the order hypothesis exclude cyclotomic roots at sufficiently large $m$. Dobrowolski then gives the asserted lower bound, with bounded degrees absorbed into the constant. One may use a fixed smaller ceiling-logarithmic width below $N$ since adding independent sites cannot increase the peak. [Every-prime observed-atom lift](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

Now draw a fresh ordinary pair conditional only on collision at $x$. By (1) and the union bound, with failure probability at most
```math
                m\exp[-c_s E_*],\qquad E_*=\min_y E_N(y),
```
where the minimum is over the eligible roots (the claim is vacuous for an empty list), **every secondary mark surviving the sampled pair respects all primary returns on at most $s$ sites of span at most $m-N+1$**. In particular take $s=\lfloor\log_4 m-6\log_4\log m\rfloor$ at large $m$. Then $`c_sE_*\gg_\delta (\log m)(\log\log m)^3`$, so the exceptional probability is smaller than every fixed inverse power of $m$. This is a one-way guarantee on the surviving list. The extension to an absolute positive lower bound on $E_m(x)/m$ for the high-order primary marks required for Lehmer's conjecture remains open.

[Exact finite checks of the block comparison and translated-witness inequality](verify_signed_relation_collision_comparison.py)
