# A bounded number of nontorsion factors at one short prefix

## The criterion

Let $`n=\lceil\log_2 p\rceil`$ and take $x$ of order at least $n$ modulo the prime $p$. Write $S$ for the natural log of the number of distinct subset sums on the first $n$ powers starting at one, and $R$ for the largest number of positions with all subset sums distinct. Put $v=\ln\sqrt2$. At width $w$ minimize

~~~math
       (w-\mathop{\mathrm{rank}} A)v+\ln\det A
~~~

over sublattices of the integer relations on these powers through exponent $w-1$. Use covolume in the span and $\det 0=1$. Denote the minimum by $B(w)$, the greatest-rank minimizer by $M(w)$ and its codimension by $k(w)$. Call $`w<n`$ regular if $M(w)\ne0$ and $k(w)=k(w+1)$. At the widths used below the minimizing lattice at a regular width consists of the fitting shifts of one monic integral polynomial $`G_w`$ and their integer combinations.

**Theorem.** There are absolute constants $`C_0,C>0`$ with the following property. If $`n\ge 2C_0R`$, there is a regular width in $`[C_0R,2C_0R)`$. Choose **any** regular width in this interval. Let $h$ be the number of distinct irreducible factors of its $`G_w`$ over $\mathbb Q$ that are noncyclotomic. Then $h\ge1$ and

~~~math
                \boxed{\displaystyle S\le \exp(C h^2) R .}             \tag{1}
~~~

There is no bound assumed on multiplicities or on the number of cyclotomic factors. The case $`n<2C_0R`$ already gives $`S\le2C_0R\ln2`$. Thus if $R=o(S)$ the number of distinct nontorsion factors must tend to infinity at **every** such choice of a short prefix. A bound on this number would remove the logarithmic loss in the [unconditional comparison](a-triple-logarithm-in-the-number-of-independent-positions.md). The argument does not prove such a bound.

The proof first gets rid of the cyclotomic roots while keeping a prescribed nontorsion root. The replacement polynomial can have new nontorsion roots. We control its degree by the total nontorsion degree before replacement. The second step compares two different widths as long as the same distinct nontorsion factors survive.

## Detecting the marked root after a power of three

For any monic integer polynomial $G$ with unit constant term write $D=\deg G$, $`D_*`$ for the degree of its noncyclotomic part including multiplicities, and $`H_G=\ln M(G)`$ for its log Mahler measure. Write $`E_G(a)`$ for the log covolume of its first $a$ coefficient shifts minus $`aH_G`$. This excess is nonnegative, nondecreasing and subadditive. Indeed the successive orthogonal lengths are nonincreasing by translation, and each is at least $`e^{H_G}`$ by Jensen and Parseval since orthogonalization multiplies $G$ by a monic polynomial.

Suppose $G$ has at most $h$ distinct noncyclotomic factors and vanishes at a nontorsion unit $\gamma$ whose minimal polynomial has exponent gcd one. For an integer $a$ sufficiently large compared with $D$, we construct a monic integral polynomial $F$ with unit constant term, without cyclotomic factors, such that

~~~math
 \begin{gathered}
    F(\gamma)=0,\qquad \deg F\le \exp(C h)D_*,\qquad
                           H_F\le \exp(C h)H_G,
    \\ E_F(a)\le \exp(C h)\big(E_G(a)+D(1+H_G)\big).
 \end{gathered}                                                       \tag{2}
~~~

Here and below the absolute constant $C$ can increase at successive occurrences. The required lower bound on $a/D$ is absolute and independent of $h$.

For $l\ge0$ let $`z_l=\gamma^{3^l}`$. Count all positive integers $j$ for which $G$ has a root of the form $`\xi z_l`$ with $\xi$ of exact order $3^j$, at any $l$. There are at most $2h$ such integers. First, the absolute logarithmic height of $`\xi z_l`$ equals $3^l$ times the positive height of $\gamma$. Thus $l$ is fixed within any contributing irreducible factor. Second, by the [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment),

~~~math
       [\mathbb Q(z_l):\mathbb Q(z_l^{3^b})]
          \le [\mathbb Q(\gamma):\mathbb Q(\gamma^{3^{l+b}})]\le 2
                               \qquad (b\ge1).
~~~

In a contributing factor fix a twist $`\xi z_l`$ of smallest positive order exponent $j$, and let $b$ be the largest such exponent. Every automorphism sending the chosen twist to another counted twist fixes $`z_l^{3^b}`$. It sends $`z_l`$ either to itself or to a single second possibility $`\eta z_l`$ with $\eta^{3^b}=1$. In the second case the new twist is the product of $\eta$ and a root of order $3^j$. If its order exceeds $3^j$, it must equal the order of $\eta$, by the elementary order rule for roots of prime power order. This gives at most two positive exponents per factor.

Choose $0\le i\le2h$ such that $i+1$ is absent, and put $q=3^i$. Let $Q$ be the first powered layer of $G$ at $q$, using at $y$ the maximum multiplicity of any $`q`$th root of $y$ in $G$. For $q=1$ this is $G$. It is monic integral with unit constant term by Galois invariance. For $`y_l=z_l^q`$ put $`a_l=\mathop{\mathrm{mult}}_{y_l} Q`$. Neither nontrivial cubic rotation of $`y_l`$ is a root of $Q$, since such a preimage in $G$ would be a twist of $`z_l`$ of exact order $3^{i+1}$. We have $`a_0>0`$ and at most $h$ of the $`a_l`$ are positive, again by height. Choose $1\le l\le h$ with $`a_{l-1}>0`$ and $`a_l=0`$.

Let $`Q_1,Q_2,Q_3`$ be the three powered layers of $Q$ at stride three, placing at each $y$ the decreasing rearrangement of the multiplicities in its cubic fiber. Use the [cubic quotient (5)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#three-residue-classes-remove-the-cyclotomic-contribution), in lowest terms,

~~~math
         \frac{V(X)}{U(X)}
              =\frac{Q_1(X) Q_3(X) Q_2(X^3)}{Q(X)Q_2(X)^2}.            \tag{3}
~~~

Every cyclotomic factor cancels. Indeed if $`c_r`$ denotes the multiplicity at primitive roots of order $r$ in $Q$, the preimages have multiplicities $`c_r,c_{3r},c_{3r}`$ when $3\nmid r$, and all three have $`c_{3r}`$ otherwise. Thus $`Q_2`$ contributes $`c_{3r}`$ at order $r$, and both sides before cancellation have multiplicity $`c_r+2c_{3r}`$. At $`y_l`$ the cubic fiber has multiplicities $`a_{l-1},0,0`$, and at $`y_l^3`$ it has $`a_l,0,0`$. The valuation of (3) at $`y_l`$ is therefore $`a_{l-1}-a_l>0`$. Put

~~~math
                           F(X)=V(X^{3^{i+l}}).
~~~

It vanishes at $\gamma$ and has no cyclotomic factors.

The degree of $Q$ is at most $D$, its nontorsion degree is at most $`D_*`$ and $`H_Q\le qH_G`$. Before reduction the numerator of (3) has nontorsion degree at most $`5D_*`$ and log measure at most $`15H_Q`$. Substitution multiplies degree by $3^{i+l}$ and preserves log measure. This proves the first line of (2).

For the second line the [interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at block width $2a$ gives

~~~math
           E_Q(a)\le E_G(2qa)+D H_Q\le 2q E_G(a)+qD H_G .
~~~

The same comparison at stride three bounds each $`E_{Q_j}(a)`$ by $`6E_Q(a)+3D H_Q`$. The shifts of $`Q_2(X^3)`$ split into three orthogonal classes, so its excess is at most $`3E_{Q_2}(a)`$. The [coprime quotient estimate (2)–(4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) applied to (3) now gives

~~~math
            E_V(a)\ll E_Q(a)+D(1+H_Q).
~~~

Indeed the log modulus after subtracting log measure is a signed sum of a bounded number of those for the displayed factors, and all degrees through reduction are at most $5D$ with log measures $`O(H_Q)`$. That estimate requires only the coprimality of $U,V$ after reduction. Finally $`E_F(a)\le3^{i+l}E_V(a)`$ by splitting the shifts into orthogonal classes again. This proves (2).

## The minimizing polynomials on the prime word

By [binary comparison and shattering](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound),

~~~math
      S\le 2B(n),\qquad B(w)\le48R(1+\ln(1+w/R)) .
~~~

We can take $`C_0`$ sufficiently large that $B(n)/n$ is small enough for the [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). It gives one nontorsion unit $\alpha$ with the same minimizing lattices at all widths through $n$ and threshold $v$. Increase $`C_0`$ also to meet the absolute lower bound on $n$ since $R\ge1$.

We have $k(w)\ll R$ at every width by the [projection and shattering estimate](a-triple-logarithm-in-the-number-of-independent-positions.md#a-comparison-over-all-widths-with-one-error-budget). For $`w\ge C_0 R`$ the minimizing lattice is nonzero, and $k(w)$ is nonincreasing there by [nesting and consecutive widths](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Thus there are $O(R)$ nonregular widths in $`[C_0R,n)`$ altogether, proving the claimed existence after increasing $`C_0`$. At regular widths the same argument gives a primitive integral $`G_w`$ vanishing at $\alpha$ with nonzero endpoints, of degree $`D_w=k(w)`$, such that the minimizing lattice consists of the integer combinations of its first $`w-D_w`$ shifts. In particular $`G_w(x)=0`$ modulo $p$. We have

~~~math
       B(w)=(w-D_w)H_{G_w}+E_{G_w}(w-D_w)+vD_w .
~~~

Thus $`H_{G_w}<\ln 2`$ for large $`C_0`$, so both endpoint coefficients are units and we normalize $`G_w`$ to be monic. As $`w\ge2D_w`$, subadditivity gives

~~~math
              E_{G_w}(w)+w H_{G_w}+D_w\ll B(w).                     \tag{4}
~~~

If $`s<t`$ are regular then $`G_t\mid G_s`$ by padding the first shift into the larger minimizing lattice. Each $`G_w`$ has a nontorsion factor because it vanishes at $\alpha$.

### Pure substitutions in the lift

Write the minimal polynomial of $\alpha$ as $P(X^e)$ with $e$ maximal. Then $\gamma=\alpha^e$ has minimal polynomial $P$ of exponent gcd one. For each regular $s$ the [orthogonal splitting by residue class](../2026-12-21/the-lattice-cost-of-ordinary-sums-below-the-square-root-of-the-degree-bound.md#when-the-marked-polynomial-is-a-substitution) shows that every residue component of $`G_s`$ belongs to the minimizing lattice at $s$. Each component has degree at most $`D_s`$ and is divisible by $`G_s`$. Consequently just one is nonzero. The constant coefficient gives

~~~math
                         G_s(X)=G_0(X^e).
~~~

The number of distinct nontorsion factors of $`G_0`$ is at most that of $`G_s`$, since substitution preserves coprimality and nontorsion. Its nontorsion degree is $`D_{s,*}/e`$, where $`D_{s,*}`$ is that of $`G_s`$. At $a=\lceil s/e\rceil$ we have $`e E_{G_0}(a)\le2E_{G_s}(s)`$, since the $s$ shifts split by residues into lengths at least $\lfloor s/e\rfloor\ge1$, and the excess is subadditive and nondecreasing.

Apply (2) to $`G_0`$ at $a$ and substitute $X^e$ into the result, calling the polynomial obtained $`F_s`$. This is legitimate since $`a/\deg G_0\ge s/D_s`$ is sufficiently large by choice of $`C_0`$. Splitting shifts again and applying (4) proves, for each regular $s$ at or after the chosen prefix,

~~~math
       F_s(\alpha)=0,\quad \deg F_s\le \exp(Ch)D_{s,*},\qquad
                 E_{F_s}(s)+s H_{F_s}\le \exp(Ch) B(s).                \tag{5}
~~~

In particular $`F_s(x)=0`$ modulo $p$ by reduction of the lift. No equality of the minimizing lattices at a higher threshold is required.

## A range of widths with the same distinct factors

Take regular $s\le t$ at or after the chosen prefix for which the sets of distinct nontorsion factors agree. Write them as $`P_1,\ldots,P_b`$ of degrees $`d_i`$, with multiplicities $`m_i`$ in $`G_s`$. We have $b\le h$. The [quadratic estimate for repeated roots (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at total width $`s\ge2D_s`$ gives

~~~math
              \sum_{i=1}^b m_i^2 d_i\ll B(s).
~~~

Indeed the estimate charges the sum of squared multiplicities of all complex roots times $`\ln(s/D_s)`$ to the log volume of the $`s-D_s`$ fitting shifts. Each $`P_i`$ has $`d_i`$ simple roots before taking its power.

For each $i$ choose any complex root $\beta$ of $`P_i`$. It is an algebraic unit because $`G_t`$ is monic integral with unit constant term, and nontorsion by the choice of factors. Every row of $M(t)$ vanishes at $\beta$ since $`P_i\mid G_t`$. Thus the lattice cost at $\beta$ at threshold $v$ is at most $B(t)$, so the negative log largest atom of the binary reading at $\beta$ is at most $2B(t)$ by [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Only this inequality is used, with no requirement that $\beta$ reduce to $x$. Also $`t/d_i\ge t/D_t`$ is sufficiently large for the [degree-uniform estimate (8)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#consequences-for-ordinary-powers), by $`D_t\ll R`$ and choice of $`C_0`$. It gives

~~~math
           d_i (t/d_i)^{1/5}\ll B(t),\qquad
                \sum_i d_i\ll h\, B(t)^{5/4}t^{-1/4}.
~~~

Consequently, writing $z=t/R$ and using shattering at both widths,

~~~math
    D_{s,*}=\sum_i m_i d_i
       \ll \sqrt{h B(s)}\, B(t)^{5/8}t^{-1/8}
       \ll \sqrt h\, R(1+\ln z)^{9/8}z^{-1/8}.                       \tag{6}
~~~

Now use the [dual sampling comparison (8)](../2026-12-19/a-linear-error-on-the-initial-block-by-dual-sampling.md#comparing-every-longer-initial-block) at terminal width $t$ and prefix $s$, with parameter $s/t$. The largest dissociated size through $t$ is at most $R$, so $s\ge8192R$ suffices. With $`v_*=v+\tfrac12\ln(t/s)`$ we obtain

~~~math
          B(t)\le B_{v_*}(s)+O(R)
            \le E_{F_s}(s)+s H_{F_s}+v_*\deg F_s+O(R).
~~~

Use the fitting shifts of $`F_s`$ as a trial in the modular kernel if $`\deg F_s<s`$. Otherwise the zero lattice already costs at most $`v_*\deg F_s`$. By (6) and (5), the degree term is $O(\exp(Ch)R)$ since $(1+\ln z)^{17/8}z^{-1/8}$ is bounded for $z\ge1$. This proves

~~~math
                 B(t)+R\le \exp(Ch)\big(B(s)+R\big).                   \tag{7}
~~~

List the regular widths from the chosen one up to $n-1$, grouping consecutive entries with the same set of distinct nontorsion factors. By divisibility there are at most $h$ groups, as each strict change loses at least one factor and the last set is nonempty. Use (7) between the first and last widths of each group. There are $O(R)$ nonregular widths and the cost increases by at most $v$ per step by padding. Thus each gap between groups and the final gap up to $n$ costs $O(R)$, absorbable into the factor $\exp(Ch)$ in (7). The initial cost is $O(R)$ since the initial width is at most $`2C_0R`$. Iterating proves (1).

## The contribution of all nontorsion factors to the rank sum

Write $`w_0`$ for the chosen regular width. There is a sharper estimate on the part of the [sum over widths (5)](a-triple-logarithm-in-the-number-of-independent-positions.md#a-comparison-over-all-widths-with-one-error-budget) coming from nontorsion roots,

~~~math
          \boxed{\displaystyle
             \sum_{\substack{w_0\le w\lt n\\w\text{ regular}}}
                         \frac{D_{w,*}}w \ll R\ln(2+h).}              \tag{8}
~~~

List the distinct nontorsion factors of $`G_{w_0}`$ with degrees $`d_i`$ and multiplicities $`m_i`$. For each $i$ let $`t_i`$ be the last regular width at which this factor is present. The same degree argument as before (6), now at its individual width, gives with $`z_i=t_i/R`$

~~~math
         d_i\ll R(1+\ln z_i)^{5/4} z_i^{-1/4}
                       \ll R z_i^{-1/8}.
~~~

Choose an absolute $K$ so $`\sum_i d_i\le KR`$ and $`\ln z_i\le8\ln(KR/d_i)`$. By divisibility each multiplicity is at most its initial value. The left side of (8) is therefore at most

~~~math
  C\sum_i m_i d_i(1+\ln(KR/d_i))
   \le C\left(\sum_i m_i^2 d_i\right)^{1/2}
        \left(\sum_i d_i(1+\ln(KR/d_i))^2\right)^{1/2}.
~~~

The first squared sum is $O(R)$ by the quadratic estimate at $`w_0`$. For the second, the function $x(1+\ln(1/x))^2$ is concave on $(0,1]$ and extends by zero at zero. Apply Jensen at $`x_i=d_i/(KR)`$, using $`\sum_i x_i\le1`$. With $`y=\sum_i x_i`$, the resulting upper bound is $`KR\,y(1+\ln(h/y))^2\ll R\ln^2(2+h)`$. This proves (8).

In particular, if $`G_{w_0}`$ has no cyclotomic factors then $S\ll R\ln(2+h)$. Indeed every later regular width has $`k(w)=D_{w,*}`$, and the nonregular widths contribute $O(R)$ since there are $O(R)$ of them and $k(w)\le w$. More generally if $R=o(S)$ and $\ln(2+h)=o(S/R)$, the cyclotomic degrees must account for a fraction tending to one of the rank sum from $`w_0`$ on. That sum is at least a constant times $S$ by the same comparison, since $`B(w_0)=O(R)`$, $`k(w_0)=O(R)`$ and $`\ln(w_0/(8192R))=O(1)`$.
