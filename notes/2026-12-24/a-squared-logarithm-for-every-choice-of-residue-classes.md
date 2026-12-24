# A squared logarithm for every choice of residue classes

## The finite prime statement

Fix $\eta>0$. Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Take

~~~math
                   (\ln n)^{3+\eta}\le Q\le n/2.
~~~

Exclude at most $O(\ln n/\ln Q)$ primes $q\in[Q,2Q]$, depending on $p,x$. For each remaining prime, any $m$ distinct labels modulo $q$, and **every** nonempty set $J$ of sites in $[0,n)$ in these classes,

~~~math
 \boxed{\displaystyle
       \ln\left|\sum_{i\in J}\{0,x^i\}\right|
               \ge c_\eta\,\frac{\ln^2(2m)}{m}\,|J| .}              \tag{1}
~~~

Here $`c_\eta>0`$ and $n$ is sufficiently large in terms of $\eta$. In particular each complete period with $m$ bits contributes at least $`c_\eta\ln^2(2m)`$ to the lower bound for the log count. There is no random choice of classes and no loss of rows. The [general scalar bound (1)](../2026-12-21/a-logarithmic-threshold-for-arbitrary-residue-classes.md#keeping-the-entropy-of-the-whole-word) gives one logarithm. The second logarithm uses the fact that our scalars are powers.

At any minimizing prime and multiplier on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) under failure of uniform growth, write $s$ for the full log count divided by $n$. For **every odd prime** $q$ with $s^{-1-\eta}\le q\le n$, (1) holds even with the left side replaced by the negative log largest probability for independent fair bits. Thus for $m=\lfloor1/s\rfloor$ one gets a factor of order $\ln^2(1/s)$ over the full rate on any such collection of rows. The fraction $m/q$ can tend to zero. This leaves open a uniform positive rate on the original interval.

## Every lattice at a reciprocal unit

Let $\alpha$ be a reciprocal nontorsion algebraic unit, $q\ge2$, $\beta=\alpha^q$, and $b=\ln M(\beta)$. It is enough to assume $b\ge q^\delta$ for fixed $`0<\delta\le1`$. The stride can be composite. In any $m\le q$ classes, for any finite set of integer sites $J$, every positive-rank lattice $L$ of integral relations on the powers $\alpha^i$, $i\in J$, satisfies

~~~math
 \boxed{\displaystyle
      \frac{\ln\det L}{\mathop{\mathrm{rank}} L}
                  \ge c_\delta\frac{\ln^2(2m)}m.}                     \tag{2}
~~~

Here and below $\det L$ is covolume in the real span. Translate the sites to make them nonnegative. We use formal polynomial rows over $\mathbb Q(T)$, one coordinate per label, $T$ denoting a step of $q$ sites. A space $U$ is admissible if all its polynomial rows $f$ satisfy $`\sum_i f_i(\beta)\alpha^i=0`$. Its height $h(U)$ is the circle integral of the log Euclidean norm of the maximal minors scaled to an integral polynomial tuple without common nonunit factor.

Suppose (2) fails at price $u=c\ln^2(2m)/m$ for a sufficiently small $c>0$ depending only on $\delta$. Choose $c$ so $`u<1/16`$ and $`mu<b`$ throughout, possible since $b\ge m^\delta$. Minimize log covolume plus $u$ times codimension among relation lattices on $J$. A nonzero optimizer exists since the proposed lower bound fails and bounded covolumes give finitely many possible integral exterior vectors. The [module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations) gives a nonzero admissible space of height at most $u$ times its dimension. Indeed the shift argument there uses only the bound on quotient covolumes from optimality, at any positive price. The raw maximal minors after integer content removal have log norm integral below $b$, so cannot all vanish at $\beta$. Thus the polynomial module basis used there keeps full rank at $\beta$, giving admissibility of the whole formal span. Removing any common polynomial factor cannot increase height.

Pass to a nonzero subspace $U$ with

~~~math
              h(U)-h(W)\le u(\dim U-\dim W)
                                  \qquad(W\subseteq U).              \tag{3}
~~~

Whenever this fails, replacing $U$ by $W$ keeps $h(W)\le u\dim W$ and cannot give zero. There can only be finitely many replacements. Discard unused coordinates. Let $t\le m$ be the number remaining and $d=t-\dim U$. Admissibility gives $d\ge1$. The [projection and minor estimates (4)–(5)](keeping-every-random-row-at-powers-arbitrarily-close-to-one.md#two-coordinates-and-the-remaining-dimension) give

~~~math
              d\ln(1/(2u))\le2h(U)\le 2tu .                         \tag{4}
~~~

In detail, the circle mean of each diagonal of the projection to $U$ is at least $e^{-2u}$ by (3) applied to the corresponding coordinate kernel. For the annihilator the complementary diagonal therefore has mean at most $2u$. A nonzero primitive $d$-row minor of the annihilator has nonnegative log measure. Bound that minor after orthonormalization by the product of the square roots of the corresponding diagonals and use Jensen. The annihilator has height $h(U)$ by complementary minors, giving (4).

## All the labels use the same inputs

Take a polynomial column basis for the annihilator that is a basis of its saturated polynomial module over $\mathbb Q[T]$. Its columns remain independent on specialization, since the quotient is free. The row space $U$ likewise has a basis of full rank there, so the specialized column space contains the column $(\alpha^i)$ of the $t$ labels by admissibility.

Use the primitive tuple of maximal minors of the column space. Some coordinate $Q$ is nonzero at $\beta$. Use the $d$ entries of the power column at this minor as the inputs $y$. For each label $i$, Cramer's rule gives

~~~math
                  \alpha^i=P_i(\beta)\cdot y/Q(\beta).
~~~

Each coefficient in $`P_i`$ is zero or a signed entry of the same primitive tuple. The bound in the [prescribed input theorem (1)](how-many-powers-can-be-expressed-from-prescribed-inputs-at-one-stride.md#a-bound-independent-of-the-input-values) therefore holds with $V=h(U)+\ln(d+1)$. Its conclusion gives

~~~math
             \ln(1+t)\ll_\delta d+\ln(2+tu+\ln(d+1)).                \tag{5}
~~~

In particular the number of sites in each class does not enter the estimate.

For clarity suppose no sufficiently small $c$ works, and take violations with $c\to0$. Then $m\to\infty$ by (4), and $\ln(1/(2u))\ge\tfrac12\ln m$ eventually. The two consequences of (4) are

~~~math
                  d\ll c\ln m,\qquad t\gg m/(c\ln m).
~~~

Now $\ln(1+t)\sim\ln m$ while the right side of (5) is $`O_\delta(c\ln m+\ln\ln m)`$. This is impossible, proving (2).

By the [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group), (2) gives the same lower bound times $`|J|/48`$ on negative log largest atom, decreasing the constant in (2) so the price is below $\ln\sqrt2$. This works for each $J$ directly.

## Returning to the prime

For (1), let $\rho$ be the smallest log count per site on any nonempty subset of the original $n$ positions. If $\rho$ exceeds a fixed small absolute constant, we may shrink $`c_\eta`$ and are done. Otherwise the [common lift (1)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) supplies a nontorsion unit $\alpha$ of degree at most $n$, with $`H=\ln M(\alpha)<\tfrac12\ln(49/48)`$ and

~~~math
              S_J(\alpha)\le S_J(x)+\epsilon |J|
                                  \le 2S_J(x)
~~~

on every nonempty mask. Here $`S_J`$ denotes log support. We choose the absolute cutoff so $\epsilon\le\rho$, possible by the error there. The unit is reciprocal by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169). By the [degree and exceptional stride bounds](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle), we have $H\gg(\ln n)^{-3}$ and $b=qH$ except at the stated number of primes. Thus $b\ge q^\delta$ with $\delta=\eta/(2(3+\eta))$ for large $n$. Apply (2) and the comparison with the binary count, proving (1) with a single set of exceptions independent of $m$.

At the retained minima use the [exact lift through twice the width](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). It has $H\sim s\to0$ and the same binary equalities on all masks by zero padding. By the [index formula (7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted), $b=qH$ at every odd prime $q$. Now $q\ge s^{-1-\eta}$ gives $b\ge q^{\eta/(2(1+\eta))}$ eventually. The probability masses agree on each mask, as required.

## Adding a row to arbitrarily chosen rows

Here is a different consequence at the same retained multipliers. Fix $`0<\tau<1`$ and $\eta>0$. Represent labels in $[0,q)$. Take any odd prime $s^{-1-\eta}\le q\le n$ and **any** set $A$ of at most $c\ln q$ labels, where $c=c(\eta,\tau)>0$ is sufficiently small. Outside at most $q^\tau$ further labels $i$ outside $A$, for every $1\le l\le n/q$ integral and every sum of a binary word on $`(A\cup\{i\})+q[0,l)`$, the number of possible bit strings on row $i$ in that fiber is at most

~~~math
                       \exp\big(l\exp(-q^{c/2})\big).                 \tag{6}
~~~

All other bits may change. In particular for $`l<\ln(2)\exp(q^{c/2})`$ the bits on the extra row are uniquely determined, regardless of any collisions on $A$. The same conclusion holds when arbitrary positions in the rectangle are fixed beforehand.

To prove it take $u=q^c$, $`c<\eta/(4(1+\eta))`$, so $`(1+|A|)u<b`$. At any of these widths let $M$ be a greatest-rank lattice optimizer at price $u$ on the rectangle. If its formal span uses the extra row, the module estimate above gives an admissible space of height at most $`(1+|A|)u`$ using that row. In a full-rank polynomial basis choose a nonzero maximal minor containing the extra column. In the primitive tuple this minor $Q$ is nonzero at $\beta$ because its log measure is at most the height, less than $b$. Solving the specialized equations with these pivot columns expresses $\alpha^i$ from the powers on $A$ as in (1) of the [prescribed input theorem](how-many-powers-can-be-expressed-from-prescribed-inputs-at-one-stride.md#a-bound-independent-of-the-input-values). The coefficient bound is $`V=(1+|A|)u+\ln(2+|A|)`$. Therefore the number of such $i$, **even allowing different widths for different labels**, has log after adding one at most

~~~math
                   O_\eta\big(c\ln q+\ln\ln q+1\big).
~~~

Choose $c$ sufficiently small. For $A=\varnothing$ the full single-row relation has slope at least $b$ by Jensen, so no label needs exclusion.

For each remaining label $M$ is zero on the extra row. Project the full integral relation lattice orthogonally off $M$. All rank-$`j`$ sublattices of the projected lattice have covolume at least $e^{uj}$, since lifts can be adjoined to $M$ in the minimization. For a given fiber subtract one representative from each word and project. Different extra strings give different projected vectors of squared length at most $`(1+|A|)l`$. By the [Gaussian estimate for these projections](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#a-deterministic-inequality-for-the-row-labels) the log count of vectors is at most

~~~math
   (1+|A|)l\left(\tfrac12 e^{-u}
                  -\ln(1-\exp(-e^u/(4\pi\mathrm e)))\right)
                  \le l\exp(-q^{c/2})
~~~

eventually. This proves (6).

## All subsets of a short random list

Take $1\le m\le c\ln q$ labels uniformly without replacement under the hypotheses of (6). Except with probability at most $m q^\tau/(q-m+1)$, **every** subset $J$ of their sites through width $n$, including any final incomplete period, satisfies

~~~math
         \ln\!\left(\max_z\#\left\{a\in\{0,1\}^J:
                          \sum_{i\in J} a_i x^i=z\right\}\right)
                        \le |J|\exp(-q^{c/2}).                       \tag{7}
~~~

Indeed expose all other labels for each specified slot. With the indicated exception probability no slot is expressible at the cost used in (6) from the other $m-1$ labels. A nonzero optimizer at price $q^c$ on any subset $J$ would express one of its active labels from the others by precisely the same minor argument. The optimizer is therefore zero for every $J$, and the Gaussian bound applies in dimension $`|J|`$.

## Strides nearer the reciprocal of the rate

The estimate also has a useful form for smaller $b$. Fix $`0<\gamma<1/2`$ and suppose

~~~math
            q^{1/2+\gamma}\le m\le q,\qquad
            b'=\min(q,b)\ge(\ln q)^{2+\gamma}.
~~~

For sufficiently large $q$, the slope in (2) is at least

~~~math
                   c_\gamma\,\frac{\ln m\ln b'}m.                    \tag{8}
~~~

Use $u=c\ln m\ln b'/m$ and argue with violations as $c\to0$. Again $`mu<b`$ and (4) implies $d=O(c\ln b')$ and $t\gg m/(c\ln b')$. In the proof of the [prescribed input theorem](how-many-powers-can-be-expressed-from-prescribed-inputs-at-one-stride.md#using-the-inverse-at-the-same-time), with $V=tu+\ln(d+1)$ the digit base satisfies

~~~math
             \ln L\le O(d)+\ln(2+V)
                 \le o(\ln b')+\ln\ln q
                 \le \left(\frac1{2+\gamma}+o(1)\right)\ln b'.
~~~

Here the coefficient one on $\ln(2+V)$ follows from the displayed formula for $L$, which is at most $\exp(O(d))(2+V)$. Thus two digits are available. The final bound there gives $t\le\exp(O(d))q^{1/2}=q^{1/2+o(1)}$, contradicting the lower bound for $t$.

For example, at the retained minimizing inputs, for any odd prime

~~~math
             s^{-1}\ln^{2+2\gamma}(1/s)\le q\le n
~~~

we have $qH\ge(\ln q)^{2+\gamma}$ eventually by $H\sim s$ and monotonicity of $q/(\ln q)^{2+\gamma}$ for large $q$. So (8) applies in the stated range of $m$, with the same factor $`|J|/48`$ for the negative log largest atom. At an arbitrary $n$-bit prime one can also take $Q=(\ln n)^3$ with the same exception count as before. In fact [the degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $H\gg(\ln\ln n/\ln n)^3$ for the common lift. Hence $qH\gg(\ln q)^3$ at the allowed strides, and the log support in (1) is at least $`c'_\gamma |J|\ln m\ln\ln q/m`$ for $m\ge q^{1/2+\gamma}$.
