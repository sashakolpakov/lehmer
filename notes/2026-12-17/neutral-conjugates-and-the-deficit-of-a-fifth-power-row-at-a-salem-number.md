# A fifth-power row with few collisions at a Salem number

Let $`Y_m(z)`$ count the distinct values of $`\sum_{h=0}^{m-1}\epsilon_h z^h`$, with $`\epsilon_h\in\{0,1\}`$. Put $`j=\lfloor n/5\rfloor`$. For a Salem number $`r`$ or any conjugate of $`\pm r`$, denoted $`\alpha`$, write

~~~math
 K=Y_j(\alpha^5),\qquad b=j\ln 2-\ln K,\qquad
 A=\ln(Y_n(\alpha)/K),\qquad v=\ln(n/(1+b)).
~~~

**Theorem.** Along every sequence with $`n\to\infty`$ and $`b=o(n)`$, allowing the Salem number to vary,

~~~math
                 \liminf\frac{A}{v^2}\ \ge\ \frac{1}{2\ln 2}.             \tag{1}
~~~

If all $`2^j`$ fifth-power sums are distinct, the ordinary width-$`n`$ count exceeds $`2^j\exp(c(\ln n)^2)`$ eventually for every $`c<1/(2\ln2)`$. The logarithmic gain above the fifth-power count persists with the same leading constant when $`b=O((\ln n)^2)`$.

For the prime-cycle application, take $`n=\lceil\log_2 p\rceil`$, $`\ell_n=\lceil\exp((\ln(2n))^2)\rceil`$ and $`R_5(p,x)=Y_n(x)^5/Y_{5n}(x)`$. On the density-one set of the faithful endpoint sieve, every sequence of $`R_5(p,x)<\ell_n`$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and a signed Salem marking source satisfies

~~~math
     \liminf_{p\to\infty}
     \frac{j\ln2-\ln Y_j(x^5)}{(\ln n)^2}
       \ \ge\ \frac{1}{2\ln2}-\frac15=0.5213475\ldots .                \tag{2}
~~~

Thus a fifth row with at least $`2^j\exp(-0.52(\ln n)^2)`$ distinct endpoints excludes a five-block exception with a signed Salem marking at every sufficiently large prime in this set. The packing estimate below applies to other signatures as well.

## Separating sums in the unit-circle coordinates

Let $`\alpha`$ be a nontorsion algebraic unit, put $`\beta=\alpha^5`$ and write $`d=\deg\beta`$. Suppose $`\beta`$ has $`s_0`$ unit-circle conjugates. For $`j>d^2`$, there is a conjugation-invariant subset of $`s`$ of them with pairwise distances at least $`j^{-1/2}`$ and

~~~math
 s_0-s \ \le
 4\,\frac{(d/2)\ln d+(d-1)\ln M(\beta)}
                  {(\ln j)/2-\ln d}.                                    \tag{3}
~~~

Here $`M`$ denotes Mahler measure. Choose a maximal collection of $`q`$ disjoint pairs at distance less than $`j^{-1/2}`$. In the Vandermonde matrix of all $`d`$ conjugates subtract one row in each pair from the other. The length of each new row is at most $`d^{3/2}j^{-1/2}`$, since $`|u^h-w^h|\le h|u-w|`$ on the circle. Each original row at $`z`$ has length at most $`\sqrt d\max(1,|z|^{d-1})`$. The squared absolute determinant is the absolute discriminant of a monic separable integer polynomial, hence at least one. Hadamard's inequality gives $`1\le d^{d/2} M(\beta)^{d-1}(d/\sqrt j)^q`$. Removing both endpoints of each pair and their conjugates removes at most $`4q`$ roots. Maximality gives separation on the remainder.

If $`s>0`$ and $`4s\le\sqrt j`$, then

~~~math
 \frac{Y_n(\alpha)}{K}\ \ge
 \frac12\left(\frac{\sqrt j}{16s\sqrt{b+\ln(4s)}}\right)^s .             \tag{4}
~~~

For each selected conjugate $`z`$ extend its embedding to $`\mathbb Q(\alpha)`$ and denote the image of $`\alpha`$ by $`a_z`$. Make conjugate choices on members of a complex conjugate pair. There are no real unit-circle conjugates. Since $`a_z^5=z`$, all $`|a_z|=1`$. Use one complex coordinate per conjugate pair, written as $`\sqrt2`$ times its real and imaginary parts. This identifies the conjugation-symmetric coordinate space isometrically with $`\mathbb R^s`$. The $`j`$ column vectors $`w_h`$ of the second row (sites $`5h+1`$) have entries $`a_z z^h`$ in the full complex coordinates and norm $`\sqrt s`$. The complex Gram operator $`\sum_h w_h w_h^*`$ has diagonal $`j`$ and off-diagonal entries of absolute value at most $`2/|z-z'|\le2\sqrt j`$. Its restriction to the conjugation-symmetric real space thus has smallest eigenvalue at least $`j-2s\sqrt j\ge j/2`$.

The centered zonotope of this row has support function $`\tfrac12\sum_h|\langle w_h,u\rangle|`$ at a unit vector $`u`$. Each summand inside the absolute value has magnitude at most $`\sqrt s`$, so the frame lower bound gives support at least $`j/(4\sqrt s)`$. The uncentered zonotope contains a ball of this radius around its center. Each of its points lies within $`s^{3/2}`$ of a binary row endpoint. Indeed, choose a vertex of the inverse fiber in the coefficient cube $`[0,1]^j`$. At most $`s`$ entries of this vertex are strictly fractional, since otherwise their columns are dependent. Rounding those entries proves the bound.

In the first row (sites $`5h`$), select the fair binary words whose coordinate vectors lie within radius $`T=\sqrt{sj(b+\ln(4s))}`$ of their mean. Each real coordinate is a sum of $`j`$ independent variables of individual range at most $`\sqrt2`$. Hoeffding and a union bound give omitted probability at most $`2s\exp(-T^2/(sj))=e^{-b}/2`$. Thus at most $`K/2`$ binary strings were omitted, and at least $`K/2`$ distinct field values remain. This compares discarded strings directly with distinct endpoints, allowing arbitrary multiplicities.

In the second row's ball take a maximal set at pairwise distances greater than $`2T+2s^{3/2}`$. Balls of that latter radius around the points cover the original ball. The set has at least $`(j/(4\sqrt s(2T+2s^{3/2})))^s`$ elements. Choose one rounded binary endpoint per point. Its translates of the retained first-row set are disjoint from the other translates, since their projected centers are at distance greater than $`2T`$. They all use sites below $`n`$. As $`s^2\le j/16`$, we have $`s^{3/2}\le T`$, proving (4). [Earlier neutral-coordinate rounding for fixed directions](../2026-12-12/how-many-neutral-conjugates-contribute-polynomial-growth-to-one-ordinary-salem-word.md)

## Forcing the degree from below and above

It suffices to prove (1) along each subsequence with $`A=O(v^2)`$, since $`v\to\infty`$. Conjugation preserves cardinalities. Replacing $`r`$ by $`-r`$ translates each finite binary endpoint set after flipping the odd-indexed bits, so we may take $`\alpha=r>1`$ and $`\beta=r^5`$. The unique conjugate of $`r`$ of modulus greater than one is $`r`$ itself. Each embedding of $`\mathbb Q(r)`$ above the positive embedding of $`\mathbb Q(\beta)`$ sends $`r`$ to a conjugate of the same modulus. Thus this extension has degree one and $`\beta`$ has degree $`d=\deg r`$, with $`s_0=d-2`$ neutral roots. We have $`v\le\ln n`$ and $`\ln Y_n(r)=j\ln2-b+A\le j\ln2+O((\ln n)^2)`$.

First $`d<j`$ for all large $`n`$. If $`d>n/4`$, the first $`\min(d,n)`$ ordinary sites already give at least $`2^{n/4}`$ values. If $`j\le d\le n/4`$, take four consecutive length-$`d`$ blocks. Each is a basis cube. Starting with $`2^d`$ values, adding each further basis cube increases the $`d`$th root of the cardinality by at least one, by the cube thickening inequality below. This yields at least $`5^d\ge5^j`$ values. Both lower bounds contradict the preceding upper bound.

Each of the five full stride rows now contains its first $`d`$ basis sites. Removing those sites leaves at least $`K/2^d`$ distinct values, because putting them back multiplies cardinality by at most $`2^d`$. In each row the remaining values lie in the lattice spanned by the removed basis, by the monic equation for $`\beta`$. For a lattice basis cube $`C`$, a finite nonempty subset $`U`$ of that lattice and any finite nonempty set $`D`$ of field elements, the thickening inequality is $`|D+U+C|^{1/d}\ge |D|^{1/d}+|U|^{1/d}`$. Thicken lattice points by a half-open fundamental parallelepiped and apply Brunn–Minkowski separately in each lattice coset of $`D`$. The doubled parallelepiped lies in the union of its translates by $`C`$. Summing the binomial expansion across the cosets gives the assertion because $`\sum_i t_i^\theta\ge(\sum_i t_i)^\theta`$ for $`0<\theta\le1`$. Start with one full row and add the four others. This gives $`Y_n(r)^{1/d}\ge K^{1/d}+4(K/2^d)^{1/d}=3K^{1/d}`$ and thus $`d\le A/\ln3=O(v^2)`$. [Cube thickening for power rows](the-rate-of-the-ratio-of-two-consecutive-block-subset-counts.md#how-a-five-block-exception-constrains-the-fifth-powers)

For $`1<r\le2`$, the interval $`I=[0,1/(r-1)]`$ is covered by $`(I+e)/r`$, $`e=0,1`$. Iterating shows that $`Y_n(r)`$ intervals of length $`r^{-n}|I|`$ cover $`I`$, hence $`Y_n(r)\ge r^n`$. If $`r>2`$, the dominant power makes every binary sum distinct, contradicting the small upper bound. It follows that $`\ln\beta\le\ln2+5A/n`$. In the other direction,

~~~math
              K\le (8j)^d\beta^j,\qquad
              \ln\beta\ge\ln2-(b+d\ln(8j))/j.
~~~

Every conjugate value of a row endpoint has modulus at most $`j\max(1,|z|^{j-1})`$ at the conjugate $`z`$ of $`\beta`$. Divide each real coordinate and both coordinates of each conjugate pair into intervals of length $`1/2`$. Differences of endpoints in the same box have modulus strictly less than one at every embedding. Their integer norm forces equality. The number of boxes gives the displayed upper bound since $`M(\beta)=\beta`$. Consequently

~~~math
           |2-\beta|\ll(1+b+A+d\ln n)/n
                      \le\exp(-v+O(\ln(2v))).                            \tag{5}
~~~

For the last inequality, if $`b\le\sqrt n`$ then $`\ln n=O(v)`$ and $`A+d\ln n=O(v^3)`$. If $`b>\sqrt n`$ the same terms are $`O((\ln n)^3)=o(b)`$. In particular $`\beta\to2`$. Being an algebraic unit, $`\beta`$ cannot equal two. Its degree tends to infinity, since bounded degree and bounded Mahler measure give only finitely many monic minimal polynomials.

The height $`h(\beta)=\ln\beta/d`$ tends to zero, and every term is nontorsion. Bilu's equidistribution theorem on $`\mathbb G_m`$ gives convergence of the conjugate measures to Haar measure on the circle. Use the bounded continuous test function $`z\mapsto\ln|2-z/|z||`$ on $`\mathbb C^\times`$, which avoids any singularity at the approaching real root. The two non-neutral terms contribute $`O(1/d)`$ to its mean. Its Haar integral equals $`\ln2`$ by the mean-value property. The real contracting root $`\beta^{-1}`$ contributes a bounded logarithm to the norm at two. Thus

~~~math
 \begin{aligned}
  1&\le |N_{\mathbb Q(\beta)/\mathbb Q}(2-\beta)|
   \\&= |2-\beta|\,|2-\beta^{-1}|
                       \prod_{|z|=1}|2-z|
   \\&\le \exp\big(-v+O(\ln(2v))+d(\ln2+o(1))\big).
 \end{aligned}                                                           \tag{6}
~~~

In particular $`d\ge(1/\ln2-o(1))v`$. [Bilu, *Limit distribution of small points on algebraic tori*, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Since $`M(\beta)=O(1)`$ and $`d=O(v^2)=O((\ln n)^2)`$, (3) gives $`s=d-o(d)`$ and $`4s\le\sqrt j`$ eventually. Also $`\ln(j/(b+\ln(4s)))\ge v-O(\ln(2v))`$ and $`\ln s=O(\ln(2v))`$. Taking logarithms in (4) now gives $`A\ge(d-o(d))(v/2-O(\ln(2v)))-\ln2`$. Combining with (6) proves (1).

Finally at a five-block exception the inequality $`Y_{5n}(x)\le p`$ gives $`\ln Y_n(x)\le(\ln p+\ln\ell_n)/5`$. The resulting $`Y_n(x)<p^{2/5}`$ has a faithful catalogue marking on the density-one set. Faithfulness at width $`n`$ preserves both the ordinary support and its fifth row, since all its sites lie in that word. Hence $`A\le b+\tfrac15\ln\ell_n+\ln2`$ at every signed Salem marking. Along any subsequence on which $`b/(\ln n)^2`$ stays bounded, $`v=(1+o(1))\ln n`$ and (1) yields (2). Every finite subsequential limit of the normalized deficit therefore satisfies (2). Larger row deficits and the remaining reciprocal signatures still enter the full five-block question. [Faithful comparison at a five-block exception](the-rate-of-the-ratio-of-two-consecutive-block-subset-counts.md#how-a-five-block-exception-constrains-the-fifth-powers)
