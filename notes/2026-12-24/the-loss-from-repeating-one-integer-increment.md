# The loss from repeating one integer increment

## Two changes of regime on a square array

Let $p$ be a $k^2$-bit prime and let $x\ne 2$ have order at least $k^2$ modulo $p$. Read the binary digits of a nonnegative integer at $x$ modulo $p$, with the units bit at $x^0$, and write the result as $`F_x`$. Include every overflow digit. Take

~~~math
 s=\sum_{i=0}^{k-1}2^{ki},\qquad
 B\ \text{uniform in }[0,2^{k^2})\cap\mathbb Z,\qquad
 D_j=F_x(B+js)-F_x(B+(j-1)s).
~~~

Use the **same** $B$ throughout. For $1\le m\le 2^{k/8}$ put

~~~math
      A_m=-\frac1k\ln\max_z\Pr((D_1,\ldots,D_m)=z),\qquad
                  f_m(k)=\min_{p,x}A_m .
~~~

Write $h=h(k)$ for the least positive log Mahler measure of an algebraic unit of degree at most $k$. The [one-increment test](one-sparse-integer-increment-in-the-original-prime-cycle.md#a-square-array-at-a-single-bit-length) asks for $`f_1(k)`$ bounded below by a positive constant.

**Theorem.** As $k\to\infty$, uniformly for the indicated choices of $m$,

~~~math
 \boxed{\begin{aligned}
  f_m(k)&\ge(1-o(1))mh\log_2(1/(mh)) &&(mh\to0),
  \\ f_m(k)&\gg 1  &&(mh\ge 1),
  \\ f_m(k)&\ge(1-o(1))\min\{\ln(mh),\tfrac12\ln m\} &&(mh\to\infty).
 \end{aligned}}                                                     \tag{1}
~~~

There is also $`f_m(k)\gg \ln(1+mh)`$ throughout. Thus the first $m$ at which $`f_m(k)`$ exceeds a sufficiently small fixed positive constant has order $1/h$ on the dyadic subsequence below if uniform growth fails.

* If uniform exponential growth of ordinary subset sums fails, then $h\to0$. On a density-one set of indices $j$ at $k=2^j$ **both** asymptotic lower bounds in (1) are equalities to first order, for every sequence of $m$ in the stated ranges. When $mh$ stays between two positive constants, $`f_m(k)\asymp1`$ there.
* Under uniform growth, $`f_m(k)\sim\tfrac12\ln m`$ whenever $m\to\infty$, without a subsequence restriction.

In particular, a lower bound $`f_m(k)\ge c\ln m`$ for some fixed $c>0$, every sufficiently large **fixed** $m$, and all sufficiently large $k$ depending on $m$, suffices for uniform growth. One can even let the possible fixed values of $m$ lie in an arbitrary unbounded set. This lower bound remains open. When $m$ grows too fast, a proof of the same inequality would give no such conclusion. For instance $`f_m(k)\sim\tfrac12\ln m`$ unconditionally if $\ln m/\ln\ln k\to\infty$, using the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) $h\gg(\ln\ln k/\ln k)^3$.

## The independent block calculation

Put $Q=2^k$, $y=x^k$, and write $`B=\sum_{i<k}b_i Q^i`$. We describe a calculation on independent uniform digits $`b_i`$, and then account for interactions between blocks. For $1\le j\le m$, put

~~~math
   G(r)=\sum_{h=0}^{r-1}x^h,\qquad
   V_j(b)=G(\nu_2(b+j)).
~~~

Whenever there are no carries between blocks at any of the additions,

~~~math
                D_j=\sum_{i\lt k}y^i(1+(x-2)V_j(b_i)).
~~~

Indeed adding one changes the trailing run of ones to zeros and the next zero to one. This formula for the independent contribution is defined even on digits where the block would overflow.

Let $`a=\lceil\log_2 m\rceil`$ and $M=2^a$. For one digit $b$, let $r$ be the unique $1\le r\le M$ with $M\mid b+r$. Then $r$ is uniform, and independently

~~~math
      t=\nu_2((b+r)/M),\qquad
      \Pr(t=l)=2^{-l-1}\quad(0\le l\lt k-a),\qquad
      \Pr(t=k-a)=2^{-(k-a)} .
~~~

Indeed the quotient is uniform from $1$ to $Q/M$. At $j=r$ the valuation is $a+t$. For $j\ne r$ it is $`\nu_2(j-r)<a`$.

Here is the rule for deleting exceptional blocks. Use any exceptional set of digits containing $b\ge Q-m-1$, with probability $\eta$. For an exact set $T$ of exceptional sites, expose the digits on $T$ and their immediate successors, when present. At all remaining sites $I$ the incoming and outgoing carries at every addition of $js$ to $B$ are zero. Every nonexceptional digit resets the outgoing carry to zero even with an incoming one. Hence the contribution of the exposed digits, including any final overflow, is fixed. On $I$ one may drop the nonexceptional condition in bounding the probability, using independent unrestricted digits in the formula for $`V_j`$. If a bound on the peak of $`\big(\sum_{i\in I}y^i V_j(b_i)\big)_{j=1}^m`$ is

~~~math
                     \exp(-kR+C(k-|I|)),\qquad C\ge0,
~~~

then the true probability of any target is at most

~~~math
            e^{-kR}(1+\eta e^{2C})^k .                             \tag{2}
~~~

This sums the probability bound $`\eta^{|T|}`$ for the exposed choices, since $`k-|I|\le2|T|`$. The scalar $x-2$ is invertible.

## A bound at every multiplier

Let $\delta k$ be the largest cardinality of a dissociated subset of $1,y,\ldots,y^{k-1}$, meaning all its subset sums are distinct. We prove

~~~math
        A_m\gg\ln(1+m\delta),\qquad
        A_m\ge\tfrac12\ln(m\delta)-O(1).                           \tag{3}
~~~

First take $m=2^a\ge8$, and $L=m/4$. Group the coordinates in quartets $j=g+lL$ for $1\le g\le L$ and $l=0,1,2,3$. Project each quartet by the same vector $u$ of four coefficients summing to zero in $`\mathbb F_p`$. If $r=g+lL$, only quartet $g$ contributes after projection. The others had all entries equal. In quartet $g$ the result is

~~~math
           w_{l,t}=x^{a-2}(u_l+u_{l+2})+
                             x^{a-1}G(t+1)u_l ,
~~~

where subscripts on $u$ are cyclic. All these coefficients can be made nonzero. Each excludes a proper hyperplane since its coefficient at $l+2$ is nonzero and the coefficients at $l+1,l+3$ vanish. There are fewer than $p$ hyperplanes. Thus a digit contributes to **one** uniform coordinate independent of its type $(l,t)$.

For a uniform field character $\chi$, the [translated dissociated set estimate](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray) gives

~~~math
       \ln\mathbb E_\chi\exp(v\sum_{i\in J}\Re\chi(w y^i))
                  \ll kv^2/\delta                                  \tag{4}
~~~

for any sublist $J$, $w\ne0$ and $`0\le v\le c_0\delta`$ with a small absolute $`c_0`$.

For a first bound keep just the type $(0,0)$ of probability $1/8$ in the triangle inequality. At independent frequencies $`\chi_1,\dots,\chi_L`$, the modulus of the characteristic function at site $i$ is at most

~~~math
  1-\tfrac18(1-|z_i|),\qquad z_i=L^{-1}\sum_g\chi_g(w_{0,0} y^i).
~~~

The following averaging argument will also be used below. For any convex combination $`z_i=\sum_g P_g z_{gi}`$ of phases,

~~~math
       1-|z_i|\ge\tfrac12\sum_{g,h}P_g P_h
                             (1-\Re(z_{gi}\overline z_{hi})).
~~~

After exponentiating the resulting negative sum over $i\in I$, Jensen bounds the exponential by the average over a **single** $h$ with weights $`P_h`$ of the exponentials with $h$ fixed. The ratios of characters to the fixed character, other than the trivial self-ratio, are independent uniform characters.

Thus Fourier inversion bounds the probability by a product of $L-1$ identical integrals

~~~math
       \mathbb E_\chi \exp\big(-v\sum_{i\in I}
                                  (1-\Re\chi(w_{0,0}y^i))\big)
              \le \exp(-v|I|+O(kv^2/\delta)),
~~~

with $v=c\min(\delta,1/L)$ for sufficiently small $c$. Apply (2) with $\eta=(m+1)/Q$, $C=(L-1)v$, to get $`A_m\gg\min(m\delta,1)`$. The error is negligible since $\delta\ge1/k$.

For large $L\delta$ condition on all types, and put $`z_i=\rho 2^{-t_i/2}`$ with $\rho=c\sqrt{\delta/L}$. An assignment of the sites to $L$ coordinates has probability $`L^{-|I|}`$. In one coordinate the weighted number of subsets with a prescribed sum of the entries $`w_{l_i,t_i}y^i`$, with weight $`z_i`$ per site, is bounded by

~~~math
       \mathbb E_\chi\prod_{i\in I}(1+2z_i\Re\chi(w_{l_i,t_i}y^i))
                    \le \exp(O(k\rho^2/\delta)).
~~~

For the first assertion allow signed choices. The zero sum maximizes their weight by Fourier inversion since every factor is nonnegative. For the inequality bound the factors by exponentials and apply Hölder over the types with exponents reciprocal to $2^{-t/2}/16$, putting any leftover weight on the constant one. The coefficient inside each exponential is now $32\rho$, so (4) applies.

Multiply the bounds for all coordinates, dropping the disjointness and covering conditions after weighting. Each true assignment was counted with weight $`\prod_{i\in I}z_i`$. Its removal and averaging over the types give the probability bound

~~~math
                   \exp(O(k))(L\rho)^{-|I|},
~~~

since $\mathbb E 2^{t/2}=O(1)$. Apply (2) with $C=\ln(L\rho)$ for large $L\delta$. Then $\eta e^{2C}=O(m^2/Q)$. This proves the second estimate in (3) and hence both by combining the ranges. For arbitrary $m\ge8$ round down to a power of two by monotonicity. For smaller $m$ the [ordinary one-increment bound (4)](one-sparse-integer-increment-in-the-original-prime-cycle.md#a-finite-estimate-using-only-ordinary-sums) gives $`A_m\ge A_1\gg\delta`$.

## Independent readings at low rank

Write $g$ for the log support divided by $k$ on the powers of $y$. By the [binary Sauer bound](the-rank-from-the-roots-of-the-signable-set-polynomial.md#counting-each-support-once),

~~~math
                  \delta\ln2\le g\le\delta\ln(\mathrm e/\delta).
~~~

When $\delta\to0$, use the [single-row lift (6)](one-sparse-integer-increment-in-the-original-prime-cycle.md#why-the-logarithmic-factor-survives-a-drop-of-degree). With $\beta$ reducing to $x$, write $\alpha=\beta^k$, $H=\ln M(\alpha)$ and $e=[\mathbb Q(\beta):\mathbb Q(\alpha)]$. Here $M(\alpha)$ denotes Mahler measure. We have

~~~math
         h\le H\ll g,\qquad eH\ge kh ,
~~~

the latter by [the relative norm argument (11)](one-sparse-integer-increment-in-the-original-prime-cycle.md#a-comparison-at-the-actual-row-count). At $`0<v\le H`$, for the signed return polynomial $Z$ on the $k$ powers of $y$ with weight $z$ per nonzero digit,

~~~math
                         \ln Z(v/2)=o(kv).                           \tag{5}
~~~

Indeed the [signed transfer (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) at parameter $v/(1+v)$ costs $O(kv^3)$, and the log of the lifted series is at most $`kP_\alpha(v)`$ by the [limiting pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). Convexity gives $`P_\alpha(v)/v\le P_\alpha(H)/H=o(1)`$.

In particular $\delta\gg h$ at every input. For $\delta$ bounded below this follows from boundedness of $h$. Otherwise sample sites with probability $H/(2\mathrm e)$, and delete the union of a maximal family of disjoint nonempty signed returns on the sample. The remainder is dissociated. The exponential of the number deleted is bounded by the sum of $`\exp(|v|)`$ over signed returns on the sample, since the union with its signs is a return. Its expectation is $Z(H/2)$. By Jensen the expected number deleted is $o(kH)$, proving the claim. This and (3) prove $`A_m\gg\ln(1+mh)`$.

The next argument will be used on sequences satisfying

~~~math
                 \delta\to0,\qquad m\le\delta^{-C_1}                \tag{6}
~~~

for fixed $`C_1`$. Use the original $M=2^a$, $`m\le M<2m`$. Put $`u=a+\lceil (10+3C_1)\log_2(1/\delta)\rceil`$. Since $\delta\gg h\gg(\ln\ln k/\ln k)^3$, we have $`u<e`$ and $`u<k`$ eventually. Include among the exceptional digits all with $a+t\ge u$. Then

~~~math
      \eta\le(m+1)/Q+\delta^{10+3C_1}.
~~~

For nonexceptional digits each $`V_j(b_i)`$ uses only the first $u$ powers within block $i$. For each fixed target of one coordinate, the possible binary sums on this mask before reduction, at $\beta$, number at most $\exp(\epsilon ku)$ with $\epsilon=o(\delta^N)$ for every fixed $N$. In fact the [fiber estimate in the proof of the single-mask lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) gives $\epsilon=40w e^{-2w}$ for a price $w\gg\ln(1/g)/g$. Hence for all coordinates the log cost is at most $m\epsilon ku=o(k\delta^N)$ for every fixed $N$.

Each lifted sum specifies its row readings at $\alpha$, since $1,\beta,\ldots,\beta^{u-1}$ are independent over $\mathbb Q(\alpha)$. In particular, at row $a+l-1$ for $1\le l\le u-a$, coordinate $j$ specifies

~~~math
                    \sum_{i\in I:r_i=j,\ t_i\ge l}\alpha^i .
~~~

If $a\ge1$, row $a-1$ similarly specifies the sum for $`r_i=j`$ without restricting $`t_i`$, provided $j\le m$. We may reduce these specified values to $y$. In applying (2), first retain the nonexceptional condition to obtain these equations. Then drop it when bounding the probability of the specified equations in the independent digit model.

## The regime below one

Suppose $mh\to0$. To prove the first bound in (1) we may assume $`A_m=O(mh\log_2(1/(mh)))`$. By (3), $m\delta\to0$ and $`\delta\ll h\log_2(1/(mh))`$. Thus (6) holds. Set

~~~math
        R=\log_2(1/(mh)),\qquad l_*=\lfloor R-2\log_2 R\rfloor .
~~~

Then $`l_*+1\le u-a`$ for large $k$ by the bound on $\delta$. Subtraction of adjacent row readings specifies the $`m l_*`$ sums at $y$ for categories $(j,l)$ with $1\le j\le m$, $`1\le l\le l_*`$, where $`r_i=j`$ and $`t_i=l`$. Each category has probability $2^{-l-1}/M\gg hR^2$. Pool the remaining outcomes into one further category, of probability at least $1/2$.

The averaging argument after (4) bounds the probability for these sums by the product of $`m l_*`$ identical integrals, now with coefficient $h$ since each category probability exceeds $2h$. The pooled category has trivial character. Ratios to any single character are still independent and uniform after the self-ratio is omitted, since the ratios to the pooled character determine all the others and changing the reference is invertible. Each integral satisfies

~~~math
     \mathbb E_\chi\exp\left(-h\sum_{i\in I}(1-\Re\chi(y^i))\right)
         \le e^{-h|I|+O(kh^2)}Z(h/2)
         \le e^{-h|I|+o(kh)}.
~~~

Replace the exponential factors after extracting $`e^{-h|I|}`$ by $1+h\Re\chi(y^i)$ at relative cost $e^{O(h^2)}$ per site and enlarge the signed return count to the whole word. This uses (5). The transfer cost and $\eta$ are negligible on the scale $`kmhl_*`$ and $`mhl_*=o(1)`$, so (2) gives the first bound.

## The regime above one

Let $mh\to\infty$. It suffices by monotonicity to take $m$ a power of two, since rounding down changes the proposed log bound by $O(1)$. Fix $`0<\epsilon_0<1/2`$. If $`\delta\ge m^{-\epsilon_0}`$, (3) gives

~~~math
               A_m\ge\tfrac12(1-\epsilon_0)\ln m-O(1).
~~~

Otherwise apply (6) with $`C_1=1/\epsilon_0`$. Row $a-1$ now specifies all $m$ category sums in the reduced list with entries $y^i$. For any $`0<z\le1/2`$ the probability of prescribed sums is at most

~~~math
                       (mz)^{-|I|} Z(z)^m.
~~~

As in the proof of (3), weight each occupied site by $z$, drop the covering and disjointness conditions, and bound each target by the signed zero sum. The enlargement from $I$ to all sites is harmless in the zero count.

For any fixed integer $D\ge6$, use the [signed return estimate after (1)](all-fixed-powers-after-removing-short-zero-subsums.md) at length $k$ and multiplier $y$. It gives

~~~math
     \ln Z(\lambda\delta)\ll_D
        k\delta(\lambda^D+\delta^5\lambda^6)
                  \qquad(0<\lambda\le1).
~~~

The order of $y$ is at least $k$ and $p>2^{k-1}$ as required. Choose

~~~math
               z=\min(\delta(m\delta)^{-1/D},\,m^{-1/6}).
~~~

Then $`m\ln Z(z)=O_D(k)`$. Also $mz\to\infty$ since $\delta\gg h$. Apply (2) with $C=\ln(mz)$, using $\eta m^2=o(1)$. This gives

~~~math
         A_m\ge \min\left((1-1/D)\ln(m\delta),
                                 \tfrac56\ln m\right)-O_D(1).
~~~

Letting $D$ grow and $`\epsilon_0`$ decrease proves the last inequality of (1).

## Matching constructions

For an unconditional upper bound take $r=k$ when $k$ is even, $r=k+1$ otherwise. There is a $k^2$-bit prime $p\equiv1\bmod kr$ for every sufficiently large $k$ by the [prime number theorem for small moduli, Section 11](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36), since $kr\asymp k^2$. Choose $x\ne2$ of order $kr$, so $y$ has order $r$. Pair indices at distance $r/2$, leaving at most one index unmatched. In each pair require the two digits to have identical first $a+1$ bits, with bit $a$ zero. This has probability $2^{-a-2}$ per pair. There is no overflow at any of the additions, and the two $`V_j`$ agree, so their contributions cancel by $y^{r/2}=-1$. If needed set the low $a+1$ bits of the unmatched digit to zero. Hence

~~~math
                    f_m(k)\le\tfrac12\ln m+O(1).
~~~

This proves the assertion under growth since $h$ then stays bounded below.

Suppose now that uniform growth fails. Use the [square array construction and dyadic comparison](one-sparse-integer-increment-in-the-original-prime-cycle.md#a-square-array-at-a-single-bit-length). On a density-one set of indices $j$ with $k=2^j$, one can take $y=x^k$ at an eligible input with

~~~math
                   g\le (1+o(1))h .
~~~

Indeed the displayed construction reduces a unit of log measure $h(k')\sim h(k)$ and degree at most $k'=\lfloor k/(\ln k)^6\rfloor$ at $y$. The packing cost $k'\ln(1+2k)/k$ is $o(h)$.

If $mh\to0$, put $`l=\lceil\log_2(1/(mh))\rceil`$. Require at every block $`t<l`$. This has probability $(1-2^{-l})^k$ and precludes overflow for all additions. To determine all coordinates it suffices to give the $M$ sums at $y$ for each $r$, then for each $j\le m$ give the sums at $y$ for $r=j$, $`1\le t<l`$. Indeed only the coordinate matching $r$ depends on $t$. Thus

~~~math
        f_m(k)\le -\ln(1-2^{-l})+(M+m(l-1))g
                   \le (1+o(1))mh\log_2(1/(mh)).
~~~

If $mh$ is bounded away from zero, choose $u=\min(m,\lceil 1/h\rceil)$ and require $r\le u$, $t=0$ at every digit. This has probability $(u/(2M))^k$, and the $u$ sums suffice. Therefore

~~~math
                f_m(k)\le\ln(2M/u)+u g
                             \le\max(0,\ln(mh))+O(1).
~~~

Together these constructions prove all the comparisons. The transition at $mh$ of order one accounts for the dependence of the successive increments. Beyond it the extra loss per marked site grows at most logarithmically in $m$, even though the first few increments can each cost almost as much as the first.
