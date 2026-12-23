# The first passage of ordinary subset sums beyond the bit length

## One bound for all widths at the same prime

Let $N$ be the bit length of an odd prime $p$, let $x$ have order at least $N$ modulo $p$, and put

~~~math
       P=\ln p,\quad S_m=\ln\left|\sum_{i=0}^{m-1}\{0,x^i\}\right|,
       \qquad D=68\cdot 2^{10}.
~~~

Write $`h_N`$ for the least log Mahler measure of a nontorsion algebraic unit of degree at most $N$. Then for **every** integer $m\ge1$,

~~~math
        \boxed{\displaystyle
         S_m\ge\min\{m h_N,\ m(\ln2)/68,\ P/D\}.}                     \tag{1}
~~~

The point of the third term is that $m$ can be much larger than $N$. The order bound stays at $N$ even when powers repeat. Up to width $N$ the [one-in-sixty-eight theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives (1) without the third term.

More precisely, if $m\ge N$ and $`S_m\le P/D`$, there is a monic integral polynomial $F$ of degree $`r<N`$ with unit endpoints and $F(x)=0\bmod p$. Every irreducible factor vanishing at $x$ is nontorsion and

~~~math
                 \boxed{S_m\ge m\ln M(F)+0.37 r.}                    \tag{2}
~~~

This statement gives (1) at the longer widths. It bounds the time to reach $p^{1/D}$ different sums by $`\max(N,\lceil P/(D h_N)\rceil)`$. The remaining uniform question is whether this time is $O(N)$ for all inputs. Such a bound, even at infinitely many bit lengths, implies uniform growth. Indeed the first $C N$ positions for integer $C$ give log count at most $`C S_N`$ by concatenation, and [under failure](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) the least $`S_N/N`$ tends to zero. Conversely uniform growth gives $`\inf_N h_N>0`$.

## A price depending on the remaining dimension

Assume $m\ge N$ and $`S=S_m\le P/D`$. At width $v$ let

~~~math
       B_v(t)=\min_{M\subseteq\Lambda_v}
               \big(\ln\det M+t(v-\mathrm{rank}\,M)\big),\quad
       \Lambda_v=\{z\in\mathbb Z^v:\sum_{j\lt v} z_j x^j=0\bmod p\}.
~~~

Use covolumes and choose greatest rank in ties. We use [nesting at consecutive widths and prices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Costs increase weakly with width, at most by $t$ per step by padding. Both shifts of an optimizer embed in the next optimizer, so codimension is nonincreasing once the optimizer is nonzero. Raising the price also gives inclusion and nonincreasing codimension. Below cost $P$, the codimension is positive and the optimizer is saturated in the ambient integer lattice.

Start with $t=\ln\sqrt2$. The [binary estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`B_m(t)\le48 S`$. Thus the codimension $`k_0`$ at $m$ is at most $140 S$. We claim

~~~math
             k_0\ln(m/k_0)\le192 S,\qquad k_0\le32 S .              \tag{3}
~~~

Throughout the last $\lfloor140 S\rfloor+1$ widths the codimensions are positive and at most $140S$, much smaller than the widths. There is a consecutive equality at $v,v+1$ with $v\ge m-140 S$ and codimension $`d\ge k_0`$. By the cited consecutive-width argument the optimizer at $v$ consists of all fitting multiples of a primitive polynomial of degree $d$ with nonzero endpoints. Thus

~~~math
      48 S\ge \tfrac d2\ln\lfloor v/d\rfloor\ge\tfrac d4\ln(m/d) .
~~~

The [disjoint bases inequality (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) uses only the endpoints and saturation. The second bound uses $m/d\ge D/(140\ln2)>650$. Increasing $z\ln(m/z)$ on this range proves (3).

Starting at width $m$, when the current codimension is $k$ increase the price to

~~~math
                         a(k)=4+\ln(m/k).
~~~

Move forward to the first consecutive equality at this price, staying at the first width of the equal pair. This costs at most $2ka(k)$ including the increase of price and checking the next width. Indeed, as long as the cost stays below $P$, the pair occurs within $k$ steps since the positive codimensions are at most $k$. If the common value $r$ is at least $k/2$, stop. Otherwise repeat starting at this width with $k$ replaced by $r$.

Here is a bound which also justifies the condition on the cost throughout. The successive $k$ values are at most $`2^{-j}k_0`$ starting at $j=0$. By monotonicity of $ka(k)$, the total cost, including even a partial final search of up to $k$ steps, is at most

~~~math
       48 S + 2 k_0 \left(8+2\ln(m/k_0)+2\ln 2\right)
                             <1500 S\lt P                               \tag{4}
~~~

by (3). Thus there is no premature loss of positive codimension and the halving must stop.

## Recovering the projection cost

Let $w\ge m$ be the stopping width and $a=a(k)$ its price. The optimizer consists of the fitting multiples of a primitive integral $F$ with nonzero endpoints and degree $k/2\le r\le k$. We have $F(x)=0$ modulo $p$ and

~~~math
             H=\ln M(F)\le\frac{1500 S}{w-r}<1/50
~~~

by Jensen on orthogonalized shifts, $r\le32S$ and $S\le N(\ln2)/D$. In particular we may choose $F$ monic with unit constant term and $`r<N`$.

By nesting the stopping lattice contains the optimizer at the **original** width $N$ and original price, padded by zeros. That optimizer has log determinant at most $48 S$ and rank at least $N-140S$. A cyclotomic factor of $F$ vanishing at $x$ would have order at least $N$. The original optimizer would then be a relation lattice on $N$ distinct powers of a root of unity, giving log determinant at least $(N-140 S)(\ln 2)/3$ by the [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle). This contradicts $S\le P/D$. This is the only use of the order assumption.

Project off the stopping span. The projected modular kernel, scaled by $e^{-a}$, has every sublattice of determinant at least one, by adjoining lifts to the optimizer at price $a$. In a single residue, subtract a fixed length-$`m`$ binary word from every other word, padding by zeros to width $w$. Distinct remainders modulo $F$ give distinct projected differences. After scaling they have squared norm at most $m e^{-2a}=e^{-8} k^2/m$. The [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with scale $1/25$ bounds the log number of remainders in each residue by

~~~math
       \tfrac{625}2 e^{-8}k^2/m-r\ln(1-e^{-625/(4\pi e)})\lt r/100 .
~~~

Here $`k/m<1/650`$ and $k\le2r$. Write $`C_j`$ for the number of distinct length-$`j`$ binary remainders modulo $F$. Thus $`\ln C_m\le S+r/100`$.

We have $`\ln C_j\ge jH`$ at every length by the [contracting volume argument for the full polynomial](the-entire-prefix-count-from-the-divisors-of-one-recurrence.md#the-number-of-different-remainders-at-one-residue), including repeated factors. On an overlap of $r$ positions the powers form a basis in the quotient since both endpoints are units. The [binary overlap inequality](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#recovering-more-than-the-projection-error-by-overlap) gives $`(3/2)^r C_{i+j-r}\le C_i C_j`$ for $i,j\ge r$. Iterating on $b$ copies of the $m$-window and taking $b\to\infty$ gives $`\ln C_m\ge(m-r)H+r\ln(3/2)`$. Subtracting the projection loss proves (2) since $\ln(3/2)-1/50-1/100>0.37$.

## A fifth input for the Abel test

At $N=2^i$ put $`Q_i`$ equal to the maximum of $1$ and $m/N$ over the finite inputs of (1) with $m\ge N$ and $`D S_m\le P`$. The latter comparison uses only integers. It is enough to stop as soon as the threshold is crossed, by monotonicity. Set $\tau'=(\ln 2)/D$. For all sufficiently large $i$,

~~~math
       \ln\frac{\tau'}{\min(\tau',h_{2^{i-l(i)}})}-O(i^{-4})
           \le \ln Q_i\le\ln\frac{\tau'}{\min(\tau',h_{2^i})},
                       \qquad l(i)=\lceil 8\log_2 i\rceil .           \tag{5}
~~~

The upper bound follows from (2). For the lower bound, when the earlier minimum $`H=h_{2^{i-l(i)}}`$ is below $\tau'$, use a unit attaining it at degree $d\le N/i^8$ and the [same prime realization as in the four tests](one-abel-sum-for-two-binary-counts-and-two-determinant-tests.md#lower-bounds-on-all-four-ratios). Take $m=\lfloor(P/D-N/i^6)/H\rfloor$. Since $H\gg i^{-3}$ this is $O(Ni^3)$. The log count is at most $mH+O(d\ln m)\le P/D$ by norm packing and reduction for large $i$. If $`m<N`$ the default ratio already suffices. This proves (5).

Thus all [Abel and density conclusions](one-abel-sum-for-two-binary-counts-and-two-determinant-tests.md#abelian-comparison-and-a-tauberian-converse) hold with $`Q_i`$ and $\tau'$ in place of $`R_i`$ and $\tau$. To switch freely among all five inputs, replace the original four ratios by $`\max(1,R_i/2^{10})`$. This applies the same increasing truncation to both sides of their comparison.
