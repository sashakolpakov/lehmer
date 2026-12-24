# The cost of splitting a binary sumset at every prime

## A bound for all partitions at once

For a list of $n$ elements of an additive group let $`A_I`$ denote the set of subset sums on positions $I\subseteq [0,n)$, including the empty sum. Put $`S_I=\ln|A_I|`$, $`S=S_{[0,n)}`$, $s=S/n$, and define the cost of making $r$ disjoint readings by

~~~math
             P_r=S-\max_{I_1,\ldots,I_r\ \mathrm{disjoint}}
                                      \min_{1\le j\le r} S_{I_j}.
~~~

We allow empty parts. Adding unused positions to a part can only increase its count.

**Theorem.** Take the powers $1,x,\ldots,x^{n-1}$ at an odd prime $p$, with $`n=\lceil\log_2 p\rceil`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. For $s$ sufficiently small there is a positive integer $D\ll S/\ln(1/s)$ such that for **every** disjoint family and every $1\le r\le \lfloor n/D\rfloor+1$,

~~~math
 \boxed{\displaystyle
     \ln\sum_{j=1}^r\exp\big((S_{I_j}-S)/D\big)
           \le \delta+\frac{(r-1)(S+\delta D)}{D\lfloor n/D\rfloor},
           \qquad \delta=\exp(-10^{-8}\ln(1/s)/s).}                 \tag{1}
~~~

In particular

~~~math
                         P_r\ge D(\ln r-O(rs+\delta)).             \tag{2}
~~~

The dimension is that of a single integral polynomial quotient approximating all the readings. In the power basis of a fixed algebraic unit one may take its actual degree and $\delta=0$ for every $n$ at least that degree, with no hypothesis on $s$. The [reverse bound at fixed units](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md) is sharp up to $o(D)$ in a small-measure limit.

## Spending one basis per addition

First let the list lie in a rank-$`D`$ lattice and contain $m$ disjoint lattice bases. For $1\le r\le m+1$ we show

~~~math
          \ln\sum_{j=1}^r\exp\big((S_{I_j}-S)/D\big)
                           \le\frac{(r-1)S}{mD}.                    \tag{3}
~~~

For each part put the uniform distribution on the lexicographically least binary representative of each of its sums. Every restriction of these representatives has distinct sums for distinct restricted patterns. Otherwise substitute a smaller restricted pattern in a representative realizing the larger one. Choose $r-1$ bases uniformly without replacement and delete their sites from all parts, leaving $`I'_j`$. By the entropy chain rule,

~~~math
                 \mathbb E(S_{I_j}-S_{I'_j})
                       \le \frac{r-1}{m}S_{I_j}.
~~~

Indeed the entropy of the retained coordinates is at most $`S_{I'_j}`$ by the restriction observation. It is at least the sum, over retained coordinates, of the original conditional entropies given all earlier coordinates, as conditioning on fewer can only increase entropy. Each coordinate is deleted with probability at most $(r-1)/m$.

For any nonempty finite lattice sets $U,V$ and the binary cube $C$ on a lattice basis,

~~~math
             |U+V+C|^{1/D}\ge |U|^{1/D}+|V|^{1/D}.
~~~

Thicken each set by the same half-open basis cell and apply Brunn–Minkowski. The sum of two cells is the union of its translates by $C$. This is the [basis form of the addition estimate](../2026-12-18/a-brunn-minkowski-deficit-for-interleaved-binary-powers.md#addition-with-independent-binary-steps). Add the trimmed readings in order, spending one deleted cube at each addition. The result lies in the original sumset, so for every deletion

~~~math
                      e^{S/D}\ge\sum_j e^{S_{I'_j}/D}.
~~~

Take expectations and use convexity of the exponential and $`S_{I_j}\le S`$. This proves (3). In a quotient by a monic degree-$`D`$ polynomial with unit constant coefficient, each consecutive block of $D$ powers is a lattice basis, so $m=\lfloor n/D\rfloor$ works.

## One polynomial for all the masks

Put $L=\ln(1/s)$. We construct a monic $G\in\mathbb Z[X]$ with $G(0)=\pm1$, $G(x)=0\bmod p$ and $D=\deg G$ in the stated range such that the readings of the powers of $X$ in $\mathbb Z[X]/(G)$ satisfy

~~~math
                       S_I\le S_I(G)\le S_I+\delta D                \tag{4}
~~~

simultaneously for all masks. For width $w$ let $`\Lambda_w`$ be the integral kernel of evaluation at $x$ modulo $p$. Use the greatest-rank minimizer in

~~~math
       B_v(w)=\min_{M\subseteq\Lambda_w}
             \big(\ln\det M+v(w-\mathop{\mathrm{rank}}M)\big)
~~~

and let $`k_v(w)`$ be its codimension in $\mathbb R^w$. The determinant is the Euclidean covolume in the span. At $u=\ln\sqrt2$ the [profile bounds (1) and (7)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) imply

~~~math
           B_u(n)\le48S,\qquad k_u(w)\le384S/L\quad(w\ge n).
~~~

Indeed $`\ln(n/B_u(n))\ge L/2`$ for small $s$. The same codimension bound holds for $v\ge u$ by nesting. At $`v_0=10^{-7}L/s`$, the tangent bound at width $2n$ and subadditivity in width give

~~~math
                B_{v_0}(2n)\le 2B_u(n)+(v_0-u)k_u(2n)\le96S+384\cdot10^{-7}n<0.001n.
~~~

There is some $`v\ge v_0`$ such that

~~~math
         B_v(2n)<0.002n,\qquad 200nv e^{-2v}\le e^{-v/2}k_v(2n).
                                                                    \tag{5}
~~~

Indeed $`B_v(2n)`$ is continuous piecewise affine with right derivative $`k_v(2n)`$, eventually equal in value to $\ln p$. If the second inequality failed up to the first value $0.002n$, the total increase would be at most $`200n\int_{v_0}^\infty t e^{-3t/2}\,dt=o(n)`$, a contradiction.

Fix such a $v$. The profile is nondecreasing in width, so on $[n,2n]$ the minimizing lattices are saturated in the ambient integer lattices and the codimensions are positive. They are less than $n/2$ and decrease weakly by the [shift and saturation argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). At some consecutive widths $w,w+1$ they agree, with value $D$. The same argument gives a primitive polynomial $G$ of degree $D$, nonzero at zero, vanishing at $x$ modulo $p$, whose first $w-D$ shifts span the minimizing lattice at $w$.

The [Gaussian count inside one residue, (4)](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#how-many-remainders-can-one-residue-contain) bounds the log number of different remainders in one binary fiber by $200nv e^{-2v}$. Here one may first use the quotient by $G$ over the rationals. Pad to width $w$ and project differences off the minimizing span. Distinct rational remainders have distinct projections, which is all that the count uses. Now (5) bounds this loss by $\delta D$ since $`k_v(2n)\le D`$. In particular $`S+\delta D<n\ln2`$. Two distinct binary words have the same rational remainder. Their difference, after removing an initial power of $X$, has both extreme coefficients equal to units and is divisible by $G$ in $\mathbb Z[X]$ by primitivity and $G(0)\ne0$. Thus $G$ can be made monic with unit constant term. Reduction at $x$ gives the other direction of (4), and the same fiber bound works on every mask by setting the unused bits to zero.

Apply (3) to this quotient and then use (4) to obtain (1). The smallest summand bounds the sum below after multiplication by $r$, giving (2).

## A consequence for all strides

Write $`S_n(y)`$ for the log count on $n$ consecutive powers of $y$. For each integer $q$ in the range of (1), use the residue classes modulo $q$ among the positions. An interval of $n$ powers of $x^q$ can be broken into pieces of their respective lengths. Each piece has the same count as the corresponding class, by multiplication by a nonzero scalar. Thus $`S_n(x^q)\le\sum_j S_{I_j}`$. Jensen's inequality in (1) gives

~~~math
           \frac{S_n(x^q)}q\le S-D\big(\ln q-O(qs+\delta)\big).
~~~

No coprimality between $q$ and the order or the dimension is used.
