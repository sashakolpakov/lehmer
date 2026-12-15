# A finite degree test from binomial differences of subset-sum minima

Let $Y_n(\alpha)$ count the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{n-1}$, where $\alpha$ ranges over nontorsion algebraic units. Set $b_0=1$, and form the integers

~~~math
 b_n=\min_\alpha Y_n(\alpha),\qquad
 e_n=\sum_{j=0}^n(-1)^{n-j}\binom nj b_j .
~~~

**A proved bound $\limsup |e_n|^{1/n}\le K$ with an explicit $K<2$ gives a computable $L_K>1$ such that $b_n\ge L_K^n$ for every $n$ and $M(\alpha)\ge L_K$ for every nontorsion algebraic unit.** The calculation isolates the roots of a single integer polynomial constructed from $K$. Its margin applies at every degree of the original units. If their support-rate infimum is zero, then $\limsup |e_n|^{1/n}=2$ exactly. An exponential saving below two for these binomial differences remains open.

## The integer sequence and its lower growth

Each $b_n$ is a finite calculation. Include the collision-free value $2^n$. Factor the nonzero polynomials of degree below $n$ with coefficients in $`\{-1,0,1\}`$ after removing powers of $X$. For each noncyclotomic irreducible factor count the different binary polynomial remainders modulo that factor. Take the least of the resulting values. A collision gives one of these factors, and every factor considered is a unit polynomial up to sign.

At fixed $\alpha$, concatenation gives $Y_{n+m}(\alpha)\le Y_n(\alpha)Y_m(\alpha)$. Thus $s(\alpha)=\lim_n n^{-1}\log Y_n(\alpha)=\inf_n n^{-1}\log Y_n(\alpha)$. Put $`s_*=\inf_\alpha s(\alpha)`$ and $`L=e^{s_*}`$. Every $b_n\ge L^n$, and comparing to each fixed $\alpha$ gives $b_n^{1/n}\to L$. In addition $s(\alpha)\le\log M(\alpha)$. Indeed in the Minkowski embedding the sums lie in the lattice $\mathbb Z[\alpha]$ and in a box with each conjugate coordinate bounded by $n\max(1,|\sigma\alpha|)^n$. Enlarging the box by a fixed fundamental cell gives $Y_n(\alpha)\le C_\alpha(1+n)^{[\mathbb Q(\alpha):\mathbb Q]}M(\alpha)^n$, with complex coordinates counted twice. [Finite cyclic realization of the same limiting rate](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md)

For every fixed integer $r\ge2$, the sequence $b_n$ eventually grows faster than $n^{r-1}$. For units of degree at least $r$, split the powers into $v=\lfloor n/r\rfloor$ disjoint blocks of $r$ independent vectors over $\mathbb Q$. After $i<r$ independent selections, each block supplies at least $r-i$ vectors outside their span. Counting ordered choices and dividing by the factorial gives at least $\binom ri v^i$ independent index sets of size $i$. The number of distinct subset sums is at least the number of independent index sets. For this last assertion delete a nonzero vector and project along its rational line. Adding the vector back gains an endpoint on every occupied line, which gives the claim by deletion and contraction. Thus $Y_n\ge(1+v)^r$. For degrees below $r$ there is a uniform expanding conjugate modulus $>1+\delta_r$. Indeed the units with $M\le2$ have finitely many possible minimal polynomials by the coefficient bound, and a nontorsion unit has an expanding conjugate by Kronecker's theorem. For $M>2$ the house is at least $2^{1/r}$. Choose $t_r$ with $(1+\delta_r)^{t_r}\ge2$. Subset sums on every $`t_r`$th power are distinct, since the largest differing term dominates the sum of all preceding terms at that conjugate. This gives an exponential lower bound in the bounded-degree case. [Counting independent power subsets](../2026-12-11/how-binary-support-controls-the-directed-and-undirected-additive-diameters.md)

## A polynomial that contracts the intersection of two disks

Choose rational $K'$ with $K<K'<2$. There exist rational $1<\lambda<2$, rational $0<q<1$ and a monic $Q\in\mathbb Q[X]$ of positive degree $m$ such that

~~~math
 |Q(z)|\le q \qquad (z\in E),\qquad
 E=\{z:\ |z|\le\lambda,\ |z-1|\le K'\}.                           \tag{1}
~~~

To see existence first set $\lambda=1$. On the surviving unit-circle arc the real coordinate $u=z+z^{-1}$ belongs to $[2-(K')^2,2]$. The monic scaled Chebyshev polynomial $C_a$ of degree $a\ge1$ on this interval has rational coefficients and supremum $2((K')^2/4)^a$. This follows from $T_a(\cos t)=\cos(at)$ and the leading coefficient $2^{a-1}$. Choose $a$ making the supremum less than one. The polynomial $z^a C_a(z+z^{-1})$ is monic of degree $2a$ and has modulus less than one on that arc. By compactness the same strict inequality holds on a neighborhood of the arc in the unit-disk lens. The rest of the lens lies in $|z|\le1-\delta$ for some $\delta>0$. Multiplying by a sufficiently large power of $z$ makes the supremum less than one on the entire lens. Compactness preserves the strict inequality on increasing $\lambda$ slightly. To calculate a certificate, enumerate rational $\lambda,q$ and monic rational polynomials and test (1) by real polynomial quantifier elimination in $\Re z,\Im z$. The construction proves termination.

One can find a nonzero integer polynomial $U$ with $|U|\le1/2$ on $E$. Put $A=\lambda^{m-1}$ and $S_D=\sum_{j=0}^{D-1}\lfloor j/m\rfloor$. In the monic basis $\phi_j=z^{j\bmod m}Q(z)^{\lfloor j/m\rfloor}$, $0\le j\le N$, the lattice of ordinary integer polynomials through degree $N$ has covolume one by triangularity. Consider the symmetric box of coefficient vectors

~~~math
 |c_j|\le\frac1{2(N+1)Aq^{\lfloor j/m\rfloor}} .
~~~

Its volume exceeds $2^{N+1}$ at large $N$, since $q^{-S_{N+1}}$ grows faster than $(2(N+1)A)^{N+1}$. Minkowski’s convex body theorem gives a nonzero lattice point. Indeed the half-sized box has volume greater than one, so two distinct points have the same image modulo the covolume-one lattice, and their difference lies in the full box. Its polynomial $U=\sum c_j\phi_j$ has supremum at most $1/2$ by the triangle inequality. Hence enumerating integer polynomials and testing this supremum over $E$ terminates. Such a polynomial has positive degree since a nonzero integer constant has magnitude at least one.

## The two expansions determine a finite list of poles

It suffices to consider $L<\lambda$. At infinity the two expansions of the same function are

~~~math
 F(z)=\sum_{n\ge0}\frac{b_n}{z^{n+1}}
     =\sum_{n\ge0}\frac{e_n}{(z-1)^{n+1}} .
~~~

Indeed expansion of $z^{-j-1}$ in inverse powers of $z-1$ gives $(-1)^{n-j}\binom nj$ at order $n+1$. The series converge respectively on $|z|>L$ and $|z-1|>K$. Their overlap is connected, as the exterior of two disks, and the expansions agree there by analytic continuation. This defines $F$ on their union. The boundary $\Gamma$ of $E$ is a positively oriented piecewise-circular contour lying in that union, since $L<\lambda$ and $K<K'$.

Let $\Lambda(z^j)=b_j$ and extend by linearity. Deforming a large circle to $\Gamma$ gives $`\Lambda(W)=\int_\Gamma W(z)F(z)\,dz/(2\pi i)`$. Write $C_\Gamma=\mathop{\mathrm{length}}(\Gamma)\sup_\Gamma|F|/(2\pi)$. For $0\le j<\deg U$, all $\Lambda(z^j U^k)$ are integers of modulus at most $C_\Gamma\lambda^j 2^{-k}$. Thus there is a common $k_0$ beyond which they all vanish. Every rational polynomial is a rational linear combination of the $z^j U^r$ with $0\le j<\deg U$ and $r\ge0$, since there is one of each degree with nonzero leading coefficient. It follows that $\Lambda(z^v U^{k_0})=0$ for every $v\ge0$. This gives a constant-coefficient recurrence for $b_n$ whose characteristic polynomial is $U^{k_0}$. In particular every pole is a root of $U$.

If every pole had modulus at most one, partial fractions would bound $b_n$ by a polynomial, contradicting its lower growth. Thus some pole has modulus greater than one. The largest pole modulus is $L$, by the radius of the series at infinity. In both cases ($L<\lambda$ or $L\ge\lambda$) take $L_K$ equal to the minimum of $\lambda$ and the moduli above one of the roots of this single $U$, omitting the latter set if it is empty. Finding $U$, isolating its roots and comparing their moduli are finite procedures depending only on $K$. The unknown integer $k_0$ affects only pole multiplicities, which do not enter the margin.

Finally, if $`s_*=0`$ then $b_n^{1/n}\to1$. For each $v>1$ there is $C_v$ with $b_j\le C_v v^j$, so $|e_n|\le C_v(1+v)^n$. Sending $v$ to one gives the upper bound two. If the upper limit were strictly below two, the preceding theorem would give a positive margin. Thus two is the exact exponential base in the zero-gap case.

## One residue class of differences suffices

Fix integers $a\ge2$ and $0\le r<a$. A proved $\limsup_{n\to\infty,\ n\equiv r\bmod a}|e_n|^{1/n}\le K<2$ already gives a computable $L_{K,a}>1$ with the same conclusions. In particular a zero support rate requires upper limit two **on every arithmetic progression**. [An explicit certificate at seven fourths](a-one-percent-gap-from-binomial-differences.md)

Write $\omega=e^{2\pi i/a}$ and $w=z-1$. The filtered series and its identity near infinity are

~~~math
 F_r(w)=\sum_{n\equiv r\bmod a}\frac{e_n}{w^{n+1}}
       =\frac1a\sum_{j=0}^{a-1}\omega^{j(r+1)}F(1+\omega^j w).
~~~

The hypothesis makes $F_r$ holomorphic on $|w|>K$. At the point $w=-2$ each rotated point $1-2\omega^j$ for $1\le j<a$ has squared modulus $1+8\sin^2(\pi j/a)>1$. Choose rationals $\max(K,1)<\tau<2$ and $1<\lambda_0<2$ so that

~~~math
 |z|\le\lambda_0,\quad |z-1|\ge\tau
 \quad\Longrightarrow\quad
 |1+\omega^j(z-1)|>\lambda_0\quad (1\le j\lt a).                       \tag{2}
~~~

Such choices exist: as $\lambda_0\downarrow1$ and $\tau\uparrow2$, the compact sets on the left shrink to $`\{-1\}`$. Each of the finitely many strict inequalities holds there with a positive margin. Testing (2) for enumerated rationals is effective since the coordinates of $\omega$ are real algebraic.

Choose $K'$ strictly between $\tau$ and two and construct the contracting integer polynomial on $E$ as before, requiring $1<\lambda<\lambda_0$. Assume $L<\lambda$. Where $|w|>\tau$ and all rotated points with $j\ne0$ have modulus above $L$, the filtered identity solves for $F(1+w)$ using $a F_r(w)$ and the other $a-1$ known values. It agrees with the original Laurent series wherever $|1+w|>L$ on this domain. Indeed each such point connects to infinity along the ray $w\mapsto tw$ for $t\ge1$, since every $|1+t\omega^j w|$ increases when $|w|>1$. This proves agreement by analytic continuation from infinity. By (2) the new expression covers the part of $|z|\le\lambda$ with $|z-1|\ge K'$, including a neighborhood of its boundary. Together with the original series it supplies the same holomorphic function outside $E$ and on the contour $\Gamma$. The integer recurrence and finite root calculation now apply. When the support rate is zero the previous all-index upper bound of two applies on each progression, and this criterion rules out any smaller upper limit there.

## A translated center that works for the plastic number

Take $c=(18+25i)/41$ and define $e_n(c)=\sum_{j=0}^n\binom nj(-c)^{n-j}b_j$. The bound $\limsup |e_n(c)|^{1/n}\le7/4$ also implies an effective positive gap. The corresponding estimate holds for the entire ordinary support sequence of the plastic number by an exact radius test on its rational generating function. The estimate for the full minima is open. [Explicit pole calculation](the-exact-complex-poles-of-the-plastic-subset-count.md)

Here is the change to the proof. Write $a=|c|$, $v=c/a$. Choose rational $K'$ between $7/4$ and $1+a$. Since the $b_n$ are real, the expansions at $c$ and $\bar c$ give holomorphic continuation to the exteriors of both shifted disks of radius $K'$. They agree with the original series and with each other on overlaps, by continuation from infinity in the connected exterior of each pair of disks. Intersect the original disk with both shifted disks to obtain a set invariant under conjugation.

On $|z|=1$ with $|z-c|\le K'$, the variable $t=z/v+v/z$ lies in $[(1+a^2-(K')^2)/a,2]$, an interval of length strictly less than four. Use the monic Chebyshev polynomial on this interval and the rotation $z/v$ as before, multiplying by a unit scalar to make the polynomial monic. A power of $z$ again gives a strict contraction on the unit-disk lens. On the intersection with the reflected lens, the product with its coefficientwise conjugate is real, monic and strictly contracting. Approximate its lower coefficients by rationals and enlarge the original disk slightly. Both operations preserve strict contraction by compactness. All three disks have real algebraic defining inequalities, so the search and subsequent root isolation are effective. The integer-polynomial and contour arguments now apply without any change to the integer sequence $b_n$. The resulting effective margin at this complex center may differ from the explicit one-percent margin at center one.
