# A square root rank bound at the first change of slope

Let $z$ be a nontorsion algebraic unit and let $j\ge1$. Define the relation lattice
~~~math
       \Lambda_j(z)=\left\{a\in\mathbb Z^j:
                            \sum_{i=0}^{j-1}a_i z^i=0\right\}.
~~~
The same notation applies in a prime field for $z=x\in\mathbb F_p^\times$. In that case assume $1\le j\le n=\lceil\log_2 p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$.

Let $\det A$ be the covolume of an integer lattice $A$ in its span, $\det 0=1$, and write $h(A)$ for its rank. When the kernel is nonzero put
~~~math
          \lambda=\min_{0\ne A\subseteq\Lambda_j(z)}
                                \frac{\ln\det A}{h(A)} .
~~~
The minimizing lattices are the nonzero lattices tying with zero at the first change of slope of $\min_A((j-h(A))t+\ln\det A)$ as $t$ increases from zero.

**Theorem.** Every lattice $M$ attaining $\lambda$, of rank $h>0$, satisfies
~~~math
            \ln\det M\gg \sqrt{h\ln(2h)}.                               \tag{1}
~~~
Equivalently, at sufficiently small $\lambda$,
~~~math
               h\gg\lambda^{-2}\ln(1/\lambda).                          \tag{2}
~~~
All constants are absolute. In particular if $A$ has as rows a basis of such a minimizing lattice, the sum of the squared maximal minors of $A$ is at least $\exp(c\sqrt{h\ln(2h)})$ for an absolute $c>0$.

**Near minimizers.** More generally, let $M$ be any nonzero sublattice of the same kernel and write $\varepsilon=\ln\det M-\lambda h(M)$. If $\lambda+\varepsilon\le1/200$, then
~~~math
             h(M)\gg\frac{\ln(1/\lambda)}{\lambda(\lambda+\varepsilon)} .
                                                                         \tag{2a}
~~~
In particular the bound (2) holds up to a constant factor for every lattice whose log determinant is within $\lambda$ of the minimum slope times its rank.

This improves the [rank exponent $2/5$ for a first minimizer](power-bounds-for-the-rank-at-the-first-change-of-slope.md). We use the procedure of intersecting translates from that argument. The decisive codimension here is measured **immediately before the last progression is taken**. That progression alone forces independent coordinates there, while every previous step supplies disjoint copies. A deletion argument keeps the logarithm even when the intermediate lattice has small positive excess.

## Reduction to algebraic units

By Cauchy–Binet squared covolumes are integers, so the minimum exists. Covolume one would give a unique nonzero maximal minor, equal to $\pm1$, and every column outside that minor would vanish by Cramer's rule. The lattice would contain a coordinate vector, which is impossible. In particular $\lambda>0$ and we need only consider sufficiently small $\lambda$.

For the prime field we use the following consequence of the [exact transfer theorem (2) and first change estimate (10)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). For sufficiently large primes and sufficiently small $\lambda$, the same kernel minimum $\lambda$ is attained at a nontorsion algebraic unit $\alpha$ by the same minimizing lattices. Indeed the minimum slope at width $n$ is at most $\lambda$ by zero padding. With $u=\ln\sqrt2$, estimate (10) bounds the minimum of $((n-h(A))u+\ln\det A)/n$ by $O(\lambda)$ there. Thus (2) of that theorem identifies the minimum values and all minimizers on the first $j$ coordinates at thresholds from zero through $u$ with the corresponding ones at $\alpha$.

The nearly minimizing $M$ in (2a) also consists of relations at $\alpha$. Let $B$ be a minimizing lattice at threshold $u$. Projecting $M$ off the span of $B$ gives a lattice of some rank $r$. Its covolume is at most $\exp(\lambda r+\varepsilon)$, since the kernel of this projection on $M$ has log determinant at least $\lambda(h(M)-r)$ and the projection contracts the orthogonal quotient. On the other hand the projected lattice has covolume at least $\exp(ur)$ by optimality of $B$. Indeed adjoining $M$ to $B$ increases rank by $r$ and multiplies its determinant by at most that covolume. Therefore $r=0$, so $M$ is contained in the rational span of $B$ and vanishes at $\alpha$. The finitely many smaller primes have $\lambda$ bounded below since $h(M)\le n$ and $\det M\ge\sqrt2$ for every nonzero lattice. In the native case put $\alpha=z$. From now on all relations are at $\alpha$.

## Independence on short progressions

Write $H(\gamma)$ for log Mahler measure. We have
~~~math
               H(\alpha)\le\lambda,\qquad
               [\mathbb Q(\alpha^s):\mathbb Q]>\frac{1}{100\lambda}
                            \qquad(s=1,2,\ldots).                       \tag{3}
~~~
For the first inequality put a basis of any lattice attaining $\lambda$ in integer echelon form with increasing highest nonzero positions. Gram–Schmidt preserves each leading coefficient and divisibility over the reals by the monic minimal polynomial of $\alpha$. Thus each orthogonalized vector has norm at least $\exp H(\alpha)$ by Jensen and Parseval, since its quotient polynomial has a leading coefficient of magnitude at least one.

For the second inequality we give an elementary degree estimate. If $\gamma$ is a nontorsion algebraic unit of degree $D$ with minimal polynomial $P$, choose a prime $4D<l<8D$ by Bertrand's postulate. Then $\gamma^l$ has degree $D$. Indeed a relative degree $a=[\mathbb Q(\gamma):\mathbb Q(\gamma^l)]$ greater than one would be less than $l$. The norm of $\gamma$ would have $l$-th power $(\gamma^l)^a$, so Bézout supplies an $l$-th root of $\gamma^l$ in $\mathbb Q(\gamma^l)$. Dividing $\gamma$ by that root gives a primitive $l$-th root of unity in $\mathbb Q(\gamma)$, impossible since $l-1>D$.

The minimal polynomial $P_l$ of $\gamma^l$ is congruent to $P$ modulo $l$ by Frobenius on the elementary symmetric functions. It is distinct from $P$ by the largest conjugate modulus, which exceeds one by Kronecker's theorem. Thus $l^D$ divides their nonzero resultant, by evaluating $P_l$ at $\gamma$ and taking the norm. The Vandermonde determinant on the roots of $P P_l$ has absolute value at least this absolute resultant since the absolute discriminants of $P$ and $P_l$ are each at least one. Hadamard's inequality on the rows gives
~~~math
        l^D\le (2D)^D \exp\big((2D-1)(1+l)H(\gamma)\big).
~~~
Consequently $H(\gamma)\ge(\ln 2)/(18D)>1/(100D)$.

Now take $\gamma$ to be the norm of $\alpha$ to $\mathbb Q(\alpha^s)$. It is a nontorsion unit since $\gamma^s$ is a positive power of $\alpha^s$. Grouping the conjugates of $\alpha$ over embeddings of the smaller field and using subadditivity of $\ln^+$ under products gives $H(\gamma)\le H(\alpha)$. As $\deg\gamma\le[\mathbb Q(\alpha^s):\mathbb Q]$, this proves (3).

In particular any arithmetic progression of at most $1/(100\lambda)$ positions gives rationally independent powers of $\alpha$, by dividing out the first power and using (3).

## The codimension of a lattice of small excess

For $A\subseteq\Lambda_j(\alpha)$ put
~~~math
         e(A)=\ln\det A-\lambda h(A)\ge0,\qquad
         S(A)=\{i:\text{some row in } A\text{ is nonzero at }i\}.
~~~
Use $k(A)=|S(A)|-h(A)$, the codimension inside the active coordinates. If $A\ne0$, then $k(A)\ge1$ by evaluation. We claim that whenever $e(A)+\lambda\le1/100$,
~~~math
                    k(A)\ln(1/(4\lambda))\le2\ln\det A.                \tag{4}
~~~

At an active coordinate $i$ let $A'$ be the kernel of that coordinate on $A$, and let $p_i$ be the length of the projection of the coordinate vector onto $`\mathop{\mathrm{span}}_{\mathbb R}A`$. If the image of the coordinate on $A$ is $b\mathbb Z$, $b>0$, the orthogonal quotient by $A'$ has length $b/p_i$. Hence
~~~math
          e(A')=e(A)+\lambda+\ln p_i-\ln b,\qquad
                     p_i\ge e^{-e(A)-\lambda}.                         \tag{5}
~~~
The deletion leaves every other active coordinate active. Otherwise two active coordinate functionals would be proportional on the span. Their projections would be collinear with squared lengths summing to more than one, contradicting Bessel's inequality. Thus the deletion preserves $k(A)$.

Whenever $1-p_i^2>4\lambda$, perform that deletion. Since $\ln p_i\le-(1-p_i^2)/2$, the excess decreases by at least $\lambda$ and the determinant does not increase. In particular the hypothesis persists. At termination the new lattice has the original active codimension $k$ and all complementary coordinate projections in the remaining active space have length at most $2\sqrt\lambda$. They generate a lattice of determinant at least $1/\det A$. Indeed complete a basis of the saturation of the new lattice in its active integer lattice to a unimodular basis and project off its span. The determinant of that saturation is no larger than $\det A$. Choose $k$ independent projected coordinate vectors. Hadamard's inequality gives $1/\det A\le(2\sqrt\lambda)^k$, proving (4).

## Intersecting translates and keeping their positions

For $A,B$ in the same relation lattice write $V,W$ for their real spans and $U=V\cap W$. The intersection lattice spans $U$ by rationality. Put $J$ equal to the volume factor of the orthogonal projection from $W\ominus U$ onto its image in $V^\perp$. Then
~~~math
      e(A+B)+e(A\cap B)=e(A)+e(B)+\ln J\le e(A)+e(B).                   \tag{6}
~~~
Indeed $B_0=B\cap U$ enlarges $A$ by the index $[B_0:A\cap B]$. Projecting the rest of $B$ off $U$ gives covolume $\det B/\det B_0$, then projecting off $V$ multiplies it by $J$. Multiplying the covolumes and using rank addition gives (6).

If $e(A)+\lambda,e(B)+\lambda\le1/100$ then
~~~math
                    S(A\cap B)=S(A)\cap S(B).                           \tag{7}
~~~
In fact if a common coordinate is missing from the left side, its unit vector is perpendicular to $U$. Its normalized projections on $V$ and $W$ lie in $V\ominus U$ and $W\ominus U$, respectively. Each has inner product at least $e^{-1/100}$ with the coordinate vector by (5). Their mutual inner product is at least $2e^{-2/100}-1>0.95$. Therefore the projection defining $J$ shortens some unit vector to length less than $1/2$. Completing that vector to an orthonormal basis gives $J<1/2$, whereas (6) and nonnegative excess give $J\ge e^{-2/100}$.

Suppose $A$ is nonzero with support $S=S(A)$ and $s$ the smallest distance between two of its positions. Start with $A_0=A$. Delete the largest active position of $A_i$, shift the remaining lattice by $s$ to the right, and intersect it with $A$ to obtain $A_{i+1}$. The shift fits in the width since the support before deletion lies in $S$. It preserves covolume and relations. Whenever $q\ge2$ satisfies $q(e(A)+\lambda)\le 1/100$ and $S$ contains a progression of length $q$ and step $s$, we have for $0\le i<q$
~~~math
 \begin{aligned}
       S(A_i)&=\{z:z,z-s,\ldots,z-is\in S\},
       \\ e(A_i)+\lambda&\le(i+1)(e(A)+\lambda).
 \end{aligned} \tag{8}
~~~
Indeed (5) bounds the excess increase of the deletion by $\lambda$, so the shifted lattice satisfies the hypotheses of (7) for each required step, and (6) gives the next excess bound. The deleted maximum cannot be needed in the next support. If $z,z-s,\ldots,z-(i+1)s\in S$, both $z$ and $z-s$ belong to $S(A_i)$, so $z-s$ survives deletion. Conversely the support intersection forces the full sequence of positions. This proves (8).

## Use the codimension before the last step

For (2a) put $\eta=\lambda+\varepsilon\le1/200$, including $\eta=\lambda$ for (2). Initialize $A=M$ and $P=1$. While $P\le1/(200\eta)$ take the smallest gap $s$ of the current support, and let $q$ be the smaller of the maximum length of a progression with this step in the support and
~~~math
                         \left\lfloor\frac1{100\eta P}\right\rfloor .
~~~
The length is at least two since every nonzero relation uses at least two positions. Replace $A$ by $A_{q-1}$ of (8) and multiply $P$ by $q$. At every stage the lattice is nonzero and $e(A)+\lambda\le P\eta\le1/100$. The process terminates because $P$ at least doubles. At any step other than the last the progression length is maximal, since reaching the integer cap would end the process. Distinct progressions of maximal length at the same step are disjoint. If they met, their union would contain a longer one. By (8) every new active position is the endpoint of one of these progressions. Thus at each nonfinal step the old support has size at least $q$ times the new one.

Now let $A,P$ denote the lattice and product immediately **before** the last step of length $q$, so
~~~math
           |S(M)|\ge P|S(A)|,\qquad
                      \frac1{200\eta}\lt Pq\le\frac1{100\eta}.
~~~
The support of $A$ contains the progression of length $q$. By (3) its powers are independent, so $k(A)\ge q$. Indeed the rational span of the rows of $A$ is contained in the kernel of evaluation on its active coordinates, and that map has rank at least $q$. By (4),
~~~math
      \lambda h(A)+1/100\ge\ln\det A
                         \ge\tfrac q2\ln(1/(4\lambda)).
~~~
Therefore $|S(M)|\ge P h(A)\gg Pq\ln(1/\lambda)/\lambda$. Applying (4) also to $M$ gives $|S(M)|\le2h(M)$ for sufficiently small $\lambda$, since $h(M)\ge1$ and $\varepsilon\le1/200$. This proves (2a), including (2) at $\varepsilon=0$. For (1), if $\lambda\ge h^{-1/4}$ the result follows directly. Otherwise $\ln(1/\lambda)>\tfrac14\ln h$ and (2) gives (1), with bounded ranks covered by $\det M\ge\sqrt2$.

This argument applies to every lattice attaining the minimum slope on the full interval. It still allows that slope to tend to zero. A uniform positive slope would give the [linear bound on the logarithm of the sum of squared minors](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization).
