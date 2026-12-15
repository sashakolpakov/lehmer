# A degree cutoff from projecting near-maximal prime frequencies

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $x\in\mathbb F_p^\times$ of order at least $n$. Denote by $F$ the proportion of frequencies $\xi\in\mathbb F_p$ for which

~~~math
       \left|\sum_{j=0}^{a-1} e^{2\pi i\xi x^j/p}\right|\ge a-1 .
~~~

Let $\tau$ be Lehmer's degree-ten Salem number. At **every** such prime and multiplier,

~~~math
                     F\le \tau^{-a}\qquad (512\le a\le860).
                     \tag{1}
~~~

At $a=512$, any violation of the stronger target $F\le(5/6)^a$ has a marked polynomial of degree at most 48. The corresponding ceiling at $a=1024$ is 86. The earlier ceilings at these widths were 68 and 108. The argument also bounds $F$ in terms of the actual real rank of the observed frequency vectors. The degree ceiling for unrestricted increasing $a$ still grows. [Earlier degree and measure bounds](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md) · [Exact endpoint checks](verify_projected_frequency_degree_cutoff.py)

## Counting short projected rows in a prime lattice

This step works at any width $a\ge2$ and any $x\ne0,1$. Write $\mathbf 1=(1,\ldots,1)$ and take the integer representatives $u_j$ of $x^j$ in $[0,p)$. At a counted frequency choose the mean argument $2\pi\theta$ of its sum. The centered lifts $v_j$ of $\xi u_j/p-\theta$ satisfy

~~~math
          \sum_{j\lt a}(1-\cos(2\pi v_j))\le1,\qquad
          |v_j|\le1/4,\qquad \sum_{j\lt a}v_j^2\le1/16 .
~~~

The last inequality uses $1-\cos(2\pi t)\ge16t^2$ on $[-1/4,1/4]$. Project off $\mathbf 1$ orthogonally by $\Pi$. The vector $w_\xi=\Pi v$ has norm at most $R=1/4$, has rational entries, and lies in

~~~math
           L=\Pi\mathbb Z^a+\mathbb Z\,\Pi u/p.
~~~

Different counted frequencies give different projected vectors. Equality would make $(\xi-\eta)(u_1-u_0)$ zero modulo $p$. Write $W$ for their real span, $r=\dim W$, and $D$ for the covolume of $(W+\mathbb R\mathbf 1)\cap\mathbb Z^a$ in its span. Then

~~~math
                F\le\frac{e^2(r+1)4^{-r}\sqrt a}{D}
                     \le e^2(r+1)^{3/2}4^{-r}.                   \tag{2}
~~~

Indeed $W\cap\Pi\mathbb Z^a$ is the projection of $(W+\mathbb R\mathbf 1)\cap\mathbb Z^a$ and has covolume $D/\sqrt a$, since the primitive kernel vector $\mathbf 1$ has length $\sqrt a$. Its index in $\Lambda=W\cap L$ is at most $p$. For $r>0$ choose $r$ independent observed rows and let their sublattice be $\Gamma$. Write $h_i$ for their Gram–Schmidt lengths, all at most $R$. For $t>0$ and $\Theta(z)=\sum_{j\in\mathbb Z}e^{-zj^2}$, summation on each translate of $\Gamma$ gives

~~~math
              F\le\frac{\sqrt a}{D}\,e^{tR^2}
                    \prod_{i=1}^r h_i\Theta(th_i^2).             \tag{3}
~~~

In detail, majorize the ball indicator by $`e^{tR^2}e^{-t\|w\|^2}`$. Sum successive integer coordinates in a Gram–Schmidt decomposition. A shifted one-dimensional Gaussian sum is maximal at zero by Poisson summation. The number of cosets is $\det\Gamma/\det\Lambda$ and $\det\Gamma=\prod h_i$. By Poisson summation $`h\Theta(th^2)=\sqrt{\pi/t}\,\Theta(\pi^2/(th^2))`$ increases with $h$. Set $tR^2=\log(r+1)$, and use $\Theta(\log(r+1))\le1+2/r$ to obtain the first bound in (2). If $r=0$ only the zero frequency is counted.

For the other bound let $k=a-r-1$. The orthogonal integer lattice of the preceding primitive lattice has the same covolume $D$, by the complementary maximal minors of their primitive bases. Every row in this orthogonal lattice has sum zero. Choose an integral basis with any nonsingular $k$-column minor. After normalizing those columns to the identity, the remaining columns form a matrix $B$ with $B\mathbf 1_{r+1}=-\mathbf 1_k$. Thus $\det(I+BB^{\mathsf T})\ge1+k/(r+1)=a/(r+1)$. Undoing the normalization multiplies the volume by the absolute value of a nonzero integer. This proves $D\ge\sqrt{a/(r+1)}$, including the zero-rank kernel.

## The cost of a marked polynomial

Suppose now $a\ge512$, and let $P$ be a monic irreducible nontorsion unit polynomial of degree $8\le d<a$ with $P(x)=0\bmod p$ and $M=M(P)<6/5$. Then $r\ge d$, and the bound from the observed rank becomes

~~~math
 F\le \frac{51}{50}\sqrt{r+1}
       \left(\frac{\pi e}{8d}\right)^{d/2}
       \left(\frac{\Theta(d/2)}4\right)^{r-d}
       M^{-(a-r-1)} .                                              \tag{4}
~~~

The right side is largest at $r=d$. Each additional dimension multiplies it by less than $1/3$, since $\Theta(d/2)\le1+2/(e^4-1)<26/25$ and $r\ge8$.

To find $d$ short independent rows put $q=\lfloor(p-1)^{1/d}\rfloor$. Partition $[0,1)^d$ into $q^d<p$ half-open boxes of side $1/q$. Two of the $p$ initial phase vectors fall in one box, giving a nonzero frequency and rational lifts $t_0,\ldots,t_{d-1}$ of magnitude at most $2p^{-1/d}$. Extend by the recurrence $P$ through $a+d$ positions. Its coefficient sum in absolute value is at most $2^d M<2^{d+1}$, so all these lifts have magnitude below $1/(100a^2)$. Indeed $\log_2 p>2^a-1$, $d\le a$, and $2^a-1>4a^2(a+1)$ throughout this range. Every one of the first $d$ length-$`a`$ shifts is counted, since its total cosine deficit about zero is at most $2\pi^2a/(100a^2)^2<1$. For each of them subtracting the mean angle causes no wrap, so its projected row is precisely the projection of the rational recurrence trajectory.

These trajectories span the entire $d$-dimensional real solution space on the width. The initial rational state is nonzero. Its first $d$ successive states are independent over the rationals since the companion has irreducible minimal polynomial $P$. Their determinant is therefore nonzero over the reals as well. Projection is injective on the solution space because $a\ge d+1$ and $P(1)\ne0$. Hence we may start the basis for (3) with these $d$ rows. Each such length $h_i$ is below $1/(100a^{3/2})$. Every other length is at most $R$.

The space $W+\mathbb R\mathbf1$ contains the solution space of $P$ as well as the constants. Thus each integer row in its orthogonal lattice is the coefficient vector of an integral multiple $P G$, with $G(1)=0$. This follows by division by the monic $P$ and testing the remainder against the freely chosen first $d$ terms of a recurrence. Replace each interior root factor $X-z$ of $P$ by $1-\overline z X$, keeping all other factors. The result $P_0$ has the same modulus on the circle and constant coefficient of modulus $M$. Parseval preserves the Gram matrix when basis rows $P G_i$ are replaced by $P_0G_i$. Choose an integer echelon basis of the cofactors at their first nonzero coefficients, with nonzero integer pivots. At those positions the transformed rows have a triangular minor of absolute value at least $M^k$. They still have sum zero. The same identity-column normalization as above now yields

~~~math
                     D\ge M^k\sqrt{a/(r+1)}.
~~~

Finally take $t=8d$ in (3). For a short length, Poisson summation gives $h_i\Theta(th_i^2)\le(1+1/(100a))\sqrt{\pi/t}$ since $\pi^2/(th_i^2)>201a$ and $e^y\ge1+y$. Every other factor is at most $\Theta(d/2)/4$. As $(1+1/(100a))^d<51/50$ and $tR^2=d/2$, this gives (4).

## The finite comparisons

For $0<c\le\log(6/5)$ a violation $F>e^{-ca}$ supplies such a marked polynomial with $\log M<c$ by the previously established obstruction (B2). It is reciprocal of even degree. Apply (4) at $r=d$. Discarding the height factor bounds $F^2$ by

~~~math
 U_d=(51/50)^2(d+1)
      \left(\frac{(355/113)(271829/100000)}{8d}\right)^d .
~~~

Here $355/113>\pi$ and $271829/100000>e$. The bound decreases for $d\ge8$, since $U_{d+1}/U_d\le ((d+2)/(d+1)) (355/113)(271829/100000)/(8(d+1))<1$. At width 512 the first even $d$ with $U_d<(5/6)^{2a}$ is 50, and at width 1024 it is 88. This proves the stated ceilings. [Marked-polynomial obstruction and its order and width hypotheses](../2026-12-14/near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

For (1) set $c=\log\tau$. A violation would give $M<\tau$, so the low-degree census forces $d\ge56$. If $56\le d\le64$ the conjugates must have pairwise nontorsion quotients. Otherwise group conjugates whose quotients are roots of unity. Each class has the same size at least two. Its product is a unit, and the products over the classes form one conjugacy orbit with exactly the same Mahler measure. Their degree is at most 32, contradicting the census. For these degrees the confluent discriminant estimate gives $H=\log M>0.03839$ at 56 and $H>0.03645$ from 58 through 64. At 66 and 68, Voutier gives $H>2/\log^3(3d)>0.01$. [Degree census, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872) · [Confluent estimate for degrees 56–64](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-bounds-in-degrees-at-least-56) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Use these rational height floors $h$ and $M\ge L=1+h+h^2/2+h^3/6$. For each of the seven even degrees from 56 through 68 the verifier checks

~~~math
         U_d(117629/100000)^{1720}\lt L^{2(860-d-1)} .
~~~

Each $L$ is below $117629/100000$, which is an upper bound for $\tau$. The comparison therefore holds at every smaller width with 860 replaced by $a$. For all $d\ge70$ use $U_d\le U_{70}$ and the same comparison with $d=70$, $L=1$. Consequently (4) excludes every candidate in (1). [Rational enclosure for Lehmer's number](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#an-upper-bound-from-lattice-volume-in-the-neutral-embeddings)
