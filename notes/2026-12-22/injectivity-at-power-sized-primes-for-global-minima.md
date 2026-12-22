# Injectivity at power-sized primes for global minima

## The criterion at the original width

For a monic integer polynomial $F$ with unit constant term, write $`d_F=\deg F`$, $`H_F=\ln M(F)`$ and $`E_F(v)`$ for the log volume of its first $v$ coefficient shifts minus $`vH_F`$. Use $`E_1(v)=0`$. Take an integer $n$ and $t\to0$, and a polynomial $G$ of this type with a nontorsion root. Put

~~~math
     D=d_G,\qquad h=H_G\lt t,\qquad
                 Y=n(t-h),\qquad \ell=\ln(1/t).
~~~

Suppose the following estimates hold with fixed implied constants, with the last estimate uniform over **all** monic integer polynomials $F$ of degree at most $D$ with unit constant term and a nontorsion root,

~~~math
 \begin{aligned}
         D\ell&\ll Y,
         \\ E_G(n)&\le Y+O(D+t^{0.03}Y),
         \\ E_F(n)&\ge n(t-H_F)-O(D+t^{0.03}Y).
 \end{aligned}                                                        \tag{1}
~~~

For example, the two comparisons are exact with zero errors if $G$ minimizes $`nH_F+E_F(n)`$ and $nt$ is that minimum. The lower comparison does not require that $F$ contain any particular root of $G$.

**Theorem.** Suppose in addition that $D\ell\ge t^{0.01}Y$. For sufficiently small $t$, at every prime

~~~math
                    t^{-1/4}\le q<4t^{-1/4}
~~~

the map $z\mapsto z^q$ is injective on the distinct nontorsion roots of $G$.

We use the [centering argument](../2026-12-21/the-global-minimum-and-collisions-at-small-primes.md#centering-one-multiplicity-level) with cap $n+D$. The shift count for $G$ remains $n$. In the rotation average a selected center is charged just once. The resulting mean error can be absorbed by the first powered layer whenever there is a collision.

## The powered layers

For such a prime $q$, let $`G_i`$ put at each nonzero $y$ the $`i`$th largest multiplicity in $G$ among the $q$ preimages of $y$, counting zeros. They are monic integral by Galois invariance and integrality of the roots, with unit constant terms. Write $`d_i=d_{G_i}`$. We have

~~~math
        \sum_i d_i=D,\qquad \sum_i H_{G_i}=qh,\qquad
                     w=\lfloor n/q^3\rfloor .
~~~

In particular $D\ll nt/\ell$ and $w/D\gg \ell t^{-1/4}$. For every layer,

~~~math
       d_i\ell\ll E_{G_i}(w),\qquad
                        E_{G_i}(2qn)\ll E_{G_i}(w).                   \tag{2}
~~~

Indeed for a nonconstant layer take $\lfloor t^{-1/8}\rfloor$ consecutive blocks of $`d_i`$ powers modulo $`G_i`$. They fit by the bound on $w/D$. The [block estimate](../2026-12-21/removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#width-bounds) gives log volume at least $`(d_i/2)\ln\lfloor t^{-1/8}\rfloor`$ at the total block width, and the linear term to subtract there is at most $`d_i t^{-1/8}qt=o(d_i)`$. Use monotonicity of the excess and then [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), since $`\ln(w/d_i)\gg\ell`$ and $\ln(2qn/w)=O(\ell)$. The same width comparison at $G$ from $n$ to $4q^2n$ gives $`E_G(4q^2n)\ll Y`$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials),

~~~math
         \sum_{i=1}^q E_{G_i}(2qn)
                        \le E_G(4q^2n)+Dqh\ll Y .                     \tag{3}
~~~

Suppose a collision occurs along a sequence, and let $r\ge2$ be the largest number of distinct nontorsion roots in one fiber. Each $`G_i`$ with $i\le r$ has a nontorsion root. Summing the lower estimate in (1) for these layers and using (3) gives

~~~math
            rnt\le nqh+O(Y)+O(r(D+t^{0.03}Y)).
~~~

As $D=o(Y)$, we cannot have $r=q$. Pass to a subsequence on which $Y/(nt)$ converges. If this limit is positive, then $q-r\gg q$ and

~~~math
                     E_{G_{r+1}}(2qn)\ll Y/q .                        \tag{4}
~~~

Here the constants can depend on the positive limit. Indeed $`G_{r+1},\ldots,G_{q-1}`$ are identical and purely cyclotomic. For a root of unity of order coprime to $q$, the preimages consist of one root of the same order and $q-1$ roots with order multiplied by $q$. For an order divisible by $q$, all preimages have that order multiplied by $q$. Hence the cyclotomic parts of all the interior layers are identical, giving (4) from (3).

## A center in each fiber with a strict gap

Put $`U_i=G_i(T^q)`$ and $`U=U_1`$, with $T$ the polynomial variable. Fix a primitive $`q`$th root $\zeta$. The label of a distinct root $z$ of $U$ is the vector

~~~math
       f(l)=\mathop{\mathrm{mult}}_G(\zeta^l z),
                                     \qquad l\in\mathbb Z/q .
~~~

Write $`s_i(f)`$ for its entries sorted in decreasing order, $`m_f=s_1(f)`$ and $`\delta_f=s_r(f)-s_{r+1}(f)`$. When $`\delta_f>0`$ the top $r$ positions are a unique set. Their mean in $\mathbb Z/q$ exists since $`1\le r<q`$. Let $`c_f`$ be $`\delta_f`$ at that mean and zero elsewhere, taking $`c_f=0`$ if there is no gap.

Give $z$ multiplicity $`c_f(0)`$ in a monic polynomial $B$. Rotating $z$ by $\zeta^l$ subtracts $l$ from the mean, so the construction selects one point per fiber with a strict gap. Galois acts by multiplication by a unit on the position labels. Thus $B$ is integral, with unit constant term, and it has a nontorsion root by the definition of $r$. Each of the top $r$ points has multiplicity at least $`\delta_f`$ and they all have the same modulus as the selected point. Consequently

~~~math
                    d_B\le D/r,\qquad H_B\le h/r.                    \tag{5}
~~~

For two labels, the real dot products satisfy

~~~math
     f\cdot g-c_f\cdot c_g
          \le \sum_i s_i(f)s_i(g)-\delta_f\delta_g,                   \tag{6}
~~~

with equality on the diagonal. To see this, decompose the vectors as sums of indicators of their top $i$ positions with weights $`s_i-s_{i+1}`$, extending the sorted lists by zero. Bound each intersection by the smaller cardinality. If both gaps are positive and the means differ, the top $r$ sets differ and their intersection loses at least one, as needed.

## The smaller cap and the average of the means

Use $`V(x)=-\ln|2\sin\pi x|`$ on the circle in turns, with pairing $`\langle u,v\rangle=\int(V*u)v`$ and squared norm $`\|u\|_V^2=\langle u,u\rangle`$. Let $`V_f`$ be the monic polynomial on the distinct roots with label $f$. They are pairwise coprime over $\mathbb Q(\zeta)$ and have algebraic integer coefficients. We have $`U=\prod_f V_f^{m_f}`$. Set

~~~math
                   b=n+D,\qquad k=b-d_U\sim n .
~~~

Indeed $`d_U=qd_1\le qD=o(n)`$. Apply the [density splitting lemma (3)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#splitting-the-density-of-a-product) at cap $b$ to the factors $`V_f^{m_f}`$. Divide their split densities and nonnegative potential errors by $`m_f`$, writing $`\nu_f`$ for the densities and $`\bar h_f`$ for the means of the errors. As in that lemma contract all folded roots first by a common radius less than one. The estimates below are for the smoothed excesses, with the auxiliary splitting error $\varepsilon\downarrow0$ first, then the radius tending to one at each fixed input. The finite determinants converge by uniform convergence of the squared moduli. We take averages over cyclotomic embeddings, retaining the original labels on the factors.

For $`A=\prod_f V_f^{a_f}`$ with $`0\le a_f\le m_f`$ integers put $`\nu_A=\sum_f a_f\nu_f`$ and $`\bar h_A=\sum_f a_f\bar h_f`$. The lemma gives

~~~math
 \begin{aligned}
     \sum_f m_f\bar h_f&=\bar h+\varepsilon,\qquad
              b\bar h\ll \frac{E_U(k)+d_U}{\ln(k/d_U)},
     \\ \tfrac12\|\nu_A\|_V^2
        &\le E_A(b-d_A)+d_A\bar h_A+d_A/2,
     \\ E_A(v)&\le\tfrac12\|\nu_A\|_V^2+v\bar h_A
                                             \qquad(v\ge1).
 \end{aligned}                                                        \tag{7}
~~~

All uses of the first norm bound have $`b-d_A\gg d_A`$. At the limit, the shifts of $`U_i`$ split orthogonally by residue modulo $q$, giving

~~~math
    E_{U_i}(b-d_{U_i})\le q E_{G_i}(2qn),\qquad
                         E_{U_i}(qw)=q E_{G_i}(w).
~~~

In particular, with $`Z_1=E_{G_1}(w)`$, we have in the limit

~~~math
                     n\bar h\ll q Z_1/\ell,\qquad Z_1\ll Y .         \tag{8}
~~~

Indeed $`\ln(k/d_U)\gg\ell`$, and (2) controls both $`E_{G_1}(2qn)`$ and $`d_1`$ in (7).

Put $`\omega_i=\sum_f s_i(f)\nu_f=\nu_{U_i}`$. The same estimates bound the limiting squared norms by

~~~math
    \|\omega_i\|_V^2\ll q E_{G_i}(2qn)+q d_i(1+\bar h)
                       \ll qY .                                      \tag{9}
~~~

Here $\bar h\ll qt/\ell=o(1)$. If $Y/(nt)$ has positive limit then $`\|\omega_{r+1}\|_V^2\ll Y`$ by (2) and (4).

For each rotation $l$, the exponents $f(l)$ and $`c_f(l)`$ give rotations of $G$ and $B$ respectively. This holds also under each embedding, with the rotations permuted. Subtract the upper bound in (7) for the rotated $B$ at $v=n$ from the lower bound for the rotated $G$ at $b-D=n$. Average over rotations. The mean costs and the degree error are bounded by

~~~math
 \begin{aligned}
  &\frac1q\sum_f\left(D\sum_l f(l)+n\sum_l c_f(l)\right)\bar h_f+D/2
  \\ &\hspace{25mm}\le (D+n/q)(\bar h+\varepsilon)+D/2 .
 \end{aligned}                                                        \tag{10}
~~~

The factor $1/q$ on $n$ uses $`\sum_l c_f(l)=\delta_f\le m_f`$. After taking limits, (8) bounds (10) by $`O(D+Z_1/\ell)`$.

## Comparing the quadratic terms

The averaged quadratic term in the lower bound for $`E_G(n)-E_B(n)`$ is

~~~math
       \frac1{2q}\sum_{f,g}(f\cdot g-c_f\cdot c_g)
                                               \langle\nu_f,\nu_g\rangle .
~~~

As in the [comparison of the two quadratic forms](../2026-12-21/the-global-minimum-and-collisions-at-small-primes.md#comparing-the-two-quadratic-forms), replace the coefficients by the right side of (6). To check the error, their increases $`e_{fg}`$ satisfy $`0\le e_{fg}\le q m_f m_g`$ and $`e_{ff}=0`$. For distinct labels, the [folded resultant estimate (6)–(7)](../2026-12-19/splitting-a-single-density-to-contract-colliding-powers.md#estimates-for-subproducts) gives the upper bound in the limit

~~~math
 \langle\nu_f,\nu_g\rangle
      \le d_{V_f}(H_{V_g}+\bar h_g)+d_{V_g}(H_{V_f}+\bar h_f)
                                      -\ln|\mathop{\mathrm{Res}}(V_f,V_g)|.
~~~

For complex monic factors $H$ denotes the log Mahler measure in the current embedding. Average before dropping the resultant term, since the labels and $`e_{fg}`$ remain fixed and the nonzero algebraic integer resultant has nonnegative average log modulus. Thus the replacement costs at most

~~~math
          d_U(H_U+\bar h)\ll q^2Dt+qD\bar h\ll D
~~~

in the lower bound, using $`H_U=H_{G_1}\le qh`$ and (8). The remaining expression is

~~~math
          \frac{1}{2q}
            \left(\sum_i\|\omega_i\|_V^2
                             -\|\omega_r-\omega_{r+1}\|_V^2\right).
~~~

If $Y/(nt)\to0$, (9) bounds this below by $-O(Y)$. Together with (10) this implies $`E_B(n)=O(Y)`$. But (1) and (5) give $`E_B(n)\ge nt/2-o(Y)`$, a contradiction.

In the remaining case, expansion of the last square and (9) bound the expression below by

~~~math
              \frac1{2q}\sum_{i\ne r}\|\omega_i\|_V^2-O(Y/\sqrt q).
~~~

Use the last inequality of (7) at $v=qw$ for $`U_i`$ and divide by $q$. The total mean cost is bounded by $qw(\bar h+\varepsilon)$, hence by $`O(Z_1/(q\ell))`$ after taking limits, by (8). Combining the estimates gives

~~~math
          E_B(n)+\sum_{i\ne r} E_{G_i}(w)
               \le E_G(n)+O(D+Z_1/\ell+Y/\sqrt q).
~~~

Since $r\ge2$, the sum contains $`Z_1`$. Absorb its error, retaining at least half the sum. By (2) the sum is $`\gg(D-d_r)\ell\gg D\ell`$, since $`d_r\le D/r`$. But $`H_B\le h`$ gives $`E_B(n)\ge Y-O(D+t^{0.03}Y)`$ by (1). Consequently

~~~math
              D\ell\ll D+t^{0.03}Y+t^{1/8}Y=o(D\ell),
~~~

where the final step uses $D\ell\ge t^{0.01}Y$. This contradiction proves injectivity.
