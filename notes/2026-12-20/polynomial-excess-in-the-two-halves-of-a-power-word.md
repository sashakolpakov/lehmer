# Polynomial excess in the two halves of a power word

The [square root threshold](a-square-root-threshold-for-five-blocks-of-ordinary-binary-sums.md) has a finite list description for a bounded ratio at a fixed alphabet. With digits growing as a power of the length, the ratio may itself grow as a power of the length and the list is still finite. The scalar relating consecutive blocks of $2t$ powers can also grow. The polynomial exponent in the count includes a contribution from each repeated root on the unit circle.

## The estimate and the finite list

Fix constants

~~~math
     0\lt u<\ln 2,\qquad b>0,\qquad
         0\le c<\min(2b,b+1/2),\qquad C\ge0 .
~~~

At integer lengths $t\to\infty$ use any moduli $q\ge2$ and any integers $a$ and units $x$ modulo $q$ satisfying

~~~math
       \ln q\le ut,\qquad 2\le |a|\le 2t^c,\qquad x^{2t}=a\bmod q .
~~~

Let $D=\lfloor t^b\rfloor$ and let $A_t$ be the binary subset sums of $1,x,\ldots,x^{t-1}$. Thus $B=D A_t$, the sum of $D$ copies of $A_t$, uses all integer digits from zero through $D$.

For a monic integer polynomial $F$ with unit constant coefficient write $d=\deg F$, $h=\ln M(F)$ and $m_z$ for the multiplicity at the complex root $z$. Define

~~~math
   \beta(F)=\sum_{|z|=1}\frac{m_z(m_z+1)}2,\qquad
   d_0(F)=\sum_{|z|\le1}m_z,\qquad
   Q=|\mathop{\mathrm{Res}}(F,T^{2t}-a)|,\qquad g=\gcd(q,F(x)).
~~~

Each distinct root occurs once in these sums. We have $g\mid Q$ by the integral resultant identity. In particular $q/g$ and $Q/g$ are positive integers, since an algebraic unit cannot have an integral power of absolute value greater than one in $\mathbb Z$.

**Theorem.** Suppose $B$ misses a residue and $`|B|=O(\sqrt q\,t^C)`$. For every sufficiently late input there exists $F$ with no cyclotomic factor and

~~~math
   \boxed{\begin{gathered}
        0\lt h\lt u,\qquad b d+\beta(F)-\tfrac c2 d_0(F)\le C,\qquad
                           d\le \frac{C}{b-c/2},
              \\ q/g,\ Q/g\ \le t^{O(1)} .
   \end{gathered}}                                                    \tag{1}
~~~

Consequently the list of possible polynomials is finite, since the coefficient in position $j$ has absolute value at most $e^u\binom dj$. Repeated factors are allowed. For the polynomial furnished by the proof,

~~~math
        |B|=(V_F+o(1))\,\frac qg\,D^d t^{\beta(F)}e^{th}               \tag{2}
~~~

with a positive constant $V_F$ specified below. Equivalently, up to fixed factors,

~~~math
       \boxed{\displaystyle
       \frac{|B|}{\sqrt q}\asymp
        D^d t^{\beta(F)} |a|^{-d_0(F)/2}
                       \sqrt{\frac qg\,\frac Qg}.}                     \tag{3}
~~~

For example $b=2$, $c=1$ gives $d\le2C/3$, with the stronger necessary inequality $2d+\beta(F)-d_0(F)/2\le C$.

There is an exact criterion at the level of big $O$. The condition $`|B|=O(\sqrt q\,t^C)`$ holds along a sequence if and only if on each sufficiently late input either $q=O(t^{2C})$ or some member of the list in (1) makes the right side of (3) $O(t^C)$, with uniform implied constants. Necessity on inputs with $B$ equal to the whole group is immediate. Sufficiency will follow by counting in the integer polynomial quotient. In the second case the polynomial is eventually unique and (2) applies.

## Letting the lattice threshold grow with the digits

Take $\lambda=\ln(D/\ln t)$, so $e^\lambda=o(D)$ and $\lambda=(b+o(1))\ln t$. Let $\Lambda_j$ be the kernel of evaluation modulo $q$ on the first $j$ powers. Use covolumes in real spans and at each width choose the greatest-rank minimizer of

~~~math
               \min_{N\subseteq\Lambda_j}
                       \big(\ln\det N+(j-\mathop{\mathrm{rank}}N)\lambda\big).
~~~

If $B$ misses a residue this minimum at $t$ is strictly below $\ln q$. Otherwise the full lattice minimizes and every sublattice of rank $k$ in its dual has determinant at least $e^{-k\lambda}$ by orthogonal quotient comparison. The [cube covering bound](five-copies-and-one-residue-in-every-prime-cycle.md#the-covering-estimate) of Letwin, Reis and Rothvoss would give sup norm covering radius at most $\pi e^\lambda\lt D/2$. Applying it after centering at the constant digit $D/2$ would reach every residue.

We recall the [last equal pair and index calculation](deleting-one-short-interval-from-a-prime-cycle.md#the-shorter-interval-under-a-measure-bound) for this setting. Intersecting with the zero last coordinate proves monotonicity of the minimum, because any discarded rank-one quotient has length at least one by integrality. Throughout the last half of the widths the codimensions are therefore positive and at most $\ln q/\lambda=o(t)$. The two zero paddings preserve the kernels. The [minimizing spans argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) applies since $x$ is a unit and gives nonincreasing codimensions. At the last equal consecutive pair $w,w+1$ of codimension $d$,

~~~math
             t-d\le w\lt t,\qquad s=w-d\ge t-2d .
~~~

The saturation $S$ of the minimizer $N$ at $w$ has a basis of the $s$ fitting shifts of a primitive integer polynomial $F$ of degree $d$ with nonzero constant coefficient. Primitivity in $\Lambda_w$ gives $N=S\cap\Lambda_w$, and the image of $S$ is generated by $F(x)$, so $[S:N]=q/g$. Orthogonalizing the shifts, each residual is $F$ times a monic polynomial, hence has norm at least $M(F)$ by Jensen. Thus for $E=\ln\det S-sh$,

~~~math
       E\ge0,\qquad
       \ln\det N=\ln(q/g)+sh+E,\qquad sh+E+d\lambda<\ln g .            \tag{4}
~~~

Since $\lambda>2u$ eventually, $h\ge u$ contradicts $\ln g\le tu$. Thus $h\lt u$, forcing the two end coefficients to be units. Choose the monic sign. By the product over roots,

~~~math
                      \ln g\le\ln Q\le 2th+d\ln(1+|a|).               \tag{5}
~~~

## Counting at the larger threshold

We need the lower bound

~~~math
                     \ln|B|\ge\ln\det N+d\lambda-O(d) .               \tag{6}
~~~

Here is a version of the [projected torus argument](the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md#counting-integral-classes-by-volume) in which no estimate on the largest coordinate projection is needed. Put $`V=\mathop{\mathrm{span}}N`$, $W=V^\perp$ in $\mathbb R^w$, let $\Pi$ be projection onto $W$ and $J=\Pi\Lambda_w$. Then $\dim W=d$. By optimality, each sublattice of rank $k$ in $J$ has determinant at least $e^{k\lambda}$, by lifting and adjoining $N$. Each sublattice of rank $k$ in $N^\vee$, the dual within $V$, has determinant at least $e^{-k\lambda}$ by comparing with kernels of orthogonal quotients. Thus the [central section covering estimate](reading-the-first-divergent-moment-by-comparing-two-ranks.md#the-short-rows-contain-the-minimizing-lattice) gives sup norm covering radius at most $\pi e^\lambda$ for $N$ in $V$.

Let $U=W\cap[-e^\lambda,e^\lambda]^w$. Its image in $W/J$ has volume at least $e^{d\lambda-O(d)}$, using unnormalized Lebesgue volume on a fundamental domain. To see this, scale by $e^{-\lambda}$ and use the [Gaussian estimates (9) and (10)](the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md#the-gaussian-on-the-projected-torus) with Gaussian parameter one on the scaled space. The lattice $e^{-\lambda}J$ is weakly stable, meaning that every sublattice has determinant at least one. Hence the density modulo it of the standard Gaussian with density $`e^{-\pi\|y\|^2}`$ is at most $e^{O(d)}$ by (10) there. For $`z_i=\|\Pi e_i\|^2`$ we have $z_i\le1$, $\sum z_i=d$. The Gaussian rectangle inequality bounds the negative log probability of all coordinate magnitudes being at most one by $O(\sum_{z_i>0}\exp(-\pi/z_i))=O(d)$. Dividing by the density bound and undoing the scaling gives the stated volume.

Project the torus $\mathbb R^w/\Lambda_w$ onto $W/J$. Each fiber is a translate of $V/N$ of volume $\det N$. Every fiber above the image of $U$ lies in the image of the cube of radius $(1+\pi)e^\lambda$ by the covering bound on $N$. Thus the latter image has volume at least $\det N$ times the volume just estimated, by orthogonal disintegration. Translate that cube to the constant vector $D/2$. Rounding its points to the nearest integer in each coordinate gives allowed words for large $t$. Each integer class modulo $\Lambda_w$ accounts for volume at most one, by the unit cube tiling. This proves (6) using only the first $w$ positions.

Combining (4)–(6) gives

~~~math
 \ln\frac{|B|}{\sqrt q}\ge
       \tfrac12\ln(q/g)+\tfrac12\ln(Q/g)
       +E+d\left(\lambda-\tfrac12\ln(1+|a|)-O(1)\right).               \tag{7}
~~~

Indeed $sh\ge th-2du$. The parenthesis is at least $(b-c/2-o(1))\ln t$. This proves the degree cutoff $d\le C/(b-c/2)$ eventually by integrality, and both polynomial bounds on the indices in (1). In particular we may now work uniformly over a fixed finite list.

## Excluding cyclotomic factors

Suppose $\Phi_l\mid F$ and put $P=F/\Phi_l$. Take $A$ to be the remainder of $T^{2t}$ modulo $\Phi_l$. There are only finitely many such remainders since $T^l=1$ modulo $\Phi_l$. The polynomial $R=P(A-a)$ is nonzero of degree below $d$ and satisfies $R(x)=0\bmod g$. Thus the vector of $R$ at width $w$ differs from some element of $\Lambda_w$ by an integer multiple of $F$. Its projection $\Pi R$ is a nonzero member of $J$.

All shifts $T^{jl}R$ that fit have the same projection, since their differences are divisible by $F$, even when $\Phi_l$ is repeated. Select $\gg_F t$ of them with disjoint supports and average. This gives

~~~math
              e^\lambda\le\|\Pi R\|\ll_F(1+|a|)/\sqrt t ,
~~~

contradicting $c\lt b+1/2$. Thus there are no cyclotomic factors and $h>0$ by Kronecker's theorem.

For a fixed remaining $F$ the product over roots now gives, uniformly over the allowed $a$,

~~~math
                    Q\asymp_F e^{2th}|a|^{d_0(F)}.                    \tag{8}
~~~

Indeed on a root of modulus greater than one the exponential dominates $|a|$ eventually. On the other roots use $|a|\ge2$. This also shows that $q$ is exponentially large in $t$ in the noncoverage case of (1).

## Equality modulo the polynomial

For any selected $F$, two words with digits zero through $D$ agree modulo $g$ if and only if they have the same remainder modulo $F$. Divisibility by $F$ suffices by definition. Conversely, let $W$ be their difference and suppose $W(x)=0\bmod g$. The finite ring

~~~math
                    \mathbb Z[T]/(F,T^{2t}-a)
~~~

has order $Q$, by the determinant of multiplication by $T^{2t}-a$ in the power basis modulo $F$. Its evaluation onto $\mathbb Z/g\mathbb Z$ has kernel of order $K=Q/g$, polynomially bounded. Hence

~~~math
                 KW=(T^{2t}-a)Z+F Y,\qquad Z,Y\in\mathbb Z[T].        \tag{9}
~~~

Let $P$ be a monic irreducible factor of $F$ of multiplicity $m$ and let $\alpha$ be a root. Write $H=\ln M(P)>0$. Inductively suppose $P^j$ divides $W$ and $Z$, with $0\le j\lt m$. Divide (9) by $P^j$ and evaluate at $\alpha$. If $(W/P^j)(\alpha)$ is nonzero, then

~~~math
    |\mathop{\mathrm{Res}}(P,T^{2t}-a)|
       \le\left|\mathop{\mathrm{Norm}}_{\mathbb Q(\alpha)/\mathbb Q}
                            (K(W/P^j)(\alpha))\right|
       \le e^{tH+O_F(\ln t)} .
~~~

For the last inequality, at each root $z$ of $P$ use

~~~math
        (W/P^j)(z)=\frac{W^{(j)}(z)}{j!\,P'(z)^j},\qquad
        |W^{(j)}(z)|\le D t^{j+1}\max(1,|z|)^t .
~~~

The left side of the norm bound is $\gg_F e^{2tH}$ by (8) applied to $P$, a contradiction. Thus $P^{j+1}$ divides $W$ and also $Z$ by (9) and coprimality with $T^{2t}-a$. Starting at $j=0$ proves the claim including all multiplicities.

In fact this equality test requires only a member of a fixed finite list of monic unit polynomials without cyclotomic factors, a divisor $g$ of $\gcd(q,F(x))$, and a polynomial bound on $Q/g$. As a result there cannot be two different list members satisfying the index conditions in (1) on arbitrarily late inputs. Take $g$ to be the gcd of the two corresponding $g$ values. Each $Q/g$ is still polynomially bounded, since $q/g$ is at most the product of the two original $q/g$ values. Each polynomial is eventually itself a difference of allowed words. Both vanish at $x$ modulo $g$, so each divides the other. This proves uniqueness. In the criterion above the bound on the right side of (3) forces both polynomial index bounds directly.

## A volume constant for all the roots

Use $R_F=\mathbb R[T]/(F)$ with Lebesgue volume giving the integer power basis covolume one. Write $U$ for multiplication by $T$ and $v$ for the vector of one. Define the centered zonotope

~~~math
         Z_t=\sum_{i=0}^{t-1}[-1/2,1/2]U^i v .
~~~

We claim

~~~math
    V_F=\lim_{t\to\infty}
                  e^{-th}t^{-\beta(F)}\mathop{\mathrm{vol}}(Z_t)
                                   \quad\text{exists in }(0,\infty). \tag{10}
~~~

Split $R_F$ into its contracting, expanding and neutral real invariant subspaces according to the moduli of the roots. On the first two use respectively the identity and $U_+^{-t}$, where $U_+$ is the expanding restriction. On the neutral subspace use the coordinates

~~~math
       f\longmapsto z^j f^{(j)}(z)/j!,\qquad
             |z|=1,\quad 0\le j\lt m_z .
~~~

These are the usual remainder coordinates at the powers of the distinct linear factors, with conjugate coordinates paired over the reals. In coordinate $(z,j)$ scale by $t^{-j-1}$. The resulting real transformation $S_t$ has absolute determinant $e^{-th}t^{-\beta(F)}$ and bounded operator norm. In fact the powers of the contracting restriction and of $U_+^{-1}$ are summable in operator norm by Jordan form.

We show that $S_t Z_t$ converge to a convex body with interior. Their support functions at a real functional $\ell$ are

~~~math
                   \tfrac12\sum_{i=0}^{t-1}|\ell(S_t U^i v)|.
~~~

The contracting contribution is concentrated near the beginning, the expanding one near the end, and each neutral term is $`O_F(\|\ell\|/t)`$. Consequently the limit of the support functions is the sum of the limits for the three individual subspaces. Indeed retain the first and last $M$ sites for the contracting and expanding parts respectively. The omitted tails have uniformly summable bounds tending to zero as $M$ grows, and removing those $2M$ sites from the neutral part costs $`O_F(M\|\ell\|/t)`$. The two end limits are absolutely convergent sums. Each is positive if the functional is nonzero on that subspace, since the powers of $v$ span and $U$ is invertible.

For the neutral contribution the sum, up to the factor $1/2$, has the form

~~~math
              \frac1t\sum_{i=0}^{t-1}
               \left|\sum_{|z|=1} p_z(i/t) z^i\right|+o(1).
~~~

Indeed the scaled coordinate is $t^{-1}t^{-j}\binom ij z^i$, and $t^{-j}\binom ij=(i/t)^j/j!+O_F(1/t)$ for $j>0$. The polynomials $p_z$ have conjugate symmetry and are not all zero if the neutral functional is nonzero. Every fixed integer moment of the real inner sum converges by expansion. Each resulting term is an average of a polynomial in $i/t$ times $\xi^i$ for fixed $|\xi|=1$, giving its integral at $\xi=1$ and zero otherwise by summation by parts. Uniform polynomial approximation to the absolute value on a bounded interval gives convergence as claimed. The second moment tends to $`\sum_z\int_0^1|p_z(s)|^2\,ds`$ by distinctness of the $z$, so boundedness gives strict positivity for a nonzero neutral functional.

The support functions are uniformly Lipschitz on the unit sphere by the same summability and coordinate bounds. Hence the convergence there is uniform with a positive minimum in the limit. This gives both a fixed inner ball and convergence of the volumes, by comparing the late bodies with one another up to dilations tending to one. This proves (10).

## Counting the classes with their full multiplicity

All integer remainders of words of length $t$ lie in the translate of $D Z_t$ by the remainder of the constant digit $D/2$. For $D'\to\infty$ the number of integer lattice points in any translate of $D'Z_t$ is

~~~math
                   (1+o(1))(D')^d\mathop{\mathrm{vol}}(Z_t).
~~~

Indeed $Z_t$ contains a centered power basis cell for $t\ge d$. Adding disjoint half-open cells gives an upper bound by the volume at $D'+1$ and covering the translate at $D'-1$ gives the lower bound. Since a fixed remainder determines one residue modulo $g$, at most $q/g$ residues modulo $q$ arise from it. This upper bound requires only $F(x)=0\bmod g$. With (8) and (10) it proves sufficiency in the finite list criterion.

For the lower bound take the same translate with scale $D-2R$ where

~~~math
                   R=\pi e^\lambda+\tfrac12\|F\|_1=o(D).
~~~

An integer lattice point in this inner set is the remainder of a real word with all coefficients in $[R,D-R]$. Subtract its integral remainder polynomial from this word and divide by $F$. Round the resulting real quotient coefficientwise to integers and reconstruct the word. The degree stays below $t$ and each coefficient changes by at most $`\|F\|_1/2`$. This gives an integer word with a margin of $\pi e^\lambda$ at both ends of the digit range. Distinct inner points give distinct residues modulo $g$ by (9).

For each such word every residue in its fiber modulo $g$ can be reached without leaving the digit range. Indeed the required change modulo $q$ lies in the image of $S$ at width $w$, namely the subgroup generated by $g$. Choose a vector in $S$ producing the change. Subtract an element of $N$ to bring its sup norm down to at most $\pi e^\lambda$, as in (6), and insert this integral correction on the first $w$ sites. It preserves the polynomial remainder and produces the required residue. Thus each inner point supplies exactly $q/g$ classes. Since $(D-2R)/D\to1$, comparison with the upper bound proves (2). Equation (8) then gives (3), whose power of $t$ implies the remaining inequality in (1).

At fixed $a$ the exponent from the alphabet and neutral roots is therefore $bd+\beta(F)$, with the additional factor $\sqrt{(q/g)(Q/g)}$ measured by ordinary integer indices. This result concerns polynomial excess. An excess of the form $q^{o(1)}$ in the square root question can be much larger, and the uniform positive gap is still open.
