# A single long coordinate in the height bound for progressions

## The one-progression rate for a growing number of progressions

In the [setting of disjoint progressions](counting-the-starts-of-progressions-instead-of-all-the-positions.md#a-rate-depending-on-the-number-of-progressions), let $J$ consist of $t$ disjoint progressions of length $m$ with the same positive step $b$. Use a nontorsion algebraic unit or work modulo an odd prime with $x$ of order at least the bit length $n$ and $J\subseteq[0,n)$. For independent fair bits $B_i$ put

~~~math
 N=tm,\qquad s=-N^{-1}\ln\max_y\Pr\left(\sum_{i\in J}B_i x^i=y\right),
 \qquad L=\ln(2N),\quad l=\ln\ln(4N),\quad D=(l/L)^3 .
~~~

**Theorem.** There are absolute constants such that

~~~math
          \boxed{\displaystyle
             s\gg\min\left\{D,\frac{1}{t}\sqrt{\frac{L}{l}}\right\}.} \tag{1}
~~~

In particular $s\gg D$ throughout $t\le (L/l)^{7/2}$. No condition on the spacing of the starts is needed beyond disjointness of the progressions. For $t$ larger than this range one can also use the [bound depending subpolynomially on the number of starts](counting-the-starts-of-progressions-instead-of-all-the-positions.md#a-rate-depending-on-the-number-of-progressions).

If the number of ordinary subset sums is at most $(1+t)^{Km}$ for fixed $K$, then

~~~math
                 \boxed{\displaystyle t\ll_K
                    \frac{(\ln(2m))^3}{(\ln\ln(4m))^2}.}             \tag{2}
~~~

Indeed by [the preliminary cutoff (2)](counting-the-starts-of-progressions-instead-of-all-the-positions.md#a-rate-depending-on-the-number-of-progressions) we have $t\le(\ln m)^{3+o(1)}$ as $m\to\infty$. Thus $s\gg D$, while $ts\le K\ln(1+t)=O_K(l)$. This proves (2) using $L\sim\ln m$. Bounded $m$ also forces bounded $t$ by the same preliminary estimate.

The proof uses the full length $m$ in just one direction of a projective embedding. The remaining directions can have coefficients much smaller than $m$. This avoids a loss growing with the number of generators in the range of (2). The bound $D$ still tends to zero.

## A height estimate with one distinguished variable

Let $A$ consist of at most $N$ distinct integers of the form $i=x_i\cdot s_0$, with $s_0\in\mathbb Z^k$ and words $x_i\in\mathbb Z^k$ satisfying

~~~math
         |x_{i1}|\le m T,\qquad |x_{ij}|\le T\quad(j>1),
             \qquad 1\le m\le N,\quad T\ge1 .
~~~

Assume $N$ sufficiently large and

~~~math
              k^2\ln(2k)+k\ln(2T)\le C L                            \tag{3}
~~~

for fixed $C$. Suppose a nonzero rational row space $U$ of relations on these powers of a nontorsion unit $\gamma$ has a spanning set of integral rows of coefficient one-norm at most $N^{C'}$, for fixed $C'$. We claim

~~~math
                         h(U)\gg_{C,C'} D\dim U ,                    \tag{4}
~~~

where $h(U)$ is the log covolume of the saturated integer lattice. In particular the heights of the generators $s_0$ themselves do not enter.

Use the [minimal subtorus construction](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-subtorus-with-one-more-dimension). Thus $\Lambda\subseteq\ker(s_0\cdot)$ is saturated of least rank $j$ such that its torus has a hypersurface $X$ irreducible over $\mathbb Q$, containing the point $\gamma^{s_0}$ and annihilating all rows. Its equation $P$ in the free quotient character group is primitive irreducible. The same argument excludes the cyclotomic alternative because a primitive monomial taking a torsion value at the point takes the value one, and on its kernel distinct input words remain distinct. Write $\mu$ for the logarithmic Mahler measure of $P$. The [height argument (4)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations) gives $h(U)\ge\mu\dim U$.

Take successive minima $\lambda_1,\ldots,\lambda_j$ of $\Lambda$ for the norm

~~~math
               \|v\|_*=\max(|v_1|/m, |v_2|,\ldots,|v_k|).
~~~

We can suppose $s_{01}\ne0$, since if it is zero we can delete the first variable and use any remaining one as distinguished. A single position has no nonzero relation, so some nonzero generator is available. Then every minimum is at least one, since a nonzero vector in $\Lambda$ cannot be supported on the first coordinate alone.

## Degree and Chow height in the long coordinate

Embed the ambient torus by

~~~math
              (z,Z_2,\ldots,Z_k)\longmapsto
                  [1:z:z^2:\cdots:z^m:Z_2:\cdots:Z_k].
~~~

Its projective closure is the cone over the rational normal curve, of degree $m$. Its primitive Chow form has log measure at most

~~~math
                       O(m(\ln(2m)+k\ln(2k))).                       \tag{5}
~~~

Here is a direct verification. For $k$ generic hyperplanes eliminate the last $k-1$ coordinates by an invertible minor. The remaining binary form of degree $m$ has $m$ simple roots for generic coefficients, each giving one point, with no common point on the vertex. This gives the degree. For $k+1$ hyperplanes use the first $k-1$ rows to eliminate the same coordinates. The last two binary forms after clearing the pivot determinant have coefficients which are $k$ by $k$ determinants of hyperplane coefficients. Their resultant is a nonzero integral polynomial, as is seen by specializing to eliminate the free coordinates and leave two forms without a common root. It vanishes on the Chow hypersurface where the minor is nonzero. This is dense there, since a hyperplane tuple through a point off the vertex can have the specified minor invertible. Thus the primitive Chow form divides this polynomial integrally. The resultant has coefficient one-norm at most $(2m)!(k!)^{2m}$ by the Sylvester determinant. This proves (5), since the integral quotient has nonnegative log measure. For $k=1$ there is no elimination and the same resultant estimate applies.

Write $e,h$ for degree and log Chow measure of the closure of $X$ in this embedding. For $j\ge1$ we have

~~~math
          e+h\le m\exp(O_{C'}(k\ln(2k)+\ln(2T)+\ln(2L)))
                                      \prod_{a\lt j}\lambda_a .         \tag{6}
~~~

Indeed perform the first $j-1$ binomial cuts for independent minimizing vectors and then two row cuts as in the minimal subtorus construction. At each binomial step keep the component for the saturated partial lattice. At the next step take a nonzero row from the short spanning set and keep a component containing $X$. Some spanning row cuts this component properly by minimality of $j$, and $X$ is then a component by dimension. A Laurent polynomial supported in $`\|\cdot\|_*\le R`$ with $R\ge1$ can be cleared and homogenized in degree at most $4kR$ in the embedding. Indeed every nonnegative first exponent up to $2mR$ uses at most $\lceil 2R\rceil$ factors from $z,\ldots,z^m$. The other exponents after clearing require at most $2(k-1)R$ factors. The coefficient one-norm does not increase. Thus we can take degree bounds $4k\lambda_a$ and $4kT$ respectively, with log coefficient norms at most $\ln 2$ for binomials and $C'\ln N$ for rows. By the [component inequalities (12)](counting-labels-by-heights-of-generic-sections.md#cutting-a-projective-variety-over-the-rationals), a cut of degree $d$ and log coefficient norm $u$ increases degree to at most $de$ and height to at most $dh+eu$. Starting at (5) and dividing by the running product of degree bounds gives (6).

For integers $R\ge\lambda_j$, let $N_R$ count cosets modulo $\Lambda$ represented in $[0,mR]\times[0,R]^{k-1}$. The [dyadic fiber argument (6)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#counting-cosets-in-a-large-box) now gives

~~~math
                N_R\ge 2^{-j}mR^{k-j}\prod_{a\le j}\lambda_a .
~~~

Indeed the divided differences at dyadic level $u$ have norm $`\|\cdot\|_*\le R/2^u`$, so the same bound on branching applies. Each representative is a monomial of projective degree at most $kR$ in the new coordinates. The new coordinates on the torus themselves have a saturated relation lattice, since the extra characters map to successive multiples of the first one. Its quotient after the subtorus restrictions is again $\mathbb Z^k/\Lambda$, so the [generic section estimate (11)](counting-labels-by-heights-of-generic-sections.md#hypersurfaces-in-a-subtorus-over-the-rationals) applies with the same $P$. It gives

~~~math
       N_R\mu\le(kR+1)^{k-j-1}
                    (e\mu+kRh+\tfrac e2\ln N_R).
~~~

Divide by $R^{k-j}$ and let $R\to\infty$. The factor $m$ cancels against (6), yielding

~~~math
           \lambda_j\mu\le
              \exp(O_{C'}(k\ln(2k)+\ln(2T)+\ln(2L))).                \tag{7}
~~~

## A separating direction

Set $\lambda=\lambda_j$ if $j>0$ and $\lambda=1$ otherwise. The entries in the first column of a matrix of independent minimizing rows are bounded by $m\lambda$, all others by $\lambda$. Thus every $j$ by $j$ minor is at most $m(k\lambda)^k$. In the [separating direction construction](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-degree-in-just-one-direction) this gives a primitive integral direction perpendicular to $\Lambda$ separating all words, with entries at most $k(N^2+1)m(k\lambda)^k$. Indeed take the integral Cramer basis of the rational orthogonal complement and avoid fewer than $N^2$ proper hyperplanes with coefficients from $0$ to $N^2$, then divide by the content.

In this direction every nonzero row has a unique leading word, so the nonunit Laurent divisor $P$ has positive degree $d$ after removing monomial factors. Bounding the exponent span of a row gives

~~~math
                \ln(3d)\ll L+\ln(2T)+k\ln(2k)+k\ln\lambda .
~~~

By the [one-variable measure estimate](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md), $\mu\gg(\ln(3d))^{-3}$. For $j>0$ use this in (7), absorbing the term $3\ln(1+\ln\lambda)$, to obtain

~~~math
                \ln\lambda\ll_{C'} k\ln(2k)+\ln(2T)+\ln(2L).
~~~

This is automatic at $j=0$. By (3), $k\ln(2L)=O_C(L)$ and hence $\ln(3d)=O_{C,C'}(L)$. Applying the full one-variable bound $\mu\gg(\ln\ln(3d)/\ln(3d))^3$ proves (4).

## Generators at the scale of the starts

Use $M_J,U_J,d_J,h_J,\alpha$ of the [common relation space (3)](counting-the-starts-of-progressions-instead-of-all-the-positions.md#relations-available-on-every-subset). Thus for $s\le1/768$ we have $\dim U_J\ge N/2$, $d_J+h_J\le384Ns$ and $U_J$ has a basis of integral rows with norm $O(N)$ vanishing at $\alpha$. We can assume $N$ is large. If $\deg(\alpha^b)<m$, the same reduced-degree argument gives $s\gg D$. For $t\le L$ the first bound there also gives $s\gg D$. Assume from now on $t>L$ and $\deg(\alpha^b)\ge m$.

We show that after one common dilation the positions can be written with

~~~math
                   k\ll ts+\ln(2t),\qquad T=t^{O(1)}                 \tag{8}
~~~

in the notation of (3), with $b$ as the first generator. We include the dependence on $t$ since dilation polynomial in $N$ alone would cost too much.

Use the [field for the starts and step](counting-the-starts-of-progressions-instead-of-all-the-positions.md#one-field-for-the-starts-and-the-step) and the first stage of the [count of sums of starts (6)](counting-the-starts-of-progressions-instead-of-all-the-positions.md#counting-sums-of-starts-with-the-step-available). Let $I$ be all the start labels, $v$ the step label with $\ell(v)=b$, and use singleton groups with no other shifts. Write $a$ for the nullity of the collapsed matrix. Then

~~~math
                          a m\le d_J,\qquad a\le384ts .               \tag{9}
~~~

Indeed any row of $U_J$ supported just on the $a$ free progressions must give the zero row after collapse, since one may prescribe the free coordinates arbitrarily. Its entries on those progressions are polynomials of degree less than $m$ in $z_v$. Specializing these identities at $\alpha^b$ proves that the original row is zero.

Take $w=\lceil\ln t\rceil$. In the cited count the conditions $w(t+1)(t^{10}+1)\le t^{14}$ and $\ln|wI+V|=O(t)$ still hold. Products of the free coordinates commute, so there are at most $\binom{a+w-1}w$ products. The coefficient matrix thus has rank at most $2|V|\binom{a+w-1}w$. Its log column one-norm is still $O(t^3)$, and the same height comparison gives

~~~math
                 |wI+V|\le t^{20}|V|\binom{a+w-1}w,\qquad
                V=\{jv:|j|\le mh\},\quad 1\le h\le t^{20}.
~~~

Choose a maximal $R\subseteq I$ for which translates of $V$ by sums of distinct size-$`w`$ multisets from $R$ are pairwise disjoint. Then

~~~math
           (|R|/w)^w\le\binom{|R|+w-1}w
                      \le t^{20}\binom{a+w-1}w
                      \le t^{20}\big(e(a+w)/w\big)^w .
~~~

Consequently $|R|\ll a+w$. For each omitted $i$, adjoining it creates intersecting translates. Its multiplicities in the two multisets must differ, as otherwise one could replace those copies in both multisets by the same member of $R$. Thus

~~~math
                u_i i=\sum_{c\in R}n_{ic}c+j_i v,\qquad
             1\le u_i\le w,\quad |n_{ic}|\le w,\quad |j_i|\le 2mh .
~~~

The same representation with $u_i=1$ works inside $R$. Let $Q$ be the least common multiple of $1,\ldots,w$. Then $Q=e^{O(w)}=t^{O(1)}$ by the [binomial divisibility estimate](separated-intervals-with-few-sums-have-few-generating-shifts.md#a-short-list-of-generators). Applying $\ell$ and clearing denominators gives every position in $QJ$ as an integer combination of $b$ and the starts from $R$, with coefficients at most $m t^{O(1)}$ on $b$ and $t^{O(1)}$ elsewhere. This proves (8). For the dilated positions use any $Q$-th root $\gamma$ of $\alpha$, again a nontorsion unit, so the same rows and their coefficient bounds apply.

## Conclusion

Suppose $ts\le\sqrt{L/l}$, since otherwise (1) follows immediately. If $t$ is very large, the term $\ln(2t)$ in (8) needs control. By the [subpolynomial bound (1)](counting-the-starts-of-progressions-instead-of-all-the-positions.md#a-rate-depending-on-the-number-of-progressions),

~~~math
                  t\ll (L/l)^{7/2}e^{O(F(t))},
                \qquad F(t)=(\ln(2t))^{2/3}(\ln\ln(4t))^{1/3}.
~~~

Hence $\ln(2t)=O(l)$, because $F(t)=o(\ln t)$. We have $k=O(\sqrt{L/l})$, $\ln(2T)=O(l)$, giving (3) with an absolute constant. Applying (4) to the rows on $QJ$ yields

~~~math
                          384Ns\ge h_J\gg D\dim U_J\gg DN.
~~~

This proves (1).

## An arbitrary selection with small boundary in one direction

For any nonempty finite set $J$ of permitted integer positions, take $N=|J|$, $b\ge1$ and

~~~math
                    t=|(J+b)\setminus J|.
~~~

Then (1) still holds with the same definitions of $L,l,D$, up to an absolute constant. The boundary count here uses the original integer positions.

Indeed $J$ consists of $t$ maximal progressions of step $b$, counting singletons. Take $m=\max(1,\lfloor N/(2t)\rfloor)$. Split the progressions into pieces of length $m$, discarding a remainder of length less than $m$ from each. This keeps at least $N/2$ sites in at most $4t$ disjoint pieces. The largest atom cannot increase upon adding back independent bits, since the new distribution is an average of translates. Applying (1) to the equal pieces and dividing by $N$ proves the assertion. The same argument gives the second bound in [the estimate with loss depending on the starts](counting-the-starts-of-progressions-instead-of-all-the-positions.md#a-rate-depending-on-the-number-of-progressions), since $F(4t)=O(F(t))$.
