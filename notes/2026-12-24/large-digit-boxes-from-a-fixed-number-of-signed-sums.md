# Large digit boxes from a fixed number of signed sums

## Counting all the exceptional inputs

At an $n$-bit prime $p$ take $x$ of order at least $n$. Put

~~~math
   A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad D=A-A,\qquad S=\ln|A|.
~~~

Use [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). Thus $n=2^j$, the minimum $`s_j`$ of $S/n$ satisfies $`i^3 s_i\ge j^3 s_j`$ for $`j<i\le 2j`$, $`s_j\to0`$, and $`S/n\le (1+O(1/j))s_j`$. Let $d$ be the degree of the retained lift.

Fix a positive integer $r$. Take linearly independent polynomials $`f_1,\ldots,f_k`$ over $`\mathbb F_p`$ in $r$ variables of total degree at most $b$, where $b\ge1$. Coefficients may depend on the input. For $z\in D^r$ consider the condition

~~~math
       \sum_{i=1}^k q_i f_i(z)=0\bmod p,\qquad
       0\ne q\in\mathbb Z^k,\qquad
       \prod_{i=1}^k\max(1,|q_i|)\le p^\theta .                       \tag{1}
~~~

**Theorem.** For $0\le\theta\le1$, uniformly in the coefficients,

~~~math
 \boxed{\displaystyle
   \#\{z\in D^r:\text{there exists a relation (1)}\}
                          \le \exp((r-1+\theta+o(1))S).}             \tag{2}
~~~

The same bound holds even for **dependent** polynomials provided the relation counted in (1) has $`\sum_i q_i f_i`$ nonzero as a polynomial over $`\mathbb F_p`$. The conclusion holds for any fixed $k,b$ and more generally when $kbS=o(\ln p)$ and $k=o(d)$. It also holds with $D$ replaced by $A$ or a sum of up to $n^C$ copies of $D$ for fixed $C$. No primes are discarded within the hypotheses.

For example, at every $a\ne0$ the number of $z\in D$ for which $az$ is a nonzero fraction $u/v$ with $`|uv|\le p^\theta`$ is at most $\exp((\theta+o(1))S)$. Use $1,aZ$. The same bound holds for a nonconstant rational function of bounded degree in place of $aZ$, using its numerator and denominator. With $r=2$ and the two coordinate functions, at most $\exp((1+\theta+o(1))S)$ ordered pairs have a ratio in this range.

## Almost the full prime cycle

For each fixed $k$ almost every list of $k$ **ordinary** sums $`z_i\in A`$ has the following property. For each fixed $\epsilon>0$, simultaneously for every list of positive integers $`B_i`$ with $`\prod_i B_i\le p^{1-\epsilon}`$,

~~~math
       \boxed{\displaystyle
       \sum_{i=1}^k b_i z_i
       \quad (0\le b_i\lt B_i,\quad b_i\in\mathbb Z)
       \quad\text{are all distinct modulo }p.}                       \tag{3}
~~~

Indeed two digit vectors giving the same sum would violate the exclusion of (1) for the coordinate functions. The fraction of exceptions is at most $\exp((-\epsilon+o(1))S)$. With equal ranges the largest side has log asymptotic to $(\ln p)/k$, since there are only $p$ outputs.

There is a version requiring just **one ordinary sum** $z$. Take $1,Z,\ldots,Z^{k-1}$ with $r=1$. Except for at most $\exp((1-\epsilon+o(1))S)$ choices of $z\in A$, (3) holds with $`z_i=z^{i-1}`$. This permits $k$ varying with $k^2 S=o(\ln p)$ and $k=o(d)$.

The large coefficient ranges in (3) matter. Even at hypothetical inputs with $S=o(n)$ one can get $p^{1-o(1)}$ weighted outputs with fixed $k$. The required exponential lower bound for the binary count at $x$ remains open.

## A polynomial identity on any large subset of the conjugates

Write $P$ for the monic minimal polynomial of the lifted unit $\alpha$, $H=\ln M(P)$ and $F$ for its splitting field. We use

~~~math
        P(x)=0\bmod p,\qquad d\to\infty,\qquad
        d\ln n=o(S),\qquad nH\sim S=o(n).
~~~

Lift each input value to a polynomial in $\alpha$ of degree less than $n$ with integral coefficients of modulus at most $n^C$ for a fixed $C\ge0$. For $D$ take $C=0$. For any root $`\alpha_h`$ its evaluation has modulus at most

~~~math
        R_h=n^{C+1}\max(1,|\alpha_h|)^n,\qquad
        W=\sum_{h=1}^d\ln R_h=nH+(C+1)d\ln n\sim S.
~~~

The chosen lifts agree with their original values under $\alpha\mapsto x$. Distinct residues therefore give distinct lifts. In the $r$ copies of the field use the $rd$ coordinates $`Z_{hj}`$ given by the $d$ embeddings in each copy. They are independent linear coordinates on extending scalars to $F$, by Vandermonde invertibility. Call the variables with index $h$ row $h$.

Fix $`0\le\theta<1`$ and $`0<\delta<(1-\theta)/4`$. It suffices first to handle a rectangular range $`|q_i|\le B_i`$ with $`B_i\ge1`$ and $`\prod_i B_i\le p^{\theta+\delta}`$. At each point take all nonzero relations with these bounds, always excluding identically vanishing polynomial combinations. Set

~~~math
        m=\lceil(\theta+3\delta)d\rceil,\qquad
        J=\lceil 8 b r d/\delta\rceil .
~~~

We claim that on **every** set $U$ of $m$ rows there exists a nonzero polynomial of degree at most $k^2J$, in just the variables of $U$, vanishing on the lifts of every point admitting such a relation.

We first obtain vector identities. Fix an arbitrary nonzero rational subspace $E\subseteq\mathbb Q^k$ of dimension $l$ and consider only relations $q$ in $E$. If none remain there are no further constraints. Otherwise choose $l$ pivot coordinates $I$ such that the other coordinates of $q$ are linear combinations of $`q_I`$ with coefficients integral at $p$. Indeed take a basis of the saturated lattice $E\cap\mathbb Z^k$ and a maximal minor nonzero modulo $p$. After this substitution (1) uses $l$ polynomials $`g_i`$ modulo $p$. At least one is nonzero, since a remaining relation gives a nonzero polynomial combination.

Take any $U'\subseteq U$ omitting at most $k$ of its rows. We will find a nonzero polynomial vector $`v=(v_i)_{i\in I}`$ of degree at most $J$ on $U'$ satisfying

~~~math
                  \sum_{i\in I}q_i v_i(Z)=0\quad\text{in }F          \tag{4}
~~~

for all the indicated points and relations in $E$.

Let $N,N'$ count monomials of degrees **at most** $J,J-b$ in $`r|U'|`$ variables. Then

~~~math
     N'/N=\prod_{j=0}^{b-1}\frac{J-j}{J-j+r|U'|}\ge1-\delta/4.
~~~

The matrix of (4) has rows $`(q_i Z^\nu)_{i\in I,\ |\nu|\le J}`$ evaluated on the indicated points and $lN$ columns. Suppose a square minor on all columns has nonzero determinant $\Delta$. The entries are algebraic integers.

Fix a prime ideal over $p$ in $F$ and an index $`h_0`$ with $`\alpha_{h_0}`$ reducing to $x$ there. As $\sigma$ varies over the Galois group, a fraction $`|U'|/d`$ have $`h_0\in\sigma U'`$, by transitivity. For each of these the conjugated minor loses at least $N'$ ranks after reduction. Indeed the polynomial vectors

~~~math
                \big(g_i(Z_{h_0,1},\ldots,Z_{h_0,r})R\big)_{i\in I}
~~~

for monomials $R$ of degree at most $J-b$ on $\sigma U'$ are independent as formal vectors and are in the kernel after reduction by (1). Therefore $\sigma\Delta$ lies in the $N'$-th power of the prime ideal, by eliminating on unit pivots in the local ring.

The prime is unramified in $F$ for sufficiently large $n$. The discriminant bound

~~~math
       1\le |\mathop{\mathrm{disc}}P|\le d^d \exp((2d-2)H)\lt p
~~~

follows by Hadamard on the Vandermonde matrix. Thus the inertia group fixes each root since their reductions are distinct, and is trivial. Multiplying the conjugates and using that the norm is a rational integer yields

~~~math
 \frac{\ln |N_{F/\mathbb Q}(\Delta)|}{[F:\mathbb Q]}
             \ge \frac{|U'|}d N'\ln p .                              \tag{5}
~~~

For the opposite bound apply Hadamard by columns at each embedding. Each variable factor has modulus at most $`R_{\sigma h}`$ and the average of its log bound is $W/d$. Each $`B_i`$ for $i\in I$ contributes to exactly $N$ columns. Consequently

~~~math
 \frac{\ln |N_{F/\mathbb Q}(\Delta)|}{[F:\mathbb Q]}
    \le N\sum_{i\in I}\ln B_i+
              lN\left(\tfrac12\ln(lN)+JW/d\right)
    \le (\theta+\delta+o(1))N\ln p .                                 \tag{6}
~~~

Here $`\ln N=O_{r,\delta}(d\ln(2b))`$ and $kbW=o(\ln p)$. This contradicts (5), since $`|U'|\ge m-k`$ and $k=o(d)$. Thus (4) has the required nonzero solution.

## Eliminating the relation coefficients

Over the rational function field of the variables in $U$ with constants $F$, let $K$ be the span of all degree-at-most-$`J`$ polynomial vectors satisfying (4) on those rows. For $V\subseteq U$ let $`K_V`$ be the full-field span of those vectors in $K$ expressible using just the variables of $V$. Thus $`K_V`$ increases with $V$ and $`K_\varnothing`$ is spanned by constant vectors in $K$.

We claim $K$ contains a nonzero constant vector. Otherwise, starting with $V=U$, whenever $`K_V\ne0`$ take its unique reduced row echelon basis. Its entries belong to the rational function field on rows in $V$. Some entry must depend on some row in $V$, since a nonzero constant vector is excluded. Delete that row. The dimension drops strictly, since equality of the spaces would make the same reduced basis expressible without that row. After at most $l\le k$ deletions we get zero. This contradicts (4) on the remaining rows.

Choose a basis of $K$ among the polynomial vectors spanning it, and let $`D_E`$ be a nonzero maximal minor of the basis matrix. It has degree at most $lJ$. At any point where $`D_E`$ is nonzero the specialized span contains the same nonzero constant vector, by solving on those columns. Thus (4) forces $`q_I`$ to be orthogonal to that vector. Expand the constant vector in a rational basis of $F$ and keep one nonzero rational component. This gives a fixed proper rational subspace of $E$ containing **all** the relations in $E$ at all such points.

Start with $E=\mathbb Q^k$ and iterate with that smaller subspace until reaching zero or running out of admissible relations, in at most $k$ steps. Outside the zeros of the product of the minors no nonzero relation in the box survives. This nonzero product has degree at most $k^2J$ and uses only the rows of $U$, proving the claim.

## Counting points cut out by the identities

We explain why polynomials of degree at most

~~~math
                     L=\left\lceil 10r d^3 e^{W/d}\right\rceil
~~~

interpolate arbitrary functions on the lifted tuples. For a single coordinate divide the embedding coordinates by $`R_h`$. These normalized points lie in a Euclidean ball of radius $\sqrt d$ in the real space with conjugate coordinates paired. The normalized image of $\mathbb Z[\alpha]$ is a lattice in it, with every nonzero vector of length at least $\lambda=e^{-W/d}$ by the norm bound.

In any lattice slice of positive rank $a\le d$ the difference lattice still has minimum at least $\lambda$. Its dual in its span contains a nonzero vector of length at most $a/\lambda$. Indeed Minkowski's first theorem applied to the lattice and its dual with Euclidean balls gives a product at most $a$ for their two minima, using the cube of side $2/\sqrt a$ in the unit ball. The corresponding linear functional therefore takes at most $`1+2\sqrt d\,a/\lambda`$ values on the slice of points, spaced by at least one. To separate a chosen point, multiply linear factors vanishing at all those levels except its own and continue on its level. The rank decreases, so after at most $d$ rounds this polynomial separates the point. The real linear forms extend to complex linear forms on the embedding coordinates. Taking products over the $r$ coordinates gives the interpolation assertion.

Use any degree-compatible monomial order in the $rd$ embedding variables. For each set of $m$ rows take the leading monomial of its identity. On the exceptional points, polynomials of degree at most $L$ are spanned by monomials of degree at most $L$ divisible by none of the chosen leading monomials. Indeed substitution from the identities decreases the order without increasing degree. A surviving monomial has at most $m-1$ rows in which **every** exponent is at least $k^2J$, since otherwise it would contain the leading monomial for some $m$ rows. Its count is thus at most

~~~math
       2^d\big(r(k^2J+1)\big)^d(L+1)^{rd-(d-m+1)} .                 \tag{7}
~~~

Choose $d-m+1$ rows with a small exponent, its column and value in each such row, and bound all other exponents by $L$. Interpolation bounds the number of points by (7). Since $`\ln L=W/d+O_r(\ln n)`$ and $d\ln n=o(S)$, its log is at most $(r-1+\theta+3\delta+o(1))S$.

Finally round each $`\log_p\max(1,|q_i|)`$ upwards to a multiple of $\delta/k$. The resulting profiles have sum at most $\theta+\delta$, so there are at most $`\binom{\lfloor(\theta+\delta)k/\delta\rfloor+k}{k}=\exp(O_\delta(k))`$ boxes. Their log cost is $o(S)$. Let $\delta$ decrease to zero to obtain (2). The case $\theta=1$ follows by the same lattice packing in dimension $d$ giving at most $(1+2\sqrt d/\lambda)^d=\exp((1+o(1))S)$ choices per variable. Uniformity in $\theta$ follows by monotonicity and a fixed mesh of arbitrarily small spacing.

## A larger number of steps for one prescribed box

For a single specified box of product at most $p^{1-\epsilon}$ one can use more steps. Suppose

~~~math
                 k=o(d),\qquad k^2d\ln n=o(\ln p).
~~~

Then (3) holds for **some** $`z_1,\ldots,z_k\in D`$ for this box, all differences from a common point of $A$. For this assertion we only need the [common progression construction (1)](long-progressions-in-many-directions-in-the-original-binary-sums.md#one-set-of-starting-points-for-every-step) and the identities above.

In fact the identities alone give the following independent statement. Suppose $P$ is any monic irreducible integral polynomial of degree $d\to\infty$ reducing to zero at $x$, with $k=o(d)$ and $k^2d(\ln n+H)=o(\ln p)$. Then the steps can be chosen from

~~~math
  \left\{\sum_{j=0}^{d-1} u_j x^j:
                      u_j\in\mathbb Z,\quad |u_j|\le n^6\right\}.     \tag{8}
~~~

Use the coordinate functions, $r=k$, $b=1$, $\theta=1-\epsilon$ and $\delta=\epsilon/5$. Lift the grid (8) using $\alpha$ in place of $x$. In (6) use $W=d\ln(dn^6)+(d-1)H$, $`J=O_\epsilon(kd)`$, $`\ln N=O_\epsilon(kd)`$. Thus (6) still holds and we get a nonzero polynomial of degree at most $`k^2J<n^6`$ vanishing on all tuples with a relation in the box. The invertible change from the power basis to the embeddings preserves its degree and nonvanishing. Successive univariate interpolation shows it cannot vanish on the entire grid. This proves the independent assertion.

At the retained inputs a nonzero dilation of (8) lies in $A-c$ for some $c\in A$ by the cited construction. Its shift cutoff divided by $d$ tends to infinity, and the required budget $dn^6$ has log $o(S/d)$. With the constant parameter $400$ the second bound there for the log number of choices of the common nonzero dilating factor is $S-o(S)$. Multiplication by this factor preserves distinctness, completing the proof.

## A range at every prime without minimizing

Keep $r,k,b$ fixed and allow arbitrary $n$-bit primes and $x$ of order at least $n$. Set $s=S/n$. Suppose

~~~math
                  s=o\left((\ln\ln n/\ln n)^{3/4}\right).
~~~

Then for any fixed $C>0$ the number of tuples in $A^r$ with a relation as in (1) of product at most $\exp(CS)$ and with nonzero polynomial combination is at most

~~~math
                            \exp((r-1+o(1))S).                       \tag{9}
~~~

In particular for each $a\ne0$, even allowing all numerator and denominator pairs of product at most $`|A|^C`$, at most $`|A|^{o(1)}`$ nonzero points in $aA$ are represented.

Use any marked irreducible from the [common lift at an arbitrary prime (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). We have

~~~math
      H\le s,\qquad d\ll S s^{1/3}/\ln(1/s),\qquad
      d\ln n=o(n),\qquad d=o(S),\qquad d\to\infty .
~~~

The third estimate follows from $s^{4/3}\ln n/\ln(1/s)\to0$. The last follows from nontorsion and finiteness at bounded degree and measure by the coefficient bounds. In particular $W=nH+d\ln n=o(n)$ and the discriminant argument still applies. One may lift one representative per residue without needing the whole partition to lift.

First take $r=1$. Enlarge the coefficient range to one box with each $`B_i=e^{CS}`$. Use

~~~math
                   m=\lceil 8kC dS/\ln p\rceil+2k+1=o(d).
~~~

Repeat the argument for (4) on any $m$ rows with one change. Use **individual degree** at most $2b$ per variable instead of a total degree cutoff. Thus on $U'$ we have $`N=(2b+1)^{|U'|}`$. For the kernel at the distinguished row, restrict only its variable to degree at most $b$ in the multiplier $R$, leaving all other variables unrestricted up to $2b$. This gives $N'/N=(b+1)/(2b+1)>1/2$ in (5). The upper estimate (6), divided by $N$, is at most

~~~math
      kCS+O_{k,b}(m+mW/d)
                  \le (1/8+o(1))m\ln p/d .
~~~

But (5) divided by $N$ is at least $m\ln p/(4d)$ since $`|U'|\ge m-k`$. Thus (4) still holds. Elimination gives an identity of individual degree at most $2bk^2$ on every $m$ rows. In (7) use this constant in place of $k^2J$. The log count is

~~~math
             O_{k,b}(d)+O(m(W/d+\ln n))=o(S).
~~~

Indeed $\ln n=o(S)$, and $W=o(n)$ while $W/d\le S/d+\ln n=o(S)$. The [degree lower bound for nontorsion units](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $s\ge H\gg(\ln\ln n/\ln n)^3$ since $d\le n$.

For larger $r$ fix the first $r-1$ inputs. Whenever the combination remains a nonzero polynomial in the last variable, the one-variable estimate applies uniformly. Otherwise one of its coefficients, as a polynomial in the first $r-1$ variables, is nonzero but vanishes at the chosen inputs. Apply (9) inductively to that coefficient list, sum over at most $b+1$ choices and allow all $`|A|`$ last inputs. This proves (9).
