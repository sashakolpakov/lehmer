# Large digit boxes through the reciprocal rate of the powers

## Consecutive powers of one ordinary sum

For an $n$-bit prime $p$ and $x$ of order at least $n$, put

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad D=A-A,\qquad S=\ln|A|,\qquad T=\frac{\ln p}{S}.
~~~

Take [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate). Thus $n=2^j$, the minimum $`s_j`$ of $S/n$ satisfies $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, $`s_j\to0`$ and $`S/n\le(1+O(1/j))s_j`$. In particular $T\to\infty$.

Set $l=\lfloor T/4\rfloor$. For all but at most $\exp((4/5+o(1))S)$ choices of **one ordinary sum** $z\in A$, the map

~~~math
         \boxed{\displaystyle
              (b_0,\ldots,b_{l-1})\longmapsto
                    \sum_{i=0}^{l-1} b_i z^i\bmod p,\qquad
                        0\le b_i< |A|}
                                                                    \tag{1}
~~~

is injective on integer digits. Thus these powers give $p^{1/4-o(1)}$ distinct values. The same exceptional set works for any list of positive integer alphabet sizes $`B_i`$ in place of $`|A|`$ with $`\prod_i B_i\le p^{1/4}`$.

More generally for each fixed $`\beta<1`$ with $\beta>0$ and $l=\lfloor\beta T\rfloor$, one can take $`\prod_i B_i\le p^{c_\beta}`$ for a positive $`c_\beta`$ and discard only $\exp((1/2+o(1))S)$ choices of $z$. At $l=o(T)$ one can take $`\prod_i B_i\le p^{1-\epsilon}`$ with $\exp((1-\epsilon+o(1))S)$ exceptions for any fixed $`0<\epsilon<1`$.

The [linear interpolation bound (2)](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#counting-all-the-exceptional-inputs) treats $l=o(\sqrt T)$ in the last assertion. Here we use homogeneous monomials of growing degree in the relation coefficients and count several powers of $p$ in the same determinant. The large ranges in (1) concern digits on powers of $z$. A positive uniform lower bound for the original binary rate at $x$ is still open.

## A relation with variable coefficient ranges

Let $\alpha$ be the retained lift, $d$ its degree and $H$ its log Mahler measure. Put

~~~math
       \Phi(\beta)=\sup_{c>0}
                \left(1-\frac{1-e^{-c}}{c}-\frac{c\beta}{2}\right).
~~~

We have $\Phi(0)=1$ and $\Phi(\beta)>0$ for $`0\le\beta<1`$, by expansion at $c=0$ when $\beta>0$. Let $r$ be fixed. Take $k=o(d)$ polynomials $`f_i`$ over the prime field in $r$ variables of degree at most $b\ge1$, with $b\le(\beta+o(1))T$ for some $`0\le\beta<1`$. All the coefficients may depend on the input.

**Theorem.** For fixed $`0<\eta<1`$ and $`0\le\theta<\eta\Phi(\beta)`$, count tuples $z\in D^r$ admitting integers $`q_i`$ with

~~~math
   \prod_{i=1}^k\max(1,|q_i|)\le p^\theta,\qquad
   \sum_i q_i f_i\ne0\text{ as a polynomial},\qquad
   \sum_i q_i f_i(z)=0\bmod p .
~~~

Their number is at most

~~~math
                         \boxed{\exp((r-1+\eta+o(1))S).}             \tag{2}
~~~

For (1) use $r=1$ and $1,Z,\ldots,Z^{l-1}$. The [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) with $H\sim S/n$ gives $\ln d\gg (S/n)^{-1/3}\ln(n/S)$, so $T=o(d)$. For $\beta=1/4$, using $c=2$ gives $(4/5)\Phi(1/4)\ge (4/5)(1/4+e^{-2}/2)>1/4$. A collision supplies a forbidden relation by subtracting the two digit vectors. For $l=o(T)$ let $\eta$ decrease to $1-\epsilon$ after applying (2) with $\beta=0$. These applications use $A\subseteq D$.

It suffices to prove (2) for $r=1$. Indeed $`\ln|D|=S+o(S)`$ by [alphabet growth (2)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber). Fixing the first $r-1$ entries gives the one-variable problem if the relation remains a nonzero polynomial in the last variable. Otherwise at least one coefficient in that variable, a nonzero polynomial combination in the first $r-1$ variables, vanishes. Apply (2) inductively to its coefficient list, sum over the $b+1=\exp(o(S))$ possible coefficients and allow all choices of the last entry.

We may take $k\to\infty$ by padding with zero polynomials up to $\lfloor\sqrt d\rfloor$ when needed. We may also replace the product bound by

~~~math
          |q_i|\le B,\qquad k\ln B\le\theta\ln p                     \tag{3}
~~~

at the expense of increasing $\theta$ by any sufficiently small fixed amount. To see this, take $B=\lceil p^{\delta/k}\rceil$ for fixed $\delta>0$, and expand each $`q_i`$ with signed base-$`B`$ digits using $`j_i`$ places. One may take $`\sum_i j_i\le k+\theta k/\delta`$, allowing one place at zero. Use the list $`B^j f_i`$ for $`0\le j<j_i`$. It has $`k'=\sum_i j_i=o(d)`$ entries and $k'\ln B\le(\theta+\delta+o(1))\ln p$. There are only $`\exp(O_\delta(k))=\exp(o(S))`$ possible lists of lengths and the resulting combination is unchanged. In the proof below use notation $k,\theta$ for the parameters after this reduction.

## Homogeneous interpolation

Choose a lift of each signed value in $D$ with coefficients $0,\pm1$ on the first $n$ powers of $\alpha$. Write $`Z=(Z_1,\ldots,Z_d)`$ for its coordinates at the roots $`\alpha_h`$ of the minimal polynomial. In the splitting field $F$ we have

~~~math
         |Z_h|\le R_h=n\max(1,|\alpha_h|)^n,\qquad
         W=\sum_h\ln R_h=d\ln n+nH\sim S ,
~~~

since $d\ln n=o(S)$ and $nH\sim S$. The prime $p$ is unramified in $F$ and at a fixed prime over $p$ some $`\alpha_{h_0}`$ reduces to $x$, by the [discriminant argument before (5)](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#a-polynomial-identity-on-any-large-subset-of-the-conjugates). Thus $`Z_{h_0}`$ reduces to the original residue.

Take **any** nonempty finite collection of pairs $(Z,q)$ of lifted points and their relations in (3). Fix a set $U$ of $m=\lceil\eta d\rceil$ embedding indices. Choose positive constants $a,c$ to be specified, with $R=\lfloor ac\rfloor\ge2$. Put

~~~math
        t=\lfloor ak\rfloor,\qquad J=b R-1,\qquad N=(J+1)^m .
~~~

We show that on these pairs there is a polynomial identity of homogeneous degree $t$ in $q$ and individual degree at most $J$ in the $`Z_h`$ for $h\in U$, such that some coefficient polynomial in $q$ does **not** vanish on the whole collection of relation vectors.

For $0\le j\le t$ take the rational subspace of vectors indexed by the pairs spanned by the evaluations of the degree-$`j`$ homogeneous monomials in $q$. Write $`h_j`$ for its dimension, and $`C_j`$ for an integer matrix whose columns give a basis of the intersection of this subspace with the integral lattice. Its columns stay independent on reduction modulo $p$ by saturation. For $j\ge1$,

~~~math
                     \frac{h_{j-1}}{h_j}\ge\frac{j}{j+k-1}.           \tag{4}
~~~

Indeed take the monomials contributing independent columns successively in a monomial order within each degree. Each predecessor by division by one variable of a retained monomial is retained, since an earlier dependence could be multiplied by that variable. For each retained monomial count all its predecessors weighted by the exponent of the removed variable. The sum is $`j h_j`$, and each degree-$`(j-1)`$ predecessor contributes at most $j+k-1$.

Form the evaluation matrix whose columns are those of $`C_t`$ multiplied pointwise by every monomial in the $m$ indicated variables with individual degrees at most $J$. If its columns are dependent we obtain the desired identity, since $`C_t`$ has independent columns given by rational combinations of homogeneous evaluation vectors. Suppose instead a square minor on all $`h_tN`$ columns has nonzero determinant $\Delta$.

## Counting the powers of the prime in the determinant

For an upper bound replace $`C_t`$ by any $`h_t`$ independent degree-$`t`$ monomial columns. This multiplies $\Delta$ by the $N$-th power of a nonzero integer, since all these columns are integral combinations of the saturated basis. At any embedding, apply Hadamard by columns and then average the log over all embeddings. Each monomial in $q$ costs at most $t\ln B$. Each individual exponent on an embedding coordinate averages $J/2$ over the $N$ monomials, and the average log bound at any conjugate is $W/d$ by transitivity. Consequently

~~~math
      \frac{\ln|N_{F/\mathbb Q}(\Delta)|}{[F:\mathbb Q]h_t N}
          \le t\ln B+\frac{m J W}{2d}+\frac12\ln(h_tN).              \tag{5}
~~~

For a lower bound fix an automorphism $\sigma$ of $F$ for which $`h_0\in\sigma U`$. Fix $`1\le u<R`$, so eventually $u\le t$. For each column of $`C_{t-u}`$ multiply pointwise by the following polynomial in a formal variable $Y$,

~~~math
                         \left(\sum_i q_i \widetilde f_i(Y)\right)^u ,
~~~

where the tildes are integral lifts. Every coefficient vector is an integral combination of columns of $`C_t`$, by saturation and the degrees in $q$. These polynomial vectors in the $`C_t`$ basis are independent after reduction over $`\mathbb F_p(Y)`$. Indeed in the original pair coordinates this is diagonal multiplication of independent columns by nonzero polynomials on reduction, by the nonzero polynomial condition on every relation.

Substitute the formal variable at index $`h_0`$ for $Y$ and also multiply by every monomial on $\sigma U$ of individual degrees at most $J$, with the exponent at $`h_0`$ restricted to at most $J-ub$. All resulting polynomial vectors have the allowed degrees in the $`C_t`$ basis. Their coefficient columns are independent modulo the fixed prime ideal. This follows by grouping a linear dependence by the column of $`C_{t-u}`$, using the independence just proved over the field of rational functions in all the formal variables, and then comparing monomials. Their number is

~~~math
                     h_{t-u} N \left(1-\frac{u}{R}\right).
~~~

Applying the conjugated minor to each such coefficient column gives a vector divisible by the $u$-th power of the prime ideal, because evaluation of the linear combination at $`Z_{h_0}`$ gives zero modulo that ideal. Thus at least this many Smith exponents of the minor are at least $u$. Indeed over the local discrete valuation ring the reductions of all vectors sent into that power have dimension equal to the number of diagonal exponents at least $u$. Summing the counts over $u$ bounds the determinant valuation from below.

A fraction $m/d$ of the automorphisms satisfy $`h_0\in\sigma U`$. Multiply the conjugates and use that the norm is a rational integer and $p$ is unramified to obtain

~~~math
      \frac{\ln|N_{F/\mathbb Q}(\Delta)|}{[F:\mathbb Q]h_t N}
        \ge \frac{m\ln p}{d}
                   \sum_{u=1}^{R-1}\frac{h_{t-u}}{h_t}
                                      \left(1-\frac uR\right).       \tag{6}
~~~

For fixed $a,c$, (4) gives $`h_{t-u}/h_t\ge(a/(1+a))^u-o(1)`$ for every $u$ used. Also $`\ln h_t=O_a(k)`$ by the monomial count, and $`\ln N=O_{a,c}(d\ln n)=o(S)`$. Comparing (5) and (6), dividing by $a\ln p$ and taking a limit along any sequence of failures of the identity gives

~~~math
     \theta \ \ge
      \ \eta\left(
         \frac1a\sum_{u=1}^{R-1}
                  \left(\frac{a}{1+a}\right)^u\left(1-\frac uR\right)
                    -\frac{R\beta}{2a}\right).
~~~

As $a\to\infty$ the sum with the prefactor tends to

~~~math
           \int_0^c e^{-v}(1-v/c)\,dv=1-\frac{1-e^{-c}}c .
~~~

Choose $c$ so the resulting right side exceeds $\theta$, then fix $a$ sufficiently large that this still holds. The contradiction establishes the identity for every collection and every $U$ for sufficiently large inputs.

## Eliminating the growing list of coefficients

Work in complex affine space with $d+k$ coordinates $(Z,q)$. We bound the distinct lifted points in the projection of our pairs to $Z$. Start with the entire space. At each stage consider an irreducible component $V$ of dimension at least $m+k$ containing some pairs. In its function field the subfield generated by the $`q_i`$ over the constants has transcendence degree at most $k$. Thus some $m$ of the embedding coordinates are algebraically independent over this subfield. Apply the identity to these coordinates and the pairs on $V$. A coefficient in $q$ is nonzero somewhere on those pairs, so the identity polynomial is nonzero in the function field of $V$. It cuts $V$ properly and still contains all pairs there in its zero set.

The total degree of each cut is at most $t+mJ$. By the hypersurface case of Bézout, intersecting an irreducible component with such a proper cut gives components of lower dimension with sum of degrees at most $(t+mJ)\deg V$. Indeed one may take projective closure and then discard components at infinity. Continue until every component has dimension at most $m+k-1$, ignoring empty collections. The sum of degrees at the end is at most

~~~math
             (t+mJ)^{d+k}\le \exp(O_{a,c}(d\ln n))=\exp(o(S)).
~~~

For each final component $V$ there are at most

~~~math
            (\deg V)\left(1+2d^{3/2}e^{W/d}\right)^{\dim V}          \tag{7}
~~~

possible lifted points. To see this, normalize each embedding coordinate by $`R_h`$. The points then lie in the radius-$`\sqrt d`$ ball in the real subspace with conjugate coordinates paired. Their lattice has minimum at least $e^{-W/d}$ by the norm of an integral difference. In any current affine lattice slice of positive rank, the [dual lattice argument](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#counting-points-cut-out-by-the-identities) supplies a nonconstant linear functional taking at most $1+2d^{3/2}e^{W/d}$ levels on the slice of points. Extend the functional complex linearly, using the fact that the paired real subspace is a real form, and use only the $Z$ variables. If it is constant on the component, retain at most one level and reduce lattice rank. Otherwise on each possible level intersect by its hyperplane. This drops component dimension with sum of degrees no larger than before on that level. In either case the lattice rank drops and at rank zero there is at most one projected point. Induction gives (7).

The log of the parenthesis in (7) is $W/d+O(\ln n)$. Since $k=o(d)$ and $W\sim S$, summing (7) gives at most $\exp((\eta+o(1))S)$ projected points. Every exceptional residue contributes such a point, proving (2).
