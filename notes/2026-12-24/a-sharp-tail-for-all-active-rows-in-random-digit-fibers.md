# A sharp tail for all active rows in random digit fibers

## All witnesses on one sample

Let $\alpha$ be a nontorsion algebraic unit of log Mahler measure $H$.
Take $q\ge2$ with $\beta=\alpha^q$ of log measure $qH$, and fix $u\ge1$.
The labels are the elements of $\mathbb Z/q$, represented in $[0,q)$.
For a row space $U$ over $\mathbb Q(T)$, let $h(U)$ be the circle average of
the log Euclidean norm of its tuple of maximal minors, scaled to integral
polynomials without a common nonunit factor. Set $h(0)=0$.

On a set $A$ of labels allow every space $U$ supported there such that

* every polynomial row $f$ in $U$ satisfies $`\sum_i f_i(\beta)\alpha^i=0`$,
* for every subspace $W\subseteq U$ we have
  $h(U)-h(W)\le u(\dim U-\dim W)$.

Let $F(A)$ be the union of the supports of **all** these spaces. For a
uniform $m$-subset $`A_m`$ of the $q$ labels, write $`Z_m=|F(A_m)|`$.
For every integer $1\le a\le m\le q$ and an absolute $C$ we have

~~~math
        \boxed{\displaystyle
        \Pr(Z_m\ge a)\le
           \min\left\{1,\left(\frac{C m^2 u}{a q H}\right)^{a/2}\right\}.}
                                                                    \tag{1}
~~~

This controls even rows participating in different equations on different
subsets of the sample. The same exceptional set works at every width.

## Counting in both orders

The proof uses just monotonicity of $F$, the inclusion $F(A)\subseteq A$,
and the [arbitrary-set extension bound (2)](paying-only-for-the-remaining-dimension-when-translating-row-relations.md#how-many-labels-have-an-equation-of-bounded-height)

~~~math
    |\{y\notin B:y\in F(B\cup\{y\})\}|\le L|B|,
                  \qquad L=48u/H .                                  \tag{2}
~~~

The empty input works because a singleton admits no nonzero space.
The argument also gives (1) for $`0<u<1`$ by taking $`L=C_*u/H`$ with
$`C_*\ge1`$ from the [small-price extension (3)](keeping-every-random-row-at-powers-arbitrarily-close-to-one.md#the-extension-bound-at-small-prices).
We can assume $H\le u$, since otherwise the
[height lower bound (3)](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization)
excludes every nonzero witness. In particular $L\ge1$.

Put $\lambda=m^2 L/q$ and $R=a/\lambda$. It suffices to consider $R\ge256$.
Take $M=\lfloor m\sqrt R\rfloor$. Then $M^2 L/q\le a$ and
$M\le q/(L\sqrt R)\le q/16$ since $a\le m$.
Expose a uniform permutation and let $`A_v`$ denote its first $v$ labels.
Count the steps $`M<v\le2M`$ at which the newly added label belongs to
$`F(A_v)`$, calling this count $X$. At each step (2) bounds the conditional
probability by $4ML/q$. Iterating conditional expectations gives

~~~math
           \mathbb E e^X\le \exp(4(\mathrm e-1)a).
~~~

Read the same steps backwards. While $`Z_v\ge t`$, the next uniform
deletion hits an active label with probability at least $t/(2M)$.
On $`Z_M\ge t`$ the condition holds throughout, by monotonicity. Using
independent uniform numbers to choose first whether to hit an active
label and then a uniform label of the chosen kind, the hits dominate
independent Bernoulli trials of parameter $t/(2M)$ up to the first
failure of the condition. The count of actual hits is exactly $X$.
Thus for $1\le t\le M$, the binomial lower tail and the forward bound give

~~~math
     \Pr(Z_M\ge t)
       \le \Pr(X\ge t/4)+\Pr(\mathrm{Bin}(M,t/(2M))\lt t/4)
       \le \exp(4(\mathrm e-1)a-t/4)+e^{-t/16}.
~~~

Summing the tail gives $`\mathbb E e^{Z_M/32}\le C_0^a`$ for an absolute
$`C_0`$. Hence $`\mathbb E\binom{Z_M}{a}\le C_1^a`$ by expanding
$`(1+(\mathrm e^{1/32}-1))^{Z_M}`$. Conditional on $`A_M`$, the set $`A_m`$
is a uniform $m$-subset and $`F(A_m)\subseteq A_m\cap F(A_M)`$. Therefore

~~~math
     \Pr(Z_m\ge a)\le\mathbb E\binom{Z_m}{a}
       \le\frac{\binom{m}{a}}{\binom{M}{a}}\,\mathbb E\binom{Z_M}{a}
       \le (C_1m/M)^a .
~~~

Since $M\ge m\sqrt R/2$, this proves (1).

## Exact digit fibers at a prime reduction

Suppose $\alpha$ has degree $d$ and its minimal polynomial vanishes at
$x$ modulo a prime $p$. Fix integers $n,D\ge1$ with

~~~math
       nH+d\ln(nD)<\ln p,\qquad
       \ln(D\sqrt n)\le u\lt qH.                                      \tag{3}
~~~

On any set $J\subseteq[0,n)$ of integer sites with labels in $`A_m`$, use
digits $0,\ldots,D$ in the sum $`\sum_{j\in J}b_j x^j\bmod p`$.
Let $`J_*`$ be the sites of $J$ whose labels belong to $`F(A_m)`$.
**Every fiber fixes the digits on $`J\setminus J_*`$.**
If $`\Sigma_J`$ denotes the set of sums, then simultaneously for every $J$,

~~~math
       |\Sigma_J|=(D+1)^{|J\setminus J_*|}|\Sigma_{J_*}|.
                                                                    \tag{4}
~~~

In fact a nonzero digit difference polynomial $P$ giving a collision
must vanish at $\alpha$. Otherwise the absolute norm of $P(\alpha)$ is
divisible by $p$ and is at most $\exp(nH)(nD)^d$ by bounding each
conjugate separately. Write $`P(X)=\sum_i X^i f_i(X^q)`$ and divide the
tuple $f$ by its common polynomial factor $g$ in $\mathbb Z[T]$ to make
it primitive. Jensen's inequality and Parseval give

~~~math
       \ln M(g)+h(\mathbb Q(T)f)
             =\int_{|T|=1}\ln\|f(T)\|_2
             \le \ln\|P\|_2\le u ,
~~~

where the circle measure is normalized and the last norm uses
coefficients. Both terms on the left are nonnegative. Thus
$g(\beta)\ne0$ by (3), and the primitive tuple still gives an equation.
Every polynomial row of its line is a polynomial multiple over
$\mathbb Q[T]$, so the line is allowed. This places every differing
digit in $`J_*`$. For each assignment of the other digits the sums are
a translate of $`\Sigma_{J_*}`$, and these translates are disjoint.

For example, let $p>2^{n-1}$, $`\mathrm{ord}_p(x)\ge n`$, and
$`s=n^{-1}\ln|\sum_{j=0}^{n-1}\{0,x^j\}|`$. Along any sequence with
$s\to0$ and $s^{4/3}\ln n/\ln(1/s)\to0$, the
[common lift (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients)
gives such a reducing unit with $H=o(1)$ and $d\ln n=o(n)$.
Fix $B\ge1$, take $D=\lfloor n^B\rfloor$, $u=(B+1)\ln n$, and use
[the degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution)
to get $H\gg(\ln\ln n/\ln n)^3$. For $n^\rho\le Q\le n/2$ with
fixed $\rho>0$, (3) holds for large $n$ and the required powering
identity holds outside the [usual exceptional set](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle)
of $O(\ln n/\ln Q)$ primes
in $[Q,2Q]$. Thus (4) holds with

~~~math
          \Pr(Z_m\ge a)\le
             \left(\frac{C_B m^2(\ln n)^4}
                        {a q(\ln\ln n)^3}\right)^{a/2}.
~~~

Whenever $`Z_m>0`$ it is at least two. In particular $a=2$ bounds the
probability of any collision on a sample of size $m\ge2$.

## Sharpness for arbitrary units

For each $q\ge2$ take a real root $\alpha>1$ of $X^q-X-1$ and $u=1$.
It is a unit and $\alpha^q=\alpha+1$ preserves the field, so the
log measure becomes $qH$. We have $H\le\ln\sqrt3$ by Parseval.
For a short lower bound let $P$ be the minimal polynomial and $`P^*`$ its
reciprocal. Since $\alpha^{-1}$ is not a root, $`P/P^*`$ is nonconstant.
Its expansion at zero has integral coefficients and constant term
$\pm1$. Let $B$ be the product of $(z-w)/(1-\bar w z)$ over roots $w$
of $`P^*`$ inside the unit disk, with multiplicity. Then $`|B(0)|=e^{-H}`$.
Both $B$ and $`BP/P^*`$ are analytic on the closed disk with unit boundary
modulus, since $P$ and $`P^*`$ are coprime and have no unit circle roots.
Their nonconstant coefficients have modulus at most
$\sqrt{1-e^{-2H}}$ by Parseval. Comparing at the first nonconstant
term of $`P/P^*`$ gives $e^{-H}\le2\sqrt{1-e^{-2H}}$, so $H\gg1$.

Each consecutive pair $i,i+1$ with
$`0\le i<q-1`$ supports the line with entries $T-1,-1$. Its height is
at most $\ln\sqrt3$ and the equation is
$\alpha^{i+q}=\alpha^i+\alpha^{i+1}$.

Fix $\lfloor q/2\rfloor$ disjoint consecutive pairs. For
$2k\le m\le q/4$ and $m^2/q\le k$, the probability of selecting exactly
$k$ complete pairs is at least

~~~math
      \binom{\lfloor q/2\rfloor}{k}
          \frac{\binom{m}{2k}}{\binom{q}{2k}}
                \exp(-C_2m^2/q)
           \ \ge\ \left(\frac{c m^2}{kq}\right)^k .
~~~

Indeed, after forcing any specified $k$ pairs, at draw $j+1$ among
the remaining $m-2k$ draws at most $j$ mates are forbidden among
$q-2k-j$ labels. Multiplying the avoidance probabilities gives the
exponential factor. The last inequality uses
$(N/r)^r\le\binom Nr\le(\mathrm e N/r)^r$. This event forces
$`Z_m\ge2k`$, matching the exponent in (1) for even thresholds.
The unit varies with $q$ and its measure stays bounded away from one.
The example establishes sharpness for the general activation estimate.
