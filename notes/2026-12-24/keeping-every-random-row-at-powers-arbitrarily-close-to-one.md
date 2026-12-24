# Keeping every random row at powers arbitrarily close to one

## Ordinary binary sums

Fix $`0<\theta<1`$ and $`0<\eta<1`$. Let $p$ be an odd $n$-bit prime and let $x$ have order at least $n$ modulo $p$. For $n^\eta\le Q\le n/2$ omit $`O_\eta(1)`$ primes $q$ in $[Q,2Q]$ depending on $p,x$. At any remaining prime $q$, choose $\lfloor q^\theta\rfloor$ labels uniformly without replacement from $\mathbb Z/q$. Use **every** position in $[0,n)$ with a selected residue modulo $q$.

With probability $1-o(1)$, every nonempty subset $J$ of those positions satisfies

~~~math
    \boxed{\displaystyle
       \ln\left|\sum_{j\in J}\{0,x^j\}\right|
          \ge c(1-\theta)\ln\!\left(\frac2{1-\theta}\right)|J| }       \tag{1}
~~~

with $c>0$ absolute. No sampled label is discarded. This leaves open uniform exponential growth for the full set of positions.

The proof first bounds the number of forbidden extensions at **every** positive price. A set carrying a relation space at small price has many orders in which to delete its labels. Counting these orders in reverse improves the probability estimate over a union bound for the first forbidden step.

## The extension bound at small prices

Use the [height and admissibility definitions](paying-only-for-the-remaining-dimension-when-translating-row-relations.md#how-many-labels-have-an-equation-of-bounded-height). Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$, $q\ge2$ integral and $\beta=\alpha^q$ with $\ln M(\beta)=qH$. On coordinates $0,\ldots,q-1$ use row spaces over $\mathbb Q(T)$. A space $U$ is admissible if every polynomial row $f$ in it satisfies $`\sum_a f_a(\beta)\alpha^a=0`$. Its height $h(U)$ is the normalized circle mean of the log norm of its primitive tuple of maximal minors $`P_U`$, scaled to integral polynomials with no common nonunit factor. Set $h(0)=0$.

For a fixed label set $A$ of size $m\ge1$ let $E$ consist of all $i$ outside $A$ with an admissible witness $`U_i`$ supported on $`A\cup\{i\}`$, using coordinate $i$, and satisfying at price $u>0$

~~~math
                h(U_i)-h(W)\le u(\dim U_i-\dim W)
                         \quad(W\subseteq U_i).                       \tag{2}
~~~

Then

~~~math
                       N=|E|\le C m u/H                              \tag{3}
~~~

with $C$ absolute. For $u\ge1$ this is the [previous extension bound (2)](paying-only-for-the-remaining-dimension-when-translating-row-relations.md#how-many-labels-have-an-equation-of-bounded-height). For $1/16\le u\le1$ use that bound at price one by inclusion. We prove (3) for $`0<u<1/16`$.

### Two coordinates and the remaining dimension

Write $`\ell_a(U)`$ for the diagonal entry at $a$ of the orthogonal projection onto the row space at a circle point, defined almost everywhere. For any used coordinate $a$ of a space $U$ satisfying (2),

~~~math
                       \int\ell_a(U)\ge e^{-2u}.                     \tag{4}
~~~

Indeed $`\ell_a(U)`$ is the fraction of the squared norm of $`P_U`$ on minors using $a$, by taking orthonormal rows. This subtuple equals up to signs $`g P_{U'}`$ with $`U'=U\cap\{z_a=0\}`$ and $g$ a nonzero integral polynomial by primitivity. Thus $`-\tfrac12\int\ln\ell_a(U)=h(U)-h(U')-\ln M(g)\le u`$. Apply Jensen.

We will use a dimension estimate on a space $R$ in $m$ coordinates. If $`\int(1-\ell_a(R))\le v<1`$ for every coordinate, then its codimension $d$ satisfies

~~~math
                         d\ln(1/v)\le2h(R).                         \tag{5}
~~~

For positive $d$ choose a nonzero primitive Plücker coordinate of the bilinear annihilator of $R$, indexed by $I$ of size $d$. Its log measure is nonnegative. By complementary minors the annihilator has height $h(R)$, and its projection diagonal is $`1-\ell_a(R)`$ by complex conjugation. Applying Hadamard to orthonormal rows on columns $I$ bounds that log measure by
$`h(R)+\tfrac12\sum_{a\in I}\int\ln(1-\ell_a(R))`$. Jensen gives (5).

Assume $N>0$. Fix the witnesses, discard any unused labels of $A$ and use $m$ for the remaining size, positive by admissibility. Set $`R_i=U_i\cap\{z_i=0\}`$ and $`R=\sum_i R_i`$ on $A$. For any $a\in A$ choose $i$ using $a$. The projection lost from $`U_i`$ to $`R_i`$ has rank one and diagonal entry $`\ell_i(U_i)`$ at $i$. Therefore

~~~math
        \ell_a(R)\ge\ell_a(R_i)
                     \ge\ell_a(U_i)-(1-\ell_i(U_i)).
~~~

So $`\int(1-\ell_a(R))\le4u`$ by (4). Also $h(R)\le2um$. Indeed on adding $`R_i`$ to a previous sum $R'$ with rank increase $t>0$, [height submodularity](expressing-one-more-residue-class-by-several-translated-relations.md#height-and-specialization) bounds the increment by $`h(R_i)-h(R_i\cap R')\le u(t+1)\le2ut`$, using $`h(R_i)\le h(U_i)`$ and (2). By (5),

~~~math
                  d=m-\dim R\le\lambda m,\qquad
                       \lambda=\frac{4u}{\ln(1/(4u))}.
~~~

The column kernel of all witnesses on $A\cup E$ has dimension at most $d$, since restriction to $A$ is injective there and has image annihilated by $R$.

### Summing the costs of translates

In [the rounds of random translates](paying-only-for-the-remaining-dimension-when-translating-row-relations.md#the-spaces-after-each-round) retain $k=\lceil q/N\rceil$ shifts per round and $b=km$. Only the initial estimate (3) there changes. The set of possible leading coordinates of the original column kernel has size at most $d$. For the column kernel dimension $`d_j`$ on the domains covered through round $j\ge1$, the same leading-coordinate calculation gives

~~~math
 \begin{aligned}
  \mathbb E d_j
  &\le q\left[(1-(N+m-d)/q)^{jk}-(1-(N+m)/q)^{jk}\right]
  \\ &\le jk d(1-N/q)^{jk-1}\le\lambda b j e^{1-j}.
 \end{aligned}
~~~

The [charges (4)–(7)](paying-only-for-the-remaining-dimension-when-translating-row-relations.md#using-all-old-expressions-for-new-inputs) apply unchanged for positive $u$. The only term in their sum previously using $u\ge1$ is the logarithm in (6) there. By concavity and monotonicity of $z\ln(1+b/z)$, extended by zero at zero,

~~~math
   \sum_{j\ge1}\mathbb E\left[\frac{d_j}2\ln(1+b/d_j)\right]
     \le\frac{b\lambda}2\sum_{j\ge1} j e^{1-j}
                     \big(\ln(1+1/\lambda)+j-1\big)\ll bu .
~~~

Here $\lambda\ln(1+1/\lambda)\ll u$. Hence [the total expected charge](paying-only-for-the-remaining-dimension-when-translating-row-relations.md#summing-the-charges) is $O(bu)$. If $qH$ exceeds a sufficiently large multiple of $bu$, with positive probability every sum stays admissible even though eventually all shifts appear and the kernel is zero. This is impossible. Since $b\le2qm/N$, (3) follows.

## Counting all deletion orders

Call a set good when every nonzero admissible space $U$ supported on it has $h(U)>u\dim U$. Take $`0<u\le1/16`$ and put

~~~math
        \delta=\frac{2u}{\ln(1/(2u))},\qquad
        z=\frac{64C m^{1+\delta}u}{qH},\qquad C\ge1
~~~

with $C$ as in (3). For a uniform $m$-subset of the $q$ labels, if $z\le1/2$ then

~~~math
          \boxed{\displaystyle
          \Pr(\text{sample is not good})\le3z^{\lceil1/\delta\rceil}.} \tag{6}
~~~

In particular $`m\le c_0(qH/u)^{1/(1+\delta)}`$ suffices with a small absolute $`c_0`$ for the failure probability to tend to zero as $u\to0$. For fixed small $u$ the same holds when $m=o((qH/u)^{1/(1+\delta)})$.

A bad sample contains the support of a nonzero admissible space $U$ satisfying (2). Indeed start from a violation of goodness and pass to any subspace violating (2) until none remains. Each step preserves the violation of goodness and strictly lowers the dimension. Let $s=\dim U$ and $t=s+d$ be its support size. Admissibility excludes $d=0$. By (4) and (5) on this support, $d\le\delta s$ since $h(U)\le su$.

From this support delete $s$ labels successively. At current dimension $k$, starting with $k=s$, the current space has height at most $su$. Inside it descend as before to a subspace satisfying (2) at price $2su/k$. Its dimension is at least $k/2$, since every discarded dimension in the descent costs more than $2su/k$ in lost height, and heights stay nonnegative. Choose any coordinate used by this subspace, giving at least $k/2$ choices. Delete that coordinate by intersecting the **current space before descent** with its coordinate kernel. This drops the dimension by exactly one and cannot increase height. Retain all remaining labels, including any now unused.

There are at least $s!/2^s$ resulting orders per support. Read an order backwards from its $d$ final labels. The $k$-th addition has a witness at price $2su/k$ on the $d+k-1$ previous labels and the added label. By (3) the number of possible supports for this $s,d$ is at most

~~~math
  \binom qd\frac{2^s}{s!}
       \prod_{k=1}^s\frac{2C(d+k)su}{kH}
      =\binom qd\frac{(4Csu/H)^s}{s!}\binom{s+d}d.
~~~

Each support lies in the sample with probability at most $(m/q)^{s+d}$. Thus its class contributes at most

~~~math
            (em/d)^d\binom{s+d}d
                    \left(\frac{4eCmu}{qH}\right)^s\le z^s ,
~~~

using $d\le\delta s$ and $`\delta<1/8`$. Summing over $s\ge r=\lceil1/\delta\rceil$ and at most $\delta s$ values of $d$ gives (6), since $`\sum_{s\ge r}\delta s z^s\le(2\delta r+2\delta)z^r`$.

## Every subset of the selected rows

For a good sample with $`mu<qH`$, take any finite set $J$ of nonnegative positions in these rows. The [lattice transfer](expressing-one-more-residue-class-by-several-translated-relations.md#greedy-sampling-and-the-prime-cycle) shows that the minimizing lattice among the integral relations of the powers $\alpha^j$ on $J$, at price $u$ per missing dimension, is zero. The argument works for all $u>0$. Indeed the [module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations) uses only optimality on sublattices. A nonzero optimizer would give a formal row space of rank $s\le m$ with height at most $su$, admissible because $`su<qH`$ excludes a rank loss at $\beta$.

The minimum of log covolume plus price times codimension is therefore $`u|J|`$. Increasing the price to $\ln\sqrt2$ cannot decrease the minimum. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives log support at least $`u|J|/48`$ at $\alpha$, and the same lower bound for the negative log largest atom.

To prove (1), set $a=1-\theta$ and $`u=c_1 a\ln(2/a)`$ for a sufficiently small absolute $`c_1>0`$. We may ensure $u\le1/16$ and $\delta\le a/2$ since $\ln(1/(2u))\ge\tfrac12\ln(2/a)$. If the minimum log support per position over nonempty masks at $x$ is already at least $u/96$, we are done. Otherwise the [common lift (1)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) from a minimizing mask gives a unit $\alpha$ with loss at most $u/96$ per position on every mask. Indeed the loss divided by the minimum rate tends to zero with that rate, so the claim follows by choosing $`c_1`$ sufficiently small.

By the [degree bound and stride exclusions](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle), $H\gg(\ln n)^{-3}$ and $\ln M(\alpha^q)=qH$ apart from $`O_\eta(1)`$ primes in range. For $m=\lfloor q^\theta\rfloor$ we have $z\ll q^{-a/2}(\ln n)^3=o(1)$, which also ensures $`mu<qH`$. Apply (6) and subtract the transfer loss to prove (1).
