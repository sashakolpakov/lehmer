# The cost of repeated roots in a sum of dyadic dilates

Suppose $y=z^{2^J}$ modulo a prime. Take one binary sumset on the powers of $y$ and add copies multiplied by $z,z^2,z^4,\ldots,z^{2^{J-1}}$. A repeated root modulo two of the lifted polynomial of $z$ forces an extra binary choice **at every step of this chain**. These contributions add even when the total number of choices obtained this way exceeds the degree. Only the original list needs all its sites in the count.

## The dyadic statement

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and take $y$ of order at least $n$ modulo $p$. Use

~~~math
  B=\left\{\sum_{i=0}^{n-1}\epsilon_i y^i:\epsilon_i\in\{0,1\}\right\},
  \qquad S=\ln|B|,\quad \rho=S/n,\quad 0\lt\rho\le10^{-30},
  \qquad t=\frac{1}{10^5\rho}.
~~~

For a set $D$ of nonzero residues containing $1,y$, let $T=\sum_{a\in D}a\cdot B$, taking a separate summand for each distinct scalar. Throughout suppose

~~~math
                           \ln|T|\lt (2-2e^{-t})S.                    \tag{1}
~~~

If (1) fails we already have the indicated lower bound on the sumset.

**Theorem 1.** Suppose $J\ge1$, $z^{2^J}=y$ and $D$ includes $1$ and the powers $z^{2^j}$ for $0\le j\le J$. There is a nontorsion algebraic unit $\gamma$ reducing to $z$, with $\beta=\gamma^{2^J}$ reducing to $y$ and $\mathbb Q(\gamma)=\mathbb Q(\beta)$. Their common degree $d$ satisfies

~~~math
         2^J\ln M(\gamma)+\frac{d}{4n}\ln(1/\rho)\le\rho .            \tag{2}
~~~

Write $r_u$ for the multiplicity of each distinct root $u$ of the monic minimal polynomial $P_\gamma$ modulo two, over $\overline{\mathbb F}_2$. Define

~~~math
    A=\sum_{i=1}^J\sum_u \left\lceil\frac{r_u-1}{2^i}\right\rceil,
    \qquad \kappa=40t e^{-2t}.
~~~

Then

~~~math
 \boxed{\displaystyle
        \ln|T|\ge S+A\ln2-\kappa(n+A)
                  \ge (1-e^{-t})S+(\ln2-\rho e^{-t})A.}               \tag{3}
~~~

If $n+A\le e^{2t}$ the first error can be omitted. Let $r$ count the distinct roots and $R$ those of multiplicity at least two. Then

~~~math
            A\ge \sum_u\lfloor r_u/2\rfloor+(J-1)R
                    \ge (d-r)/2+(J-1)R .
~~~

In particular, when all multiplicities are at most two, $A=J(d-r)$. With the larger set of dilates $z^j$ for all $0\le j\le 2^J$, one may always take

~~~math
                        A=J\sum_u\lfloor r_u/2\rfloor .               \tag{4}
~~~

These statements use the polynomial of the common lift. They require no assumption on its index in the maximal order. If the specified chain has repetitions, the small-sum hypothesis itself will exclude them. The lower bounds apply also if extra copies of any scalar are used, by first deleting those copies.

## A common lift for the joint kernel

We strengthen the choice of lift in [the addition and multiplication table theorem](lifting-the-addition-and-multiplication-tables-of-binary-dilates.md#a-joint-sum-in-the-prime-cycle). That theorem gives a unit $\beta$ reducing to $y$, with degree $d$ and

~~~math
               \ln M(\beta)+\frac{d}{4n}\ln(1/\rho)\le\rho,
~~~

as well as nonzero lifts $\widehat a\in\mathbb Q(\beta)$ of the scalars, preserving the pairwise sum and product tables, with $\widehat1=1$ and $\widehat y=\beta$. In particular $d\le n$.

Use the joint list with entries $a y^j$ for $a\in D$ and $0\le j\lt n$. In its modular integer kernel $\Lambda$ let $M_0$ minimize

~~~math
                 (n|D|-\mathop{\mathrm{rank}} M)t+\ln\det M
~~~

with greatest rank at ties and Euclidean covolumes. The lifts can be chosen to satisfy

~~~math
    \sum_{a\in D}\widehat a\, V_a(\beta)=0
       \quad\text{whenever}\quad
       (V_a)_{a\in D}\in\mathop{\mathrm{span}}_{\mathbb Q}M_0 .           \tag{5}
~~~

Here the coordinates in a list are interpreted as coefficients in ascending order. To prove (5), take a basis of $M_0$ as additional unshifted vectors in [the scalar identity argument (8)](lifting-the-addition-and-multiplication-tables-of-binary-dilates.md#scalar-identities-before-choosing-a-field). Every shift by $0,\ldots,3n$ of the whole basis is in the minimizing lattice on the lists of length $4n$, by isometric inclusion since shifting multiplies the value by a nonzero residue. That larger lattice is saturated by (6) of the cited proof.

For detail let $F$ be the base gcd there and use the fractions $f_a/g_a$ of degree below $n$ with $f_a(y)/g_a(y)=a$. For each added vector the polynomial

~~~math
       \sum_{a\in D}V_a f_a\prod_{b\ne a}g_b
~~~

has remainder modulo $F$ whose shifts through $n$ on the base list belong to the larger rational span. Indeed multiply the vector by the remainder of $\prod_b g_b$ modulo $F$, and use the relations $g_a e_a=f_a e_1$ with multipliers given by the remainders of $V_a\prod_{b\ne a}g_b$. All operations are modulo the span, which contains every fitting multiple of $F$ on every list. The multipliers have degrees below $n$, so the extra shifts through $n$ fit. The monic gcd of $F$ and all the original and added polynomials thus still vanishes at $y$ modulo $p$, by taking the ideal modulo $F$ and using saturation. Choose $\beta$ from a factor of this gcd vanishing at $y$. All denominators are nonzero there by reduction. This proves (5) while retaining all the original conclusions.

For the dyadic list the product identities give $\widehat{z^{2^j}}=\gamma^{2^j}$ with $\gamma=\widehat z$. Thus $\gamma^{2^J}=\beta$, so $\gamma$ and its inverse are integral. The fields coincide because $\gamma\in\mathbb Q(\beta)$ and $\beta$ is its power. The heights give (2) by counting the conjugates. All these powers, including the zeroth power, are distinct since $\gamma$ is nontorsion, so the corresponding residues in the specified list must also be distinct. If every exponent through $2^J$ is included, induction using products with $z$ gives the same conclusion for every one of them.

## The cost of adding several dilates

The next statement applies to any $D$ satisfying (1), with the same choice of lifts for all tests. Put $O=\mathbb Z[\beta]$. Choose any initial scalar $a_0$ and then disjoint nonempty groups $D_1,\ldots,D_s$ of additional scalars in $D$. Form the additive groups

~~~math
     O_0=\widehat a_0 O,\qquad
     O_i=O_{i-1}+\sum_{a\in D_i}\widehat a O .
~~~

They have rank $d$ and successive indices are finite by clearing denominators in the common field. In each group choose any set of sites $`J_i\subseteq D_i\times\{0,\ldots,n-1\}`$. Let $Y_i$ count the distinct binary sums of $\widehat a\beta^j$ on those sites **modulo** $O_{i-1}$. Write $w=n+\sum_i|J_i|$.

**Theorem 2.** Every such choice satisfies

~~~math
         \boxed{\displaystyle
             \ln|T|\ge S+\sum_i\ln Y_i-\kappa w .}                    \tag{6}
~~~

The error vanishes for $w\le e^{2t}$. In particular (3) holds for $A=\sum_i b_i$ whenever $b_i$ sites in group $i$ have distinct binary subset sums modulo $O_{i-1}$. One may take

~~~math
          b_i=\dim_{\mathbb F_{\ell_i}}
                     O_i/(O_{i-1}+\ell_i O_i)
~~~

with independently chosen primes $\ell_i$. Indeed the available sites span this vector space, since $n\ge d$. Choose a basis among them. The sum of these dimensions can exceed the dimension of the single quotient $O_s/(O_0+\ell O_s)$ even if all the primes equal $\ell$.

For a single scalar $a$ at step $i$, the index calculation uses the ideal $`I_i=\{v\in O:\widehat a v\in O_{i-1}\}`$. In the [chain of cyclic quotients](the-order-index-detected-by-affine-intersections-of-binary-sums.md#a-bound-at-every-width-in-the-order) for $O/I_i$, take $b_i$ to be the number of indices with $h_j>1$. The corresponding sites have distinct binary sums modulo $O_{i-1}$ by considering the largest differing bit. This gives a factor two for every nontrivial cyclic quotient, including those of order two.

### Proof of the count

Use one binary word on the first scalar for each of the $|B|$ distinct values. These words have distinct lifted values by reduction. On group $i$ use one binary word on $J_i$ for each of the $Y_i$ classes. The resulting $|B|\prod_i Y_i$ tuples have distinct lifted totals. Indeed the last differing group separates the totals modulo the preceding group. If only the initial word differs, its lifted value separates them.

Inside a fiber of the modular total subtract one fixed word from every word. These differences lie in $\Lambda$, have norm at most $\sqrt w$ and are supported on the same $w$ sites. They project to distinct points off the real span of $M_0$ by (5), since an integral vector in this span is in its rational span. The projected kernel has every rank-$`j`$ sublattice of covolume at least $e^{jt}$, strictly greater for $j>0$. Intersect it with the projection of the coordinate space on the active sites. The resulting lattice has rank at most $w$. The [stable Gaussian count](the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting) bounds the fiber size by $\exp(40w t e^{-2t})$. If $\sqrt w\le e^t$ there is only one point since every nonzero projected vector has norm greater than $e^t$. This proves (6). Finally $40t e^{-t}\le\rho$ by $t=1/(10^5\rho)$ and the stated range of $\rho$, proving the second bound in (3).

## The repeated roots on each step of the chain

Start with $a_0=1$. At step $i=1,\ldots,J$ add just the scalar with lift $c=\gamma^{2^{J-i}}$. Thus $c^{2^i}=\beta$. All preceding lifts and $\beta$ belong to $\mathbb Z[c^2]$, so $O_{i-1}\subseteq\mathbb Z[c^2]$. Each $c$ generates $\mathbb Q(\beta)$ since it is in that field and has $\beta$ as a power. Its minimal polynomial $P_c$ is congruent to $P_\gamma$ modulo two by Frobenius on the conjugates.

Suppose $c f(\beta)\in O_{i-1}$ for $f\in\mathbb Z[Y]$. Then for some $g\in\mathbb Z[Y]$ we have

~~~math
             X f(X^{2^i})\equiv g(X^2)\pmod{P_c(X)}.
~~~

Reduce modulo two and substitute $X=u+T$ at a root of multiplicity $r_u$. The right hand side has only even powers of $T$. In $(u+T)f(u^{2^i}+T^{2^i})$ the odd powers come precisely from $T f(u^{2^i}+T^{2^i})$. Thus

~~~math
             \mathop{\mathrm{ord}}_{u^{2^i}}(f\bmod 2)
                      \ge \left\lceil\frac{r_u-1}{2^i}\right\rceil .
~~~

The points $u^{2^i}$ are distinct as $u$ varies. Consequently, writing $b_i=\sum_u\lceil(r_u-1)/2^i\rceil\le d$, the first $b_i$ sites of this scalar give distinct binary sums modulo $O_{i-1}$. Otherwise their signed difference would give a nonzero polynomial modulo two of degree below $b_i$ satisfying all these divisibilities. This proves (3) from (6).

### Using all intermediate powers

With all the powers present, take $D_i$ to be the residues with lifts $c^a$ for odd $1\le a\lt 2^i$, where again $c=\gamma^{2^{J-i}}$. The groups are disjoint by the exact powers of two dividing the exponents of $\gamma$. At step $i$,

~~~math
                    O_{i-1}=\mathbb Z[c^2],\qquad O_i=\mathbb Z[c].
~~~

Indeed before that step all even exponents below $2^i$ are present over $O$ and afterwards all exponents are present, with $c^{2^i}=\beta$. Modulo two the quotient $O_i/(O_{i-1}+2O_i)$ is the vector space of $\mathbb F_2[X]/(P_c\bmod 2)$ modulo the image of $\mathbb F_2[X^2]$. After extending scalars to $\overline{\mathbb F}_2$, its summand at $u$ is the truncated polynomial space modulo $T^{r_u}$ divided by its even powers. The even parts are all attainable independently by the Chinese remainder theorem in the variable $X^2$, since the points $u^2$ are distinct. The remaining odd powers number $\lfloor r_u/2\rfloor$. This gives the dimension asserted at each step in (4), and (6) proves the result.

### Other prime powers

The same argument works for $y=z^{\ell^J}$ at any rational prime $\ell$ if $D$ includes the intermediate powers along addition chains giving the products from $z^{\ell^j}$ to $z^{\ell^{j+1}}$. These ensure the same lift identities by the multiplication table. For the short list, use only the sites at $z^{\ell^j}$, ignoring other added scalars in the count. With $r_u$ now the multiplicities of $P_\gamma$ modulo $\ell$, the two respective choices in (3) become

~~~math
      \sum_{i=1}^J\sum_u\left\lceil\frac{r_u-1}{\ell^i}\right\rceil,
       \qquad
      J\sum_u\left(r_u-\left\lceil r_u/\ell\right\rceil\right).
~~~

For the first formula the powers $1+h\ell^i$ in the expansion are disjoint from all multiples of $\ell$. For the second, group the full list by the exact $\ell$-adic valuation of the exponent. The local image consists of powers of $T$ divisible in exponent by $\ell$. In either case the growth counts binary choices independently of $\ell$.

These bounds apply under the small-sum hypothesis (1). A squarefree reduction at the tested prime gives no extra term by this argument. The proof does not exclude that case or give an absolute lower bound for $\rho$.
