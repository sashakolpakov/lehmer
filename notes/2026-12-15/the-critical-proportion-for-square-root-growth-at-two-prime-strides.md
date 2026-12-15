# The critical proportion for square-root growth at two prime strides

For a prime $p$ put $m=\lceil\log_2p\rceil$. Write $A_j(x)$ for the ordinary subset sums of $1,x,\ldots,x^{j-1}$, with $`A_0(x)=\{0\}`$. Take distinct primes $r<s\le2m$ with $rs>m$, and write $Y=\max(|A_m(w^r)|,|A_m(w^s)|)$. The centers considered here are all $w\in\mathbb F_p^\times$ whose order exceeds $\sqrt p$ and is coprime to $rs$.

Put $B=12{,}432{,}332$, $D=16{,}479{,}802$, $u=\log_2 B-47/2$ and $v=\log_2 D-24$. The critical proportion is

```math
 \lambda_* = \frac{u-v}{48u-47v}
   =0.0209539426976\ldots,\qquad 1/\lambda_*=47.7237155045\ldots .
```

There is an absolute $C>0$ and a set of primes of relative density one on which, for all sufficiently large $p$, every such pair and center satisfies

```math
                 s\ge\lambda_*m \quad\Longrightarrow\quad
                 Y>\frac{\sqrt p}{(\ln p)^C}.                         \tag{1}
```

For each fixed $`c<\lambda_*`$ there are prescribed pairs with $s\ge cm$ and a fixed $\delta>0$ for which some center has $Y\le p^{1/2-\delta}$ on a positive proportion of primes in every sufficiently large dyad $(2^{m-1},2^m]$. At $`c=\lambda_*`$ a positive dyadic proportion admits $Y\le p^{1/2+o(1)}$ for prescribed pairs with $`s\ge\lambda_*m`$. Thus the endpoint in (1) is included and its exponent is sharp.

## Interpolating the two finite counts

The minimum of $|A_j(\gamma)|$ over nontorsion algebraic units is strictly above $2^{j/2}$ for $1\le j\le47$. The minima at 47 and 48 are $B$ and $D$, both attained by the plastic number $\rho$, the positive root of $X^3-X-1$. In particular $u>0>v$. [Finite support minima through width 48](binary-subset-sum-minima-through-width-48.md)

On a single density-one set, if $Y\le\sqrt p/(\ln p)^C$, the two-stride inverse theorem supplies a nontorsion unit $\gamma$ and a lift $\beta$ of $w^r$ with $\beta^s=\gamma$ and $[\mathbb Q(\beta):\mathbb Q(\gamma)]=s$. It also gives $|A_m(\beta)|\le(1+o(1))|A_m(w^r)|$ uniformly. Linear independence of $1,\beta,\ldots,\beta^{s-1}$ over $\mathbb Q(\gamma)$ makes the native cardinality exactly the product of the $s$ support sizes at $\gamma$ obtained by splitting the positions modulo $s$. [Two-stride inverse theorem](../2026-12-13/binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#recovering-the-common-algebraic-source-from-two-small-supports)

If $s\ge m/47$, every nonempty class has length at most 47, and the product exceeds $2^{m/2}$. If $m/48\le s\le m/47$, there are $48s-m$ classes of length 47 and $m-47s$ of length 48. Their product is at least the integer

```math
 T(m,s)=B^{48s-m}D^{m-47s},\qquad
 \log_2 T(m,s)-m/2=(48u-47v)(s-\lambda_*m).                         \tag{2}
```

At $`s\ge\lambda_*m`$ this gives $|A_m(\beta)|\ge2^{m/2}\ge\sqrt p$, contradicting the assumed upper bound. More generally the same argument gives $`Y\ge\min\{(1-o(1))T(m,s),\sqrt p/(\ln p)^C\}`$ throughout the interpolation interval. Formula (2) can be tested without logarithms by comparing $T(m,s)^2$ to $2^m$.

## Ordinary words giving the matching upper bound

In fact for every prescribed pair in the interpolation interval a positive proportion of each sufficiently large dyad has a center with $Y\le T(m,s)$. The pair may vary with $m$ and is fixed before the prime in the dyad is chosen. The positive proportion can be taken independently of that choice.

The native counts satisfy $|A_j(\rho)|\le D^{j/48}$ for every $j\ge48$. The following exact check from the repository root covers $48\le j\le95$. For $j\ge96$ split off 48 positions and use submultiplicativity. [Certificate counting one word per plastic endpoint](../2026-12-13/verify_finite_binary_support_minima.py)

```python
from runpy import run_path

counts = run_path("notes/2026-12-13/verify_finite_binary_support_minima.py")[
    "plastic_lexicographic_counts"
](95)
assert (counts[46], counts[47]) == (12_432_332, 16_479_802)
assert all(counts[j - 1] ** 48 <= counts[47] ** j for j in range(48, 96))
```

Select a scalar reduction $y$ of $\rho$ with order $U>\sqrt p$ coprime to $rs$. Here are the uniform prime quantifiers. The unrestricted high-order readings have lower dyadic proportion $a>0$. For a fixed sufficiently large $K$ and $r>K$, Brun–Titchmarsh excludes at most $O(1/K)+O(1/s)<a/2$ of all dyadic primes by deleting $p\equiv1\pmod r$ or $p\equiv1\pmod s$. For $r\le K$ use the fixed positive-proportion set with $U$ coprime to every prime through $K$, then delete $p\equiv1\pmod s$ at cost $O(1/s)=o(1)$ since $s>\sqrt m$. Taking the smaller retained proportion proves the assertion. [High-order readings with finitely many prescribed primes absent from the order](../2026-12-13/counting-multipliers-of-one-exact-order-from-independent-units.md#an-unconditional-bound-for-one-source-and-its-powers)

Choose $w=y^{(rs)^{-1}\bmod U}$. It has order $U$. Splitting the powers of $w^r$ into classes modulo $s$ gives at most $T(m,s)$ possible sums, because $(w^r)^s=y$ and every subset sum at $y$ is an image of one at $\rho$. For $w^s$ use classes modulo $r$. If $r\ge m/48$, the bound is $T(m,r)\le T(m,s)$ by (2). At $r<m/48$ all classes have length at least 48, giving at most $D^{m/48}\le T(m,s)$. This proves the asserted bound on both ordinary supports.

For $`c<\lambda_*`$ take the first two primes above $\lambda m$ for fixed $`\max(c,1/48)<\lambda<\lambda_*`$. Both are $(\lambda+o(1))m$ by the prime number theorem. Formula (2) gives a fixed exponent loss below $1/2$. Taking $`\lambda=\lambda_*`$ instead gives the endpoint upper bound. For a prescribed sequence with $`s/m\to\lambda\in(1/48,\lambda_*)`$, the same lower and upper estimates give $Y=(1+o(1))T(m,s)$ at the constructed centers on a positive proportion of every sufficiently large dyad, since there $T(m,s)$ is smaller than $\sqrt p/(\ln p)^C$ by a fixed power of $p$.
