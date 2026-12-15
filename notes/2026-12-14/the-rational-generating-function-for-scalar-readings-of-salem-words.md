# The rational generating function for scalar readings of Salem words

Let $\lambda$ be a Salem number of degree $d$, fix $b\ge1$ with $\beta=\lambda^b<\sqrt2$, and choose a nonempty list $J$ of offsets from $0$ through $b-1$ containing zero. Repeated offsets specify independent bits. Let $L_J=\sum_{j\in J}\lambda^j\mathbb Z[\beta]$ and let $L:L_J\to\mathbb Z$ be any surjective additive map. For $m\ge0$ define

```math
 T_m=\left\{\sum_{i=0}^{m-1}\sum_{j\in J}\epsilon_{ij}L(\lambda^j\beta^i):
                      \epsilon_{ij}\in\{0,1\}\right\},\qquad
 H_m=\sum_{i=0}^{m-1}\sum_{j\in J}|L(\lambda^j\beta^i)|.
```

At every sufficiently large width, translating $T_m$ to have minimum zero gives all the integers from $0$ through $H_m$ except for a fixed finite set $F$ near zero and its reflection $H_m-F$. In particular

```math
 |T_m|=1+H_m-2|F|.                                                     \tag{1}
```

Write $P_b$ for the minimal polynomial of $\beta$ and $Q_b(z)=z^dP_b(1/z)$. The series $\sum_{m\ge0}|T_m|z^m$ is rational. Its reduced denominator with constant term one is exactly $Q_b(z)$ or $(1-z)Q_b(z)$. Thus the scalar counts determine $P_b$, including from any tail of widths. The proof gives a terminating finite check for the tail and its exceptions at each fixed input. For a nonzero map with image $g\mathbb Z$, division by $g$ gives the same counts.

## From a lattice fiber to an interval of integers

Orient $L$ by a choice of sign. Extend it rationally to $K=\mathbb Q(\lambda)=\mathbb Q(\beta)$ and write $`L(y)=\mathop{\mathrm{Tr}}_{K/\mathbb Q}(uy)`$ with $u\in K$ and expanding real conjugate $u_+>0$. The trace pairing is nondegenerate. Put $S_\pm=\sum_{j\in J}\lambda^{\pm j}$ and $I=[0,\beta/(\beta-1)]$. The periodic covering theorem (2), in the original coordinates, represents every $y\in L_J$ when its expanding coordinate divided by $\beta^{m-1}$ and its contracting coordinate belong to fixed compact interior intervals of $S_+ I$ and $S_- I$, respectively, and its neutral coordinates remain bounded. Indeed, undoing the centering rotates each neutral coordinate and leaves its norm unchanged. The theorem supplies a positive neutral neighborhood for every $\beta<\sqrt2$, also for a single row. [Periodic covering theorem](the-volume-of-periodic-rows-of-binary-powers-at-a-salem-number.md#filling-the-periodic-mask)

Denote the real contracting coordinate by a subscript $-$. The kernel lattice $\Gamma=\ker L\cap L_J$ has rank $d-1\ge2$. Its contracting coordinates form a dense subgroup of $\mathbb R$. A discrete subgroup there is cyclic and the field embedding is injective. For any $\eta>0$ we can therefore choose $d-1$ independent vectors in $\Gamma$ whose contracting coordinates have total absolute value less than $\eta$. First take a nonzero vector with arbitrarily small contracting coordinate. Extend it to an independent list in $\Gamma$ and subtract integer multiples of the first vector from each of the others.

Fix a compact subinterval of the interior of $u_+ S_+ I$. For any integer $t$ with $t/\beta^{m-1}$ in that subinterval, take a real Minkowski vector with contracting coordinate equal to the midpoint of $S_- I$, all neutral coordinates zero and expanding coordinate chosen so its real trace functional is $t$. Surjectivity supplies some lattice vector with the same reading. The difference of these two vectors lies in the real span of $\Gamma$. Rounding its coordinates in the independent list gives a lattice point $y$ of reading $t$ whose contracting error is less than $\eta$ and all other errors are bounded by constants independent of $t,m$. Choose $\eta$ smaller than the contracting interior margin. The expanding error divided by $\beta^{m-1}$ tends to zero, so the covering theorem represents $y$. Every such integer $t$ belongs to $T_m$ for all sufficiently large $m$.

## A finite stopping certificate

Order the sites by nondecreasing exponent, including repetitions, and write $a_n=L(\lambda^n)$ for the coefficient at exponent $n$. Put $C=\sum_{\sigma\ne+}|\sigma u|$, the sum over all other embeddings. Then $|a_n-u_+\lambda^n|\le C$. Consecutive selected exponents $n,n'$ satisfy $0\le n'-n\le b$. As soon as

```math
    u_+\lambda^n>C,\qquad (2-\beta)u_+\lambda^n>3C,                    \tag{2}
```

every subsequent weight is positive and $a_{n'}\le2a_n$ at every subsequent pair. Rational enclosures for the algebraic numbers suffice for both strict tests.

Translate the subset sums to have minimum zero. This gives the subset sums of the absolute weights, with endpoints $0,H_m$. Compute their integer support by starting from $`\{0\}`$ and adjoining each weight $h$ by union with the translate by $h$. At a full width $m$ satisfying (2) for $n=bm$, look for an integer interval $[A,B]$ in the support with at least $a_{bm}$ sites. The search terminates. The preceding section supplies intervals whose lengths divided by $\beta^m$ approach $u_+S_+/(\beta-1)$ from below in the sense of a lower limit. This is strictly greater than $\lim_m a_{bm}/\beta^m=u_+$, since $S_+\ge1$ and $\beta<2$. Translation does not change interval length.

If an interval has at least $h$ integer sites, adjoining weight $h$ extends it without any missing integer, adding $h$ sites. Its new length is at least $2h$ and hence absorbs the next weight by (2). It follows that all later supports contain the interval from $A$ through their current upper endpoint minus $H_m-B$. Take $D=\max(A,H_m-B)$. At a later full width $s\ge m$, check $H_s>2D$ and $u_+\lambda^{bs}-C>D$. Every later digit exceeds $D$, so the set $F$ of missing integers below $D$ freezes. Reflection about half the current total gives the upper exceptions, proving (1). The growing-interval and sign checks certify the answer without an effective onset in the geometric covering theorem.

## Recovering the denominator

Set $v=u\sum_{j\in J}\lambda^j$. For all large $m$ the added layer is positive, so (1) gives

```math
      |T_{m+1}|-|T_m|=\mathop{\mathrm{Tr}}(v\beta^m)
                    =\sum_\sigma(\sigma v)(\sigma\beta)^m.             \tag{3}
```

All coefficients are nonzero since $v\ne0$. The conjugates of $\beta$ are distinct and different from one. Indeed an equality between two $`b`$th powers of conjugates of $\lambda$ could be transported by Galois action to two conjugates of the same modulus as $\lambda$, which is the unique conjugate of that modulus. Thus (3) has $d$ distinct simple poles at the inverse conjugates of $\beta$. Taking partial sums preserves every one of these poles and can add only a simple pole at one. A finite change to the first coefficients leaves the pole set unchanged. In particular the radius of convergence is $1/\beta$. This determines the individual source degree. A uniform bound on the degrees across different sources would require another estimate.

At a prime with a reducing root $x$ of the polynomial of $\lambda$, the prime-field transfer in the periodic covering note preserves the whole binary endpoint partition whenever $C_{\lambda,b,J}\beta^{m-1}m^{d-2}<p$. Under this condition one may assign the reading to a represented modular endpoint by applying $L$ to the word that represents it. All choices of word give the same reading. This uses the native functional $L$ and the word labels. The modular cardinality alone supplies a different statistic. [Transfer to prime fields](the-volume-of-periodic-rows-of-binary-powers-at-a-salem-number.md#row-gains-and-prime-field-counts)

## A varying reading retains the full number of endpoints

Let $E_m\subset L_J$ be the set of native endpoints before a scalar reading and put $V=\beta^{m-1}m^{d-2}$. For each sufficiently large $m$ there is a primitive integer reading whose image on $E_m$ contains a full interval of $\gg V$ consecutive integers, and whose fibers on $E_m$ have bounded size. A second choice gives an injective integer reading on all of $E_m$ with range of length $O(V)$. All constants may depend on the fixed source, stride and mask. The width-dependent readings retain the factor $m^{d-2}$ in $|E_m|\asymp V$.

Use the uncentered real coordinates of the coverage theorem, dividing the expanding coordinate by $\beta^{m-1}$ and the neutral coordinates by $m$. Write $\Lambda_m$ for the rescaled lattice and $\Delta$ for the original covolume of $L_J$, so $\det\Lambda_m=\Delta/V$. The rescaled endpoint set lies in a fixed ball and contains all lattice points in a smaller ball of fixed positive radius for large $m$. This follows from the outer real intervals and neutral radii and the compact inner coverage, taking the smaller ball around a point with neutral coordinates zero.

The shortest nonzero vector of $\Lambda_m$ has length at least $V^{-1/d}$. Indeed the norm of its original algebraic integer has absolute value at least one, while the product of the rescaled real moduli and the squared complex moduli is at most the $`d`$th power of the vector length. Minkowski's second theorem on successive minima now supplies $d$ independent vectors of length $O(V^{-1/d})$. Their sublattice has index $q=O(1)$ by the determinant bound. In coordinates where these vectors are the standard basis, the full lattice lies between $\mathbb Z^d$ and $q^{-1}\mathbb Z^d$. There are only finitely many such intermediate lattices at bounded $q$, so the full lattice also has a basis of length $O(V^{-1/d})$. Its basis matrix has smallest singular value $\gg V^{-1/d}$ by its determinant and the bounds on its other singular values.

In this basis take $K=\lfloor cV^{1/d}\rfloor$ with sufficiently small fixed $c>0$. A translated integer coordinate cube of side $K$ fits inside the smaller ball. To place it, round the desired center to a lattice point, which costs $O(V^{-1/d})$ in rescaled Euclidean distance. Every endpoint in the outer ball has each basis coordinate in an integer interval of length $O(K)$. Give the basis vectors readings $1,K,\ldots,K^{d-1}$, pulled back to the original $L_J$. The inner cube with coordinates from $0$ to $K-1$ up to translation maps to $K^d$ consecutive integers. For a fixed reading, successive reductions modulo $K$ allow only $O(1)$ choices of each coordinate from its outer interval, and the last coordinate is determined. Thus the full endpoint fibers have uniformly bounded size.

For an injective reading use a base $K'=O(K)$ larger than every outer coordinate interval length. Residue reduction then determines each coordinate uniquely. The image diameter is $O((K')^d)=O(V)$. It follows from Bertrand's postulate that one can also read the whole labeled partition in a finite cyclic group of prime order $O(V)$, by reducing this reading modulo a prime greater than its image diameter. The resulting digit weights are the reductions of the chosen linear functional at the respective powers. They need not be powers of one multiplier. The first, interval-producing reading and this injective reading use different bases.

## Four missing integers at degree ten

Take the degree-ten Salem number with polynomial $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$, $b=1$, $`J=\{0\}`$, and $u=2+\lambda$. The reading at exponent one is $-1$, so $L$ is primitive. Here $7/6<\lambda<6/5$ and $C\le27$. The following exact test uses Newton sums and certifies (2) at $m=30$, with all later weights greater than $4$. At each width $m\ge30$ the four missing values after translation are $2,3,H_m-3,H_m-2$.

```python
from fractions import Fraction

c = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
lo, hi = Fraction(7, 6), Fraction(6, 5)
def P(x):
    return sum(a*x**(10-j) for j, a in enumerate(c))
assert P(lo) < 0 < P(hi)
assert (2-hi)*(2+lo)*lo**30 > 3*27 and (2+lo)*lo**30-27 > 4

tr = [10]
for n in range(1, 32):
    value = sum(c[j]*tr[n-j] for j in range(1, min(n-1, 10)+1))
    tr.append(-value - (n*c[n] if n <= 10 else 0))
digits = [2*tr[n]+tr[n+1] for n in range(31)]
assert digits[1] == -1 and digits[30] == 412
bits = 1
for digit in digits[:30]:
    bits |= bits << abs(digit)
total = sum(map(abs, digits[:30]))
assert total == 2362
assert [t for t in range(total+1) if (bits >> t) & 1 == 0] == [2,3,2359,2360]
assert total-7 >= digits[30]  # the interval from 4 through total-4
```
