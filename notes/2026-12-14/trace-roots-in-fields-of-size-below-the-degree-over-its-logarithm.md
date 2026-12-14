# Trace roots in fields of size below the degree over its logarithm

Let $B(X)=X^s Q(X+X^{-1})$ be the monic minimal polynomial of a nontorsion reciprocal algebraic unit and put $H=\ln M(B)$. Let $q=p^f$ and $r=\deg\gcd(\bar Q,Y^q-Y)$, counting distinct trace roots in $\mathbb F_q$. Fix $A,\eta>0$ and the positive integer $f$. For any sequence with $s\to\infty$,

```math
 q\sim A\,\frac{s\ln\ln s}{(\ln s)^2},\qquad r\ge\eta q
       \quad\Longrightarrow\quad
       \liminf H\ge\frac{3\eta^2 A}{8f^2}.                         \tag{1}
```

The proportion of all trace roots detected in (1) may be as small as order $\ln\ln s/(\ln s)^2$. The earlier pair count gives a vanishing lower bound at this scale. The proof here uses many equalities of powers of each detected root. The finite inequality also gives a positive bound when the fraction of the residue field occupied by the roots tends to zero. [Pair count in a common finite field](how-many-conjugate-traces-can-lie-in-a-small-finite-field.md) · [Earlier norm bound at ramification-weighted prime ideals](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md)

For example, take a Salem mark of degree $2s$, choose a prime $p\sim s\ln\ln s/(\ln s)^2$, and suppose at least half the elements of $\mathbb F_p$ are roots of the trace polynomial modulo $p$. Then **every eighth original position has distinct subset sums** for all sufficiently large $s$ along such a sequence. With $A=f=1$ and $\eta=1/2$, (1) gives $\liminf H\ge3/32>(\ln2)/8$. The positive real conjugate $b=e^H$ therefore has $b^8>2$ eventually, and the largest term dominates any signed sum of earlier eighth powers. The original marked prime can differ from the auxiliary prime $p$. [Transfer to the original prime](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## A finite estimate from distinct geometric roots

Among the trace values other than $2,-2$, classify $u$ by the action of the $`q`$th power on the two roots of $X^2-uX+1$. Both roots are fixed or they are exchanged. For one choice of $k=q-1$ or $q+1$, at least $h\ge(r-2)/2$ distinct nonendpoint traces therefore lift to $2h$ distinct geometric roots of $\bar B$ satisfying $z^k=1$. For every integer $J\ge2$ one has

```math
 H\ge\frac{6s}{k(J+1)}
       \left(\frac{h}{s}\ln p-\frac{\ln J}{J-1}\right).           \tag{2}
```

For the proof let $a_p(k)=\deg\gcd(\bar B,X^k-1)$ when $p\nmid k$. This counts distinct geometric roots, irrespective of the multiplicities in $\bar B$. For arbitrary $k$ use the number of distinct common roots. In both cases the degree of the common gcd with $X^{kj}-1$ is at least $a_p(k)$ for every positive $j$. The integer resultant $`\mathop{\mathrm{Res}}(B,X^{kj}-1)`$ is divisible by $p^{a_p(k)}$ since the multiplication matrix of $X^{kj}-1$ on the integral power basis has nullity at least $a_p(k)$ modulo $p$. Nontorsion ensures that this resultant is nonzero. This proof works at every prime, including those at which the defining order ramifies or has index divisible by $p$.

Take the polynomial

```math
 V_J(T)=\prod_{1\le j\lt J}(1-T^j)^{J-j},\qquad
 \deg V_J=J(J^2-1)/6.
```

On the unit circle its absolute value is the Vandermonde determinant of the $J$ points $1,T,\ldots,T^{J-1}$ in absolute value, hence at most $J^{J/2}$ by Hadamard's inequality. The maximum modulus principle and reversal bound $|V_J(T)|$ by $J^{J/2}\max(1,|T|)^{\deg V_J}$ everywhere. The norm of $V_J(z^k)$ for a root $z$ of $B$ consequently has log absolute value at most $sJ\ln J+k\deg(V_J)H$. At $p$ its log divisibility is at least $a_p(k)J(J-1)\ln p/2$. Taking $a_p(k)\ge2h$ proves (2). This is the consecutive-exponent auxiliary polynomial used for pooled signed residue orders. [Auxiliary-polynomial estimate](../../research/lehmer-mahler-measure/a-mahler-lower-bound-from-pooled-signed-residue-orders.md#a-finite-inequality-including-higher-residue-powers)

For several primes sharing the same integer $k$, put $\theta=\sum_p a_p(k)\ln p/(2s)$ over any finite selection of them. Then the bracket in (2) can be replaced by $\theta-\ln J/(J-1)$. Separate primes may supply arbitrarily small parts of the total. A common residue-normalized target other than one can be included by replacing $k$ with a multiple that kills this target. The cost in (2) is the resulting exponent. The unshifted formula uses no bound on local ramification indices.

## The limiting scales

For (1), take $J\sim t\ln s$ with $t>0$. The two choices of $k$ are both asymptotic to $q$. Now $\ln p\sim (\ln s)/f$ and $\ln J\sim\ln\ln s$. Substitution in (2) gives

```math
 \liminf H\ge\frac{6}{At}\left(\frac{\eta A}{2f}-\frac1t\right).
```

Taking $t=4f/(\eta A)$ proves (1). In the other direction, on any sequence with $H\le H_0$ for fixed $H_0>0$, solving (2) for $r$ gives the explicit inequality

```math
 r\le 2+\frac{2s}{\ln p}
       \left(\frac{\ln J}{J-1}+\frac{(q+1)(J+1)H_0}{6s}\right).      \tag{3}
```

If $q=o(s)$ and $q\to\infty$, use $J\sim\sqrt{3s\ln(s/q)/(q H_0)}$. This yields

```math
 r\le2+\left(\frac{2}{\sqrt3}+o(1)\right)
        \frac{\sqrt{H_0 s q\ln(s/q)}}{\ln p}.                       \tag{4}
```

At $q\sim s/\ln s$ it follows that $r/q=O_{f,H_0}(\sqrt{\ln\ln s/\ln s})$. Thus a fixed positive fraction of such a field would force unbounded $H$. More precisely, at that scale if

```math
 r\ge c\,\frac{s\sqrt{\ln\ln s}}{(\ln s)^{3/2}},
```

then $\liminf H\ge 3c^2/(4f^2)$. Indeed every fixed $H_0$ smaller than that number contradicts (4) on any subsequence with $H\le H_0$. At $q\asymp s$ there is another simple consequence. Already $r\ln p/s\ge c>0$ suffices for a fixed positive gap. Here $\ln p/s=o(1)$ since $p\le q$, so one can choose a constant $J$ with $\ln J/(J-1)<c/4$ in (2). A positive bound on $H$ gives the standard positive fraction on marked signed inputs. [Transfer to the original power positions](when-powers-from-different-inverse-pairs-agree-at-large-order.md)

Even in the thinner range of (1), a lower bound for $r$ of the required size at some prime or a sufficient pooled substitute still needs a separate argument.

## A common target of growing order

There is a test at fixed characteristic that can use only large-order targets. Assume here that the distinct conjugates of $B$ have nontorsion quotient. Let $D_k(z+z^{-1})=z^k+z^{-k}$. Choose a monic irreducible $G\in\mathbb F_p[Y]$ of degree $d$ and let $n_k$ be the number of distinct residue traces sent by $D_k$ to one specified geometric root of $G$. Frobenius gives the same number for every root of $G$. In particular,

```math
  d n_k=\deg\gcd(\mathop{\mathrm{rad}}\bar Q,\ G(D_k(Y))).
```

Here the radical is the product of the distinct monic irreducible factors. In the integral trace discriminant for stride $k$ these common targets give

```math
  2(s-1)kH\ge d n_k(n_k-1)\ln p-s\ln(4s-3).                       \tag{5}
```

Each of the $d$ targets contributes $\binom{n_k}{2}$ distinct unordered pairs before squaring the determinant. Thus at fixed $p$, if $k/\ln s\to\infty$, $n_k\ge\eta k$ and $d n_k\ge\delta s$, then $\liminf H\ge\delta\eta\ln p/2$. An individual fiber can occupy a vanishing fraction of the traces. For unequal strides $k,l$, keeping just the cross pairs in the two-stride determinant gives

```math
  2(2s-1)(k+l)H\ge 2d n_k n_l\ln p-2s\ln(8s-3).                  \tag{6}
```

These estimates use the integrality of the original discriminant and apply at ramified primes as well. The target orders can be checked directly from $G$: if $b+b^{-1}$ is a root, its oriented order divides $p^d-1$ or $p^d+1$. Conversely an oriented order $o$ implies $d\ln p\ge\ln(o-1)$ for $o>2$. [Multistride discriminants, including cross pairs](when-powers-from-different-inverse-pairs-agree-at-large-order.md#one-polynomial-gcd-for-several-strides)

For a signed Salem example use $m=7^j-1$, $s=m/2$ and $B_m=X^m-X^{m-1}-\cdots-X+1$. Its oriented roots modulo two are the nonidentity $`7^j`$th roots of unity, each simple. Take $k=7^a$ where $1\le a<j$, $k/\ln s\to\infty$, and $o=7^{j-a}\to\infty$. The traces of the primitive $`o`$th roots form one irreducible factor $G$ over $\mathbb F_2$ of degree $d=3o/7$. Indeed two has order $3\cdot7^{j-a-1}$ modulo $o$. Including inversion then gives all $6\cdot7^{j-a-1}$ units modulo $o$, so there is one Frobenius orbit on inverse pairs. Each primitive $`o`$th root has exactly $k$ preimages under the $`k`$th power, all primitive of order $7^j$. Pairing with the preimages of its inverse gives exactly $n_k=k$ trace preimages. Thus $dn_k/s\to6/7$. Formula (5) gives $\liminf H\ge3\ln2/7$, certifying every third original position for all sufficiently large members. [Irreducibility and the reduction at two](how-many-conjugate-traces-can-lie-in-a-small-finite-field.md#a-signed-salem-family-of-unbounded-degree)

Use now the two strides $k,3k$. Cubing permutes the $`7^j`$th roots of unity, so $n_{3k}=k$. Every cross pair joins different trace labels. Otherwise an oriented point $z$ on that label would have $z^{3k}=z^{\pm k}$, forcing the order of $z^k$ to divide two or four. Consequently (6) alone, counting just these cross pairs at two, yields $\liminf H\ge 3\ln2/28$. This certifies every tenth position eventually. All the source orders are exactly $7^j$ and all the counted target orders are exactly $o$. For instance $a=\lfloor j/2\rfloor$ gives target orders of order $\sqrt s$. Taking $a=\lceil2\log_7 j\rceil$ gives target orders of order $s/(\ln s)^2$. The ratio of the two strides is three while the testing characteristic is two.

## Signed reductions with no extra mixed coincidences at a prescribed small prime

For either fixed $p=2$ or fixed $p=3$ there are genuine normalized reciprocal signed marks in every sufficiently large even degree $2s$ with the following property. At this specific auxiliary prime and for **every** pair of strides $1\le k,l\le T$, with

```math
                    T(p^{\lceil s/2\rceil}+1)\lt p^s+1,
```

their trace lists have only the equalities forced by Frobenius and inversion. In particular, distinct strides prime to $p$ have disjoint trace lists, and each list consists of $s$ distinct values. This includes every prescribed polynomial stride range in large degree. The construction is at one specified characteristic. At two a choice of signs below also prescribes every higher valuation of the mixed comparisons in this range.

Put $M=p^s+1$, and choose a primitive $`M`$th root $\xi$ in the finite field of size $p^{2s}$. Its minimal polynomial has degree $2s$. Indeed $p^s\equiv-1\pmod M$ and none of $p^d$ for $0<d<2s$ is one modulo $M$, by reducing exponents above $s$ and using $p^a+1<M$ for $a<s$. Inversion permutes its distinct conjugates, so its minimal polynomial is reciprocal with constant term one. Lift the coefficients symmetrically to signed digits, using $0,1$ at two and $0,\pm1$ at three. The resulting monic signed $B$ is irreducible over the rationals by irreducibility of its reduction.

These lifts have no distinct conjugates with torsion quotient in large degree. The order of any quotient of different reduced conjugates is $M/\gcd(M,p^d-1)$ with $0<d<2s$. Replacing $d$ by $2s-d$ preserves the gcd. At $d=s$ it is at most two. For $0<d<s$ it is at most $p^{\lceil s/2\rceil}+1$: use $p^d-1$ for $d\le s/2$ and multiply by $p^{s-d}$ in the other case to get $-(1+p^{s-d})$ modulo $M$. Hence every residue quotient has exponentially large order. A root-of-unity quotient of two native roots would have degree at most $4s^2$ and order at most $32s^4$, since $\varphi(m)\ge\sqrt{m/2}$. Its reduction could have at most that order. This also excludes torsion for the original unit.

The trace labels are $\xi^{p^i}+\xi^{-p^i}$ for $0\le i<s$. A coincidence at strides $k,l$ is exactly a congruence $k p^i\equiv\pm l p^j\pmod M$. Using $p^s\equiv-1$ and exchanging the two sides if necessary, it becomes $b p^t\equiv\pm a\pmod M$, with $`\{a,b\}=\{k,l\}`$ and $0\le t\le\lfloor s/2\rfloor$. For the stated stride range the absolute difference and the positive sum are smaller than $M$. Only the ordinary integer equality $a=b p^t$ is possible, with the corresponding shift of label by Frobenius. Thus no rich additional local target is forced at this prime by the signed and reciprocal hypotheses.

Each fixed lift occurs at unbounded eligible original prime widths. Completely split primes in its fixed splitting field have positive density. Among primes $r\le X$, any at which some root has order at most $2\ln X$ divides the nonzero product of $`|\mathop{\mathrm{Res}}(B,X_0^j-1)|`$ over $1\le j\le2\ln X$, using $X_0$ for the polynomial variable. This product has log absolute value $O_B((\ln X)^2)$ by the elementary bound $`|\mathop{\mathrm{Res}}(B,X_0^j-1)|\le2^{2s}e^{jH}`$. Thus at most $O_B((\ln X)^2)$ primes are excluded. At arbitrarily large split primes the root order exceeds the required $\lceil\log_2 r\rceil$, and $B$ itself is then a signed collision at the prescribed width. No small-measure hypothesis is asserted for these lifts. [Chebotarev density theorem, Corollary 8.32](https://mathweb.ucsd.edu/~csorense/teaching/math204B_W19/Milne_ANT.pdf#page=148)

### Exact higher valuations at two

For $p=2$ one can choose a signed lift so that even the higher digits contribute exactly the prime-power congruence guaranteed for every such pair of powers. Let $Q_k$ be the monic polynomial on the $s$ traces $D_k(t_i)$. For distinct $k,l$ in the preceding exponential range the chosen lift satisfies

```math
 v_2(\mathop{\mathrm{disc}}Q_k)=0,\qquad
 v_2(\mathop{\mathrm{Res}}(Q_k,Q_l))=
 \begin{cases}
 s(1+\min(v_2(k),v_2(l))) & \text{if the larger stride divided by the smaller is a power of two},
 \\ 0 & \text{otherwise}.
 \end{cases}                                                        \tag{7}
```

Work in the unramified extension of $\mathbb Q_2$ of degree $2s$. Let $\tilde\xi$ be the Teichmüller representative of $\xi$ and let $\sigma$ denote the local Frobenius automorphism. For a proposed lift, its simple residue root $\xi$ has a unique native root $\alpha$ in this field. We choose the signs so that $\alpha=\tilde\xi(1+2b)$ with $\bar b\notin\mathbb F_2$.

Indeed there are at least two independently signable nonleading terms or reciprocal pairs. If the sole nonzero interior group were a noncentral pair, the residue polynomial would vanish at one. If it were just the central term, the polynomial would divide $X^{3s}-1$, contrary to the order $M>3s$ for large $s$. There must be an interior group since $X^{2s}+1$ is inseparable. Start with the zero-one lift. Switching the signs of one group changes the polynomial by $-2E(X)$, where $E=X^s$ or $X^j+X^{2s-j}$ with $0<j<s$. By Hensel's formula through modulus four, this changes $\bar b$ by $E(\xi)/(\xi\bar B'(\xi))$. The two chosen $E$ are linearly independent at $\xi$ over $\mathbb F_2$, since their supports are disjoint and their degrees are less than $2s$. The four sign choices give four different first digits, so at least two avoid $0,1$. One can test a choice over the integers by checking that $X^M$ is congruent to neither $1$ nor $-1$ in $(\mathbb Z/4)[X]/(B)$: $M$ is odd and $(1+2b)^M\equiv1+2b\bmod4$.

For $t\ge1$ put $u=\alpha^{2^t}/\sigma^t(\alpha)$. The Teichmüller factors cancel. Modulo four this yields $u\equiv1-2\sigma^t(b)$. Since $\overline{\sigma^t(b)}\notin\mathbb F_2$, both $u-1$ and $u+1$ have valuation exactly one. Consequently $v_2(u^h-1)=1+v_2(h)$ for all $h\ge1$. For odd powers the geometric sum is a unit; the first squaring contributes one additional valuation and each subsequent squaring does likewise since $u^2\equiv1\bmod4$. All these statements hold at every Frobenius conjugate of $\alpha$.

Suppose $l=2^t k$ with $t\ge1$. For a matched pair of labels choose the orientation at the $`k`$th power to be the Frobenius image under $\sigma^t$ of the orientation at the $`l`$th power. The difference between their oriented powers then has valuation $1+v_2(k)$. The trace difference has the same valuation: the other factor in the difference of two traces is a unit, since their common oriented residue has order greater than two. In fact the original residue order $M$ is odd and $k,l<M$, so no orientation powers to one. There is exactly one such match per label, and all remaining differences are units. This proves (7). Thus varying the precision at this designated prime need not furnish any surplus in the unbounded-degree signed class.
