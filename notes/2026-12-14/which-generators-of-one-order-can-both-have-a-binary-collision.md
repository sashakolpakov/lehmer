# Which generators of one order can both have a binary collision?

Write $S_a(x)$ for the set of binary subset sums of $1,x,\ldots,x^{a-1}$ in $\mathbb F_p$, including the empty sum. For a prime power $q^k$ with $k\ge1$, put

```math
 b(q^k)=\begin{cases}\varphi(q^k)&q\text{ odd},
 \\ \max(1,\varphi(2^k)/2)&q=2.
 \end{cases}
```

Let $a\ge2$, and let $M\mid p-1$ satisfy

```math
 (a-1)^2\ln2+M(a-1)\ln a<\ln p.                                  \tag{1}
```

For each $q^k\parallel M$ keep the largest $0\le j\le k$ for which $j=0$ or $b(q^j)\le a-1$, and let $g$ be the product of the resulting $q^j$. Write $\mu_v$ for the order-$`v`$ subgroup of $\mathbb F_p^\times$. **Inside each coset of $\mu_M$, every $x$ with $|S_a(x)|<2^a$ lies in a single coset of $\mu_g$.** In particular if a colliding multiplier $y$ is known, *every* $x$ in $y\mu_M\setminus y\mu_g$ gives all $2^a$ ordinary sums. The two collisions may use completely different signed words. These conclusions apply at every prime satisfying (1).

For prime $M=\ell>a$ and odd $\ell$, at most one multiplier in each $\ell$-element coset has a collision. At the original width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, (1) allows every such $\ell\le(1-\epsilon)\ln p/(a\ln a)$ for fixed $0<\epsilon<1$ and sufficiently large $p$. The criterion also works for powers of small primes. For instance when $M=2^k$, $g\le4(a-1)$, so at most $4(a-1)$ multipliers in any such coset can collide. The estimate leaves the multipliers in the exceptional coset unresolved.

## The degree cost of a prime-power ratio

Suppose $\alpha,\beta$ are nonzero algebraic numbers and $\beta/\alpha$ is a root of unity of order divisible by $q^k$. Then

```math
                  \max([\mathbb Q(\alpha):\mathbb Q],
                        [\mathbb Q(\beta):\mathbb Q])\ge b(q^k).        \tag{2}
```

Raise both numbers to the order of the ratio divided by $q^k$. This can only decrease their degrees, so assume the ratio itself is a primitive $`m`$th root $\zeta$ for $m=q^k$. Set $F=\mathbb Q(\alpha^m)=\mathbb Q(\beta^m)$, $s=[F:\mathbb Q]$ and $E=F(\alpha,\zeta)$. The Galois group of $E/F$ permutes the roots $\alpha\zeta^i$ of $T^m-\alpha^m$ by affine maps $i\mapsto ui+v$ on $\mathbb Z/m\mathbb Z$. Its group of multipliers $U$ has size $[F(\zeta):F]\ge\varphi(m)/s$. For odd $q$, the units modulo $q^k$ are cyclic. For $q=2$, they have a cyclic subgroup of index at most two. Hence some $u\in U$ has order at least $|U|$ for odd $q$, or at least $|U|/2$ for $q=2$.

Lift this $u$ to an affine map. When $u=1$ its order as a multiplier is one and the next orbit bound is immediate. Otherwise, of the two displacements $v,v+u-1$ at $i=0,1$, at least one has $q$-adic valuation at most that of $u-1$. If this point returns after $h$ iterates then its displacement times $1+u+\cdots+u^{h-1}$ is zero modulo $q^k$. By the valuation inequality, $(u-1)(1+u+\cdots+u^{h-1})$ is zero too. Thus $u^h=1\bmod m$. At least one of the two orbits under the full Galois group has size at least the order of $u$. Their sizes are $[F(\alpha):F]$ and $[F(\beta):F]$. Multiplication by $s$ proves (2).

## The finite test for two polynomial readings

Let $P,Q$ be monic integer polynomials of positive degrees $d,e$ and constant terms $\pm1$, with logarithmic Mahler measures $H,K$. Suppose $P(y)=Q(x)=0$ in $\mathbb F_p$ and $x/y$ has exact order $m$. If $m$ has a prime-power divisor $q^k$ with $b(q^k)>\max(d,e)$, then

```math
                    \ln p\le de\ln2+m(eH+dK).                        \tag{3}
```

Indeed, writing $\alpha,\beta$ for the complex roots of $P,Q$ with multiplicity, form $B(Z)=\prod_{\alpha,\beta}(Z-\beta/\alpha)$. Its coefficients are Galois-invariant algebraic integers. It is monic of degree $de$ and $\ln M(B)\le eH+dK$, since inversion preserves the logarithmic measure of a monic unit polynomial. Reduction of the product at any prime above $p$ shows $B(x/y)=0$. By (2) none of its complex roots has order $m$. Remove from $B$ all copies of the cyclotomic factors $\Phi_t$ with $t\mid m$. They have $t<m$, and none vanishes at $x/y$ modulo $p$ since $p\nmid m$. The remaining monic factor $B_0$ still vanishes there. Its resultant with $Z^m-1$ is a nonzero integer divisible by $p$. The bound $|z^m-1|\le2\max(1,|z|)^m$ at each root of $B_0$ proves (3).

A binary collision at $y$ gives a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ and degree less than $a$ vanishing at $y$. Remove an initial monomial and choose the overall sign to make it monic. Both endpoints have modulus one and Jensen's inequality bounds its logarithmic Mahler measure by $\tfrac12\ln a$. One can also select any irreducible factor vanishing at $y$ with the same bounds. Do this independently for a collision at $x$. If $x/y\in\mu_M\setminus\mu_g$, its order $m\mid M$ has a prime-power divisor with $b(q^k)>a-1$. Inequality (3) contradicts (1). Applying this argument to pairs gives the single-coset assertion.

## How many generators of an exact order are determined?

For any $r\mid p-1$ and $v\mid r$ set

```math
 J_r(v)=v\prod_{q\mid v,\ v_q(v)=v_q(r)}(1-1/q),
```

where the product is over primes. A coset of $\mu_v$ in $\mu_r$ containing one generator of $\mu_r$ contains exactly $J_r(v)$ generators. Indeed write that generator as $z^u$ in a fixed generator $z$ of $\mu_r$. The exponents in the coset are $u+jr/v$ with $0\le j<v$. Coprimality with $r$ is automatic at primes dividing $r/v$; for each other prime $q\mid r$ it forbids exactly one class modulo $q$. The Chinese remainder theorem gives the formula.

Consequently for every $r\mid p-1$ and every divisor $M\mid r$ satisfying (1), **at least the fraction $1-J_r(g)/J_r(M)$ of order-$`r`$ generators give all $2^a$ sums**. The same fraction holds in *each* coset of $\mu_M$ that contains generators. For prime $M=\ell>a$, $\ell$ odd, the bound is $1-1/\ell$ if $\ell^2\mid r$ and $1-1/(\ell-1)$ if $\ell\parallel r$. The earlier torsion-twist test constructs one common signed relation from joint masks and treats fixed algebraic sources at large phase orders. Estimate (3) instead tests two individual scalar readings at the given prime with independently chosen colliding words. [Earlier torsion-twist criterion](../2026-12-13/which-periods-can-destroy-binary-dissociation-on-a-torsion-twist.md)

## Pooling several divisors of the same order

Fix $r\mid p-1$ and a real $T$ for which (1) holds with $T$ in place of $M$. Choose any set $\mathcal D$ of divisors of $r$, including $1$, such that all their prime factors exceed $a$ and $\mathop{\mathrm{lcm}}(m,n)\le T$ for every $m,n\in\mathcal D$. For instance one can take all such divisors up to $\sqrt T$. For $q^e\parallel m$ put $w_r(q^e)=\varphi(q^e)$ if $e<v_q(r)$ and $w_r(q^e)=q^{e-1}(q-2)$ otherwise. Then the fraction of generators of order $r$ whose binary list has any collision is at most

```math
             \left(\sum_{m\in\mathcal D}\prod_{q^e\parallel m}
                   w_r(q^e)\right)^{-1},
```

with the summand at $m=1$ equal to one. For prime divisors $a<q\le\sqrt T$, using all these primes gives the denominator $1+\sum_q(q-1-\mathbf 1_{q\parallel r})$.

To prove this, let $D$ contain all elements of $\mu_r$ whose orders belong to $\mathcal D$. Distinct $u,v\in D$ have quotient of order at most $T$ whose prime factors all exceed $a$. Thus (3) forbids two colliding multipliers with that quotient. The translates $yD$ about distinct colliding order-$`r`$ generators $y$ are disjoint. Count only the generators in each translate. At a prime $q\mid m$ with $e=v_q(m)<v_q(r)$, every order-$`q^e`$ phase preserves the full $q$-part of the order of $y$. If $e=v_q(r)$, multiplying that component of $y$ by a primitive phase corresponds to adding a unit exponent to a fixed unit modulo $q^e$. Exactly $q^{e-1}$ of the $\varphi(q^e)$ choices give a nonunit sum. The counts multiply across distinct primes and then add across the orders in $\mathcal D$, proving the bound.

## A colliding generator and its full binary neighbors

Take $p=2^{521}-1$, $a=9$ and $y=(1+5^{(p+1)/4})/2\bmod p$. It satisfies $P(y)=0$ for $P=T^2-T-1$, so the signed word $1+T-T^2$ vanishes. The list at $y$ has exactly $143$ binary sums. For each $q=11,17,41$, every other element of $y\mu_q$ has all $512$. Indeed (3) would give $\ln p\le16\ln2+q(8\ln((1+\sqrt5)/2)+2\ln3)$. Even the larger upper estimate $2^{16}((5/3)^8\cdot9)^{41}$ for $p$ is strictly smaller than $2^{521}-1$. In all three cases $q$ divides the order of $y$ and $q\parallel p-1$. Hence $q-2$ other generators of the same exact order in that coset have all $512$ sums. The following check verifies the counts, order conditions and elementary bounds.

```python
p = 2**521 - 1
v = 4
for _ in range(519):
    v = (v*v - 2) % p
assert v == 0  # Lucas-Lehmer at prime exponent 521
y = (1 + pow(5, (p+1)//4, p)) * pow(2, -1, p) % p
assert (y*y-y-1) % p == 0
assert all(pow(y, j, p) != 1 for j in range(1, 521))
assert 2**16 * (5**8 * 9)**41 < p * 3**(8*41)

def count(x):
    sums = {0}
    for j in range(9):
        step = pow(x, j, p)
        sums |= {(s+step) % p for s in sums}
    return len(sums)

assert count(y) == 143
for q in (11, 17, 41):
    assert (p-1) % q == 0 and (p-1) % (q*q) != 0
    assert pow(y, (p-1)//q, p) != 1
    z = next(v for b in range(2, 1000) if (v := pow(b, (p-1)//q, p)) != 1)
    assert all(count(y*pow(z, j, p) % p) == 512 for j in range(1, q))
```
