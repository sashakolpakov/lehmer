# When the order of a rational function of the multiplier forces full dissociation

Let $p$ be prime, $N=\lceil\log_2p\rceil$, $a=\lfloor\log_2 N\rfloor\ge6$, and let $x\in\mathbb F_p^\times$ have order at least $N$. Write $D$ for the largest number of original positions among $1,x,\ldots,x^{a-1}$ with all binary subset sums distinct.

Choose $r\ge1$ and integers $A,B,C,F$ with $AF-BC\ne0$. Suppose
```math
       y=\frac{Ax^r+B}{Cx^r+F}\in\mathbb F_p^\times
```
is defined. Put $`s=\mathop{\mathrm{ord}}_p(y)`$ and $J=\max(|A|+|B|,|C|+|F|)$. All $2^a$ subset sums are distinct whenever
```math
      (a-1)\ln 2+s\big((a-1)\ln J+(r/2)\ln a\big)<\ln p .        \tag{1}
```
The order can vary with the prime. For $y=1+x$ and every fixed $c<1/\ln2$, the whole interval $s\le c\ln p/a$ meets (1) for sufficiently large $p$. Thus even a multiplier for which many small gcd tests fail is completely certified by a single change of variable in that range.

There is a stronger finite test using the *actual* order. Write $\Phi_h$ for the $`h`$th cyclotomic polynomial, $`L_h=\|\Phi_h\|_1`$ and $u_h=(s/h)\varphi(h)$ for $h\mid s$. All positions are dissociated if
```math
     (a-1)\ln L_h + u_h\big((a-1)\ln J+(r/2)\ln a\big)<\ln p     \tag{2}
```
for any one divisor $h$. At any order the retained fraction obeys
```math
 \frac Da\ge\min\left(\frac12,\,
       \max_{h\mid s}\frac{\ln p}
       {a\ln L_h+u_h(a\ln J+12r\ln2)}\right).                       \tag{3}
```
For $h=1$ the first test (2) recovers (1). Taking $h=s$ pays the degree $\varphi(s)$.

## Why a binary collision rules out a torsion value

Suppose an original binary collision occurs. It gives a signed polynomial trimmed to have constant and leading coefficients of modulus one. Take its monic irreducible factor $P$ vanishing at $x$ modulo $p$. Write $\alpha$ for a complex root, $d=\deg P$, and $H=\ln M(P)$. This is a nontorsion unit with a native binary collision. The original short-width transfer gives $d\le D\le a-1$, $H\le(\ln a)/2$ by the coefficient two-norm, and $H\le 12(\ln2)D/a$ if $D<a/2$. [Marked-factor transfer and bounds](../2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

Let $U(T)=AT^r+B$, $V(T)=CT^r+F$. They have no common complex root since $AF-BC\ne0$. We claim $U(\alpha)/V(\alpha)$ cannot be a root of unity. If it were $\zeta$, inversion of this rational Möbius transformation would put $\alpha^r$ in $\mathbb Q(\zeta)$. A pole of the inverse cannot be attained at the finite value $\alpha^r$. Write $K_0=\mathbb Q^{\rm tr}(i)$, where $\mathbb Q^{\rm tr}$ is the field of totally real numbers. This field contains the cyclotomic fields. The classification of colliding radicals in $K_0$ gives, for $e=[K_0(\alpha):K_0]$, that $e\mid r$ and $`\alpha^e\in\{\pm g,\pm g^{-1}\}`$, where $g=(1+\sqrt5)/2$. Indeed the extension acts on $\alpha$ by a subgroup of $\mu_r$ of order $e$, and the native binary collision forces the displayed golden values at its generator power. In particular $\alpha^r$ is real at the chosen embedding. Thus $\zeta=\pm1$, and the same Möbius inverse gives $\alpha^r\in\mathbb Q$. A rational power of a nontorsion algebraic unit cannot be a rational unit. This application uses the native signed collision. General radicals of abelian units can take nonreal phases. [Classification proof, including twists at nonreal embeddings](../../research/lehmer-mahler-measure/the-exact-fibonacci-minimum-for-radicals-of-totally-real-and-cm-units.md)

For $h\mid s$ use the homogenization of $\Phi_h$ at $(U^{s/h},V^{s/h})$ as an integral test polynomial $Q$. It vanishes at $x$ modulo $p$, so $p$ divides the resultant with $P$. This resultant is nonzero by the preceding paragraph. Indeed if a conjugate made $Q$ zero then its two block values would both be nonzero and their ratio raised to the $`s`$th power would be one. At an embedding $\sigma$, both block moduli are at most $J\max(1,|\sigma\alpha|)^r$, giving
```math
          \ln p\le d\ln L_h+u_h(d\ln J+rH).                           \tag{4}
```
The two bounds on $d,H$ yield (2) and (3). This covers every possible order satisfying the test with one proof.

For an exact finite instance take $p=2^{521}-1$, $a=9$, and $x=3^{(p-1)/10}-1\bmod p$. Then $y=1+x$ has order $10$ with $\varphi(10)=4<a$, and $x$ has order at least $521$. Condition (1) holds since after doubling and exponentiating it reduces to $2^{176}9^{10}<p^2$. The following integer calculation also checks all $512$ endpoints and the primality certificate.

```python
p = 2**521 - 1
lucas = 4
for _ in range(521 - 2):
    lucas = (lucas**2 - 2) % p
assert lucas == 0
y = pow(3, (p - 1) // 10, p)
x = (y - 1) % p
assert pow(y, 10, p) == 1 and all(pow(y, j, p) != 1 for j in (2, 5))
assert all(pow(x, j, p) != 1 for j in range(1, 521))
assert 2**176 * 9**10 < p**2
endpoints = {0}
for j in range(9):
    power = pow(x, j, p)
    endpoints |= {(z + power) % p for z in endpoints}
assert len(endpoints) == 512
```

## Orders of values of general sparse rational functions

Now take coprime $U,V\in\mathbb Z[T]$ giving a nonconstant rational function $W=U/V$. Assume the total number of their terms, counted separately, is at most $k$. Remove a common initial monomial and put $E=\max(\deg U,\deg V)\ge1$ and $`J=\max(\|U\|_1,\|V\|_1)`$. Let $s$ denote the order of the defined nonzero value $W(x)$ at the input prime. Suppose (2) holds with $r$ replaced by $E$.

If $\varphi(s)>a-1$, all the binary sums are distinct. If $\varphi(s)\ge\eta E$ for fixed $\eta>0$, a positive fraction of the original positions have distinct subset sums, uniformly in $p,s,E$ and the coefficients at fixed $k,\eta$. More precisely the following bounds hold.

* If a collision occurs, the marked factor has $W(\alpha)$ of exact order $s$, hence $d\ge\varphi(s)$, and
```math
              H\ge\frac1{1024k^2\max(1,E/d)}.                       \tag{5}
```
* For fixed $k$, there exists $B(k)$ such that if $d/E\ge B(k)$, then $H\ge(d/E)/(1024k^2)$. In particular $\varphi(s)/E\to\infty$ under (2) forces a retained fraction tending to one. If $\varphi(s)/E\ge B(k)$ and $\varphi(s)/E>512 k^2\ln a$, the entire word is dissociated. Each conclusion is uniform in the order of the phase.

For the lifting assertion, the estimate (4) applies with $E$ in place of $r$ whenever the resultant is nonzero. Condition (2) forces $Q(\alpha)=0$. The quotient is a root of unity $\zeta$ of order dividing $s$. The residue map $\mathbb Z[\alpha]\to\mathbb F_p$, $\alpha\mapsto x$, extends upon inverting $V(\alpha)$ since $V(x)\ne0$. Therefore $s$ divides the order of $\zeta$ as well. The field $K=\mathbb Q(\alpha)$ contains $\mathbb Q(\zeta_s)$.

Here are details of the height bound for a sparse ratio taking a torsion value. The case $\zeta=\pm1$ gives the ordinary rational sparse relation; in this case $d\le E$ and the rational coefficient-correlation bound directly gives $H\ge d/(64 E k^2)$. For $s>2$ the relation $U(\alpha)-\zeta V(\alpha)=0$ uses at most $k$ columns $\zeta^j\alpha^i$ with $0\le i\le E$ and $j=0,1$. At each exponent there is at most one column of each kind. Form their Gram matrix for the complex embeddings of $K$, normalizing each entry of the embedding matrix by $\sqrt d\max(1,|\sigma\alpha|)^E$. It is singular because its columns have a nontrivial rational relation.

With radial factors replaced by angular parts, the submatrix at each exponent has diagonal one. Its off-diagonal entry when present is the mean of the primitive $`s`$th roots, $\mu(s)/\varphi(s)$, of modulus at most $1/2$. Here $\mu$ is the Möbius function. These diagonal blocks have least eigenvalue at least $1/2$. Normalization changes each entry of the phase matrix by at most $4EH/d$, since $\sum_\sigma |\ln|\sigma\alpha||=2H$. Entries between different exponents in the phase matrix are angular means at
```math
       \beta=\alpha^h\zeta^j,\qquad 1\le |h|\le E,\quad j=0,\pm1 .
```
Set $v=|h|H/d$, $b=[\mathbb Q(\beta):\mathbb Q]$. The mean has modulus at most
```math
 \sqrt{e^{1/b}\left(2v+\frac{\ln(2b)+1/2}{b}\right)}+2v.       \tag{6}
```
This is the folded-discriminant estimate for the nontorsion unit $\beta$. Its degree error satisfies $(\ln(2b)+1/2)/b\le32H$. Indeed $\gamma=N_{K/\mathbb Q(\beta)}(\alpha)$ has degree at most $b$ and logarithmic measure at most $H$ by grouping embeddings. Its $`h`$th power differs from $\beta^{d/b}$ by a root of unity, so it is nontorsion. The same effective degree estimate applied to $\gamma$ gives the stated bound. [Folded-discriminant estimate (3) and its explicit degree bound](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md#one-angular-coefficient-at-the-degree-of-the-actual-power)

Put $L=\max(1,E/d)H$. Since $b\ge2$, (6) and normalization give an error at most $8\sqrt L+6L$ in each entry relative to the matrix with the indicated diagonal blocks and zeros elsewhere. If $L<1/(1024k^2)$ its operator norm is bounded by the maximum absolute row sum, strictly less than $1/2$. This contradicts singularity and proves (5).

For the stronger estimate, each $\beta$ above is the value of the rational function $T^h W(T)^j$ of degree at most $2E$. This function is nonconstant. A monomial ratio $W=cT^u$ with a torsion value would give a rational power of a nontorsion unit up to torsion, an impossibility since the rational factor would itself have to be a unit. The equation over $\mathbb Q(\beta)$ consequently gives $b\ge d/(2E)$. Choose $B(k)$ large enough that $(\ln(2b)+1/2)/b\le1/(1024k^2)$ for all $b\ge B(k)/2$. If $EH/d<1/(1024k^2)$, the bound (6) and the radial error are together at most $\sqrt{3e^{1/2}}/(32k)+6/(1024k^2)<1/(2k)$, again impossible. This proves the stronger estimate. The retained fractions follow from the all-width extraction bound at positive and increasing logarithmic measure, together with transfer to the marked input. [Positive all-width extraction](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers) · [Fraction tending to one](how-many-original-positions-survive-at-large-mahler-measure.md)

Several different rational functions can strengthen the same certificate. Suppose $W_i$ have defined nonzero values at $x$ of orders $s_i$, and each passes its own bound (2) with its own degree and coefficient norm. On any collision they lift simultaneously at the same marked factor. Its field then contains the group of roots of unity of order $`m=\mathop{\mathrm{lcm}}_i s_i`$. In particular $\varphi(m)>a-1$ suffices for full dissociation. If just one $W_i$ has at most $k$ terms and span $E$, one may replace $\varphi(s)$ by $\varphi(m)$ in all the sparse-ratio conclusions above. The other functions can be dense. The common field contains every phase because the residue lifting is performed at the entire signed factor $P$, separately for each polynomial test.

These order tests depend only on the original prime and multiplier. An input where all tested ratios have order outside the estimates still requires another source of positive growth.
