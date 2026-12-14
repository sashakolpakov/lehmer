# The degrees of the factors modulo two at a delayed binary collision

Let $f\in\mathbb Z[T]$ be an irreducible monic unit polynomial of degree $d$ with a nontorsion root $\alpha$. Put $H=\ln M(f)$ and $R=\mathbb Z[\alpha]$. The quantity $r_f(q)$ is the first width at which distinct ordinary binary sums in $R$ agree modulo $qR$. Factor $f$ over $\mathbb F_2$, retaining all multiplicities. Let $\theta_j$ be the proportion of its total degree contributed by irreducibles of degree exactly $j$.

There is an absolute constant $C$ such that, for $L\ge1$ and $x=H2^L/L\le1/16$,
```math
                  \sum_{j=1}^L\theta_j
                       \le C x\ln(2/x).                                \tag{1}
```
In particular, on a hypothetical sequence with $H\to0$, put $A=\log_2(1/H)$. For any $L$ tending to infinity with $L\le A+\log_2 A-\omega(1)$, all but a vanishing fraction of the degree belongs to irreducibles of degree **greater than $L$**. This concerns the complete factorization modulo two, including repeated factors.

If a proportion at least $\eta>0$ is contributed by degrees at most $L$, then
```math
               r_f(2^d)\ \ll
                 \ \frac{2^L\ln(2/\eta)}{L\eta}\, d^2 .                 \tag{2}
```
This supplies a quadratic bound on the corresponding class of inputs. A degree-independent bound for unrestricted factorizations remains open. [Definition, entropy upper bound and the uniform quadratic problem](the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)

## A bound for a large fixed subspace

Let $r\ge1$, $\beta=\alpha^r$, and let $U$ be the nullity of multiplication by $\beta-1$ on $R/2R$. For any $K\ge2$,
```math
       \frac Ud\ln 2 \le
                 \frac{\ln K}{K-1}+\frac{K+1}{3}\frac{rH}{d}.          \tag{3}
```
Every power of $\beta$ fixes this whole subspace. Thus the integer matrix for multiplication by $\beta^n-1$ has nullity at least $U$ modulo two. Its determinant, the field norm, is divisible by $2^U$, as follows by integer Smith form. None of these norms vanish.

On the unit circle the Vandermonde determinant at $1,z,\ldots,z^{K-1}$ has modulus at most $K^{K/2}$ by Hadamard. Removing a monomial gives
```math
             P(z)=\prod_{n=1}^{K-1}(z^n-1)^{K-n},
             \qquad\deg P=\binom{K+1}{3}.
```
The polynomial is reciprocal up to sign. By the maximum-modulus principle, $|P(z)|\le K^{K/2}\max(1,|z|)^{\deg P}$ on the whole plane. The absolute norm of $P(\beta)$ is at least $2^{U\binom K2}$ by the preceding divisibilities. The product of the archimedean bounds is at most $K^{Kd/2}\exp(rH\binom{K+1}3)$. Taking logarithms proves (3).

## From a return to a factor-degree bound

If $\theta_j>0$, let $e$ be the largest multiplicity of a degree-$`j`$ irreducible factor. We have $e\le\theta_j d/j$. Every such factor divides $T^{2^j-1}-1$, since its roots are nonzero elements of $\mathbb F_{2^j}$. Take
```math
                r=(2^j-1)2^{\lceil\log_2 e\rceil}.
```
In characteristic two, raising to this power of two gives all required multiplicities. Thus $T^r-1$ kills the whole degree-$`j`$ part in the primary decomposition of $R/2R$, and $U\ge\theta_j d$. Notice that $rH/d\le2 y_j\theta_j$ with $y_j=H(2^j-1)/j$. In (3) take $K-1=\lfloor\ln2/(4y_j)\rfloor$ when $y_j\le1/16$. The height term is at most $\theta_j\ln2/2$, giving
```math
                  \theta_j\ll y_j\ln(2/y_j).
```
The sequence $(2^j-1)/j$ increases by a factor at least $4/3$ at each step. Indeed this is immediate from $2(j)/(j+1)\ge4/3$ for $j\ge2$, and the first ratio is $3/2$. For $j\le L$ we obtain $y_j\le x(3/4)^{L-j}$. Summing the geometric bound and its logarithm proves (1). If $L$ lies below the stated cutoff, then $H2^L/L\to0$ by monotonicity or direct substitution.

If the left side of (1) is at least $\eta$, inversion of the increasing function $x\ln(2/x)$ near zero gives $H\gg L\eta/(2^L\ln(2/\eta))$. This also holds if $x>1/16$, after adjusting the absolute constant. The binary-fiber estimate $r_f(2^d)\le1+\lfloor d^2\ln2/I_0(H)\rfloor$ with $I_0(H)\gg\min(H,1)$ now gives (2). [The binary-fiber estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The argument also applies modulo any fixed prime $\ell$. The left side in (3) becomes $(U/d)\ln\ell$. In the period use $(\ell^j-1)\ell^{\lceil\log_\ell e\rceil}$. For $x_\ell=H\ell^L/L$ sufficiently small depending on $\ell$, the resulting degree fraction is $O_\ell(x_\ell\ln(2/x_\ell))$.

## A bound that retains the multiplicities

Fix an integer $e\ge1$. Let $\theta_{j,e}$ be the fraction of the degree contributed by degree-$`j`$ irreducibles after capping each multiplicity at $e$. This counts at least the whole contribution of degree-$`j`$ factors whose multiplicity is at most $e$. If $v=e2^LH/d\le1/16$, then
```math
              \sum_{j\le L}\theta_{j,e}
                        \ll\sqrt{v\ln(2/v)} .                           \tag{4}
```
Indeed take $r=(2^j-1)2^{\lceil\log_2e\rceil}$. On a primary factor $g^b$, multiplication by $T^r-1$ has a kernel of dimension at least $(\deg g)\min(e,b)$. To see this, $g^{\min(e,b)}$ divides $T^r-1$ on each degree-$`j`$ factor, so the elements divisible by $g^{b-\min(e,b)}$ in that component lie in the kernel. Now (3) applies with $U/d\ge\theta_{j,e}$ and $rH/d\le2v_j$, where $v_j=e2^jH/d$. Choose $K-1=\lceil\sqrt{\ln(2/v_j)/v_j}\rceil$ to get $\theta_{j,e}\ll\sqrt{v_j\ln(2/v_j)}$. Summing as before, now using $v_j=v2^{j-L}$, proves (4).

In particular, if $f\bmod2$ is squarefree and $H\to0$, a vanishing fraction of its degree lies at or below any $L\le\log_2(d/H)-\omega(1)$. Directly counting all possible irreducibles of degree at most $L$ bounds their total degree by $\sum_{j\le L}2^j<2^{L+1}$. The height-dependent estimate extends the resulting cutoff $\log_2d-\omega(1)$ by $\log_2(1/H)$. The same result with $d/(eH)$ applies when $e$ bounds all multiplicities.

## Reciprocal polynomials and their traces

Suppose $f$ is reciprocal of degree $2D$, and write $f(T)=T^D F(T+T^{-1})$ with $F$ the integral monic trace polynomial. Let $\eta_j$ be the proportion of degree $D$ contributed by degree-$`j`$ irreducibles of $F\bmod2$, retaining multiplicity. In the range of (1),
```math
                    \sum_{j\le L}\eta_j\ll x\ln(2/x).                  \tag{5}
```
Thus almost all degree of a reciprocal slow source belongs to reciprocal blocks of size greater than $2L$ at the same cutoff. A block consists of a self-reciprocal irreducible or a pair exchanged by inversion.

Indeed, over a degree-$`j`$ trace root $y\ne0$ in $\mathbb F_{2^j}$ the two roots of $T^2-yT+1$ are inverse and distinct. If they lie in $\mathbb F_{2^j}$, their orders divide $2^j-1$ and they belong to two reciprocal irreducibles of degree $j$ each. Otherwise $2^j$-Frobenius exchanges the two roots, their orders divide $2^j+1$, and they belong to one self-reciprocal irreducible of degree $2j$. The trace generates $\mathbb F_{2^j}$, ruling out a smaller orbit in either case. The multiplicities of the degree-$`j`$ trace factor are carried into both lifts. For the root $y=0$, the trace factor $Y$ lifts to $(T-1)^2$. Include its full multiplicity in the order-one component.

Separate the degree-$`j`$ mass of $f$ into the split and nonsplit types. For each nonempty type, calling its degree proportion $\theta$, the largest multiplicity of a lifted factor is at most $\theta d/j$, also in the exceptional case $j=1$. Apply (3) twice, using periods with odd parts $2^j-1$ and $2^j+1$. Since $2^j+1\le3\cdot2^{j-1}$, the preceding geometric summation still gives (5) with an absolute constant, increasing it for the range where the right side is bounded away from zero. The combined degree proportion equals $\eta_j$, because every trace factor contributes twice its degree with the indicated multiplicity upstairs. The exceptional order-one block has size two when counted as the lift of $Y$.

## How many residues the powers on a stride occupy

There is a separate limitation on compressing the additive group generated by a short stride. Set $\gamma=\alpha^s$, $D=[\mathbb Q(\gamma):\mathbb Q]$ and $1\le k\le D$. In $R/qR$ the subgroup generated by $1,\gamma,\ldots,\gamma^{k-1}$ has size at least
```math
                 q^k k^{-k/2}\exp[-k(k-1)sH/d].                       \tag{6}
```
Write the $k$ power vectors as columns of a $d$-by-$`k`$ integer matrix in the power basis of $R$. Its rank is $k$, and the gcd $T$ of its maximal minors is its index in the saturation of its column lattice. The product of the nonzero Smith factors is $T$, so reduction modulo $q$ produces at least $q^k/T$ elements.

Choose $k$ embeddings taking distinct values on $\gamma$. The Vandermonde determinant of those values is nonzero and belongs to $T$ times the integers of the normal closure, by Cauchy–Binet applied to the evaluation and coordinate matrices. A row at $z$ has norm at most $\sqrt{k}\max(1,|z|)^{k-1}$. In the geometric mean over the automorphisms of the normal closure, each selected value of $\gamma$ runs uniformly through all its conjugates. Its average positive logarithm is $sH/d$. Hadamard therefore gives $T\le k^{k/2}\exp(k(k-1)sH/d)$, proving (6).

For example, if $\gamma$ is a scalar modulo $qR$, two of its distinct conjugates differ by a nonzero multiple of $q$ in the normal closure. Formula (6), or the two-row determinant itself, forces $q\le2\exp(2sH/d)$. At $q=2^d$, a stride $s=O(d)$ with $D=d$ has subgroup size at least $\exp(d^2\ln2-O(d\ln d+sdH))$. Along $H\to0$ this is $2^{(1-o(1))d^2}$. This lower bound counts all integral combinations of the stride powers. Constructing a new collision still requires coefficients in $`\{-1,0,1\}`$.
