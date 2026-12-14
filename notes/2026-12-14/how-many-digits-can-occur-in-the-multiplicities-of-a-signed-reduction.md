# How many digits can occur in the multiplicities of a signed reduction?

Let $F$ be a nonzero signed integer polynomial of degree $D$, with nonzero constant coefficient. At a prime $\ell$, suppose its reduction has at most $r$ distinct geometric roots. The exponents of its residue factors can grow without bound. Two conclusions hold uniformly in $\ell$, including when the prime grows with $D$.

1. Every base-$`\ell`$ digit of every root multiplicity lies in the union of $[0,3^{2r+1}-1]$ and $[\ell-r,\ell-1]$. For fixed $r$ these are finitely many possibilities measured from the two ends. No degree-ratio assumption is needed.
2. Fix $C\ge1$. **Every nontorsion marked factor** $P\mid F$ of degree $d\ge D/C$ retains a fraction $c_{r,C}>0$ of the original positions with all subset sums distinct, at every marked width. There is a nonzero polynomial of at most $3^{2r+1}(2Cr+2r+2)$ terms and degree at most $2Cd$ whose gcd with $\bar P$ occupies at least half the marked degree. The test counts full multiplicities. No comparison between the number of terms of the signed host and its degree, restriction on the residue orders, or field-degree condition on powers of the marked unit is needed.

An exact factorization of the coefficient rows over the rationals also gives a positive fraction for every marked factor without the degree-ratio restriction. [All-factor bound via the norm](a-positive-fraction-for-every-factor-of-a-signed-polynomial-with-few-residue-roots.md)

When there is just one geometric root, the signed integer hosts at every odd prime also admit an explicit classification without the assumption $d\ge D/C$. [Single-root classification and the dyadic bounds](selection-from-the-boolean-degree-and-reflection-of-a-coefficient-mask.md)

## A differential identity with a finite coefficient window

Let $Q=\sum q_i X^i$ be a nonzero polynomial over $\mathbb F_\ell$, with coefficients in a set of size $h$ containing zero. Suppose its constant coefficient is nonzero, and write $R$ for the number of distinct geometric roots. Take $B=\mathrm{rad}(Q)$ monic, of degree $R$. The logarithmic derivative gives $B Q'=A Q$ with $\deg A<R$. This holds in positive characteristic even when some multiplicities vanish in the logarithmic derivative, as is seen by writing it as a sum of simple fractions with multiplicities. For $Q$ constant one can take $B=1$ and $A=0$.

For each index $i$, the window $(q_i,\ldots,q_{i-R})$ determines $u_i=[X^i]BQ$ as well as the value $i u_i$ in the field. Indeed
```math
             i u_i=[X^i]X(BQ)'=[X^i]X(B'+A)Q ,
```
where $X(B'+A)$ has degree at most $R$. Extend the input coefficients by zero at both ends. Whenever $u_i\ne0$, the window therefore determines $i\bmod\ell$. It follows that **the nonzero coefficients of $BQ$ occupy at most $h^{R+1}$ residue classes of exponent modulo $\ell$**, however large its degree is.

If a polynomial occupies $L$ nonempty such classes, the multiplicity of each of its nonzero roots is congruent modulo $\ell$ to an integer in $[0,L-1]$. For a proof write it as $\sum_a X^a E_a(X^\ell)$ over the occupied representatives $0\le a<\ell$. At a nonzero root $w$ put $t=\min_a v_{X-w^\ell}(E_a)$, working over an algebraic closure. Divide the entire polynomial by $(X-w)^{\ell t}$. Modulo $(X-w)^\ell$, the quotient is a nonzero polynomial $\sum_a c_a X^a$ with at most $L$ terms, since at least one $c_a$ survives the division. Its order at $w$ is at most $L-1$. Indeed if there are $L'$ nonzero terms, the powers $`(X\,d/dX)^j`$ for $0\le j<L'$ at $w$ give a Vandermonde matrix on the distinct exponents modulo $\ell$, with nonzero column factors $w^a$. Thus its first $L'$ derivatives cannot all vanish. Here $L'\le L\le\ell$, so this also gives the order of the quotient modulo $(X-w)^\ell$.

## An arithmetic progression of coefficients at each digit

For $s=\ell^b$, let $`Q(X)=\sum_j [X^{sj}]\bar F\, X^j`$. It has nonzero constant coefficient and still uses at most three values. Write $m_z$ for the multiplicity of a geometric root $z$ of $\bar F$. There is a factorization over the prime field
```math
     \bar F(X)=E(X)G(X^s),\qquad
     E(X)=\prod_z(X-z)^{m_z\bmod s},\qquad
     G(X)=c\prod_z(X-z^s)^{\lfloor m_z/s\rfloor},
```
where $c$ is the leading coefficient. Frobenius permutes the roots and their multiplicities, and $\deg E\le r(s-1)$. Taking the section gives $Q=H G$, where $`H(X)=\sum_j[X^{sj}]E\,X^j`$ has degree strictly less than $r$ for $r\ge1$. In particular $Q$ has at most $2r$ distinct roots.

Suppose the digit in question belongs to $m_z$ at position $b$. If $m_z<s$ it is zero. Otherwise $w=z^s$ is a root of $Q$, and its multiplicity in $BQ$ is exactly $\lfloor m_z/s\rfloor+h_w+1$ with $0\le h_w\le r-1$. By the finite-window argument this number is congruent to an integer between zero and $3^{2r+1}-1$ modulo $\ell$. Subtracting $h_w+1$ modulo $\ell$ proves the first conclusion.

For the second take $s$ to be the largest $\ell$-power at most $d/(2r)$, using $s=1$ when $d<2r$. Then $r(s-1)<d/2$, and $D/s\le2Cr\ell$. The degree of $BQ$ is at most $D/s+2r$. The finite-window argument therefore shows that the total number of its terms is at most $3^{2r+1}(2Cr+2r+2)$. Take the certificate $(BQ)(X^s)$, of degree at most $2D$ since $\deg B\le\deg Q$. At every root $z$ of the original host it sees multiplicity at least $s\lfloor m_z/s\rfloor$. Summed over all residue roots, the missed multiplicity even for the entire host is at most $r(s-1)$. Thus at least half of the marked reduction is captured. The uniform sparse gcd selection theorem now applies with the displayed term, span and detection bounds. [Sparse gcd to original-position selection, uniformly in the auxiliary prime](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#finite-constants)

## A bound with arbitrarily many geometric roots

One can choose a stride $s=\ell^b$ directly from the multiplicities, including for inputs with an unbounded number of roots. Put
```math
 U_s=\sum_z (m_z\bmod s),\qquad
 C_s=\#\{z: \lfloor m_z/s\rfloor\not\equiv0\pmod\ell\},\qquad
 W_s=C_s+\lfloor U_s/s\rfloor .
```
The same section $Q=HG$ now has $\deg H\le\lfloor U_s/s\rfloor$. Use only the poles of $Q'/Q$ in choosing the monic denominator $B$. They are exactly the roots whose multiplicity in $Q$ is nonzero modulo $\ell$. Such a root must be a root of $H$ or one of the $C_s$ surviving roots of $G$. Thus $\deg B\le W_s$. The numerator of the reduced logarithmic derivative is still of smaller degree, including when the derivative is zero with $B=1$. The finite-window proof gives a nonzero certificate $(BQ)(X^s)$ of degree at most $2D$ with at most
```math
               3^{1+W_s}\left(1+
                  \left\lfloor\frac{D/s+W_s}{\ell}\right\rfloor\right)
```
terms. It misses at most $U_s$ of the original degrees with multiplicity. For a marked reduction with multiplicities $p_z\le m_z$, the sharper bound on how much it misses is
```math
                      \sum_z\max(0,p_z-s\lfloor m_z/s\rfloor).
```
Consequently any bounded $D/d,W_s,D/(s\ell)$ and detection of at least $\eta d$ degrees for fixed $\eta>0$ suffice. For instance, besides a bounded number of roots of arbitrary multiplicity there may be a tail with unboundedly many roots of total multiplicity $O(s)$. Their total contribution to $C_s$ is then bounded, and their contribution to $U_s/s$ is bounded as well. The detected marked degree must still satisfy the stated lower bound.

For a signed family with a growing number of simple roots, take $s=2^j$ with $j$ odd, $G=X^2-X-1$, and
```math
                 F=(1+X+\cdots+X^{s-2})G(X^s).
```
The marked factor $P=G(X^s)$ is irreducible of degree $2s$. Indeed the same unit-norm argument for the golden ratio in the linked single-root classification works for every positive substitution index. At two the geometric factor has $s-2$ distinct roots, all different from the two roots of $\bar G$ since $3\nmid s-1$. Thus $C_s=2$ and $U_s=s-2$, although the number of distinct roots is $s$. The section at stride $s$ is $\bar G$, and the three-term certificate $(\bar G^2)(X^s)$ sees the entire marked degree. This also illustrates the improved marked loss estimate.

For example take $\ell=101$, $D=3(101^3+101^2+1)$, and multiply the three signed polynomials $1-X^s-X^{2s}+X^{3s}$ for $s=1,101^2,101^3$. Their product is signed since the digit positions are disjoint. Its reduction has roots $1,-1$ of multiplicities $2(101^3+101^2+1)$ and $101^3+101^2+1$. This illustrates that the base may vary and that independent digit positions can carry multiplicities at both roots. The positive-fraction conclusion also applies with nontorsion roots, for example to any substitution of the signed quadratic $1+X-X^2$ at a power of five, whose two residue zeros coalesce at that prime. The general case still includes multiplicity profiles for which no such stride supplies the required detection and term bounds.
