# A positive fraction for every factor of a signed polynomial with few residue roots

Fix $r\ge1$. Let $F$ be a nonzero signed integer polynomial. Suppose that at **some** prime $\ell$ its reduction has at most $r$ distinct roots in the algebraic closure, with arbitrary multiplicities. Then every nontorsion irreducible unit factor $P$ of $F$ satisfies
```math
                            \ln M(P)\ge c_r>0 .
```
One positive fraction of the original power positions can therefore be retained with all binary sums distinct, at every algebraic width and on every prime prefix marked by such a factor. The fraction is independent of the auxiliary prime, the multiplicities, the residue orders, the degree of the signed collision and the degree of its marked factor. In particular the factor can be arbitrarily small relative to the host. More generally the proof works when the integer coefficients of $F$ have absolute value at most a fixed $B\ge1$, with a constant depending only on $r,B$. The zero polynomial modulo $\ell$ is excluded. [Sparse gcd estimate and transfer to original positions](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

A direct coefficient-window test on the host gives an explicit sparse certificate when the factor occupies a positive fraction of its degree. To remove that restriction we first recover exact rational factorizations of the host. The final sparse certificate is for a unit obtained by taking a field norm of the marked unit. A lower bound on its measure is a lower bound on the measure of the original factor. [Coefficient-window test and the digits of the multiplicities](how-many-digits-can-occur-in-the-multiplicities-of-a-signed-reduction.md)

## Common divisors of the coefficient rows in characteristic zero

Write $D=\deg F$. An initial monomial can be discarded. First assume
```math
                      \ell>(2r)^r B^{2r}.
```
In particular no nonzero coefficient disappears on reduction. For each $s=\ell^j$ write uniquely
```math
             F(X)=\sum_{i=0}^{s-1} X^i A_{s,i}(X^s).
```
Let $G_s$ be the monic gcd over $\mathbb Q$ of the nonzero rows $A_{s,i}$. We claim that
```math
         \lfloor D/s\rfloor-(r-1)^2\le \deg G_s\le\lfloor D/s\rfloor .       \tag{1}
```
Over the residue field split the multiplicity $m_z$ of each geometric root $z$ into its quotient and remainder on division by $s$. This gives $\bar F=E(X)V(X^s)$ with $\deg E\le r(s-1)$, since $(X-z)^s=X^s-z^s$. The polynomials can be taken over the prime field because Frobenius permutes the roots with their multiplicities. Consequently every reduced row is $V$ times a polynomial of degree at most $r-1$. Two rank statements lift from this observation.

* The rational span of the rows has dimension at most $r$. Over the residue field this is immediate. Any $(r+1)$-rowed minor of their integer coefficient matrix has absolute value at most $(r+1)^{(r+1)/2}B^{r+1}\le(2r)^r B^{2r}$ by Hadamard. A minor that vanishes modulo $\ell$ is zero as an integer.
* Given two nonzero rows $A,A'$, each of $A/\gcd(A,A')$ and $A'/\gcd(A,A')$ has degree at most $r-1$. Indeed the $2r$ shifted polynomials $X^iA,X^iA'$ for $0\le i<r$ are linearly dependent modulo $\ell$ by the common factor $V$ and the degree bounds on the two quotients. Equivalently one can cross multiply the two quotients to get a relation. The coefficient matrix has entries of absolute value at most $B$, so its maximal minors vanish integrally by the same bound. The resulting rational syzygy $UA+U'A'=0$ uses nonzero polynomials of degrees at most $r-1$. Dividing out the gcd shows $A/\gcd(A,A')\mid U'$ and the other quotient divides $U$.

Choose a row $A$ of degree $\lfloor D/s\rfloor$, and extend it to a basis of the row span using at most $r-1$ further rows. The gcd of these basis rows is the gcd of all rows. For each irreducible in $A$, the loss of multiplicity in the full gcd is the maximum of its pairwise losses, hence at most their sum. The total degree lost is therefore at most $(r-1)^2$. This proves (1), including the case of a single nonzero row.

For successive strides the recombination
```math
       A_{s,i}(Y)=\sum_{j=0}^{\ell-1}Y^j A_{\ell s,i+js}(Y^\ell)
```
gives $G_{\ell s}(Y^\ell)\mid G_s(Y)$. The quotients
```math
       L_s(Y)=G_s(Y)/G_{\ell s}(Y^\ell)
```
are rational polynomials of degree strictly below $C_r\ell$ with $C_r=1+(r-1)^2$, by (1) and the two floors. At $s>D$ the gcd is one. At $s=1$ it is a scalar multiple of $F$. Telescoping expresses $F$, up to a nonzero scalar, as the product of the $L_s(X^s)$. This is an equality in characteristic zero and includes all the factors of $F$.

## Descending the marked factor without losing the measure bound

Take a root $\alpha$ of $P$. There is an $s=\ell^j$ such that $\beta=\alpha^s$ is a root of $L_s$. Put $K=\mathbb Q(\alpha)$, $K'=\mathbb Q(\beta)$, $t=[K:K']$, and $u=N_{K/K'}\alpha$. Then $u^s=\beta^t$, so $u$ is a nontorsion algebraic unit, and
```math
         n=[\mathbb Q(u):\mathbb Q]\le [K':\mathbb Q]\lt C_r\ell,
             \qquad \ln M(u)\le\ln M(P).                              \tag{2}
```
For the measure inequality group the complex embeddings in the norm and use $\max(1,|z_1\cdots z_t|)\le\prod_i\max(1,|z_i|)$. Summing over embeddings of $K'$ counts every conjugate of $u$ at least once.

Let $Q$ be the monic minimal polynomial of $u$. Its reduction modulo $\ell$ again has at most $r$ distinct roots. To see this, fix a place of a normal closure above $\ell$. For every embedding $\sigma$, the reductions satisfy $\overline{\sigma(u)}^s=(\overline{\sigma(\alpha)}^t)^s$. Taking an $`s`$th power is injective in the residue field. Thus every conjugate of $u$ reduces to the $`t`$th power of one of the at most $r$ residue roots of $F$.

It remains to compare $\ell$ from above with $n$. The cases $\ln M(P)\ge1$ and $n\le2r$ already give a uniform gap, the latter by (2) and Northcott finiteness below measure $e$ in bounded degree. Otherwise the gcd of $\bar Q$ and $\bar Q'$ has degree at least $n-r$. This is the nullity of multiplication by $Q'$ in the reduced power basis. Smith normal form gives the left inequality below, while Hadamard on the Vandermonde of the conjugates of $u$ gives the right one:
```math
        \ell^{n-r}\le |\mathrm{disc}(Q)|
                  \le n^n M(u)^{2n-2}\le n^n e^{2n}.
```
For $n>2r$, taking logarithms yields $\ell\le e^{2r+4} n$. For example $r\ln n/(n-r)\le 2r\ln n/n$ and $2n/(n-r)\le4$. Together with (2), this controls the ratio between the new marked degree and the auxiliary prime in both directions.

The squarefree part $S$ of $\bar Q$ has degree at most $r$. The polynomial $S^{C_r\ell}$ has at most $r C_r+1$ terms by Frobenius, has degree at most $r C_r e^{2r+4}n$, and is divisible by $\bar Q$ since each multiplicity is at most $n<C_r\ell$. The uniform sparse gcd theorem thus gives $\ln M(u)\ge c(r)>0$. Equation (2) proves the claim for $P$.

Finally suppose $\ell\le(2r)^r B^{2r}$. Work directly with $P$, of degree $d$. Its full-degree reduction divides the nonzero $\bar F$ since $P$ is monic. The squarefree part of $\bar P$ has degree at most $r$. Raise it to the first $\ell$-power at least $d$. The resulting polynomial has at most $r+1$ terms and degree at most $r\ell d$, and catches $\bar P$ with every multiplicity. The same sparse gcd theorem, now at a bounded auxiliary prime, supplies one constant for this entire branch.

For a finite check across three successive layers, put $A=X^2-X-1$, $\ell=17$ and $F=A(X)A(X^{17})A(X^{289})$. Its degree is $614$, its coefficients are signed, and it reduces to $A^{307}$ with two distinct geometric roots. Here $G_{17}=A(X)A(X^{17})$, $G_{289}=A$, and $G_{4913}=1$. The degree-two marked factor already has host-to-factor ratio $307$. More factors $A(X^{17^i})$ make this ratio unbounded without adding a third residue root. The following exact calculation recovers the layers from the coefficient rows.

~~~gp
layergcd(f,s)={my(D=poldegree(f),g=0);for(i=0,min(s-1,D),g=gcd(g,sum(j=0,(D-i)\s,polcoef(f,s*j+i)*x^j)));g/pollead(g)};
A=x^2-x-1; F=A*subst(A,x,x^17)*subst(A,x,x^289);
if(poldegree(F)!=614 || vecmax(abs(Vec(F)))!=1,error("signed host"));
if(F*Mod(1,17)!=(A*Mod(1,17))^307,error("residue roots"));
if(layergcd(F,17)!=A*subst(A,x,x^17),error("first layer"));
if(layergcd(F,289)!=A || layergcd(F,4913)!=1,error("upper layers"));
~~~

## Allowing arbitrarily many residual roots of the host

Only the first part of the proof used all the distinct roots of the host. More generally assume the reduction of the **marked factor** has at most $r$ distinct roots. For the host multiplicities $m_z$ it suffices that a fixed integer $R$ satisfies
```math
       \left\lfloor \frac{1}{s}\sum_z (m_z\bmod s)\right\rfloor\le R
                        \qquad(s=\ell^j,\ j\ge0).
```
The left side is the degree bound for the residual coefficient rows after their common factor $V$ is removed in characteristic $\ell$. Accordingly the two rank arguments and the rational factorization apply with $r$ there replaced by $R+1$. The high-prime threshold becomes $(2R+2)^{R+1}B^{2R+2}$. In the norm argument the conjugates of $u$ reduce to powers of the conjugates of $\alpha$, so only the $r$ roots of the marked factor enter the discriminant and sparse-polynomial estimates. This proves a positive fraction depending only on $r,R,B$ even when the number of distinct roots of the host grows. For example, at most $c\ell$ simple residue roots add at most $c$ to the left side at every stride. For $s>D$ the left side is zero.

In particular, along any putative sequence of marked inputs with vanishing selection fraction, the minimum number of distinct residue roots of a signed collision host, over all such hosts for the mark and all auxiliary primes, must go to infinity. The proof gives uniform coverage for each fixed bound on that number. It remains possible for the minimum to grow with the input.
