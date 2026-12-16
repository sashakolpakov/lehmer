# A sparse residue polynomial of bounded span forces ordinary binary growth

Fix a prime $\ell$, a positive integer $s$, and $0<\eta\le1$. Let $P\in\mathbb Z[T]$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with degree $d$ and logarithmic Mahler measure $H$. Let $F\in\mathbb F_\ell[T]$ have between one and $s$ nonzero coefficients. Write $L$ for the difference between its largest and smallest occupied exponents. There is a constant $c_{\ell,s,\eta}>0$ such that

~~~math
 \deg\gcd(P\bmod\ell,F)\ge\eta d
       \quad\Longrightarrow\quad
             \frac{L}{d}H\ge c_{\ell,s,\eta}.                              \tag{1}
~~~

The gcd counts multiplicities. The constant is uniform in the degree, the exponents and the residual factorization of $P$. In particular, for any fixed $C>0$ a witness with $L\le Cd$ gives $H\ge c_{\ell,s,\eta}/C$. The proof below uses equidistribution. A separate Frobenius determinant gives an effective constant, with a closed bound for real conjugates. [Effective determinant proof](a-finite-frobenius-determinant-bound-for-sparse-residue-relations.md)

## What the gcd measures at the auxiliary prime

Remove the lowest monomial from $F$, which preserves the gcd degree because $P(0)=\pm1$. Write the result as $\sum_{i=1}^t c_iT^{e_i}$, where $0=e_1<\cdots<e_t=L$, and lift the $c_i$ to integers between $1$ and $\ell-1$. Write $f$ for this lift. A monomial has gcd degree zero, so suppose $t\ge2$.

Let $A$ be multiplication by $f(\alpha)$ on $\mathbb Z[T]/(P)$ in the power basis. Its nullity modulo $\ell$ is $r=\deg\gcd(P\bmod\ell,F)$ by polynomial division. Let $v_\ell(\ell)=1$ and $v_\ell(0)=+\infty$. The $d$ embeddings into $\overline{\mathbb Q}_\ell$, counted once each, satisfy

~~~math
    \sum_{\sigma}\min\{1,v_\ell(f(\sigma\alpha))\}\ge r.                 \tag{2}
~~~

Indeed, left and right unimodular operations over $\mathbb Z_\ell$ put $A$ in Smith normal form with at least $r$ rows divisible by $\ell$. Applying the same operations to $\ell ZI-A$ shows that all coefficients of its determinant are divisible by $\ell^r$. On factoring this polynomial as $\prod_\sigma(\ell Z-f(\sigma\alpha))$, multiplicativity of the polynomial Gauss norm identifies the least coefficient valuation with the left side of (2). This also covers $f(\alpha)=0$ and ramified primes.

## The limiting torus

Suppose (1) fails. Take a sequence with $LH/d\to0$ and $r/d\ge\eta$. Pass to a subsequence with $t,c_1,\ldots,c_t$ fixed, so the linear polynomial $G(X)=\sum_i c_i X_i$ is fixed. For each member form the point $z=(\alpha^{e_1},\ldots,\alpha^{e_t})$ of the split torus. Its coordinate heights are at most $Lh(\alpha)=LH/d\to0$.

By diagonal extraction, for every $a\in\mathbb Z^t$ the equality $\sum_i a_i e_i=0$ either holds eventually or fails eventually. The vectors for which it holds eventually form a saturated sublattice $\Lambda$ of $\mathbb Z^t$. Its finite basis gives a fixed split subtorus $S$, defined by $X^a=1$ for $a\in\Lambda$, containing all sufficiently late $z$. Its character lattice is $\mathbb Z^t/\Lambda$. Distinct occupied exponents imply that the coordinate characters $X_i$ restrict to pairwise distinct characters on $S$, including the constant character from $e_1=0$. In particular $G$ restricts to a nonzero Laurent polynomial on $S$ modulo $\ell$.

Here is the genericity needed to apply equidistribution at a finite place. Every nontrivial character of $S$ at $z$ is eventually a nonzero power of $\alpha$ and hence nontorsion. Its height tends to zero since the character is fixed. The points thus form a strict small sequence on $S$ in the sense of Bilu. His theorem gives convergence of their complex Galois orbits to Haar measure on the compact real torus of $S(\mathbb C)$. This implies Zariski genericity. If infinitely many points belonged to a fixed proper subvariety, a nonzero Laurent polynomial would vanish on them. Taking the product of its finitely many Galois conjugates gives a nonzero rational Laurent polynomial vanishing on the entire orbits of that subsequence. Its closed zero set cannot contain the support of Haar measure since the compact torus is Zariski dense. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Choose a character basis of $S$ and the compactification $(\mathbb P^1)^{\dim S}$ with its canonical product height. This height tends to zero, as each new coordinate is a fixed monomial in the old coordinates. Equidistribution for a generic small sequence now applies at $\ell$. The limiting measure is the point mass at the Gauss point of $S$, which evaluates the absolute value of a Laurent polynomial as the maximum of the $\ell$-adic absolute values of its coefficients in distinct characters. Thus $|G|=1$ at this point. Counting embeddings of $\mathbb Q(\alpha)$ gives the same probability measure as the Galois orbit of $z$, since each embedding of $\mathbb Q(z)$ has the same number of extensions. [Yuan, Theorem 3.7](https://math.berkeley.edu/~yxy/preprints/big.pdf#page=38) · [Burgos Gil, Philippon, Rivera-Letelier and Sombra, Definition 5.1 and Theorem 5.2](https://www.maia.ub.edu/~sombra/publications/Small_points/Small_points.pdf#page=33)

All the local conjugates lie in the compact analytic domain on which the chosen character-basis coordinates have absolute value one, because $\alpha$ is a unit. Within that domain the set $|G|\le\ell^{-\eta/2}$ is closed, hence compact and closed in the compactification. It excludes the Gauss point, so its proportions in the Galois orbits tend to zero. But (2) and $r/d\ge\eta$ give proportion at least $\eta/(2-\eta)$ there, since every summand is bounded by one. This contradiction proves (1).

## Two consequences for the original prime cycle

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_m(x)$ for the number of distinct ordinary subset sums of $1,x,\ldots,x^{m-1}$.

First put $b=\lfloor\log_2 n\rfloor$ and suppose $Y_b(x)\le e^{b/4}$. Factor a signed difference witnessing a collision at width $b$, remove its initial monomial, and retain the unique monic irreducible factor $P$ with $P(x)=0\bmod p$. The short-prefix estimates give a nontorsion unit, $d<b$, and $H\le(\ln2)/2$. For all sufficiently large $p$ every native binary word of width $n$ retains its equality partition at $x$, since $d\ln n+(n-1)H<\ln p$. The native bound $\ln Y_n(\alpha)\ge n(1-e^{-2H})/2$ therefore applies. Consequently whenever the residue polynomial of this observed factor admits the witness in (1) with $L\le Cd$, one has

~~~math
            Y_n(x)\ge \exp\!\left(\frac n2
                  (1-\exp(-2c_{\ell,s,\eta}/C))\right).                 \tag{3}
~~~

In particular a bounded number of runs of equal coefficients of $P\bmod\ell$ suffices. Multiplying by $1-T$ leaves just the changes between runs and two endpoints, with span $d+1$. More generally, any fixed-order linear recurrence among the residual coefficients, with a bounded number of violations, gives the same conclusion. Its nonzero recurrence polynomial multiplied by $P\bmod\ell$ has boundedly many terms, including the terms at the two boundaries, and span at most $d$ plus the recurrence order. In both applications the gcd has degree $d$. [Short collision, mark and height bound](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies) · [Native bound and preservation of the binary partition](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

A second test uses only a relation and ordinary subset counts at the given $x$. Fix $C,J>0$, $0<\delta\le\ln2$, and $\ell,s$ as above. Suppose some $1\le m\le n$ has $Y_m(x)\ge e^{\delta m}$. Suppose also $R(x)=0$ for an integer Laurent polynomial of span at most $Cn$ and coefficient one-norm at most $J$. If $R\bmod\ell$ has between one and $s$ terms and these terms fit in an interval of span at most $Cm/\ln(2m)$, then $Y_n(x)\ge e^{c'n}$ for a constant $c'=c'(C,J,\delta,\ell,s)>0$ at every sufficiently large prime. The positions carrying coefficients divisible by $\ell$ can occur anywhere in the full interval of span $Cn$.

Indeed, a contrary sequence would have $\ln Y_n(x)/n\to0$. The all-prime inverse theorem supplies a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, degree $d=o(n)$ and $H=o(1)$. Remove an initial monomial from $R$. If $P$ did not divide it, its nonzero resultant would be divisible by $p$ and have log absolute value at most $d\ln J+CnH=o(n)$, a contradiction. Thus the residual gcd has degree $d$. Reduction sends the native binary set onto the modular one, and boxing the native conjugates gives $\delta m\le\ln Y_m(\alpha)\le mH+d\ln(6m)$. Hence $d\gg_\delta m/\ln(2m)$ along the contrary sequence. The residual span is $O_{C,\delta}(d)$, contradicting (1). These results do not supply a sparse residue witness for every multiplier. [All-prime inverse theorem, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Native upper bound](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

## Automatic coefficient words at prime-power widths

Fix an $\ell$-automatic sequence $(a_j)_{j\ge0}$ with values in $\mathbb F_\ell$, and put $D_N(T)=\sum_{j<N}a_jT^j$. For $N=\ell^k$, all sufficiently large nonzero $D_N$ divide a nonzero polynomial over $\mathbb F_\ell$ with a bounded number of terms and span $O(N)$, uniformly in $k$. Consequently, for any fixed $\kappa,\eta>0$, every nontorsion unit polynomial $P$ of degree $d\ge\kappa N$ satisfying

~~~math
          D_N\ne0,\qquad \deg\gcd(P\bmod\ell,D_N)\ge\eta d               \tag{4}
~~~

has $H\ge c(a,\ell,\kappa,\eta)>0$. This includes every such factor of an integer polynomial reducing to $D_N$. It also applies in (3) if the marked factor satisfies (4). Zero prefixes supply no test. The same theorem holds for $N=h\ell^k+b$ with $1\le h\le h_0$ and $|b|\le b_0$ fixed in advance, including arbitrary overrides of the boundedly many terminal digits. The constants may then depend on these bounds. Unrestricted prefix lengths need a further argument.

The $\ell$-kernel is the finite set of sequences $(a_{\ell^j n+r})_{n\ge0}$ for $j\ge0$ and $0\le r<\ell^j$. Form a vector $v_n$ listing their values at $n$, including $a_n$. For $0\le r<\ell$ there is a fixed matrix $B_r$ with $v_{\ell n+r}=B_rv_n$, since taking another such subsequence stays in the kernel. Thus $A(T)=\sum_{r<\ell}T^r B_r$ and the semilinear map $\Phi(v)=A(T)v^{[\ell]}$, where the brackets denote entrywise powers, give the identity
~~~math
        \sum_{i<\ell^k} v_{j\ell^k+i}T^i=\Phi^k(v_j)
                 \qquad (j,k\ge0).
~~~
Here and below sums defining blocks start at zero. The identity follows by splitting into residue classes modulo $\ell$ and using that the coefficient vectors lie in $\mathbb F_\ell$. [Eilenberg's finite-kernel characterization, Theorem 2.1](https://www.cs.cmu.edu/~sutner/papers/auto-seq.pdf#page=3)

Work over the algebraic closure $E$ of $\mathbb F_\ell(T)$. The nested images of $\Phi^k$ stabilize at a space $W$ by an index $k_0$ at most the matrix dimension, since Frobenius is an automorphism of $E$. The restriction of $\Phi$ to $W$ is a semilinear bijection with a basis of fixed vectors. Indeed, in any basis it is $v\mapsto Bv^{[\ell]}$ with $B$ invertible. Lang–Steinberg for $\mathrm{GL}(W)$ gives an invertible $C$ with $B=C(C^{[\ell]})^{-1}$, so its columns are fixed. Express $\Phi^{k_0}(v_j)$ in this fixed basis, and take $\ell^{k_0}$-th roots of its coefficients in $E$. At each coordinate this gives the following expression for $k\ge k_0$, with $u_i,w_i$ fixed algebraic functions of $T$:
~~~math
                   [\Phi^k(v_j)]_{\rm coord}=\sum_i u_iw_i^{\,\ell^k}.
~~~
There are only finitely many $v_j$ and coordinate choices. This argument also covers singular $A(T)$, including a zero stable image. [Lang–Steinberg theorem for a connected group, Theorem A.50](https://www.ams.org/books/surv/150/surv150-endmatter.pdf#page=53)

Here is a coefficient elimination that gives the sparse multiple. Use independent variables $T,U$, write $q=\ell^k$, and take the monic minimal polynomials of the finitely many $u_i,w_i$ over $\mathbb F_\ell(T)$. For each $u_i$ adjoin a formal root $X_i$ of its monic equation in $T$ and for each $w_i$ a formal root $Y_i$ of its monic equation with $T$ replaced by $U$. Do this by successive polynomial-ring quotients over
~~~math
           R=\mathbb F_\ell[T,U,1/(g(T)g(U))]
~~~
with a fixed nonzero $g$ clearing the coefficient denominators. The resulting algebra is finite free over $R$ by successive monic division. Multiplication by $\sum_i X_iY_i$ satisfies its own monic characteristic polynomial, hence so does the element itself by evaluating the identity at one. Clear denominators to obtain a fixed nonzero $\Psi(T,U,Z)\in\mathbb F_\ell[T,U,Z]$. The substitution $U=T^q$, $X_i=u_i$, $Y_i=w_i^q$ respects all defining equations because the ground field is $\mathbb F_\ell$, and both inverted denominators stay nonzero. Thus $\Psi(T,T^q,D_q(T))=0$.

Divide $\Psi$ by its largest common power of $Z$, and take the resulting constant coefficient $A_0(T,U)\ne0$. Whenever $D_q\ne0$ the divided polynomial still vanishes upon substitution, so $D_q(T)\mid A_0(T,T^q)$. For $q>\deg_T A_0$ the distinct monomials of $A_0$ stay distinct, yielding a nonzero witness with boundedly many terms and degree at most $\deg_T A_0+q\deg_U A_0$. In particular the specialization cannot lose the desired factor to an identically zero witness. Now (1) proves the claim. Finitely many smaller widths can be absorbed into the constant since (4) bounds $d\le(\deg D_N)/\eta$ there and nontorsion units have a positive gap in bounded degree.

For the extended widths, split $[0,hq)$ into $h$ aligned blocks. The formula for $\Phi^k(v_j)$ gives their sum at the chosen coordinate by multiplying the corresponding expressions by $T^{jq}$ for $0\le j<h$. A bounded change of endpoint or of terminal digits adds $T^{hq}E_0(T)$ for one of finitely many Laurent polynomials $E_0$ of bounded span and bounded exponents. In the same finite free algebra use the element $\sum_{j<h}U^j\sum_i X_{ji}Y_{ji}+U^h E_0(T)$, inverting $T$ as well. Its specialization gives the modified prefix. There are only finitely many choices of $h,E_0$ and the algebraic-function lists, so the same argument gives a uniform witness. Adding terminal zeros alone simply preserves the original prefix polynomial and its degree comparison.

For example let $\ell=2$ and let $a_j$ be the parity of the sum of the binary digits of $j$. At $q=2^k$, putting $u=T/(1+T)$ and $C_q=(1+T^q)/(1+T)$ gives $D_q=C_q\sum_{i<k}u^{2^i}$ by summing the contribution of each occupied bit. In characteristic two, squaring the sum and adding it back gives $u^q+u$. Consequently
~~~math
             (1+T)^3(D_q^2+C_qD_q)=(1+T^q)(T^q+T).
~~~
Thus the four-term right side is a witness for the Thue–Morse prefix whenever $q\ge2$. The complementary prefix $D_q+C_q$ satisfies the identical quadratic equation. Every degree-comparable nontorsion unit factor of either residual prefix therefore has a positive uniform margin.

## The Legendre elliptic period in its modular parameter

Let $\lambda(\tau)$ be the modular lambda function. The weight-one form $\theta_3(\tau)^2$ has the following expansion in the parameter $T=\lambda(\tau)$ at the cusp:
~~~math
    \theta_3(\tau)^2={}_2F_1(1/2,1/2;1;T)
               =\sum_{j\ge0}\binom{2j}{j}^2 (T/16)^j .
~~~
This is the normalized period of the Legendre elliptic curve. The coefficient variable in this example is the Hauptmodul $T$. [Zagier, *Elliptic modular forms and their applications*, equation (73)](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=63) · [NIST DLMF, theta constants and the complete elliptic integral](https://dlmf.nist.gov/20.9)

Fix an odd prime $\ell$, put $u=(\ell-1)/2$, $c_j=\binom{2j}{j}^2/16^j\bmod\ell$ and $B_\ell(T)=\sum_{j=0}^{u}c_jT^j$. If $j=\sum_i j_i\ell^i$, then $c_j=\prod_i c_{j_i}$, with $c_{j_i}=0$ for $j_i>u$. Indeed a carry in doubling $j$ makes the central binomial coefficient divisible by $\ell$. Without a carry Lucas's formula gives the product of the central binomial coefficients of the digits, and Frobenius gives the same rule for the denominators. For $q=\ell^k$ the largest occupied index below $q$ is $u(1+\ell+\cdots+\ell^{k-1})=(q-1)/2$. Thus for every integer width $(q+1)/2\le w\le q$ the unmodified prefix in $T$ satisfies
~~~math
       \sum_{j<w}c_j T^j
         =\prod_{i=0}^{k-1} B_\ell(T^{\ell^i})
         = B_\ell(T)^{(q-1)/(\ell-1)}.                                  \tag{5}
~~~

There is a positive gap for a nontorsion unit factor $P$ of **any degree** in any integer polynomial reducing to (5). Since $B_\ell(0)=1$, let $R_\ell$ be the least common multiple of the orders of its roots in $\overline{\mathbb F}_\ell^\times$. Every root of $P\bmod\ell$ is among those roots. For $d=\deg P$ take $m=R_\ell\ell^{\lceil\log_\ell d\rceil}\le R_\ell\ell d$. Then $P\bmod\ell$ divides $T^m-1$, including multiplicities. The determinant of multiplication by $\alpha^m-1$ on the power-basis order is a nonzero multiple of $\ell^d$. Its absolute value is at most $2^d e^{mH}$ by the product over conjugates. Hence
~~~math
                     H\ge \frac{\ln(\ell/2)}{\ell R_\ell}.
~~~
Reciprocal prefixes permit **every truncation width**. Let $D(T)=\sum_{j<w}c_jT^j$ have positive degree $t$ and reciprocal support, meaning that its nonzero coefficient positions are invariant under $j\mapsto t-j$. Write $t=vq+b$ with $q$ the highest power of $\ell$ in its base-$\ell$ expansion, $1\le v\le u$, and $0\le b\le(q-1)/2$. Put $a=(q-1)/2$. The occupied positions in $[0,a]$ form a complete block of all indices below $q$ whose digits are at most $u$. The top block is $vq$ plus an initial segment of this same set. Reflecting the complete bottom block sends it above $(v-1)q+a$, because $vq+b-a>(v-1)q+a$. There are no occupied positions between $(v-1)q+a$ and $vq$. Hence the top block must contain at least as many positions as the bottom block and is complete. Thus $b=a$ and the digit rule gives
~~~math
          D(T)=B_\ell(T)^{(q-1)/(\ell-1)}
                       \left(\sum_{j=0}^v c_j T^j\right)^q .
~~~
All its roots belong to a fixed finite list as $w$ varies. Taking $R_\ell$ to include the root orders of the finitely many partial sums with $1\le v\le u$ gives the preceding bound for every nontorsion unit factor of any lift of a reciprocal-support prefix, in every width. This condition holds in particular when the full prefix is the reduction of a reciprocal unit polynomial.

For $\ell=3$ the entire list consists of the root $-1$. Every nontorsion unit polynomial with $P\bmod3=(T+1)^d$ satisfies
~~~math
                H\ge \frac{(\ln3)^2}{\ln12}>\ln(3/2).                   \tag{6}
~~~
The same argument gives a positive bound for every fixed proportion of such roots. Put $A=\ln3$. For $B\ge0$ let $j=\lfloor B/A\rfloor$, $b=B-jA$ and
~~~math
                  f(B)=\frac{A^2}{3^j(A+2b)}.
~~~
This function decreases continuously, since the limit as $b\uparrow A$ agrees with the next interval's value at $b=0$. If $r>0$ of the $d$ roots of $P\bmod3$, counted with multiplicity, equal one sign $a\in\{1,-1\}$, then
~~~math
                        H\ge f\big((d/r)\ln2\big).                       \tag{7}
~~~
Exactly $r$ of the conjugates $z$ in $\overline{\mathbb Q}_3$ reduce to $a$. Each has $v_3(z-a)\ge1/r$, with $v_3(3)=1$. Indeed all conjugates over $\mathbb Q_3$ of such a $z$ reduce to $a$, so its local degree, and hence its ramification index, is at most $r$. Choose the least $m=3^k$ with $k\ge0$ and $m\ge r/2$, so $t=m/r\in[1/2,3/2)$. The binomial theorem gives $v_3((1+y)^3-1)\ge\min(3v_3(y),1+v_3(y))$. Apply it to the principal unit $az$. In the cubings up to exponent $m$ each preceding guaranteed valuation is at most $t/3<1/2$, giving $v_3((az)^m-1)\ge t$. Each further cubing increases the guaranteed valuation by one since $t\ge1/2$. Thus $v_3((az)^{3^i m}-1)\ge t+i$ for every $i\ge0$.

The nonzero integer norm of $(a\alpha)^{3^i m}-1$ is at least $3^{r(t+i)}$ by these $r$ embeddings, and at most $2^d e^{3^i mH}$ by the archimedean product. Take $B=(d/r)\ln2$. At the two consecutive indices $i=j,j+1$ this gives
~~~math
    H\ge 3^{-j}\max\!\left\{A-b/t,\ \frac{A+(A-b)/t}{3}\right\}.
~~~
As $t$ increases the first term is nondecreasing and the second decreases. They agree at $t=(A+2b)/(2A)$, with common value $A^2/(A+2b)$. This proves (7). For $r=d$ it gives (6), whose strict comparison follows from $A^2-(A-\ln2)(A+2\ln2)=\ln2\ln(4/3)>0$. The short-prefix mark with $H\le(\ln2)/2$ from (3) cannot have the full mod-three Legendre pattern.

If at least $\eta d$ of the roots of $P\bmod3$ lie in $\{1,-1\}$, counted with multiplicity and $0<\eta\le1$, then
~~~math
                        H\ge\tfrac12 f\big((\ln2)/\eta\big).             \tag{8}
~~~
Indeed, set $\beta=\alpha^2$ and $D=[\mathbb Q(\beta):\mathbb Q]$. Each conjugate of $\beta$ occurs $d/D$ times among the $d$ squares of conjugates of $\alpha$, including at the chosen local place. At least $\eta D$ roots of its residual polynomial equal one. Apply (7) to $\beta$, use the monotonicity of $f$, and use $H=d\ln M(\beta)/(2D)\ge\frac12\ln M(\beta)$.

Already $r/d\ge2/5$ at a single sign gives $H\ge A^2/(15\ln2-3A)$, and $\eta\ge3/5$ in the union of the signs gives $H\ge A^2/(20\ln2-6A)$. Both bounds exceed $0.164$, since $A>1.098$ and $\ln2<0.694$ by the series for $2\operatorname{arctanh}(1/2)$ and $2\operatorname{arctanh}(1/3)$. Since $1+0.164+0.164^2/2>1.1763$, both conditions exclude measures below the degree-ten benchmark $\tau_0<1.1763$. [Verified benchmark bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

The full Legendre estimate (6) excludes a first drop for this entire coefficient class at every dyadic width under consideration. Write $P_0=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ and $\tau_0=M(P_0)$. Its unique real root above one gives $\tau_0<6/5$ since $P_0(1)=-1$ and $5^{10}P_0(6/5)=6762031>0$. The powered-root polynomial with multiplicities has score $2^{\deg P}\|P^{[m]}\|_1\ge 2^d M(P)^m$ by Jensen, while the product of the ten linear-factor coefficient norms bounds the benchmark score by $2^{20}\tau_0^m$. A nontorsion unit has degree at least two. Thus for every $m\ge63$ the score ratio exceeds $2^{-18}(5/4)^m>1$, because $(5/4)^7>4$. This covers all widths $64\cdot2^i$, including the first. [Benchmark and score definition](the-first-drop-along-a-chain-of-two-isogenous-elliptic-curves.md#the-scores-and-the-argument) · [Verified benchmark and its conjugates](../2026-12-14/a-56-position-collision-forces-sharp-binary-growth.md#binary-sums-at-bounded-stable-degree)

## A cyclic reading of the Fourier coefficients of the modular discriminant

The Fourier expansion of the weight-twelve form $\Delta$ reduces modulo two to $\sum_{j\ge0} q^{(2j+1)^2}$. Fix a prime $r\equiv1\bmod8$. Retain the $(r-1)/2$ terms with $1\le2j+1\le r-2$ and reduce their exponents modulo $r$, using representatives from $0$ to $r-1$. This computes a polynomial in the cyclic group ring $\mathbb F_2[T]/(T^r-1)$. Before this last operation the Taylor prefix has degree $(r-2)^2$. The odd numbers in the chosen range represent each pair $\{u,-u\}$ of nonzero residues exactly once. Thus the canonical representative after the operation is $A_r(T)=\sum_{a\in D}T^a$, where $D$ is the set of nonzero quadratic residues represented in $[1,r-1]$. [Nicolas and Serre, the parity of the modular discriminant](https://arxiv.org/abs/1204.1036)

Here $-1$ and $2$ are squares modulo $r$. Consequently $A_r(T)/T$ is a reciprocal polynomial of degree $r-2$ and has a root at one since $|D|=(r-1)/2$ is even. The polynomial
~~~math
                  C_r(T)=\frac{A_r(T)}{T(T+1)}\in\mathbb F_2[T]
~~~
is monic reciprocal of even degree $r-3$ and has constant term one. At the primitive $r$-th roots in $\overline{\mathbb F}_2$, $A_r$ takes two values, one on the exponents in $D$ and one on its other coset. Squaring preserves each coset and hence each value, so the values belong to $\mathbb F_2$. Their sum is $\sum_{a=1}^{r-1}\zeta^a=1$ for a primitive root $\zeta$. Exactly $(r-1)/2$ primitive roots therefore vanish on $C_r$. If $P\bmod2$ is a divisor of $C_r$ of degree $d\ge(1/2+\varepsilon)r$, then
~~~math
     \deg\gcd(P\bmod2,T^r-1)
       \ge (r-1)/2-(r-3-d)\ge\varepsilon r.
~~~
The binomial has span $r=O(d)$, so (1) gives a positive gap depending only on $\varepsilon$ for every such nontorsion unit polynomial $P$.

For the full residue pattern $P\bmod2=C_r$ there is the explicit estimate
~~~math
                     H\ge\frac{r+3}{8r}\ln2>\frac{\ln2}{8}.             \tag{9}
~~~
Indeed, with $U=\deg\gcd(P\bmod2,T^r-1)\ge(r-1)/2$, the three power-basis determinants for $\alpha^r-1,\alpha^r+1,\alpha^{2r}+1$ are each divisible by $2^U$. This follows by their nullities modulo two, since $(T^r-1)^2=T^{2r}+1$ there. Their product is the nonzero norm of $\alpha^{4r}-1$, at most $2^{r-3}e^{4rH}$. This gives (9). If this pattern occurs at a short-prefix mark in (3), it yields $\ln Y_n(x)/n>(1-2^{-1/4})/2$.

## Several scales and errors at arbitrary positions

Fix $B$. The uniform gap conclusion in (4) also holds for every $N$ with at most $B$ nonzero base-$\ell$ digits, after at most $B$ arbitrary coefficient changes at any sites in $[0,N)$. There is no bound on the distances between those sites or between the nonzero digits of $N$.

More generally one may use a signed sum of at most $B$ aligned automatic blocks, shifted to any prescribed nonnegative positions, plus at most $B$ monomials. Assume the block lengths, shifts and monomial exponents are $O(N)$ with a fixed implied constant. Here an aligned block of length $q=\ell^k$ is read from the fixed sequence beginning at a multiple of $q$. The polynomial after these additions must be nonzero. A prefix of the specified length has such a decomposition by processing its digits from largest to smallest, with at most $(\ell-1)B$ blocks. In base two this also covers a bounded number of runs of ones in the binary expansion of $N$: traverse one run from its leading end by adding the power just above the run and subtracting the power at its lower end. The forward and backward intervals are aligned and their lengths and endpoints are at most $2N$.

For the proof use the finite list of algebraic functions for the coordinates of $\Phi^k(v_j)$ above. Include the finitely many short lengths $k<k_0$ as fixed polynomials. Introduce separate indeterminates $U_i$ for the powers $T^{q_i}$ and $V_i$ for the shifts $T^{a_i}$, including the exponents of individual error monomials. Build the same finite free algebra over the localized ring in $T,\mathbf U,\mathbf V$, adjoining monic roots in each required variable. In this algebra take the signed sum of the block expressions multiplied by their corresponding $V_i$, plus the error monomials with their coefficients. The characteristic polynomial gives a relation $\sum_{j=0}^M A_j(T,\mathbf U,\mathbf V)Z^j=0$ after clearing denominators. There are finitely many possible relations as the state vectors, coordinates, signs and error coefficients range over the finite choices. Their leading coefficients specialize to nonzero polynomials, since the denominator factors are nonzero univariate polynomials in $T$ or in $T^{q_i}$.

At the actual lengths and shifts, take the *least* $j$ for which $A_j(T,(T^{q_i}),(T^{a_i}))$ is nonzero. Divide the specialized relation by the $j$th power of the nonzero block sum. This shows that the block sum divides that specialized coefficient. Its number of terms is bounded by the fixed template and its degree is $O(N)$. This choice after specialization allows any overlaps or coincidences among the exponents. Applying (1) proves the assertion, with bounded-degree cases again absorbed. The number of allowed blocks and errors is fixed independently of $d$.

## Reciprocal factors after changing a ternary Legendre prefix

Put $q=3^k$, $k\ge1$, and $h=(q-1)/2$. The complete prefix with ternary digits restricted to zero and one is $(1+T)^h$ over $\mathbb F_3$. Change one coefficient at an arbitrary exponent $e\ge0$ by adding $cT^e$ with $c\in\mathbb F_3^\times$. Every reciprocal divisor $\bar P$ of the resulting polynomial with nonzero constant term satisfies

~~~math
 \bar P\mid (T^{g_0}-1)(T^{g_1}-1),\qquad
 g_0=\gcd(h,2e),\quad g_1=\gcd(h+1,2e+1).                              \tag{10}
~~~

In particular its degree is at most $g_0+g_1$. For $e=aq+b$ with fixed integers $a,b$ and $a+b\ne0$, this is at most $2|a+b|+|1+2b-2a|$, independently of $k$, by reducing $q$ modulo $h$ and $h+1$.

Work in $\mathbb F_3[T,T^{-1}]/(\bar P)$, writing $x$ for $T$. The changed polynomial vanishes at both $x$ and $x^{-1}$ by reciprocity. Multiplying its second equation by $x^h$ and comparing gives $x^{2e-h}=1$. Squaring its first equation and multiplying by $1+x$ gives $(1+x)x^{2e}=1+x^q$, since $c^2=1$. Substituting $x^q=x^{4e+1}$ then gives $(1-x^{2e})(1-x^{2e+1})=0$. A common divisor of a polynomial $A$ and a product $BC$ divides $\gcd(A,B)\gcd(A,C)$, with multiplicities. Apply this with $A=T^{|2e-h|}-1$ and use $\gcd(T^a-1,T^b-1)=T^{\gcd(a,b)}-1$, also when one exponent is zero. This proves (10).

The first new occupied position after the complete prefix is $e=q$, with coefficient $c=1$. Here $g_0\le2$ and $g_1=1$. The only possible roots of a reciprocal divisor are $1$ and $-1$. The value at $-1$ is $-1$ and the derivative at $1$ is $h2^{h-1}\ne0$ in $\mathbb F_3$. Such a divisor therefore has degree at most one. In particular no reciprocal nontorsion algebraic unit has a minimal polynomial reducing to a divisor of this extended prefix.

More generally append $T^q E(T)$ with $E\in\mathbb F_3[T]$, $E(0)\ne0$ and $s=\deg E$. Every reciprocal divisor with nonzero constant term of $(1+T)^h+T^qE(T)$ divides a fixed nonzero polynomial of degree at most $8s+4$ depending only on $E$. This covers every prefix extending through a bounded number of additional positions beyond $q$, once $q$ exceeds that bound. The degree bound also applies to repeated factors.

Indeed put $E^*(T)=T^s E(1/T)$. In the same quotient, squaring the two equations at $x,x^{-1}$ gives a common root $Y=x^q$ of

~~~math
 A(T,Y)=(1+T)E(T)^2Y^2-Y-1,\qquad
 B(T,Y)=T^{2s+1}Y(1+Y)-(1+T)E^*(T)^2
~~~

after setting $T=x$. Their resultant in $Y$ therefore vanishes in the quotient, by the polynomial Bézout identity for the resultant. At $T=0$ the first quadratic retains its degree and the second becomes the nonzero constant $-E^*(0)^2$, so their degree-two Sylvester determinant there is nonzero. Every matrix entry has $T$-degree at most $2s+1$, giving the stated bound. Since $\bar P(0)\ne0$, divisibility in the Laurent polynomial ring gives divisibility in $\mathbb F_3[T]$ as well.
