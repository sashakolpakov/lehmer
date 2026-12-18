# How often a first omission breaks the partition congruence

Fix $0<s\le\ln2$. Write $G_m$ for the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over the monic minimal polynomials of nontorsion algebraic units, where the roots of $P^{[m]}$ are the $`m`$th powers of the roots of $P$ with their multiplicities. Retain the positive odd sizes $m$ with $G_m\ge e^{sm}$ in $S$. If the log Mahler infimum $h$ satisfies $h\ge s$, all positive odd sizes survive. If $h<s$, one polynomial with log measure below $s$ omits every sufficiently large size. The size $1$ survives in both cases.

Let $P_S(x)=\prod_{m\in S}(1+x^m)^{24}$ and $Z_k=[x^k]P_S(x)^k$. This counts selections of total size $k$ from $24k$ distinguishable copies of each retained part size. The following congruences involve the ordinary integers $Z_k$.

* At every selector, $24\mid Z_k$ for $k\ge1$ and $Z_{2k}\equiv Z_k\pmod{48}$.
* At the full selector, $Z_k\equiv8\pmod{16}$ holds precisely when $k$ is a power of two, including $k=1$.
* At the first omitted size $M$, the congruence $Z_k\equiv8\pmod{16}$ holds for the first odd $k\ge3$ precisely at $k=M$. Put $D=24\sum_{m\in S}m$ on this finite branch. For every integer $N\ge1$ another such odd index occurs in $(N,DN]$.

In particular $h\ge s$ if and only if, for every $C>1$, there is some integer $N\ge1$ for which $(N,CN]$ contains no odd $k$ with $Z_k\equiv8\pmod{16}$. A proof of these empty intervals from the actual minimum scores at one fixed positive $s$ would establish a positive gap. [Modular form and the generating function of the positive counts](the-modular-form-of-the-positive-partition-counts-and-its-first-branch-point.md)

## Duplication in characteristic two

First work over $\mathbb Z$. Let $x=x(z)$ be the formal inverse of $z=x/P_S(x)$ at zero. Lagrange inversion and implicit differentiation give

~~~math
 F(z)=\sum_{k\ge0} Z_kz^k
     =\frac{1}{1-xP_S'(x)/P_S(x)},\qquad
 \frac{xP_S'(x)}{P_S(x)}=24\sum_{m\in S}\frac{mx^m}{1+x^m}.
~~~

Since $F$ is integral with constant term one, $U=(F-1)/24$ is integral by multiplication of the displayed identity. Reduce coefficients modulo two and put

~~~math
 B(x)=\prod_{m\in S}(1+x^m),\qquad
 T(x)=\sum_{m\in S}\frac{x^m}{1+x^m},\qquad
 z(x)=\frac{x}{B(x)^{24}}.
~~~

As every $m$ is odd, $U(z(x))=T(x)$ over $\mathbb F_2$. In particular $z'(x)=1/B(x)^{24}$. The chain rule and differentiation of each summand give

~~~math
           zU'(z)=U(z)+U(z)^2=:W(z),\qquad
           W(z(x))=xT'(x)=T(x)+T(x)^2 .
~~~

The series $zU'$ is supported on odd indices and agrees there with $U$. The even coefficients of $U+U^2$ therefore give $[z^{2k}]U=[z^k]U$ for every $k\ge1$, which gives the stated duplication modulo $48$. At odd $k$, $[z^k]W=1$ means precisely that $Z_k/24$ is odd, equivalently $Z_k\equiv8\pmod{16}$.

## The full discriminant and the first changed coefficient

For the full odd set, the coefficient of $T(x)$ at $x^n$ is the parity of the number of odd divisors of $n$. The odd coefficients of $T+T^2$ therefore select exactly the odd squares, and the even coefficients vanish. Also $B(x)=1/\prod_{j\ge1}(1+x^j)$ in characteristic two, by separating even from odd indices and applying Frobenius. Thus

~~~math
 z(x)=x\prod_{j\ge1}(1+x^j)^{24}
      =\Delta(x)\bmod2
      =\sum_{\ell\ge1,\ \ell\ {\rm odd}} x^{\ell^2}.
~~~

The last equality follows by taking the eighth power of Jacobi's identity for $\prod_{j\ge1}(1-x^j)^3$ and multiplying by $x$. Its exponents become $1+8r(r+1)/2=(2r+1)^2$ and every signed factor $2r+1$ becomes one. Hence $W(z)=z$. Since $U(0)=0$, $U+U^2=z$ yields $U=\sum_{j\ge0}z^{2^j}$. This proves the congruence at every positive index of the full selector. [Theta derivative as a product](https://dlmf.nist.gov/20.4.E2) · [Jacobi theta Fourier series](https://dlmf.nist.gov/20.2.E1)

Now denote full-set objects by a subscript $0$ and a proper selector by $S$. If $M$ is the least omitted odd index, $T_S-T_0=x^M+O(x^{M+1})$ over $\mathbb F_2$. The same first difference holds between $T_S+T_S^2$ and $T_0+T_0^2$. Since $B_0/B_S=1+O(x^M)$ and $8\mid24$, Frobenius gives $z_S-z_0=O(x^{8M+1})$. Subtracting the full identity now gives

~~~math
                    W_S(z_S(x))-z_S(x)=x^M+O(x^{M+1}).
~~~

The change of variable $z_S=x+O(x^2)$ preserves both this first exponent and its leading coefficient. The first odd failure is exactly at $M$, which is at least three since $1\in S$.

## A bound on every subsequent gap

On the finite branch, let $d=\deg B=\sum_{m\in S}m$ and $D=24d$. Since $T$ has denominator dividing $B$ and numerator degree at most $d$, the function $T+T^2$ has denominator dividing $B^2$ and numerator degree at most $2d$ in that presentation.

Fix $N\ge1$ and truncate $W(z)$ through degree $N$ to obtain a polynomial $J(z)$ of degree $e$. The first coefficient of $W$ equals one, so $1\le e\le N$. In the algebraic closure of $\mathbb F_2$ take a primitive $`m_*`$th root of unity, $`m_*=\max S`$. It is a simple zero of $B$, since $`m_*`$ is odd and no other retained size is its multiple. Only the summand indexed by $`m_*`$ has a pole there in $T$, of order one. Thus $T+T^2$ has a pole of order two while $J(x/B^{24})$ has pole order $24e$. This also applies when $`m_*=1`$. Their difference is nonzero.

Multiplying this difference by $B^{24e}$ leaves a polynomial of degree at most $De$. For the $T+T^2$ term the bound follows from its denominator and numerator degrees. Each monomial from the other term after clearing denominators is a scalar multiple of $x^j B^{24(e-j)}$, with degree at most $24de$. Since $B(0)=1$ and $z=x+O(x^2)$, the order at zero of this nonzero polynomial is the order of $W-J$ in $z$. It exceeds $N$ by construction and is at most $De$. The first nonzero index past $N$ is consequently odd and belongs to $(N,De]\subseteq(N,DN]$. On the full branch the only odd index with residue eight is one. These two conclusions prove the empty-interval criterion.

## Polynomially many odd failures after a drop

Define the exceptional count by

~~~math
 E_s(X)=\#\{3\le k\le X:\ k\ {\rm odd},\ Z_k\equiv8\pmod{16}\}.
~~~

On the full branch $E_s(X)=0$. On every finite branch there exists an exponent $\alpha_S>0$ such that $E_s(X)\ge X^{\alpha_S}$ for every sufficiently large $X$. The exponent and the starting point may depend on the selector. In particular the following approximation at one fixed $s>0$ already forces exact agreement at that threshold:

~~~math
                \liminf_{X\to\infty}\frac{\ln(1+E_s(X))}{\ln X}=0.
                \tag{2}
~~~

Work over the algebraic closure $k$ of $\mathbb F_2$. The separable rational map $z=x/B(x)^{24}$ has degree $D=24\deg B$ and has no proper intermediate function field between $k(z)$ and $k(x)$. Indeed an intermediate field gives a decomposition $z=g(h(x))$ by Lüroth's theorem. The fiber above zero consists of $0$ and $\infty$, with local degrees $1$ and $D-1$. Both $g$ at $h(0)$ and $h$ at zero have local degree one. If $h(\infty)\ne h(0)$, the fiber of $h(0)$ contains only zero, forcing $\deg h=1$. If $h(\infty)=h(0)$, that fiber also contains infinity with local degree $D-1$, forcing $\deg h=D$. This proves the claim.

The pole of $W(z(x))=T+T^2$ at the primitive root used above has order two. A rational function of $z(x)$ with a pole there has pole order divisible by $24$, since $z(x)$ has pole order $24$. Thus $W$ generates the whole degree-$`D`$ extension over $k(z)$.

Let $K$ be the union of $k(z^{1/n})$ over positive odd integers $n$. Each of these is a cyclic Galois extension of $k(z)$ of odd degree. Its intersection with $k(x)$ is $k(z)$ since $k(x)$ has no proper intermediate field and its degree $D$ is even. The degree of $W$ stays $D$ after this base extension: for a finite Galois field $L=k(z^{1/n})$, restriction identifies the group of $Lk(x)/k(x)$ with a subgroup of the group of $L/k(z)$ having fixed field $L\cap k(x)=k(z)$. The subgroup is the whole group. Degrees in the compositum now give $[L(W):L]=D$. A smaller degree over the directed union $K$ would already occur at a finite stage.

For an algebraic series with coefficients in $\mathbb F_2$ whose support has polylogarithmic counting growth, Albayrak and Bell's Theorem 1.1 implies that the Galois closure of $W(z^{2^j})$ over $K$ has degree a power of two for some $j\ge0$. Here $W(z^{2^j})=W(z)^{2^j}$. Separability gives $K(W^{2^j})=K(W)$ because the extension between them is also purely inseparable. But this field has degree $D$, divisible by three. This rules out polylogarithmic support. [Albayrak and Bell, Theorem 1.1](https://arxiv.org/pdf/1909.02942#page=2)

Finally $W$ is algebraic over $\mathbb F_2(z)$ by its rational parametrization, so its support is a binary automatic set by Christol's theorem. For such a set the alternative to a polylogarithmic count is a lower bound $X^\alpha$ for some $\alpha>0$ at every sufficiently large $X$. The support here consists of $1$ and exactly the indices counted by $E_s$. Decreasing the exponent absorbs this single index. This proves (2) as a sufficient condition. A subpower upper bound along one unbounded sequence for the actual score selector remains open. [Automatic-set growth dichotomy, Theorem 3.2](https://arxiv.org/pdf/1909.02942#page=8)

## An explicit exponent from three conjugates

For every finite selector define $L=\lceil\log_2(4D^3)\rceil$. Then for every real $X\ge4D$,

~~~math
                   E_s(X)\ \ge\ \frac12
                   \left(\frac{X+1}{4D}\right)^{1/L}.
                   \tag{3}
~~~

We prove (3) directly by following the coefficients along their binary digits. Write $x=x(z)$ for the inverse series at zero over $\mathbb F_2$. For a series $f$ let $`\Lambda_e f=\sum_{j\ge0}[x^{2j+e}]f(x)\,x^j`$, where $e$ is zero or one. If $H(x)$ is regular at zero, changing variables in the residue for the coefficient of $H(x(z))$ gives

~~~math
              [z^n]H(x(z))=[x^n]H(x)B(x)^{24n}.
~~~

Indeed $dz/z=dx/x$ in characteristic two. Extracting coefficients with subscripts $2n+e$ from the right side gives the coefficients of $H_e(x(z))$, where

~~~math
                   H_e(x)=\Lambda_e\bigl(H(x)B(x)^{24e}\bigr).
~~~

This follows by taking the even power $B(x)^{48n}$ outside the coefficient extraction as $B(x)^{24n}$ after applying $\Lambda_e$. Call $H_e$ the state obtained by reading digit $e$. Every polynomial state of degree less than $D$ has both successors in the same degree range. Starting from $R=T+T^2$, the state $A=\Lambda_1(RB^{24})$ is polynomial of degree less than $D$, since $R$ has a presentation with denominator $B^2$ and numerator of degree at most $2\deg B$. Its series is the odd subsequence of $W$. This state is nonconstant since the first omitted odd size $M\ge3$ contributes a nonzero coefficient of $W$ at $M$.

Fix any nonconstant polynomial state $H$ of degree less than $D$. Then $H(x)$ generates $k(x)$ over $k(z)$ by the absence of intermediate fields proved above. Indeed a nonconstant rational function of $z$ has degree at least $D$ as a function of $x$. Hence the $D$ conjugates $H(x_i)$ corresponding to the $D$ conjugates of $x$ are distinct. For at least one triple of distinct indices $a,b,c$, the function

~~~math
        Q_H=\frac{H(x_a)-H(x_b)}{H(x_a)-H(x_c)}
~~~

is nonconstant. To prove this assertion suppose every such ratio belongs to $k$. Using two of the conjugates as an origin and a unit identifies the full set of conjugates with a subset of $k$ of size $D$. Its Galois group, acting on these normalized coordinates, is a faithful group of affine maps $y\mapsto uy+v$. The action is primitive because there are no intermediate fields. The kernel of the homomorphism taking an affine map to $u$ consists of translations. If this kernel were trivial, the group would embed into $k^\times$ and have odd order, incompatible with a transitive action of even degree $D$. A nontrivial translation kernel is normal. Its orbits form an invariant partition, so it is transitive by primitivity. It acts freely, so $D$ equals the size of a finite additive subgroup of $k$, a power of two. This contradicts $3\mid D$ and proves the assertion.

For the chosen triple put $K_3=k(x_a,x_b,x_c)$. Successively adjoining three distinct roots shows $[K_3:k(z)]\le D(D-1)(D-2)$. Each $H(x_j)$ in the triple therefore has pole divisor of degree at most $(D-1)(D-2)\deg H$ on the smooth projective curve of $K_3$. The pole divisor of a difference has degree at most the sum of the two individual pole degrees. A quotient has poles only from poles of its numerator and zeros of its denominator, and zero and pole degrees agree. Consequently the nonconstant $Q_H$ has pole degree at most $4(D-1)^2(D-2)$.

After $L$ binary digits there are $q=2^L$ states $H_i$, indexed by residues $0\le i<q$, with the formal identity

~~~math
                  H(x(z))=\sum_{i=0}^{q-1}z^i H_i(x(z))^q .
~~~

There must be a nonconstant state since otherwise $H(x)$ would be a polynomial in $z$. If there were just one, denoted by $G$ at position $i$, substitution of $z=z(x)$ would give $H(x)=J(z)+z^iG(x)^q$ for some polynomial $J$. Taking the three conjugates in $Q_H$ cancels $J$ and $z^i$. Thus $Q_H$ would be a $`q`$th power in $K_3$, and its positive pole degree would be at least $q$. But $q\ge4D^3$ exceeds the pole degree bound. Every nonconstant state consequently has at least two nonconstant descendants after exactly $L$ digits.

Iterating from $A$ produces at least $2^r$ distinct digit strings of length $rL$ leading to nonconstant states. Put $b=\lceil\log_2D\rceil$. For each final state $H$ choose the least positive exponent $j$ of a term in $H$. Then $1\le j<D$ and $[z^j]H(x(z))=1$ since $x(z)=z+O(z^2)$. Appending $j$ in $b$ binary digits to the more significant end of its string gives a positive index $n<2^{rL+b}$ in the odd subsequence with coefficient one. The original strings distinguish the indices modulo $2^{rL}$. Thus at least $2^r$ distinct odd failures $2n+1\ge3$ lie below $2^{rL+b+1}$. Choose $r=\lfloor L^{-1}\log_2((X+1)/2^{b+1})\rfloor$, nonnegative when $X\ge4D$. Since $2^{b+1}\le4D$, this proves (3).

For the score selector, the first omitted size $M$ bounds $D$ above as well. Choose a polynomial achieving a score below $e^{sM}$ at $M$, let $a$ be its degree and let $H_0$ be its log Mahler measure. The coefficient norm is at least the Mahler measure, so $a\ln2+M H_0<sM$. For every $m\ge2M$ its log score is at most $2a\ln2+mH_0<sm$, using the product bound on the coefficients in terms of its roots. Thus all retained sizes are among $1,3,\ldots,2M-1$ with $M$ deleted. Their sum is at most $M^2-M$, giving $D\le D_M:=24(M^2-M)$. For $X\ge4D_M$ inequality (3) holds with $D_M$ substituted throughout. The resulting exponent is $1/\lceil\log_2(4D_M^3)\rceil$, of order $1/\log M$.

The same states give a density upper bound. Set $b=\lceil\log_2D\rceil$, $t=b+1$ and $\delta_D=-\log_2(1-2^{-t})/t$. A word containing the block $0^b1$ in order from least to most significant digit has coefficient zero. Indeed $b$ zero transitions decimate a polynomial of degree less than $D$ down to its constant, and the next digit sends that constant to zero since $B^{24}$ has only even powers. Among all binary strings of length $v$, partition the first $t\lfloor v/t\rfloor$ positions into disjoint blocks of length $t$. At most $2^v(1-2^{-t})^{\lfloor v/t\rfloor}$ strings avoid the forbidden word on all these blocks. Taking $v=\lceil\log_2(X+1)\rceil$ includes each eligible index $n=(k-1)/2$ in its padded binary representation, so

~~~math
                        E_s(X)\ll_D (X+1)^{1-\delta_D}.
~~~

Thus the full congruence holds at a density-one set of odd indices on both branches. The subpower condition (2) distinguishes them.
