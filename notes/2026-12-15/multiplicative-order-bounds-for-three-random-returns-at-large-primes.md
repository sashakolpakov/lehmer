# Multiplicative order bounds for three random returns at large primes

Fix the monic minimal polynomial $P$ of a nontorsion algebraic unit, admitting a nonzero multiple with coefficients in $`\{-1,0,1\}`$. Let $G$ be the monic integer gcd of all such nonzero multiples after powers of $X$ are removed. A row $W$ is the difference of two independent uniform binary words of length $n$, conditioned on $P\mid W$. Put $U=W/G$ in $\mathbb Z[X]$, allowing $U=0$. Removing an initial power of $X$ from a nonzero row gives the same tests below.

For all sufficiently large $n$, outside finitely many primes depending only on $P$, and for every nonzero $a$ in every finite extension of $\mathbb F_p$, let $r$ be its multiplicative order. Uniformly in the extension degree and target $z$,

~~~math
 \Pr[U(a)=z]\ll_P \frac1p+\frac{1}{\sqrt n\min(r,n)}.                 \tag{1}
~~~

## The character level sets

Fix finitely many signed witnesses $L$ whose normalized gcd is $G$, each normalized by removing powers of $X$. A Bézout identity for their quotients $L/G$ over $\mathbb Q[X]$, with denominators cleared, shows that at least one $b=(L/G)(a)$ is nonzero outside a fixed finite set of primes. For any witness with $b\ne0$, put

~~~math
 K=\mathbb F_p(a),\qquad f=[K:\mathbb F_p],\qquad N=n-\deg L,\qquad
 T=\frac{N}{(1+s(s-1))4^s},
~~~

where $s$ counts the occupied sites of $L$. For $N\ge2f$ there is an absolute constant $C$ such that

~~~math
 \left|\Pr[U(a)=z]-p^{-f}\right|
 \le \frac{C}{\min(r,N)}\sqrt{\frac fT}+e^{-T/(50f)}
 \qquad(z\in K).                                                       \tag{1a}
~~~

This estimate includes characteristic two whenever a witness has $b\ne0$. The exchange estimate on the translated sites of $L$ gives, for each additive character $\chi:K\to\mathbb R/\mathbb Z$,

~~~math
 |\mathbb E e^{2\pi i\chi(U(a))}|\le e^{-(2T/N) F(\chi)},\qquad
 F(\chi)=\sum_{j=0}^{N-1}\|\chi(ba^j)\|^2 .
~~~

Here the norm is distance to the nearest integer. Exchanging the two complementary binary patterns of $L$ at shift $j$ preserves the native endpoint and changes the quotient evaluation by $\pm ba^j$. Thus the disjoint-shift conditioning and coloring proof of the exchange estimate applies to this character, using $`1-|\cos(\pi t)|\ge2\|t\|^2`$. The constants are uniform over the finite witness list. [Exchange estimate, inequality (2)](the-common-integer-factors-of-two-random-binary-collisions.md#a-bound-using-only-the-width-and-size-of-signed-relations)

Put $`S_t=\{\chi:F(\chi)\le t\}`$ and $c=1/100$. Each nonzero $ba^j$ takes a uniform character to a uniform multiple of $1/p$ modulo one. Its mean squared distance is $(1-p^{-2})/12$ for odd $p$ and $1/8$ for $p=2$, so $S_{cN}$ is proper. For $\chi\in S_{cN}$ the real part of $\sum_j e^{2\pi i\chi(ba^j)}$ is at least $(1-2\pi^2 c)N>N/2$. Character orthogonality counts ordered pairs of equal powers, giving

~~~math
 \frac{|S_{cN}|}{|K|}\le\frac{4}{N^2}\#\{(i,j):0\le i,j\lt N,\ a^i=a^j\}
 \le\frac{8}{\min(r,N)}.
~~~

For $0\le t\le cN-1$ put $\ell=\lfloor\sqrt{cN/(t+1)}\rfloor$. The triangle inequality gives $\ell S_t\subseteq S_{cN}$. The stabilizer $H$ of this proper sumset has size at most $|K|/p$. In the quotient by $H$ every intermediate sum of $S_t$ has trivial stabilizer, since its periods would also stabilize the final sum. Iterating Kneser's theorem there gives $|\ell S_t|\ge\ell |S_t|-(\ell-1)|H|$. Consequently

~~~math
 \frac{|S_t|}{|K|}\le\frac1p+
    \frac{C}{\min(r,N)}\sqrt{\frac{t+1}{N}}.
~~~

Fourier inversion and integration against $`v e^{-vt}\,dt`$ with $v=2T/N$ prove (1). The integral over $t>cN-1$ is exponentially small for the fixed witness list, and $N=n-O_P(1)$. [Kneser's addition theorem](https://arxiv.org/abs/1303.3539)

For (1a), consider any affine line of characters $\chi_1+h\chi_0$, $h\in\mathbb F_p$, with $\chi_0\ne0$. Each block of $f$ consecutive $ba^j$ is an $\mathbb F_p$-basis of $K$. At least $\lfloor N/f\rfloor$ sites therefore satisfy $\chi_0(ba^j)\ne0$. At each of these sites the line average of the squared distance is at least $1/16$, since its phases traverse all multiples of $1/p$ modulo one. Thus the line average of $F$ is at least $N/(32f)$ when $N\ge2f$. The set $S_{cN/f}$ contains no entire affine line.

For $0<t\le cN/f$ take $\ell=\lfloor\sqrt{cN/(ft)}\rfloor$. The sumset $\ell S_t\subseteq S_{cN/f}$ has trivial stabilizer, as a nonzero period would give a whole line through each member. Kneser's theorem and the bound for $|S_{cN}|$ now give

~~~math
 \frac{|S_t|-1}{|K|}\le\frac{|S_{cN}|}{\ell |K|}
 \le \frac{16}{\min(r,N)}\sqrt{\frac{ft}{cN}}.
~~~

Subtracting one removes the zero character. Integrate against $`ve^{-vt}\,dt`$, bounding the part above $cN/f$ by $e^{-T/(50f)}$. This controls the sum of the absolute values of all nontrivial Fourier coefficients divided by $|K|$. Fourier inversion at any $z\in K$ proves the two-sided estimate. The argument applies to any probability law satisfying the displayed characteristic-function bound in absolute value, including nonsymmetric laws.

## Small orders at all large primes from a single exposed row

Take three independent conditioned rows, with quotients $U_1,U_2,U_3$. The probability that they vanish together at any nonzero $a$ of order $r\le n^{11/20}$ in any extension of characteristic $p>n^{3/5}$ is $O_P(n^{-1/10})$.

Fix $r$ and expose just one quotient $U$ for which the cyclotomic polynomial $\Phi_r$ does not divide $U$ over $\mathbb Q$. Formally, use each of the three fixed row choices in a union bound and discard outcomes of that row with $\Phi_r\mid U$. Then $D=|\mathrm{Res}(\Phi_r,U)|$ is a positive integer with

~~~math
             D\le n^{(1+\deg G)\varphi(r)}.                              \tag{2}
~~~

Indeed, if $m$ is the exact multiplicity of $\Phi_r$ in $G$, evaluation of $W^{(m)}/m!$ at a primitive complex $`r`$th root $\zeta$ equals $U(\zeta)(\Phi_r'(\zeta))^m(G/\Phi_r^m)(\zeta)$. The product of the absolute values of the latter two factors over the primitive roots is a nonzero absolute integer norm, at least one. The derivatives of the signed row divided by $m!$ have magnitude at most $n^{m+1}$ there. This proves (2), including $m=0$.

The valuation $v_p(D)$ is at least the degree of the common gcd of $U,\Phi_r$ modulo $p$. Multiplication by $U$ on $\mathbb Z[X]/\Phi_r$ has determinant of absolute value $D$ and its nullity modulo $p$ equals that gcd degree. Its integer Smith form gives the assertion. Every element of order $r$ is a root of $\Phi_r$ in characteristic $p$, since $p\nmid r$. Thus (2) lists at most $O_P(\varphi(r))$ pairs consisting of a prime $p>n^{3/5}$ and a distinct common irreducible factor. Test one root of each factor in its residue field. Both unexposed independent rows must vanish there. By (1) their squared cost, summed over orders and the three choices of first row, is

~~~math
 \ll_P \sum_{r\le n^{11/20}} r
       \left(n^{-3/5}+\frac1{r\sqrt n}\right)^2
 \ll_P n^{-1/10}+\frac{\log n}{n}.
~~~

If some $\Phi_r$ divides all three quotients in characteristic zero, then the first two have an extra rational common factor or a zero row. The existing two-row bound gives total probability $O_P(1/n)$ over all such $r$. [Two-row rational gcd estimate](the-common-integer-factors-of-two-random-binary-collisions.md)

For the complementary orders $r>n^{11/20}$ at $p>n(\log n)^{1/5}$, (1) gives $o_P(1/n)$ per candidate, in any extension degree. A list of $O_P(n)$ candidates determined by the first two rows can therefore be tested on the third with total probability $o_P(1)$.
