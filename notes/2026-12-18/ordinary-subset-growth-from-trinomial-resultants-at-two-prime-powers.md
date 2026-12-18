# Ordinary subset growth from trinomial resultants at two prime powers

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Fix positive constants $C,J,\delta$ and put $\phi=(1+\sqrt5)/2$.

Choose any nonempty collection of nonzero differences of two binary words of width $n$ which have equal sums at $x$ and differ in at most $J$ positions. Remove initial zero positions, normalize the leading signs, and take the monic gcd $D$ over the rationals. Factor $D$ and retain the irreducible reciprocal nontorsion unit factors $P$ satisfying $P(x)=0\bmod p$. A unit factor is monic with constant coefficient $\pm1$, and nontorsion means its roots are not roots of unity.

**Theorem.** Suppose that for each retained factor $P$ of degree $d$ one can choose a signed trinomial $F=1+\epsilon T^a+\eta T^b$, with $`\epsilon,\eta\in\{1,-1\}`$ and $0<a<b\le Cd$, such that

~~~math
             d^{-1}\ln|\mathop{\mathrm{Res}}(P,F)|\ge\ln\phi+\delta .
                                                                    \tag{1}
~~~

Then $Y_n(x)\ge\exp(cn)$ for all sufficiently large $p$, with $c>0$ depending only on $C,J,\delta$. The tests and the trinomials may differ between factors. If the retained list is empty the hypothesis holds as well.

## Certifying the resultant with local data

For distinct primes $\ell$ and any chosen positive precisions $t_\ell$, let $K_{\ell,t_\ell}$ be the kernel of multiplication by $F$ on $(\mathbb Z/\ell^{t_\ell}\mathbb Z)[T]/(P)$. Then

~~~math
      \sum_\ell \ln |K_{\ell,t_\ell}|
              \le \ln|\mathop{\mathrm{Res}}(P,F)| .                       \tag{2}
~~~

Indeed this integral multiplication matrix has determinant $`\mathop{\mathrm{Res}}(P,F)`$. It is nonzero. Otherwise a common root $\alpha$ of $P,F$ and its inverse would both solve the trinomial. The signed powers $u=-\epsilon\alpha^a$, $v=-\eta\alpha^b$ would satisfy $u+v=u^{-1}+v^{-1}=1$, forcing $uv=1$ and hence $\alpha^{2(a+b)}=1$. This contradicts the nontorsion assumption. Each Smith invariant $s_i$ of the matrix contributes $\min(t_\ell,v_\ell(s_i))\ln\ell$ to the logarithm of the kernel, proving (2).

If $P,F$ have a common monic divisor of degree $r$ modulo $\ell^t$, the cokernel maps onto the quotient by that divisor. This quotient has $\ell^{tr}$ elements, and kernel and cokernel have the same size. At $t=1$ one can take $r=\deg\gcd(P\bmod\ell,F\bmod\ell)$, including multiplicities. This gives two examples of (1).

* Use $\ell=2,3$, both at $t=\lceil\sqrt d\rceil$. A common monic divisor of degree at least $\lceil\sqrt d/3\rceil$ at each of the two prime powers gives a normalized lower bound $(\ln6)/3>\ln\phi$. This applies even if the gcd degrees modulo two and three grow only on the scale $\sqrt d$.
* At precision one use two distinct auxiliary primes $\ell_1,\ell_2\ge\exp(\sqrt d)$. Gcd degree at least $\lceil\sqrt d/4\rceil$ at each gives a normalized lower bound $1/2>\ln\phi$. The primes may vary with the factor and the original multiplier.

For each example the same trinomial is used at both places. Earlier results give exponential growth when a fixed positive fraction of the roots is detected by a sparse polynomial modulo one fixed prime. The prime-power test uses additional precision on fewer roots, and the second example uses the sizes of the two moving primes. [Fixed-prime sparse polynomial bound](../2026-12-16/a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md) · [Two-prime test for common periods](../2026-12-17/two-residual-periods-of-short-collisions-at-the-original-prime.md)

## The archimedean bound

Consider any sequence of nontorsion reciprocal units $\alpha$, with minimal polynomial $P$, along which $H=\ln M(P)\to0$. For all the trinomials above,

~~~math
       \limsup d^{-1}\ln|\mathop{\mathrm{Res}}(P,F)|\le\ln\phi .          \tag{3}
~~~

To prove this, take a subsequence realizing the upper limit and fix its two signs. Put $u=\gcd(a,b)$, $A=a/u$, $B=b/u$. After a further subsequence either $(A,B)$ is fixed or $B\to\infty$. The logarithmic height of $\alpha^m$ is $mH/d$ for positive $m$.

If $(A,B)$ is fixed, apply Bilu's theorem to $\alpha^u$, a strict sequence in the multiplicative group since its entries are nontorsion and its heights tend to zero. Its conjugates converge in distribution to uniform measure on the unit circle. Set $F_0(T)=1+\epsilon T^A+\eta T^B$. To pass to logarithms of $F_0$, first divide its absolute value pointwise by $\max(1,|T|)^B$, leaving a bounded function. Truncate its logarithm from below at $-L$ to get a bounded continuous majorant, including at the zeros. The normalization contributes exactly $bH/d=o(1)$ on averaging over the conjugates. Take the limit and then let $L\to\infty$. The limsup of the normalized log resultant is at most the circle mean $\ln M(F_0)$, by Jensen's formula. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

For completeness, reflect each exterior root $z$ of $F_0$ to $1/\bar z$, multiplying its linear factor by $|z|$. Circle moduli stay the same. The resulting polynomial has leading coefficient of magnitude $M=M(F_0)$ and constant coefficient of magnitude $1/M$, since $F_0$ has unit extreme coefficients. Its squared coefficient norm remains three by Parseval. Therefore $M^2+M^{-2}\le3$, giving $M\le\phi$. [Related bound for unit-modulus trinomial coefficients](../2026-12-13/how-the-orders-of-coefficients-in-several-prime-relations-multiply.md#at-most-two-independent-orders-at-three-or-four-terms)

If $B\to\infty$, the points $(\alpha^a,\alpha^b)$ form a strict small sequence on the two-dimensional torus. Their height is at most $(a+b)H/d$. For every fixed nonzero pair of integers $(i,j)$, equality $ia+jb=0$ can hold for at most one primitive pair $(A,B)$, and otherwise $\alpha^{ia+jb}$ is nontorsion. Bilu's theorem gives uniform measure on the two circles. Averaging over conjugates of $\alpha$ produces the same probability measure as averaging over the orbit of the pair, since the extension multiplicity is constant. Divide $|1+\epsilon U+\eta V|$ by $\max(1,|U|,|V|)$ and truncate the logarithm as above. The cost of the normalization is again $bH/d$. The upper limit is at most

~~~math
 \mu=m(1+U+V)=\frac2\pi\int_0^{\pi/3}\ln(2\cos s)\,ds
       <\frac23\ln 2<\ln\phi .
~~~

Here $m$ is the logarithmic torus mean. The signs are absorbed into Haar measure. Jensen's formula in $V$ gives the positive part of $\ln|1+U|$, and integration on the first circle gives the stated integral. This proves (3), with the sharper upper bound $\mu$ on sequences of diverging primitive span. [Trinomial torus integral](../2026-12-14/which-sparse-reciprocal-polynomials-can-pass-the-six-fifths-cutoff.md)

## Transfer to the original word

If the theorem failed, there would be eligible multipliers at primes tending to infinity with $g=(\ln Y_n(x))/n\to0$. The all-prime inverse theorem supplies a marked irreducible nontorsion unit polynomial $P$ with $\ln M(P)\le g+o(1)$. It divides all the chosen collision rows, since the number of nonzero positions in each is at most the fixed $J$ and the inverse theorem allows $\exp(c_0/g)$ positions. Smyth's lower bound for nontorsion nonreciprocal units makes this $P$ reciprocal for all sufficiently late inputs. It is therefore among the retained factors. Applying (3) to its trinomial contradicts (1). The argument provides a positive exponent for the stated certificates. Whether one exists for every potentially slow multiplier remains open. [All-prime inverse and common divisor, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)
