# Spacing the first binary collisions on every translated power orbit

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_n(x)$ for the number of distinct subset sums of $1,x,\ldots,x^{n-1}$, and put $g=n^{-1}\ln Y_n(x)$. For $z\ne0$ let $L(z)$ be the least degree of a nonzero polynomial with coefficients in $\{-1,0,1\}$, nonzero constant coefficient, and root $z$ modulo $p$. The first $L(z)$ powers have all their binary sums distinct. Two binary words first collide when the next site is added.

**At every prime, two positions $i<j$ with $j-i\le n$ and $L(ux^i),L(ux^j)\le4$, for any $u\in\mathbb F_p^\times$, imply $Y_n(x)>\exp(n/55)$.** The witnesses are ordinary subset-sum collisions on at most five sites at each of the two multipliers. The exponent in this conclusion concerns the original word at $x$.

There is also a uniform spacing estimate at growing collision lengths. Fix $0<c<\ln2$. Along every sequence with $g\to0$, for every integer $1\le B\le c/g$, the distance between any two positions with $L(ux^i),L(ux^j)\le B$ satisfies

~~~math
 j-i \ \ge\ (\ln2-o(1))\,\frac{n}{gB^2}.                       \tag{1}
~~~

The error is uniform in $u,B,i,j$ for each fixed $c$. Thus in an interval of diameter $W$ there are at most $1+(1+o(1))WgB^2/(n\ln2)$ such positions. At $B=\lfloor c/g\rfloor$, all but $O_c(1/g)$ positions of every interval of $n$ consecutive positions have all their binary sums distinct through width $B$. The exceptional fraction tends to zero since $ng=\ln Y_n(x)\ge\ln(n+1)$ for all sufficiently large primes, by adding the nonzero directions successively.

In particular one may take $u=(1+x)^s$ for any signed integer $s$ when $x\ne-1$. Neither the spacing nor its error depends on $s$. The two symmetric readings $(1+x)^s$ and $(1+x^{-1})^s$ are separated by $|s|$ steps, or by any smaller positive distance between their positions modulo $\operatorname{ord}_p(x)$. For $0<|s|\le n$ a degree-four collision at both readings gives the fixed positive exponent above.

## Eliminating the common multiplier

Use the marked inverse for the original word. For $g\le1/55$ it gives a nontorsion algebraic unit $\alpha$ reducing to $x$, with degree $d\le(\ln p)/12$, logarithmic Mahler measure $H=\ln M(\alpha)<3/160$, and $n\ge256$. Along $g\to0$, writing $v=\ln(1/g)$, the sharper simultaneous estimate is

~~~math
             H\le(1+o(1))g,\qquad (d/n)v+H\le g+o(g).            \tag{2}
~~~

These estimates concern a single mark for each $p,x$. [Fixed-scale inverse](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Simultaneous inverse bounds, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Let $F,G$ be monic signed witnesses of degrees $a,b$ at $ux^i,ux^j$. Write $A,B_0$ for their respective numbers of nonzero coefficients and $k=j-i>0$. The polynomial

~~~math
           R(U)=\operatorname{Res}_Z(F(Z),G(UZ))
~~~

has degree $ab$, leading coefficient $\pm1$, constant coefficient $\pm1$, and $R(x^k)=0\bmod p$. Indeed $R(U)=\prod_{F(z)=0}G(Uz)$, with the roots counted with multiplicity. The common root after reduction is $ux^i$. Hadamard's determinant inequality on the Sylvester matrix gives for all complex $U$

~~~math
       |R(U)|\le A^{b/2} B_0^{a/2}\max(1,|U|)^{ab}.
~~~

The matrix has $b$ translates of the coefficient row of $F$ and $a$ translates of the row of $G(UZ)$. Their Euclidean norms are at most $\sqrt A$ and $\sqrt{B_0}\max(1,|U|)^b$.

If $R(\alpha^k)\ne0$, its nonzero integral norm is divisible by $p$. Multiplication over the embeddings gives

~~~math
       \ln p \le \frac d2(b\ln A+a\ln B_0)+kabH.                 \tag{3}
~~~

If $R(\alpha^k)=0$, then $[\mathbb Q(\alpha^k):\mathbb Q]\le ab$. The relative norm $\beta=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^k)}\alpha$ is a unit and $\beta^k=(\alpha^k)^{[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]}$, so it is nontorsion. Multiplication over its embeddings shows $\ln M(\beta)\le H$, since $\ln^+|\prod z_i|\le\sum\ln^+|z_i|$ in every fiber and the norm field may contain several copies of each conjugate of $\beta$. Its degree is between $2$ and $ab$. Voutier's bound therefore gives the alternative

~~~math
                         H>\frac{2}{\ln^3(3ab)}.                  \tag{4}
~~~

This establishes (3) or (4) at each marked prime, with separate costs for the two spans and the two witness sizes. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## Fixed and growing widths

For $a,b\le4$, (4) contradicts $H<3/160$ since $2/\ln^3(48)>3/160$. For $k\le n$, equation (3) and $(\ln p)/n>11/16$ would give

~~~math
 1\le \frac{4\ln5}{12}+
           16\,\frac{3}{160}\,\frac{16}{11}<0.974 .
~~~

Thus the hypothesis $g\le1/55$ is impossible. There are instances at arbitrarily large distances proportional to $n$. For primes $p\equiv11\bmod15$ take a reduction $z$ of the golden ratio, a root of $T^2-T-1$, and put $k=3^{\lfloor\log_3 n\rfloor}$. Such primes split in $\mathbb Q(\sqrt5)$, and $3\nmid p-1$, so $x^k=z$ has a solution. For $r=\operatorname{ord}_p(z)$, the nonzero integer norm of $\big((1+\sqrt5)/2\big)^r-1$ is divisible by $p$ and has absolute value at most $2(((1+\sqrt5)/2)^r+1)$. Thus $r>n$ for all sufficiently large such primes. The positions $0,k$ with $u=1$ have collision lengths $1$ and at most $2$, and $n/3<k\le n$. Dirichlet's theorem gives infinitely many such primes.

For (1), both spans are at most $B$ and both witness sizes are at most $B+1$. Alternative (4) is impossible when $g\to0$ and $B=O(1/g)$, because $g\ln^3(3B^2)\to0$. Write $h=H/g$. Since $B\ln(B+1)\le(c+o(1))v/g$, equations (2) and (3) yield

~~~math
 \ln2-o(1)\le c(1-h)+h\,\frac{kgB^2}{n}+o(1),\qquad
             0<h\le1+o(1).                                      \tag{5}
~~~

If $kgB^2/n\le\ln2-\delta$ on a subsequence, the right-hand side is at most $\max(c,\ln2-\delta)+o(1)$. This proves (1), including when $h\to0$.

For sparse witnesses one may use the same spacing (1) at longer spans. Fix an integer $w\ge2$ and count sites admitting a witness of degree at most $B$ with at most $w$ nonzero coefficients. The estimate holds up to

~~~math
                    B\le \frac{c\ln(1/g)}{g\ln w}.
~~~

Indeed $B\ln w\le cv/g$ replaces $B\ln(B+1)$ in (5), and (4) remains impossible. The earlier algebraic-reading theorem bounded counts of translated powers that admit lifts of fixed degree and bounded height. The Sylvester estimate here permits the witness degrees to grow with $1/g$, and preserves the smaller row norm of a sparse witness. For fixed $B$, close pairs cannot occur for every $x$. There are at most $B(3^B-1)$ residues with $L(z)\le B$, by summing the degree bounds for monic signed polynomials with nonzero constant coefficient. Two hits at distance $1\le k\le n$ put $x^k$ in the quotient set of these residues. Each quotient has at most $k$ such roots, so even allowing every $u$, the certificate covers only $O_B(n^2)$ multipliers at a prime. A proof of uniform growth would still need to handle the multipliers outside this family. [Fixed-degree translated readings](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md) · [A collision at one shifted multiplier](the-first-ordinary-binary-collision-at-a-shifted-power-of-a-slow-multiplier.md)
