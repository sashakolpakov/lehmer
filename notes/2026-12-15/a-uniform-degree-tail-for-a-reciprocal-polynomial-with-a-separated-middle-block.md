# A uniform degree tail for a reciprocal polynomial with a separated middle block

For a real symmetric Laurent polynomial $A(X)=\sum_{|j|\le h}a_jX^j$, $a_{-j}=a_j$, consider the monic reciprocal polynomials
~~~math
                 P_m(X)=X^{2m}+X^m A(X)+1,\qquad m>h\ge1 .
~~~
Every monic reciprocal polynomial of even degree and constant term one has this form after removing its two outer terms, allowing also a constant or zero middle block. The generating function $1/(1+A(X)y+y^2)$ has two reciprocal poles in $y$. On the unit circle in $X$, one pole is exterior wherever $|A(X)|>2$. Counting how many of those exterior values persist under the substitution $y=X^m$ gives a finite upper cutoff on the indices $m$ that can violate a specified margin. The estimate below allows the exponents and coefficients in $A$ to vary with $m$. All logarithms are natural.

* If $A(X)=s_0+s_1(X^a+X^{-a})+s_2(X^b+X^{-b})$, with $1\le a<b$ and each sign equal to $1$ or $-1$, then $\log M(P_m)>1/180$ for **every $m\ge1000b$**.
* More generally, put $L=\sum_j|a_j|$, $S=\sum_j a_j^2$ and let $T$ be the constant coefficient of $A^4$. If $S\ge9$, $T\le3S^2$ and $m\ge100Lh(5+\lceil\log L\rceil)$, then $\log M(P_m)>1/60$. The number of nonzero coefficients can be arbitrarily large.
* For every $P_m$ of measure greater than one with an integral middle block of at most **100 nonzero coefficients**, $2\log M(P_m)>1/1000$ once $m\ge100Lh(5+\lceil\log L\rceil)$, taking $h\ge1$ and $L\ge1$. This covers arbitrary signs, coefficient heights and arrangements of those terms.

These bounds apply to the whole polynomial. They also apply to any factor $P$ for which $P_m/P$ is a product of cyclotomic polynomials. In those cases the Gram ratio of $P$ at every index is at least $M(P_m)^2$. For each fixed $A$ covered by a bound, only finitely many indices remain below its cutoff. A finite list of such blocks has a common cutoff given by their maximum. The result for the five consecutive positive middle terms also has a stronger margin and a completed finite enumeration. [Gram inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [All indices for five consecutive middle terms](a-finite-check-for-a-family-of-reciprocal-seven-term-polynomials.md)

## Freezing the two poles on the circle

Fix $2<u<L$. Set
~~~math
 B=1+\mathop{\mathrm{arcosh}}(L/2),\qquad
 \eta=L\big(e^{(\pi+B)h/m}-1\big),\qquad
 \xi=\frac{\eta}{\sqrt{(u-\eta)^2-4}} .
~~~
Assume $u-\eta>2$ and $`\xi<\min(1,\mathop{\mathrm{arcosh}}(u/2))`$. For $t_j=2\pi j/m$, $0\le j<m$, let $J$ consist of those indices with $|A(e^{it_j})|\ge u$. Then
~~~math
 \log M(P_m)\ge\frac1m\sum_{j\in J}
        \left(\mathop{\mathrm{arcosh}}(|A(e^{it_j})|/2)-\xi\right).       \tag{1}
~~~
Here $M$ is the product of the moduli of the exterior roots, counted with multiplicity. For fixed $A$ and $u$, the error per selected grid point tends to zero as $m$ increases.

To prove (1), write $`s=\mathop{\mathrm{sign}} A(e^{it_j})`$ and $`v_0=\mathop{\mathrm{arcosh}}(|A(e^{it_j})|/2)`$. Set $\theta=t_j+\pi/m$ for $s=1$, and $\theta=t_j$ for $s=-1$. For $|v-v_0|\le1$ we have $|v|\le B$. Termwise comparison gives
~~~math
           |A(e^{i\theta+v/m})-A(e^{it_j})|\le\eta .
~~~
Use $`G(v)=\mathop{\mathrm{arcosh}}(sA(e^{i\theta+v/m})/2)`$ with the branch real and positive above two in the unscaled argument. Throughout the line segment from $|A(e^{it_j})|$ to $sA(e^{i\theta+v/m})$, the unscaled argument has real part at least $u-\eta>2$. The derivative of $`w\mapsto\mathop{\mathrm{arcosh}}(w/2)`$ has modulus at most $1/\sqrt{(u-\eta)^2-4}$ there. Thus $|G(v)-v_0|\le\xi<1$. Rouché's theorem on $|v-v_0|=1$ gives a solution to $v=G(v)$, and this solution satisfies $|v-v_0|\le\xi$.

Now $z=e^{i\theta+v/m}$ satisfies $z^m=-s e^v$ and $`z^m+z^{-m}=-s\,2\cosh v=-A(z)`$. It is an exterior root and $m\log|z|\ge v_0-\xi$. The centers $\theta$ for distinct $j$ are separated modulo $2\pi$ by at least $\pi/m$. Each resulting argument differs from its own center by at most $\xi/m<1/m$, so all roots counted are distinct. This proves (1).

## A count from the second and fourth moments

When $m>2h$, discrete Fourier orthogonality gives $m^{-1}\sum_j A(e^{it_j})^2=S$. When $m>4h$ the corresponding fourth moment equals $T$. Write $f=|J|/m$. The bound $|A|\le L$ and then Cauchy–Schwarz give
~~~math
       f\ge\frac{S-u^2}{L^2-u^2},\qquad
       f\ge\frac{(S-u^2)^2}{T}\quad(S>u^2,\ m>4h).                    \tag{2}
~~~
For the second bound, the contribution of $J$ to the second moment is at least $S-u^2$ and at most $\sqrt{fT}$.

Take $u=21/10$. For the signed five-term middle block we have $L=S=5$ and $h=b$. The hypothesis $m\ge1000b$ gives $B<3$ and $\eta<1/30$. For example $\pi+3<13/2$ and $e^x\le1/(1-x)$ for $0\le x<1$. Thus $u-\eta>31/15$, $\xi<1/15$ and $`\mathop{\mathrm{arcosh}}(21/20)>3/10`$. The last bound follows from $\cosh(3/10)\le1/(1-(3/10)^2/2)<21/20$. Each selected point contributes more than $1/(5m)$ to (1). Formula (2) gives $f\ge59/2059$, whence $\log M(P_m)>59/10295>1/180$.

For the second assertion $L\ge\sqrt{S}\ge3$ and $B<1+\log L$. Its hypothesis gives $(\pi+B)h/m\le1/(100L)$, hence $\eta<1/30$ as before. Also $m>4h$, and $S\ge9$, $T\le3S^2$ give $f\ge (1-(21/10)^2/9)^2/3>1/12$. Substituting into (1) proves $\log M(P_m)>1/60$.

More precisely, if $S\ge9$ and $m\ge100Lh(5+\lceil\log L\rceil)$, the same inequalities give
~~~math
                    \log M(P_m)\,\frac{T}{S^2}
          > \frac15\left(1-\frac{(21/10)^2}{9}\right)^2
          > \frac1{20}.
~~~
In particular, any polynomial in this range with degree-squared Gram ratio at most $1001/1000$ must satisfy $T>100S^2$. Indeed $2\log M(P_m)\le\log(1001/1000)<1/1000$. Both $S$ and $T$ are integers obtained by ordinary coefficient convolution. This test leaves the smaller separations and the large-fourth-moment case open.

For an explicit class with arbitrarily many middle terms, take the exponents $0,\pm 1,\pm5,\ldots,\pm5^{r-1}$ with arbitrary symmetric signs, $r\ge4$. Here $S=L=2r+1$. Every four exponents summing to zero can be paired into opposites. Indeed each coefficient in the resulting relation between the powers of five has magnitude at most four, so reduction modulo five and repeated division by five make all coefficients zero. There are three pairings of four labeled sites and at most $S^2$ choices for the first member of each pair. Consequently $T\le3S^2$ regardless of the signs. The uniform bound applies to all these degrees as soon as the stated separation holds.

## Every integral middle block with up to one hundred terms

Let $k$ be the number of nonzero coefficients of $A$. Pointwise $|A|\le L$, and Cauchy–Schwarz on the coefficients gives $T\le L^2S\le kS^2$. For $S\ge9$, the preceding product bound gives $\log M(P_m)>1/(20k)\ge1/2000$ when $k\le100$. For integral coefficients $k\le S$. Thus when $5\le S\le8$, (1) and (2) give
~~~math
 \log M(P_m)>\frac{(S-(21/10)^2)^2}{5S^3}
             \ge\frac{(5-(21/10)^2)^2}{5^4}>\frac1{2000}.
~~~
For the middle inequality, the displayed rational function of $S$ increases between $5$ and $8$, by differentiation.

Only two nonconstant blocks with $0<S<5$ remain besides a single signed pair. At $S=3$ there is a signed constant and one signed pair, with $L=3$ and $T=19$ by direct expansion. At $S=4$ a nonconstant block has two signed pairs at $\pm a,\pm b$, $0<a<b$, with $L=4$ and $T\ge26$. Indeed in $A^2$ the constant term is four, the coefficients at $\pm2b$ have magnitude one, and those at $\pm(a+b)$ have magnitude two. Parseval gives $T\ge 4^2+2+8$. In both cases $m>4h$. On the grid the bound $A^4\le u^2 A^2$ holds off $J$ and $A^4\le L^4$ on $J$. Thus $f\ge(T-u^2 S)/L^4>1/40$. Each selected point still contributes more than $1/(5m)$, which suffices.

A single signed pair gives $(X^{m-a}\pm1)(X^{m+a}\pm1)$ with matching signs. A constant middle block of magnitude at most two gives a product of cyclotomic polynomials by substituting $X^m$ in the reciprocal quadratic. These exhaust the exceptional small values of $S$, including the zero block. Constant middle blocks of magnitude at least three have $M(P_m)=(|a_0|+\sqrt{a_0^2-4})/2$. This proves the claimed finite cutoff for each integral block with $k\le100$.
