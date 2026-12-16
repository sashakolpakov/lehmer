# Binary collisions at two residues separated by a root of a power

For an odd prime $p$ put $n=\lceil\log_2p\rceil$. For $z\in\mathbb F_p$, let $Y(z)$ count the distinct sums $\sum_{i<n}e_i z^i$ with $e_i\in\{0,1\}$ and let $K(z)$ be the reciprocal collision probability for two independent fair words. Then $K(z)\le Y(z)$. Fix $x\in\mathbb F_p^\times$ of order at least $n$ and set $g=\ln Y(x)/n$. A collision of width $t$ at a residue is an equality of two different binary words of length $t$ there.

At **every sufficiently large prime**, for each fixed $t\ge2$ there is a constant $c_t>0$ such that
~~~math
                   Y(x)\ge p^{c_t}
~~~
whenever two nonzero residues $y,z$ both have a collision of width $t$ and $z-y=x^j$ for some $1\le j\le n$. The residues can be chosen anywhere in the field. For $t\to\infty$, $t\le n$, the following uniform asymptotic bounds hold with $C=m(1+U+V)$ the logarithmic Mahler measure in two variables:
~~~math
 \log_pY(x)\ge
 \begin{cases}
 (1-o(1))/t^2 & 1\le j\le n,\\
 (2/C-o(1))\ln(t)/t^2 & j=1.
 \end{cases}                                                        \tag{1}
~~~
The first bound applies also to $(z-y)^u=x^j$ for bounded positive $u$; in the second replace $2/C$ by $2/(uC)$ for fixed $u$. In particular the all-prime test includes differences for which $y/(z-y)$ is a cube root of unity.

There is also an absolute $g_0>0$ and a single set of primes of relative natural density one on which the following holds. Take **any** $x$ of rate $g\le g_0$. For $a=z-y\ne0$ define the integer
~~~math
      W_x(a)=\min_{a^u=x^v,\ u\ge1,\ v\ne0} u|v|(u+|v|).
~~~
The minimum is over ordinary integer exponents, with the equality tested in $\mathbb F_p^\times$. It exists since powers equal to one are allowed. For every pair with $yz(y^2+ya+a^2)\ne0$,
~~~math
                    K(y)K(z)\ \ge\
            \frac{p}{W_x(a)}\exp\left(-O\left(\frac{n}{\ln n}\right)\right).    \tag{2}
~~~
In particular, whenever $a^u=x^v$ with both exponents of magnitude at most a fixed power of $n$, the product is at least $p^{1-o(1)}$. If instead the product of the two **support counts** is at most $p^{1-\epsilon}$ for any fixed $\epsilon>0$, one has $Y(x)>e^{g_0n}$ at all sufficiently large retained primes in this range of exponents. The exponent $g_0$ is independent of $\epsilon$. More generally the same conclusion holds if $W_x(a)Y(y)Y(z)\le p^{1-\epsilon}$. The exponent threshold is existential. A lower bound for $Y(x)$ without a secondary hypothesis is open.

## An algebraic difference at a slow multiplier

We use the established all-prime inverse for the ordinary subset count. At small $g$ it gives a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$ reducing to zero at $x$. With $d=\deg P$, $H=\ln M(P)$ and $h$ the absolute logarithmic height, it satisfies
~~~math
   h(\alpha)=H/d,\qquad H\le g+O(e^{-c/g}),\qquad
   d/n\le(1+o(1))g/\ln(1/g).
~~~
At width $n$ all such chosen polynomials with $g\le s$ are covered by a list of size $L\le\exp[(1/8+o(1))ns^2/\ln(1/s)]$ as $s\to0$. Also $g\gg1/\ln^3(2n)$ whenever there is such a mark. [Inverse and size of the list](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Take $A$ with $A^u=\alpha^v$, where $u\ge1$ and $v$ is a nonzero integer. Its degree $D$ satisfies $D\ge\exp(cH^{-1/3})$ at small $H$, uniformly in $u,v$. Indeed $\mathbb Q(A)$ contains $\alpha^v$. For $E=\mathbb Q(\alpha^v)$, $e=[\mathbb Q(\alpha):E]$, the unit $w=N_{\mathbb Q(\alpha)/E}\alpha$ satisfies $w^v=\alpha^{ve}$, whence $h(w)=e h(\alpha)$ and $\ln M(w)\le H$. The degree-height bound for this nontorsion unit gives $H\gg1/\ln^3(2\deg w)$ and $D\ge\deg w$. [Voutier's degree-height bound](https://arxiv.org/pdf/1211.3110#page=2)

A nonzero root of a nontrivial binary word difference will be called a signed-word root. Trimming initial zero digits and normalizing the sign gives a monic polynomial with constant $\pm1$. All conjugates of each root have modulus strictly between $1/2$ and $2$, by leading-term domination from the two ends. Suppose both $b$ and $b+A$ are signed-word roots. Then every conjugate of $A$ has modulus less than four. The house bound on $\alpha$ (or its inverse when $v<0$) gives $2^{|v|/(4du)}<4$. It follows that $h(A)=|v|H/(ud)<8H$. [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975)

There is an absolute $c_0>0$ such that, outside $(b/A)^2+b/A+1=0$, one of the two roots satisfies
~~~math
                   \ln M(b)\ \text{or}\ \ln M(b+A)\ \ge c_0\sqrt D.     \tag{4}
~~~
Here and below this assertion holds for all sufficiently small $H$. To prove it put $w=-b/A$, so $1-w=(b+A)/A$. At every embedding, both $|w|$ and $|1-w|$ exceed $1/8$. There is an absolute $\eta>0$ such that any nonzero algebraic number $s$ whose conjugates all avoid $|z-1|<1/8$ either has $h(s)\ge\eta$ or is a root of unity of order at most 50. Otherwise there would be a sequence of heights tending to zero. In unbounded degree Bilu equidistribution puts positive mass in this open disk. At bounded degree Northcott finiteness and Kronecker give torsion. A primitive conjugate $e^{2\pi i/k}$ lies in the disk for $k>50$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Apply this to $w$ and $1-w$. If neither is one of those bounded-order roots of unity, both endpoint heights are at least $\eta-h(A)$. At least one endpoint has degree at least $\sqrt D$, since their compositum contains $A$. If one of $w,1-w$ is among the bounded roots, the other belongs to a fixed finite set. It has positive height unless it too is a root of unity, since it is nonzero and integral. In the positive-height case its endpoint has height bounded below and degree at least $D/50$, by expressing $A$ as the endpoint divided by its bounded-degree scalar. If both scalars are on the unit circle, $w+(1-w)=1$ forces $w=e^{\pm i\pi/3}$, exactly the exception in (4).

## Two short collisions at an arbitrary prime

Trim and normalize actual collisions at $y,z$ to signed polynomials $F,G$ of degrees less than $t$. Their roots are counted with multiplicity. Form the monic integer polynomial
~~~math
                R(Z)=\prod_{F(b)=0,\ G(c)=0}(Z+b-c).
~~~
The modular equality puts $a=z-y$ among its roots modulo $p$. Its degree $e$ is at most $t^2$. If $a^u=x^j$, the integer norm from $\mathbb Q(\alpha)$ of $\prod_{A^u=\alpha^j}R(A)$ is divisible by $p$. This follows either by reducing the monic resultant or by extending the reduction at $x$ to a splitting field. It is nonzero whenever $\exp(cH^{-1/3})>t^2$, since a complex root of $R$ has degree at most $e$. This argument needs no exceptions among the secondary ratios.

For these signed polynomials the following bound on the unit circle is uniform as $t\to\infty$:
~~~math
                   \ln\|R\|_\infty\le (C+o(1))t^2,\qquad
 C=\int_0^1\!\int_0^1\ln|1+e^{2\pi i s}+e^{2\pi i r}|\,ds\,dr>0.     \tag{5}
~~~
Here is a proof. The elementary bound $\ln\|R\|_\infty\le e\ln5$ handles $e=o(t^2)$. Along any subsequence with $e/t^2$ bounded away from zero, both degrees tend to infinity. Each polynomial has circle norm at most its degree plus one, leading coefficient one, and constant of absolute value one. Its normalized root measure tends weakly to Haar probability on the circle by Erdős–Turán for angles and Jensen's formula for radii. The roots all lie in the closed disk of radius two. Choose a maximizing argument $Z_t$ and pass to a subsequence $Z_t\to Z$ on the circle. Replacing the logarithm by $\ln\max(\delta,|Z_t+b-c|)$ gives a continuous upper bound whose mean converges to the corresponding Haar integral. Sending $\delta$ down to zero gives $C$ by rotation invariance and Jensen integration over one variable. Explicitly $C=\int_0^1\ln^+|1+e^{2\pi is}|\,ds$, finite and positive. Thus $\limsup e^{-1}\ln\|R\|_\infty\le C$. Combining the two subsequence alternatives gives (5). [Erdős–Turán in Soundararajan's formulation](https://arxiv.org/abs/1802.06506)

The maximum modulus principle on the disk, also applied to the reversed polynomial, gives $|R(A)|\le\|R\|_\infty\max(1,|A|)^e$. Multiplying over the $u$ roots and the $d$ embeddings, a nonzero norm therefore gives
~~~math
             \ln p\le du\ln\|R\|_\infty+ejH.                          \tag{6}
~~~
For fixed $t,u$ a sequence with $g\to0$ would contradict (6) even at $j=n$. For the first inequality in (1), a violation by a fixed relative margin gives $g\le(\ln2-\delta)/t^2$, hence $t^2<\exp(cH^{-1/3})$. In (6) the first term is $o(n)$ for bounded $u$ and the second is at most $(\ln2-\delta+o(1))n$. This contradicts $\ln p/n\to\ln2$. At $j=1$, suppose $g\le(2\ln2/(uC)-\delta)\ln t/t^2$. The same degree argument applies. The second term in (6) is $O(\ln t)=o(n)$, and $\ln(1/g)\ge (2-o(1))\ln t$. Thus the inverse degree bound and (5) make the first term smaller than $n\ln2$ by a fixed proportion. This proves the second inequality in (1).

## Full-width collisions on a common set of primes

Fix $P$ with $H$ below a sufficiently small absolute constant, and a choice of $A^u=\alpha^v$. Independently sample two binary word differences at width $n$. An identically zero difference occurs with probability at most $2^{1-n}$. Otherwise trim and normalize to monic $F,G$. Over $\mathbb Q(\alpha,A)$ remove from $F$ all factors supported on $T(T+A)(T^2+AT+A^2)$, including their multiplicities. Call the result $F_0$. Its coefficients are algebraic integers since it is a monic divisor of a monic integral polynomial. At every admitted $y$ a modular zero of $F$ remains a zero of $F_0$.

The probability that the two nonzero polynomials $F_0(T)$ and $G(T+A)$ share a complex root is $O(2^{-n})$, uniformly even when $H$ is fixed below the threshold. Here are the two native estimates used in the proof. For a unit $b$ and its native collision probability $q_n(b)$, let $H_b=\ln M(b)$ and $\Theta(s)=\sum_{k\in\mathbb Z}e^{-sk^2}$. There is an absolute $c>0$ such that
~~~math
 -n^{-1}\ln q_n(b)\ \ge\ \max\{c\min(H_b,1),\
       \ln2-\ln\Theta((\ln2)M(b)^2)\}.
~~~
They follow from Gaussian sums on the word-relation lattice. [Native fair-word bounds, including their behavior at small measure](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md#a-native-collision-estimate-in-both-inputs)

For a common root $b$ in the case when neither scalar $w,1-w$ is a bounded-order root of unity in the proof of (4), both endpoint heights exceed $\eta/2$. Equation (4) makes the second bound at one endpoint arbitrarily close to $\ln2$ by choosing the threshold on $H$ small. The first bound at the other contributes at least $c\min(\eta/2,1)$. Consequently the product of the native probabilities is at most $2^{-n}e^{-c_1n}$. Only $\exp(O(\ln^2 n))$ values of $b$ need be considered. Indeed every such $b$ is a root of a signed polynomial of degree less than $n$ and measure at most $\sqrt n$ by Jensen and Parseval. Its minimal polynomial has measure at most $\sqrt n$ and degree $O(\ln n)$ by the height lower bound. Each coefficient is at most $2^{\deg b}\sqrt n$, so counting integer coefficient lists and roots gives the claim. Independence now permits summation over this deterministic list.

In the other case one endpoint is $A$ times a root of unity of order at most 50, up to sign. This endpoint is nontorsion, has degree at most $50D$, and has $H_b\gg1/\ln^3(2D)$, using the degree-height bound. The other endpoint is $A$ times a fixed scalar of positive height from a finite list and has logarithmic measure $\gg D$. Its loss from $\ln2$ in the theta estimate is smaller than the first endpoint's gain for all sufficiently large $D$. The product of native probabilities is thus at most $2^{-n}$. There are only an absolute number of such pairs per $A$. Together these bounds prove the asserted probability.

For $X=2^{n-1}<p<2X$, take a catalogue of all $P$ with $d\le n$ and measure at most a fixed constant small enough for the native bound, with $g_0$ chosen so the marked inverse lies in this catalogue. Its size is at most $L=\exp(O(n/\ln n))$. [Bounded-measure polynomial count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For fixed $P,u,v$ take one $A$ from each irreducible factor of $T^u-\alpha^v$ over $\mathbb Q(\alpha)$. Whenever $F_0,G(T+A)$ are coprime, take the absolute norm of their nonzero integral resultant. The sum of the logarithms of these norms over such representative $A$ is at most
~~~math
                du\,n\ln n+n^2\big(du\ln3+|v|H\big).
~~~
Indeed each $\sigma F_0$ has at most $n$ roots $|b|<2$, and $|G(b+\sigma A)|\le n(2+|\sigma A|)^n$. Sum the nonnegative majorants over all embeddings. The total field degree is $du$ and $h(A)=|v|H/(ud)$ for every factor. Constant polynomials satisfy the same bound. Every modular collision at admitted inputs charges its prime to that norm whenever the native polynomials are coprime.

For a box $1\le u\le U$, $1\le |v|\le V$ the sum over primes in the dyad of the expected number of such charges, counting the whole catalogue, is at most $L n^{O(1)}UV(U+V)$. This follows by counting prime divisors for each pair of sampled words before taking expectation. Outside $O(X/n^6)$ primes the total expectation at a single prime is at most $L n^{O(1)}UV(U+V)/X$, increasing the absolute polynomial factor. Take all dyadic boxes up to $U,V\le 4X$. There are $O(n^2)$ boxes, yielding a single exceptional set of relative prime density zero after summing dyads.

For an admitted modular pair with $a^u=x^v$, choose the label $P$ and a lift $A$ specializing to $a$. Such a lift exists by extending the reduction at $x$ and factoring the monic equation for $A$. A conjugate representative gives the same resultant norm. For this choice the two independent modular collision probabilities multiply, and their product is at most the expected coprime charges plus $O(2^{-n})$ for zero words and native intersections. The minimizing exponents for $W_x(a)$ may be taken at most $p-1$ in absolute value by reducing them modulo $p-1$ and representing zero by a nonzero multiple. Rounding the two magnitudes up to powers of two costs a bounded factor. This proves (2).

At rates $g\to0$ one can replace the $O(n/\ln n)$ in (2) by $(1/8+o(1))ng^2/\ln(1/g)$. For this refinement use the smaller catalogue from the inverse at rates $g\le s$, with $s$ on a grid of ratio $1+1/n$ from $1/n$ to $g_0$. There are $O(n\ln n)$ grid points and the same exceptional-set bound per box and grid point suffices. The logarithms of polynomial factors are negligible on the indicated scale by $g\gg1/\ln^3(2n)$.

## Rational multiples with a denominator

The same primes admit another family with no quadratic exception. Suppose $a=z-y\ne0$ and $a^u=(r/s)x^v$ with $u\ge1$, $v\ne0$, $s\ge2$, $r\ne0$, $\gcd(r,s)=1$, and $p\nmid rs$. Then at $g\le g_0$, including when either endpoint is zero,
~~~math
        K(y)K(z)\ \ge\
         \frac{p\exp(-O(n/\ln n))}{|r|s\,u|v|(u+|v|)}.                 \tag{7}
~~~
Use untrimmed differences $F,G$, only normalizing their leading sign when nonzero. Their roots, now including possible zeros, are algebraic integers of modulus less than two. A root of $A^u=(r/s)\alpha^v$ has negative valuation at a prime above any divisor of $s$ since $\alpha$ is a unit. Thus it cannot equal any difference of two native roots, for every sample of nonzero polynomials. For $R$ their monic difference polynomial from (5), use the nonzero integral resultant of $sZ^u-r\alpha^v$ and $R(Z)$. It vanishes modulo the specified prime whenever both modular collisions occur. With $e=\deg R\le n^2$ its norm has logarithm at most
~~~math
      e\big(du\ln5+d\ln\max(s,|r|)+|v|H\big).
~~~
This follows by taking $s^e\prod_{A^u=(r/s)\alpha^v}R(A)$ up to sign and applying the circle bound $\|R\|_\infty\le5^e$. It suffices to consider $|r|,s,u,|v|\le p$, since otherwise (7) follows from $K(y)K(z)\ge1$. Dyadic boxes for the extra two parameters multiply the number of charges by $O(|r|s)$ and add $O(n^2)$ boxes to the previous count per exponent box. Taking the per-box exceptional bound $O(X/n^8)$ still costs only polynomial factors. Identically zero differences contribute at most $2^{1-n}$ as before.

## The graph of small counts

Fix $0<\lambda<1/2$ and take the nonzero vertices $y$ with $Y(y)\le p^\lambda$. Join distinct vertices if either orientation of their difference $a$ satisfies $a^u=x^v$ with $1\le u,|v|\le n^B$ for a fixed $B$. For $g\le g_0$, on every sufficiently large retained prime, the endpoints of each edge have ratio a primitive sixth root of unity. Indeed their product of counts is at most $p^{2\lambda}$, which contradicts (2) unless $y/a$ is a primitive cube root. In that exception $(y+a)/y$ is a primitive sixth root. Every component therefore lies in one multiplicative coset of the sixth roots of unity, with edges only between neighbors on its six-cycle. At primes $p\equiv2\pmod3$ there are no edges. This describes the induced graph on low-count vertices. It leaves open whether such vertices, including $x$, can occur without any other edges on a positive-density family of primes.
