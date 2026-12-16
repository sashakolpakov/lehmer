# The first ordinary binary collision at a shifted power of a slow multiplier

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Write $g=n^{-1}\ln Y_n(x)$, where $Y_n(x)$ counts ordinary subset sums of its first $n$ powers, starting at one. For $y\ne0$ write $L(y)$ for the least degree of a nonzero polynomial $V$ with coefficients in $\{-1,0,1\}$, nonzero constant coefficient, and $V(y)=0$ modulo $p$. Thus the first $L(y)$ powers of $y$ have all $2^{L(y)}$ binary sums distinct, and the next power produces a collision.

Fix a nonzero integer $a$. Along every sequence of eligible primes and multipliers with $g\to0$, for positive integers $k$ and $y=a+x^k\ne0$ one has

~~~math
 \liminf \frac{g L(y)}{\ln(1/g)}\ \ge\ \frac{\ln2}{J(a)},\qquad
 J(a)=\int_0^1\ln^+|a+e^{2\pi i t}|\,dt,                              \tag{1}
~~~

provided $1\le k\le \exp((2/g)^{1/3})$. More generally it suffices that $k h(\alpha)\to0$ for a source $\alpha$ supplied by the ordinary-word inverse below; $h$ denotes absolute logarithmic Weil height. There is no density exception and no order hypothesis on $y$. In particular at $x+1$ the coefficient in (1) is $\ln2/0.3230659472\ldots>2.14$. Any collision at a bounded span at $1+x$ therefore certifies a positive exponential rate at $x$, and (1) quantifies the obstruction when the observed span diverges. It gives a collision-free prefix of the companion; full exponential growth on every eligible original list remains open.

## The archimedean cost at a shifted power

For small $g$ the every-prime inverse supplies a nontorsion algebraic unit $\alpha$ specializing to $x$ with degree $d$, log Mahler measure $H$, and
~~~math
              H\le g+O(e^{-c/g}),\qquad
              d/n\le(1+o(1))g/\ln(1/g).
~~~
Since $h(\alpha)=H/d$, the explicit range of $k$ in (1) has $k h(\alpha)\to0$. Indeed Voutier's bound $H>2/\ln^3(3d)$ gives $d>\exp((2/H)^{1/3})/3$. The exponentially small additive error in $H$ gives $(2/H)^{1/3}\ge(2/g)^{1/3}-o(1)$. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Put $\gamma=\alpha^k$, a nontorsion unit with $h(\gamma)=k h(\alpha)$. When this tends to zero Bilu's theorem makes the uniform conjugate measure of $\gamma$ converge to Haar probability on the unit circle. Counting all $d$ embeddings of $\mathbb Q(\alpha)$ gives the same measure, with repetitions of equal multiplicity. In particular
~~~math
 \frac1d\sum_\sigma \ln^+|a+\sigma\gamma|=J(a)+o(1).                    \tag{2}
~~~
For precision, $\ln^+|a+z|\le\ln(1+|a|)+\ln^+|z|$. Truncating the integrand above at $\ln(1+|a|)$ changes its embedding mean by at most $h(\gamma)$, and changes its circle mean by zero. The truncated function is bounded and continuous, also at $z=-a$, with $\ln^+(0)=0$. This proves (2). Equivalently (2) evaluates the ordinary log Mahler measure of $a+\gamma$ **per distinct conjugate**: translation preserves the field of $\gamma$, which may be smaller than $\mathbb Q(\alpha)$. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

Every nonzero complex root of any signed polynomial with nonzero constant coefficient has modulus strictly between $1/2$ and $2$. Outside radius two the leading term dominates the finite geometric sum of all lower terms, including on the boundary. Apply this also to the reversed polynomial. For $a=\pm1$ an open arc of $|z|=1$ has $|a+z|<1/2$. For $|a|\ge2$ an open arc has $|a+z|>2$. Equidistribution therefore gives, for all sufficiently large members of the sequence, a conjugate of $a+\gamma$ outside the signed-root annulus. No such polynomial can vanish at $a+\gamma$.

For a modular witness $V$ of degree $L=L(y)$ the algebraic integer $V(a+\gamma)$ is consequently nonzero, and its norm from $\mathbb Q(\alpha)$ is divisible by $p$. The coefficient one-norm of $V$ is at most $L+1$, so (2) gives
~~~math
            \ln p\le d\ln(L+1)+dL(J(a)+o(1)).
~~~
Here $\ln p/d\to\infty$ by the inverse bound, hence $L\to\infty$. Divide by $dL$, use $\ln(L+1)/L\to0$, and apply $d/n\le(1+o(1))g/\ln(1/g)$ and $(\ln p)/n\to\ln2$ to get (1).

In fact the height and the companion span share a single bound. Write $v=\ln(1/g)$. The same inverse gives $H+(v-\ln v-O(1))d/n\le g+O(g^3)$. Substituting the lower bound on $d$ from the norm inequality gives
~~~math
           \frac{H}{g}+\frac{\ln2}{J(a)}\,\frac{v}{Lg}\le1+o(1).        \tag{3}
~~~
Here the second summand stays bounded by (1), so its relative $o(1)$ errors are also absolute $o(1)$. Whenever $H/g\to1$, the normalized length $Lg/v$ must tend to infinity. This applies in particular if $F(n)g\to\mathcal D<\infty$, where $F(t)=(\ln t/\ln\ln t)^3$ for large $t$ and $\mathcal D=\liminf_{\deg z\to\infty}F(\deg z)\ln M(z)>0$ over nontorsion units. Indeed $d\to\infty$, $d\le n$ eventually, and $F(n)H\ge F(d)H\ge\mathcal D-o(1)$, while $H\le(1+o(1))g$. [The asymptotic Dobrowolski constant for ordinary binary words](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)

For $|a|\ge2$ one has $J(a)=\ln|a|$ by Jensen's circle formula since $|a+z|\ge1$ on the circle. For $a=\pm1$ direct integration gives
~~~math
        J(a)=\frac2\pi\int_0^{\pi/3}\ln(2\cos t)\,dt
             =0.3230659472\ldots .
~~~
This integral is the limiting archimedean cost in (2). Attainment of equality in the binary collision bound (1) is unknown. [Circle integral and its convergent series](a-finite-set-of-exponent-patterns-for-short-pair-sum-collisions.md#a-lower-bound-from-an-edge-of-the-newton-polygon)

## Arbitrarily large powers at integer shifts of magnitude at least three

For $|a|\ge3$ the native exclusion holds for every $k$: some conjugate $\alpha'$ has $|\alpha'|\le1$, so $|a+(\alpha')^k|\ge2$. Hence for every positive $k$, every such integer shift, and the same $d,H$ the direct norm estimate gives
~~~math
           \ln p\le d\ln(L+1)+dL\ln(1+|a|)+kLH.                        \tag{4}
~~~
It uses $\ln^+|a+z|\le\ln(1+|a|)+\ln^+|z|$ at each embedding, independently of the size of $k$. Since $\ln(L+1)\le L\ln2$ for $L\ge1$, (4) forces
~~~math
 L(a+x^k)\gg\min\left\{\frac{\ln(1/g)}{g\ln(1+|a|)},\
                              \frac{\ln p}{kg}\right\}
~~~
for all small $g$, with an absolute constant. This permits $a$ and $k$ to vary together.

## Two observed collisions at unbounded spans

There is a converse type of positive result that uses observations at both coordinates. At $x$ observe a signed binary difference $U$ of span $t$, and at $1+x\ne0$ a signed binary difference $V$ of span $s$ with at most $W$ nonzero coefficients. Remove their initial monomials and normalize their leading signs. For each fixed $W\ge2$, if both multipliers have order at least $n$ and
~~~math
       t\ln W+st\ln2+\tfrac{s}{2}\ln(t+1)<\ln p,                      \tag{5}
~~~
then **both** $n$-site binary sumsets have size at least $\exp(c_W n)$ with $c_W>0$. The relation at $x$ may use every site of its window. Both spans may tend to infinity, for example at the scale of $\sqrt{\ln p}$ with $st\le(1-\eta)\ln p/\ln2$ for a fixed $\eta>0$.

To prove this, take a monic irreducible factor $P$ of $U$ marking $x$, with root $\alpha$, degree $d\le t$ and $\ln M(\alpha)\le\frac12\ln(t+1)$ by Jensen and Parseval. If $V(1+\alpha)\ne0$, its nonzero integral norm is divisible by $p$ and has log absolute value at most $d\ln W+sd\ln2+s\ln M(\alpha)$, contradicting (5). Thus $\beta=1+\alpha$ is a signed-word root of log measure at most $\frac12\ln W$, again by Jensen and Parseval. Every conjugate of $\beta$ avoids the disk $|z-1|\le1/2$ since every conjugate of $\alpha$ is in the signed-root annulus. Their common degree is bounded in terms of $W$ alone. Otherwise $\beta$ would have Weil height tending to zero and unbounded degree, contradicting circle equidistribution because the disk contains an open arc of the unit circle. This applies also to roots of unity of unbounded degree. With bounded degree and bounded measure only finitely many $\beta$ occur, hence finitely many pairs $(\alpha,\beta)$.

Any torsion coordinate in this finite list has bounded order at reduction and is excluded at sufficiently large primes. For each fixed remaining unit $z$, some conjugate has modulus greater than one. Choose a fixed stride $j$ raising that modulus to at least two, making the binary sums on powers of $z^j$ all distinct. In the first $\lfloor bn\rfloor$ sites these equalities and inequalities transfer to every reducing prime when the constant $b>0$ satisfies $b\ln M(z)<\ln2$, since each nonzero signed difference has log absolute norm at most $(\deg z)\ln(n+1)+bn\ln M(z)<\ln p$ eventually. The original list contains at least $\lfloor bn/j\rfloor$ such dissociated sites, taking $b\le1$. Minimize the resulting positive rate over the finite list and include the finitely many small eligible primes by decreasing the constant. This proves the both-coordinate assertion. [Earlier projective estimates on density-one primes and the large-shift all-prime resultant](../2026-12-15/binary-growth-from-one-projective-image-of-a-fractional-power.md)
