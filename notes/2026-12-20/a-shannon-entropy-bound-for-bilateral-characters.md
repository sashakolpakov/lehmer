# A Shannon entropy bound for bilateral characters

A single nontrivial character whose two tails tend to one can separate **all distinct readings** of a bounded digit alphabet. The separation is on a window longer than the word by a constant depending on the character and alphabet. Consequently a Fourier bias on this orbit costs Shannon entropy at a rate independent of any spacing between translates.

## The bounds

Let $\beta$ be a nontorsion algebraic unit with monic minimal polynomial $P$, degree $d$ and $H=\ln M(P)>0$. Write $O=\mathbb Z[\beta]=\mathbb Z[\beta,\beta^{-1}]$. For Haar probability on the characters of the additive group of $O$ put

~~~math
 B_N(t)=\int \exp\left(t\sum_{j=0}^{N-1}\Re\chi(\beta^j)\right)d\chi,
 \qquad
 \mathcal P(t)=\lim_{N\to\infty}\frac{\ln B_N(t)}N,
 \qquad \omega=\mathcal P(H)/H.
~~~

The limit for $t\ge0$ equals the supremum by supermultiplicativity. Indeed each exponential has nonnegative Fourier coefficients, and zero frequencies on two adjacent blocks give contributions to the zero frequency on their union. The [limiting pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $\omega\to0$ as $H\to0$.

Call a unit hyperbolic if it has no conjugate on the unit circle. Take a nontrivial character $\psi$ with $z_j=\psi(\beta^j)\to1$ at both ends of $\mathbb Z$. Such a character is called homoclinic. Put

~~~math
 E(\psi)=\sum_{j\in\mathbb Z}(1-\Re z_j).
~~~

For an integer digit $X$ with $\mathbb E|X|<\infty$ let $X_j$ be independent copies. Use natural logarithms and write

~~~math
 Y_N=\sum_{j=0}^{N-1} X_j\beta^j,
 \qquad h_X=\lim_{N\to\infty}\frac{\mathsf H(Y_N)}N,
 \qquad m_X(\psi)=\left|\prod_{j\in\mathbb Z}\mathbb E z_j^{X}\right|.
~~~

The entropy rate exists by subadditivity. Finite first moment implies finite digit entropy by comparison with a probability proportional to $e^{-|k|}$ on the integers. We justify convergence of the product below.

**Theorem.** For every such character and every $t\ge0$,

~~~math
 \boxed{\displaystyle H-h_X\ \ge\ t\,m_X(\psi)-\mathcal P(t).}          \tag{1}
~~~

In particular,

~~~math
 \boxed{\displaystyle H E(\psi)\ \ge\ 2\ln\frac1{2\omega}.}            \tag{2}
~~~

For every integral Laurent polynomial $C$ not divisible by $P$,

~~~math
 \boxed{\displaystyle
 H\int_{\mathbb T}\left|\frac C P\right|^2
      \ \ge\ \frac1{\pi^2}\ln\frac1{2\omega}.}                       \tag{3}
~~~

The circle measure is normalized. With a root on the unit circle the integral in (3) is infinite and there is no nontrivial homoclinic character. When all roots are off the circle, (2) gives twice the leading logarithm obtained by taking the bilateral limit of the [finite first-defect bound](the-cost-of-a-first-defect-in-a-finite-character.md#a-logarithmic-range-for-the-real-recurrence). The finite result also applies in the presence of neutral roots.

For a fair bit $X$ put $z_j=e^{2\pi\mathrm i a_j}$ with $a_j$ in centered turns. Uniformly over the characters as $H\to0$,

~~~math
 \boxed{\displaystyle
 H-h_X\ \ge\ (1-o(1))\prod_{j\in\mathbb Z}\cos^2(\pi a_j).}            \tag{4}
~~~

This bounds a Shannon entropy deficit. It also lower bounds the deficit in collision entropy since collision entropy is at most Shannon entropy. The [separated translates construction](../2026-12-12/how-the-deficit-in-ordinary-collision-growth-forces-bulk-fourier-energy.md#strict-deficit-at-a-fixed-unit-with-no-neutral-conjugate) gives a lower bound for the latter at a fixed hyperbolic unit with a spacing factor.

## The bilateral recurrence

Write $`(Sa)_j=a_{j+1}`$ for the forward shift. The centered turns of a homoclinic character satisfy $a_j\to0$ at both ends and $P(S)a\in\mathbb Z^{\mathbb Z}$. Thus this last sequence has finite support. On the two tails the homogeneous recurrence expresses $a_j$ as a sum of exponentials in the distinct roots of $P$. On the positive tail only roots of modulus below one contribute, since applying the inverse Vandermonde matrix to $d$ consecutive values shows that each exponential tends to zero. On the negative tail only roots of modulus above one contribute. In particular $a\in\ell^1$ and $\sum_j|1-z_j|<\infty$. This proves convergence of the product in (1) since $`|1-\mathbb E z_j^X|\le \mathbb E|X|\,|1-z_j|`$. Zero factors are allowed.

With the convention $A(T)=\sum_j a_j T^{-j}$ the recurrence says $P(T)A(T)=C(T)$ for an integral Laurent polynomial $C$. A zero of $P$ on the circle would force $C$ to vanish there. Irreducibility and monicity then give $P\mid C$ integrally, making $A$ an integral Laurent polynomial. Its centered integer coefficients would all be zero, contrary to the hypothesis. In the absence of circle roots, every $C$ as in (3) conversely gives exponentially decaying real coefficients of $C/P$ in an annulus about the circle. Calling these coefficients $b_j$ in the same convention, we have $P(S)b$ integral. Hence $\beta^j\mapsto e^{2\pi\mathrm i b_j}$ defines an additive character, since the Laurent relations of $\beta$ are precisely the multiples of $P$. The character is nontrivial, since an integer sequence tending to zero has finite support and would give $P\mid C$.

For a nontrivial homoclinic $\psi$ we also have

~~~math
  \psi(y\beta^j)=1\ \text{for every }j\in\mathbb Z
                         \quad\Longrightarrow\quad y=0
                                      \qquad(y\in O).                  \tag{5}
~~~

Indeed if $y\ne0$, the ideal $yO$ has finite index in $O$ by the nonzero determinant of multiplication. A character trivial on that ideal takes values in a finite group. Since $z_j\to1$, it would be one on $d$ consecutive powers, an integral basis of $O$, and hence trivial.

## Separating all readings on one window

First suppose $|X|\le L$ for some integer $L$. Choose $0<\delta<1/4$ with $`\delta\|P\|_1<1`$, using the sum of absolute coefficients. Choose an integer $K$ so that $2L\sum_{|j|>K}|a_j|<\delta$. For each reading $y$ consider the character $\chi_y(v)=\psi(yv)$. For distinct readings $y,y'$ their ratio has a turn of magnitude at least $\delta$ somewhere on the window

~~~math
                  -N+1-K\le j\le K .
~~~

In fact, off this window the ratio at $\beta^j$ has turn of magnitude less than $\delta$, by the digit bound and the choice of $K$. If the same held on the window then the centered turns of the ratio would solve $P(S)b=0$ exactly, since the integral left side has magnitude below one everywhere. A bilateral solution tending to zero at both ends is zero, by the same Vandermonde argument. This contradicts (5).

Fix $0<r<\delta/3$. About each $\chi_y$ take the set of characters differing by less than $r$ turns at each position of the window. These sets are disjoint and each has Haar measure at least

~~~math
                          c_{P,r} e^{-(N+2K)H}.                        \tag{6}
~~~

To see this, translate to the identity and shift the window to start at zero, using that multiplication by $\beta$ is an automorphism. The dual torus is the space of real linear functionals on $O\otimes\mathbb R$ modulo those integral on $O$. In embedding coordinates, use the functionals $v\mapsto\sum_\sigma c_\sigma\sigma(v)$ with conjugate coefficients at conjugate embeddings. They parametrize the space by the invertible embedding matrix. For each embedding impose

~~~math
          |c_\sigma|\le c\max(1,|\sigma\beta|)^{-(N+2K)}.
~~~

For $c$ small in terms of $P,r$ the box projects injectively modulo the lattice and its readings have magnitude below $r$ on the shifted window. Its volume in real dimension $d$ is a constant times $e^{-(N+2K)H}$, counting the two real coordinates at a complex pair. This proves (6).

## The entropy inequality

Choose a scalar $\gamma$ of modulus one making $\gamma\prod_j\mathbb E z_j^X$ real and nonnegative. Define

~~~math
        A_N(\chi)=\sum_{i=0}^{N-1}\Re\big(\gamma\chi(\beta^{-i})\big).
~~~

Then $\mathbb E A_N(\chi_{Y_N})/N\to m_X(\psi)$. The expectation of the complex character in the $`i`$th term before the rotation is $\prod_{j=-i}^{N-1-i}\mathbb E z_j^X$, which tends to the bilateral product uniformly as both distances to the ends tend to infinity.

The Haar integral of $e^{t A_N}$ is at most $B_N(t)$. Shifting the block of powers makes it the usual forward block. In the absolutely convergent Fourier expansion of each factor the rotation only changes the phases of the coefficients. Dropping those phases bounds the integral by the unrotated one. On each set in (6) the change in $A_N$ from its value at the center is at most $2\pi rN$. Therefore

~~~math
 \begin{aligned}
 \ln B_N(t)
 &\ge \ln c_{P,r}-(N+2K)H-2\pi rtN
       +\ln\sum_{y\in\mathop{\mathrm{supp}}Y_N}e^{t A_N(\chi_y)}
 \\ &\ge \ln c_{P,r}-(N+2K)H-2\pi rtN
       +\mathsf H(Y_N)+t\mathbb E A_N(\chi_{Y_N}).
 \end{aligned}
~~~

The last step is Jensen's inequality with the actual reading probabilities. Divide by $N$, let $N\to\infty$ at the fixed unit, character and alphabet, then let $r\downarrow0$. This gives (1) for bounded digits.

For general integrable $X$ put $X^{(L)}=X\mathbf 1_{|X|\le L}$. Coupling the two digit sequences shows $|h_X-h_{X^{(L)}}|\le\mathsf H(X-X^{(L)})$, since the vector of differences converts either reading to the other. This last entropy tends to zero by finiteness of the digit entropy. The product changes by at most $\mathbb E|X-X^{(L)}|\sum_j |1-z_j|$ by telescoping. This completes (1).

## Choosing a Poisson digit

For $u>0$ take a Poisson digit of mean $u/2$. Its bias in (1) is $e^{-uE(\psi)/2}$. For an independent copy $Y_N'$ Fourier inversion gives

~~~math
                \Pr(Y_N=Y_N')=e^{-uN}B_N(u),
~~~

because the difference digit has characteristic function $\exp(u(\cos y-1))$ at angle $y$. Shannon entropy dominates the negative log collision probability by Jensen. Hence $h_X\ge u-\mathcal P(u)$, giving for all $u,t>0$

~~~math
        t e^{-uE(\psi)/2}\le H-u+\mathcal P(u)+\mathcal P(t).           \tag{7}
~~~

Setting $u=t=H$ proves (2). For the character from $C/P$, Parseval gives $E(\psi)\le 2\pi^2\sum_j b_j^2=2\pi^2\int_{\mathbb T}|C/P|^2$, proving (3).

## The small positive pressure and the fair bit

For every fixed $\epsilon>0$ we claim, uniformly as $H\to0$,

~~~math
             \mathcal P(t)=t^2/4+o(t^2)
                            \qquad(0\lt t\le H^{1+\epsilon}).              \tag{8}
~~~

Write $y_j$ for the argument of $\chi(\beta^j)$ in radians and $c_j=\cos y_j$. We use the [two all-orders bounds](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#the-estimates) with multiplicity one. In the indicated range they imply

~~~math
         \mathcal P(2t)=O(t^2),\qquad
         0\le \frac1N\ln\int\prod_{j=0}^{N-1}(1+t c_j)\,d\chi
                                    =o(t^2)                            \tag{9}
~~~

uniformly in $N$. Indeed the integral here is the signed return polynomial at $t/2$. With $\lambda=t/H$ the second bound there is a constant times $H\exp(-c/(\lambda^2\ln(e/\lambda)))+H^2\lambda^3$. The exponential beats every fixed power of $\lambda$, and $1/H\le\lambda^{-1/\epsilon}$. The same reasoning at $2\lambda$ gives the first estimate of (9).

Let

~~~math
 R_N(s)=\frac1N\ln\int
       \prod_{j=0}^{N-1}(1+t c_j)
            \exp\left(s\sum_{j=0}^{N-1}\cos(2y_j)\right)d\chi .
~~~

This is convex. Using $1+t c_j\le e^{t c_j}$ and Cauchy–Schwarz gives $R_N(t)\le\mathcal P(2t)$ since doubling preserves Haar measure on a torus. Interpolating between zero and $t$ therefore gives $R_N(t^2/4)\le o(t^2)+O(t^3)$. The uniform expansion

~~~math
 t\cos y=\ln(1+t\cos y)+t^2/4+(t^2/4)\cos(2y)+O(t^3)
~~~

gives the upper bound in (8). For the lower bound take the constant Fourier term in each exponential factor. Its value is $1+t^2/4+O(t^4)$, and all other contributions to the integral are nonnegative.

For a fair bit, $m=m_X(\psi)=\prod_j|\cos(\pi a_j)|$. Since $\cos^2(\pi a_j)=1-(1-\Re z_j)/2$ we have $m\le e^{-E(\psi)/4}$. By (2) and $\omega\to0$, $2m\le H^2$ for all sufficiently small $H$. When $m>0$ take $t=2m$ in (1) and use (8) to obtain (4). When $m=0$ take $t=0$.

Every fixed hyperbolic unit has a character for which $m>0$. For clarity, use the Laurent coefficients of $D/P$ with $D$ a positive integer clearing the algebraic denominators of all $1/P'(z)$ at the roots. Partial fractions expand $1/(T-z)$ on the unit circle in powers of $T$ or $T^{-1}$ with coefficients signed integral powers of the unit $z$. Thus all coefficients of $D/P$ are algebraic integers. None is a nonintegral half-integer, and their exponential decay ensures a positive product. The resulting character is nontrivial by $P\nmid D$.

At every fixed hyperbolic unit, (1) gives a strict fair-bit deficit for this character, since $\mathcal P(t)=O_P(t^2)$ as $t\downarrow0$. To see this choose an integer $q$ such that a conjugate of $\beta^q$ has modulus above two, and split the positions into residue classes modulo $q$. Each class then has no nonzero signed return by dominance of its largest power at that embedding. Hölder over the $q$ classes bounds the normalized log integral by $O_q(t^2)$, using $e^{qt\cos y}\le(1+qt\cos y)e^{O(q^2 t^2)}$ and integrating the product of the linear factors on each class.

## What would imply a gap

For hyperbolic $P$, define $J(P)$ as the infimum of $\int_{\mathbb T}|C/P|^2$ over the integral Laurent numerators in (3). Taking the centered turns for the converse comparison gives

~~~math
         8J(P)\le\inf_{\psi} E(\psi)\le 2\pi^2 J(P),
~~~

where the infimum is over nontrivial homoclinic characters. The lower bound uses $1-\cos(2\pi a)\ge8a^2$ for $|a|\le1/2$. The numerator from the centered turns cannot be divisible by $P$ by the bilateral recurrence argument.

By (3), $H J(P)\to\infty$ on any sequence of hyperbolic units with $H\to0$. Thus a uniform upper bound $J(P)\le C_0/H$ on that class for sufficiently small $H$ would exclude such a sequence. The argument supplies no such numerator. It also leaves units with a neutral conjugate untreated, including Salem numbers.
