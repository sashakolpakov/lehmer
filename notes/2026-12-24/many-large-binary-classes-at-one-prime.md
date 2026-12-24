# Many large binary classes at one prime

## A lower bound at every sufficiently large bit length

Write $X=2^n$, $J=\ln n$, $L=\ln J$. At a prime $p$ in $(X/2,X)$, two multipliers are in the same class through width $w$ if they give the same partition of all binary words of width $w$ by equality of readings. Read the digits in increasing powers starting at one. Padding with zeros includes all shorter widths. Write $`A_n(x)`$ for the set of readings through width $n$.

Assume [uniform exponential growth of ordinary binary subset sums](a-binary-collision-test-on-larger-composite-cosets.md#returning-to-binary-words) fails. Fix $`0<\lambda\le1`$. At every sufficiently large length there are

~~~math
                   \gg \frac{X J^{79/20}}{n^{1+2\lambda}}             \tag{1}
~~~

distinct primes, at **each** of which the following holds simultaneously for $1/L\le\theta\le 1-1/L$. Put $G=n^{\lambda\theta}$ and $\mathcal H(t)=-t\ln t-(1-t)\ln(1-t)$. There are at least

~~~math
     \boxed{\displaystyle
       n\exp\left((\lambda-o(1))\mathcal H(\theta)\frac{J}{L}\right)} \tag{2}
~~~

distinct multipliers in classes of sizes between $G$ and $5\ell G$, for a common integer $\ell\le J^{1/10}$. There are at least $1/(5G)$ times the count in (2) **different classes** represented. The little-oh is uniform in $\theta$.

All selected multipliers are squares. At the same prime there is a single $b$ of order above $\sqrt p/n^2$ such that every selected $x$ satisfies

~~~math
             x^t=b,\qquad n/(2J^2)\lt t\le n/J^2 .
~~~

For one common $r\le n^\lambda/J^2$ we have $r\mid p-1$, $g=\gcd(t,p-1)\mid r$ and $`G\le g<5G`$. All $g$ solutions to each selected equation are used. At $b$ two distinct binary words of width $\ell+1$ agree. The first collision at each selected $x$ has width exactly $t\ell+1$.

There are two choices of width.

* For any fixed $C\ge1$ one can use $w=\lceil Cn\rceil$ with $\ell$ fixed independently of $n$.
* Given any $h(n)\to\infty$ with $h(n)\le J^{1/10}$, one can take $\ell\le h(n)$ and $w/n\to\infty$. In this version $`\ln|A_n(x)|/n\to0`$ uniformly on all the selected multipliers.

For $\theta=1/2$ the exponent coefficient in (2) is $\lambda\ln 2-o(1)$. For $\theta=1-1/L$ the classes have size $n^{\lambda-o(1)}$ and the lower bound is $n\exp((\lambda-o(1))J\ln L/L^2)$. In particular $\lambda=1$ gives both sizes at the same primes, with more primes than the [permitted discards (1)](a-binary-collision-test-on-larger-composite-cosets.md#a-question-about-two-ordinary-words).

## Choosing the common unit

Use a nontorsion algebraic unit $\alpha$ of degree $d\le J^{1/20}$ with $`H=\ln M(\alpha)<(\ln 2)/2`$ such that $\alpha$ is no $q$-th power in $\mathbb Q(\alpha)$ for any prime $q$. Let $P$ be its monic minimal polynomial. By the [odd prime step argument](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset), $P(T^t)$ is irreducible for every odd $t$.

Let $\ell$ be the least degree of a nonzero polynomial with coefficients $-1,0,1$ vanishing at $\alpha$. We have $\ell\ll d\ln(2d)$ by pigeonholing. Indeed the [embedding box count](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset) gives at most $`(8m)^d e^{mH}<2^m`$ distinct binary readings at width $`m=\lceil C_1 d\ln(2d)\rceil`$ for a large absolute $`C_1`$.

Under failure the [function](a-binary-collision-test-on-larger-composite-cosets.md#a-quantitative-version-with-larger-digits) $V(y)$ tends to infinity. Its maximizer has $`d<y`$, $H\le\ln 2/V(y)$ and the required nonpower property, since a root in the same field would have the same degree and strictly smaller measure. For fixed $C$ choose a sufficiently large fixed $y$ giving $`H<\ln 2/(2C)`$. For the growing version choose $y=\lfloor\sqrt{h(n)}\rfloor$ so eventually $d\le J^{1/20}$, $\ell\le h(n)$ and $H\to0$. Use

~~~math
              w=\left\lfloor\frac{n\ln 2}{2H}\right\rfloor
~~~

in this version. In both cases $wH\le n(\ln 2)/2+O(1)$ and $\ln w=O(J)$ by the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution).

## A primorial with at most one deleted prime

Put $\beta=\sqrt\alpha$, $K=\mathbb Q(\beta)$ and $`b_0=[K:\mathbb Q]\le2d`$. The power basis discriminant bound gives $`\ln|\Delta_K|\ll d\ln(2d)`$ since the log measure of $\beta$ is at most $H$ by factoring $P(T^2)$.

Let $M$ be the largest product of consecutive odd primes starting with three with $\ln M\le\lambda J-J^{3/4}$. By the [prime number theorem](https://alexkontorovich.github.io/PrimeNumberTheoremAnd/blueprint/corollaries-chapter.html), the largest prime used is asymptotic to $\lambda J$ and $\ln M=\lambda J-J^{3/4}+O(L)$.

We arrange a large supply of primes with one common radical degree. Use the [conductor parameters](a-binary-collision-test-on-larger-composite-cosets.md#prime-supply-with-a-small-squarefree-part) $\mathcal Q$ of Thorner and Zaman. For $`E_*=K(\mu_M)`$ the cyclotomic ray modulus gives $`\ln\mathcal Q(E_*/K)\ll d J`$. By [their Theorems 3.1 and 3.3](https://arxiv.org/pdf/1803.02823#page=11), for a sufficiently small absolute $c>0$ there is at most one real zero of $`\zeta_{E_*}`$ above $1-c/(dJ)$. If present it is simple and belongs to a real character of $`E_*/K`$.

If the character has nontrivial finite conductor, delete one rational prime below a factor of that conductor from $M$ to give $M'$. This prime divides $M$, whereas the finite conductors for $`E'=K(\mu_{M'})`$ divide $`M'\mathcal O_K`$. Thus the exceptional character cannot factor through $E'/K$. The exceptional zero cannot persist there either, by simplicity in the product over primitive characters of $`E_*/K`$. The product for $E'/K$ uses a subset of these factors.

Otherwise take $M'=M$ and $`E'=E_*`$. For a real character of trivial finite conductor apply Theorem 3.3 to its own quadratic subextension, or to $K/K$ for the trivial character. The primitive character is unchanged and the log parameter is $O(d\ln(2d))=o(J)$. This gives distance from one at least $n^{-o(1)}$. Thus in all cases real zeros of $`\zeta_{E'}`$ have distance from one at least $n^{-o(1)}$.

Choose a surviving $`q\in\{3,5\}`$, and take $r=M'q^a$ with $a$ maximal such that

~~~math
              r\le n^\lambda/J^2 .
~~~

For $`E=K(\mu_r)`$ the extension $E/E'$ has odd degree dividing $q^a$, and $\ln\mathcal Q(E/K)\ll dJ$. Applying Theorem 3.1 again, any zero of $`\zeta_E`$ sufficiently close to one comes from a real character of $E/K$, hence of $E'/K$. This gives the same lower bound on the distance from one.

Put $F=E(\beta^{1/r})$. As in the [composite conductor estimate (5)](a-binary-collision-test-on-larger-composite-cosets.md#prime-supply-with-a-small-squarefree-part), $F/E$ is cyclic of odd degree $s\mid r$, and

~~~math
    \ln\mathcal Q(F/E)\ll d r J=o(n),\qquad [E:\mathbb Q]\le2dr=o(n).
~~~

Thus the relative errors in [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) tend to zero at $X,X/2$. Any exceptional term is negligible because it comes from $`\zeta_E`$ and the distance bound times $\ln X$ tends to infinity. Subtracting gives $\gg X/(ns)$ prime ideals of $E$ splitting completely in $F$. Discard at most $[E:\mathbb Q]\sqrt X$ ideals of higher residue degree and divide by $[E:\mathbb Q]$ for distinct primes. This gives

~~~math
             \gg\frac{X}{n d r^2}\gg\frac{X J^{79/20}}{n^{1+2\lambda}} .
~~~

At each such prime, the $r$-th roots of the reduction of $\beta$ are distinct in the prime field. Their squares give all $r$-th roots of the reduction $b$ of $\alpha$. We can require $`\mathrm{ord}_p b>\sqrt X/n^2`$ by removing $O(X/n^5)$ primes using the [norm sum for short powers](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset).

## Many divisors at each size

Let $m$ be the number of primes in $M'/q$. We have $m\sim\lambda J/L$. For each $\theta$ as in the statement, take the products $u$ of exactly $\lfloor\theta m\rfloor$ of these primes. At least half have

~~~math
                |\ln u-\theta\ln(M'/q)|\le J^{2/3}.
~~~

Indeed the mean has rounding error $O(L)$ and the variance is $O(JL)$ by summing squared log primes, since distinct selection indicators have nonpositive covariance. Apply Chebyshev. For these products $`u<G`$, and $u q^{a+1}\ge G$ since

~~~math
    \ln u=\theta(\lambda J-J^{3/4})+O(J^{2/3}),\qquad
    (a+1)\ln q=J^{3/4}+O(L)
~~~

and both $\theta$ and $1-\theta$ are at least $1/L$. Multiply $u$ by the least power of $q$ reaching $G$. This gives distinct divisors $g\mid r$ in $[G,5G)$, as the $u$ are prime to $q$. By Stirling their number is at least

~~~math
     \tfrac12\binom{m}{\lfloor\theta m\rfloor}
       =\exp\left((\lambda+o(1))\mathcal H(\theta)J/L\right)
~~~

uniformly, since even at the endpoints $m\mathcal H(\theta)\gg J\ln L/L^2$.

## Separating the classes

Put $T=n/J^2$. For every divisor $g\mid r$ with $Y=T/g\ge\exp(J/(2L))$, use primes $v\in(Y/2,Y]$ with $v\nmid p-1$. At least half the primes of each interval are usable simultaneously after a negligible deletion of $p$. Indeed if $s$ primes lie in the interval, at most

~~~math
                      X\,2^s(2/Y)^{s/2}\le X e^{-cY}
~~~

integers $`1<p<X`$ have $p-1$ divisible by at least half of them. This follows by counting multiples of each possible product, using $s\gg Y/\ln Y$. Summing over at most $r$ intervals leaves (1) unchanged. Every divisor constructed above qualifies since $\ln(T/(5G))\ge J/L-2L-\ln 5$.

For each $t=gv$ the equation $x^t=b$ has exactly $g$ solutions since $\gcd(t,p-1)=g$ and $b$ is an $r$-th power. Here $r\mid p-1$ since all the $r$-th roots of $b$ are in the field. They are squares by oddness of $t$ and the square property of $b$. Distinct choices give distinct $t$ since $g$ is recovered as the gcd. The solution sets are disjoint since the order of $b$ exceeds $T$.

Through width $w$ the binary partition at every such solution is exactly divisibility of word differences by $P(Z^t)$. For a nonzero resultant its log modulus is at most

~~~math
                wH+td\ln w\le n(\ln2)/2+o(n)<\ln p ,
~~~

and divisibility suffices by reduction. Since $P(Z^t)$ is irreducible, at a root $y$ with $y^t=\alpha$ the powers $1,y,\ldots,y^{t-1}$ form a basis over $\mathbb Q(\alpha)$. Thus a signed word vanishes there exactly when all $t$ rows vanish at $\alpha$. This proves the first collision assertion, since $t\ell+1\le T h(n)+1=o(n)$ in the growing case and likewise for fixed $\ell$.

Different $t$ therefore give different classes. Every member of the class must satisfy $`F_0(x^t)=0`$ where $`F_0`$ is a signed relation of degree $\ell$ at $\alpha$. Its reduction has at most $\ell$ roots, each admitting at most $g$ preimages. The class size is therefore between $g$ and $g\ell$.

There are $\gg T/(g J)$ choices of $v$ per $g$, contributing $\gg n/J^3$ distinct multipliers per divisor. Multiplying by the divisor count and absorbing $J^3$ into the uniform error proves (2). Each selected class contributes fewer than $5G$ of the chosen solutions, giving the claimed number of classes. Finally $`\ln |A_n(x)|\le nH+td\ln(8n)`$ by the embedding box bound at a radical. This is $o(n)$ in the growing version.
