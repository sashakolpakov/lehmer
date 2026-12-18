# Prime strides with full-width binary growth at every very slow prime

For an odd prime $p$, put $n=\lceil\log_2p\rceil$. Write $Y_n(y)$ for the number of distinct sums of subsets of $1,y,\ldots,y^{n-1}$ in the field containing $y$. All logarithms below are natural. Fix $\kappa=(\ln 2)/8$, and put

~~~math
 I(v)=\ln2-\mathcal H\!\left(\frac{1-\sqrt{1-e^{-2v}}}{2}\right),\qquad
 \mathcal H(t)=-t\ln t-(1-t)\ln(1-t).
~~~

**Theorem.** Let $x\in\mathbb F_p^\times$ have order at least $n$, and write $g=(\ln Y_n(x))/n$. If $g\le\kappa/(32\ln n)$, then at every sufficiently large such prime there is a real $R$ with

~~~math
 16\ln n\le R\ll\left(\frac{\ln n}{\ln\ln n}\right)^3
~~~

such that at least three quarters of the primes $q\in[R,2R]$ satisfy $Y_n(x^q)\ge\exp(nI(\kappa))$. The width is $n$ throughout. The interval may depend on $x$. The earlier prime-stride estimate permits an exceptional set of primes and uses a common interval in each dyad. [Earlier simultaneous estimate](../2026-12-12/which-prime-strides-can-keep-the-original-binary-word-slow.md)

## Preserving the binary partition

The all-prime inverse at $x$ supplies a monic irreducible polynomial $P$, with $P(x)=0\bmod p$, of a nontorsion unit $\alpha$. Write $d=\deg P$ and $H=\ln M(P)$, with $M$ denoting Mahler measure. Uniformly as $g\to0$, it gives $H\le 2g$ and $d/n\le 2g/\ln(1/g)$. For the theorem's range this implies $d\ln n=o(n)$. Take $R=\kappa/H$. The lower bound on $R$ is immediate. The upper bound follows from Dobrowolski's lower bound $H\gg(\ln\ln d/\ln d)^3$ for large $d$, since $d\le n$ and this function is eventually decreasing. Bounded degrees satisfy a fixed positive lower bound for $H$ by finiteness. [Marked inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Dobrowolski's measure bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

For any integer $q\in[R,2R]$, let $P_q$ be the minimal polynomial of $\alpha^q$. The evaluation map $\mathbb Z[\alpha]\to\mathbb F_p$ at $x$ gives $P_q(x^q)=0\bmod p$. Also $\deg P_q\le d$ and $H_q=\ln M(P_q)\le qH\le2\kappa$ by the height identity. Suppose two binary words agree at $x^q$ and have difference polynomial $W$. Its coefficient length is at most $n$ and its degree is at most $n-1$. If $W(\alpha^q)\ne0$, its norm from $\mathbb Q(\alpha^q)$ is a nonzero integer divisible by $p$. Yet

~~~math
 \ln|N(W(\alpha^q))|\le d\ln n+(n-1)H_q
           \le o(n)+2\kappa n<\ln p.
~~~

Thus **every** pair of words has the same equality test at $x^q$ and $\alpha^q$. In particular $Y_n(x^q)=Y_n(\alpha^q)$. For any algebraic unit $u$, the native binary estimate gives $Y_n(u)\ge\exp(n I(\ln M(u)))$ at every width. Indeed submultiplicativity bounds the finite-width rate below by the limiting rate. The function $I$ increases and $I(\kappa)>0$. [Native binary estimate, equations (1) and (6a)](../2026-12-11/when-all-strides-follow-the-original-growth-rate-on-the-same-binary-word.md#the-native-rate-on-an-arbitrary-set-of-sites)

## Counting the prime strides that preserve degree

For $K=\mathbb Q(\alpha)$ let $w=|\mu(K)|$, $L=\mathbb Q(\mu_w)$ and $b=[K:L]$. Every prime $q$ at which $\mathbb Q(\alpha^q)\ne K$ divides $w b$. To see this, put $B=\mathbb Q(\alpha^q)$ and $e=[K:B]\le q$. If $1<e<q$, the element $v=N_{K/B}(\alpha)$ satisfies $v^q=(\alpha^q)^e$. Bézout gives a $q$th root of $\alpha^q$ in $B$, differing from $\alpha$ by a nontrivial $q$th root of unity in $K$. If $e=q$ and $q\nmid w$, the extension $K/B$ is nonnormal, since another root of the irreducible binomial $T^q-\alpha^q$ lies outside $K$. But $BL/B$ is Galois, so prime degree forces $BL=B$ and $q\mid b$. Consequently

~~~math
 \prod_{q\,\text{losing degree}}(q-1)
       \le \prod_{q\mid w}(q-1)\prod_{q\mid b,\ q\nmid w}q
       \le \varphi(w)b=d.
~~~

At most $\ln d/\ln(R-1)$ primes in the interval can therefore lose degree. The prime number theorem gives $(1+o(1))R/\ln R$ primes there. Since $d\le n$ and $R\ge16\ln n$, at most a quarter lose degree for large $p$. Each remaining prime has $H_q=qH\ge\kappa$, proving the assertion. [Degree bound for generators of a field](../2026-12-12/which-prime-strides-can-keep-the-original-binary-word-slow.md#a-degree-bound-shared-by-all-generators-of-one-number-field)

## After removing a substitution power

There is a larger range for an associated block of strides. Let $m$ be the gcd of the positive exponents of $P$, put $\beta=\alpha^m$, and fix a positive integer $a$. If $g\le\kappa\ln\ln n/(8\ln n)$, set $u=\ln M(\beta^a)$ and $R_a=\kappa/u$. Then a fraction $1-o(1)$ of the primes $q\in[R_a,2R_a]$ satisfy

~~~math
              Y_n(x^{maq})=Y_n(\beta^{aq})\ge\exp(n I(\kappa)).
~~~

Indeed $P(T)=V(T^m)$ with $V$ irreducible of exponent gcd one. Thus $\beta$ has degree $d/m$ and $\ln M(\beta)=H$, whence $0<u\le aH$. Here $d\ln n\le (\kappa/3)n$ for sufficiently large $n$ by the same marked degree estimate. The norm argument applies to all $q$ in this interval using $\ln M(\beta^{aq})\le qu\le2\kappa$ and $\deg(\beta^{aq})\le d$.

Write $K_0=\mathbb Q(\beta)$ and $w_0=|\mu(K_0)|$. If $q>a$ and $q\nmid w_0$, then $\mathbb Q(\beta^q)=K_0$. Partial degree loss is excluded by the norm argument above. Full loss of degree $q$ would make $V(T)$ the minimal polynomial of $\beta^q$ evaluated at $T^q$, contradicting its exponent gcd one. Now $[K_0:\mathbb Q(\beta^{aq})]\le a$ by adjoining $\beta^q$, an $a$th root of $\beta^{aq}$. Hence $[\mathbb Q(\beta^a):\mathbb Q(\beta^{aq})]\le a<q$ and partial loss is again excluded. It follows that $\ln M(\beta^{aq})=qu$.

The relative height bound over the abelian field $\mathbb Q(\mu_{w_0})$ gives $\varphi(w_0)\ll(\ln(2n))^4$, since $\deg\beta\le n$ and $\ln M(\beta)\le1$. As $w_0\le2\varphi(w_0)^2$, the number of primes dividing $w_0$ in the interval is $O(\ln\ln n/\ln R_a)$. For fixed $a$ we have $R_a\gg_a\ln n/\ln\ln n$, so these account for an $o(1)$ fraction of its primes. The conclusion supplies positive growth after powering. The starting exponent $g$ can still tend to zero in these implications. [Relative height estimate and torsion bound](../2026-12-17/ordinary-subset-sums-in-arbitrarily-translated-subgroups-below-square-root-order.md) · [Amoroso and Delsinne, Theorem 1.3](https://iris.unito.it/retrieve/2342a197-c1ea-4cca-9494-25db736adef5/RelativoII16.pdf#page=3)
