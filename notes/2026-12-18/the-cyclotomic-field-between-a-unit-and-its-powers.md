# The cyclotomic field between a unit and its powers

Let $\alpha$ be a nontorsion algebraic unit. Let $m$ be the gcd of the positive exponents with nonzero coefficients in its minimal polynomial $P$. For a positive stride $j$, put $h=\gcd(j,m)$, $s=j/h$, $E=\mathbb Q(\alpha^j)$ and $\gamma=\alpha^h$. Let $D(s)$ be the product of the distinct primes dividing $s$, doubled if $4\mid s$, with $D(1)=1$. Then

~~~math
  [\mathbb Q(\alpha):\mathbb Q(\gamma)]=h,\qquad
  E\ \subseteq\ \mathbb Q(\gamma)\ \subseteq\ E(\mu_{D(s)}).           \tag{1}
~~~

Consequently $e_j=[\mathbb Q(\alpha):E]$ is $h$ times a divisor of $\varphi(D(s))$. If $H=\ln M(\alpha)$, the absolute logarithmic height identity gives

~~~math
       \frac{sH}{\varphi(D(s))}\ \le\ \ln M(\alpha^j)
                        =\frac{jH}{e_j}\ \le\ sH.                      \tag{2}
~~~

In particular, for **every** power of two $j$ the lower bound is at least $jH/(2\gcd(j,m))$. For strides supported on a fixed finite set of primes, the factor $\varphi(D(s))$ is bounded independently of their multiplicities.

## Proof of the containment

Write $P(T)=R(T^h)$. The polynomial $R$ is irreducible, since any factorization would give one of $P$. It is the minimal polynomial of $\gamma$ and its exponent gcd is $m/h$, coprime to $s$. Comparing degrees gives the first equality of (1).

Take $F=E(\mu_{D(s)})$ and let $k$ be the least positive integer with $\gamma^k\in F$. Since $\gamma^s\in F$, division with remainder gives $k\mid s$. We claim $T^k-\gamma^k$ is irreducible over $F$. For a prime $q\mid k$, an equality $\gamma^k=b^q$ with $b\in F$ would give $\gamma^{k/q}/b\in\mu_q\subset F$, contradicting minimality. If $4\mid k$, then $i\in F$ and $-4=(1+i)^4$. The exceptional possibility $\gamma^k=-4b^4$ in the binomial irreducibility criterion is therefore already excluded by the square test. For $k=1$ the polynomial is linear. [Vahlen–Capelli criterion, Theorem 8.2](https://arxiv.org/pdf/0904.3057#page=27)

The binomial is also irreducible over the subfield $\mathbb Q(\gamma^k)\subseteq F$. If $V$ is the minimal polynomial of $\gamma^k$ over $\mathbb Q$, then $V(T^k)$ vanishes at $\gamma$ and has degree $[\mathbb Q(\gamma):\mathbb Q]$. Thus $R(T)=V(T^k)$ and $k\mid m/h$. Since $k\mid s$, this forces $k=1$, proving (1). The Galois group of $F/E$ embeds in the group of units modulo $D(s)$, so its order divides $\varphi(D(s))$ and every intermediate extension is abelian.

There is a refinement at a place of $\mathbb Q(\gamma)$ with residue field $\mathbb F_p$, when $p\nmid s$. Put $b=\gcd(s,p-1)$. Every automorphism of $\mathbb Q(\gamma)/E$ sends $\gamma$ to $\gamma$ times an $`s`$th root of unity in $\mathbb Q(\gamma)$. Roots of unity of order prime to $p$ retain their order under reduction. Their orders here divide $b$, so $\gamma^b\in E$. Since $b\mid s$, this proves $E=\mathbb Q(\gamma^b)$. Apply (1) to $\gamma$ at stride $b$, coprime to its exponent gcd. This replaces $\varphi(D(s))$ in (2) by $\varphi(D(b))$. In particular $b=1$ recovers the exact coprime-stride formula. [Earlier degree-one-place argument](../2026-12-16/how-prime-stride-failures-determine-the-exponents-of-one-polynomial.md#the-degree-of-a-power-at-a-prime-of-residue-degree-one)

## Full-width subset sums at the original prime

Let $n=\lceil\log_2 p\rceil$. Write $Y_n(z)$ for the number of distinct subset sums of $1,z,\ldots,z^{n-1}$ in the relevant field. Fix a stride cap $U(p)\ge1$ with $U(p)=p^{o(1)}$. On a set of primes of relative density one, take **any** multiplier $x$ of order at least $n$ with $g=n^{-1}\ln Y_n(x)$ sufficiently small. The inverse theorem provides a marked $\alpha$ as above with $P(x)=0\bmod p$, $\deg P\le n$ and $H\le g+O(e^{-c/g})\le1$. For this single choice, uniformly for $1\le j\le U(p)$,

~~~math
     \frac{\ln Y_n(x^j)}n
            \ \ge\ I\!\left(\frac{jH}{h\,\varphi(D(s))}\right)-o(1),
     \qquad
     I(v)=\ln2-\mathcal H\!\left(\frac{1-\sqrt{1-e^{-2v}}}{2}\right),   \tag{3}
~~~

where $\mathcal H(t)=-t\ln t-(1-t)\ln(1-t)$ with the continuous endpoint values. The order assumption is on $x$ alone. [All-prime marked inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For the transfer, on a dyad $X=2^{n-1}<p<2X$ the list of monic irreducibles of degree at most $n$ and log measure at most one has size $\exp(O(n/\ln n))$. Take the minimal polynomials of all their powered roots through the dyadic maximum of $U(p)$. At exponent $j$ each polynomial has degree at most $n$ and log measure at most $j$. Hence the sum of degrees and log measures over the powered list is $X^{o(1)}$. This is the hypothesis of the full-width representative-word estimate. It gives $\ln Y_n(x^j)\ge\ln Y_n(\alpha^j)-o(n)$ simultaneously at every reduction root of the list. The native word satisfies $n^{-1}\ln Y_n(\alpha^j)\ge I(\ln M(\alpha^j))$ at every width. The function $I$ is increasing and tends to $\ln2$. Together with (2) this proves (3). [Bounded-measure count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [Full-width representative-word estimate, equation (2)](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#comparing-full-width-supports-at-many-polynomials-at-once) · [Powered lists at a slow multiplier](../2026-12-15/a-degree-bound-for-two-binary-words-related-by-a-growing-power.md#identifying-the-two-native-words) · [Native binary estimate, equations (1) and (6)](../2026-12-11/when-all-strides-follow-the-original-growth-rate-on-the-same-binary-word.md#the-native-rate-on-an-arbitrary-set-of-sites)

For example, fix $0<\tau<\ln2$ and choose $R>0$ with $I(R)>\tau$. Every dyadic $j\le U(p)$ with $`j\ge 2R\,2^{v_2(m)}/H`$ satisfies $Y_n(x^j)\ge e^{\tau n}$ at sufficiently large retained primes. Along any sequence where $jH/\gcd(j,m)\to\infty$ at dyadic strides in the cap, $Y_n(x^j)=p^{1-o(1)}$.

Such a stride exists within $j\le n$ when $U(p)=n$ and $g$ is sufficiently small in terms of $\tau$. Indeed $\alpha^m$ has degree $d/m$ and log measure $H$, where $d=\deg P$. Its reciprocal polynomial has constant term one. Dimitrov's disk bound gives a conjugate of $\alpha^m$ of modulus at least $2^{m/(4d)}$, so $m/H\le 4d/\ln2$. Rounding the dyadic threshold upward therefore gives $j=O_\tau(d)$. The marked inverse has $d=O(ng/\ln(1/g))$. This proves the asserted cutoff. A uniform positive rate at the original multiplier remains open. [Dimitrov's disk bound](https://annals.math.princeton.edu/articles/22975) · [Marked degree bound, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
