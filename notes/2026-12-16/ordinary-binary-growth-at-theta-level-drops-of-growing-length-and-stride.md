# Ordinary binary growth at theta level drops of growing length and stride

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. For integers $m\ge4$ and $a\ge1$ put $y=x^a$. Suppose the balanced theta level-drop equation holds:
~~~math
                m\sum_{j=0}^{m-1}y^{2j}
                         =\left(\sum_{j=0}^{m-1}y^j\right)^2.           \tag{1}
~~~
Write $B=(m-1)/\gcd(m-1,2)$, $b=a(m+1)$ and $q=\ln p/\ln B$. If $b=o(q)$, the uniform binary word on the original $n$ sites has greatest endpoint probability at most $\exp[-(\ln2-o(1))q]$. Consequently it has at least $\exp[(\ln2-o(1))q]$ distinct endpoints. Both $m$ and $a$ may vary with the prime. More quantitatively, with absolute constants, for $q$ sufficiently large compared with $b$ the logarithm of the greatest endpoint probability is at most
~~~math
                       -q\ln2+O\!\left(b\ln(2+q/b)\right).             \tag{2}
~~~
For $m=5$ this recovers $p^{1-o(1)}$ endpoints. The dependence on $m$ is explicit when $m$ grows. [Fixed-length theta level-drop equation and earlier bound](binary-growth-at-a-balanced-theta-level-drop-of-any-fixed-length.md)

## Torsion and the four-term relation

Since $B\ge2$, we have $q\le n$. If $q>b$, the order assumption gives $y^m\ne1$ and $y^2\ne1$, because $am,2a<b<n$. The geometric sums in (1) then give $m(1+y^m)(1-y)=(1-y^m)(1+y)$. Thus $x$ is a root modulo $p$ of the primitive polynomial
~~~math
 R(T)=\frac{F_m(T^a)}{\gcd(m-1,2)},\qquad
 F_m(Z)=(m-1)Z^{m+1}-(m+1)Z^m+(m+1)Z-(m-1).
~~~
Here $p>2$ throughout $q>b$ and the four coefficients have common divisor $\gcd(m-1,m+1)=\gcd(m-1,2)$.

Every complex root of $F_m$ has modulus one. The function $f(u)=\sin(mu)/\sin u$ has $m-1$ distinct zeros in $(0,\pi)$, and at least $m-2$ distinct critical points between successive zeros. The derivative condition
~~~math
                m\cos(mu)\sin u=\sin(mu)\cos u
~~~
at each critical point gives the root $e^{2iu}$ of $F_m$, by inserting the exponential expressions for cosine and sine. The root $1$ has multiplicity at least three by differentiation of $F_m$ at one. This exhausts its degree. In particular all roots of $R$ lie on the unit circle, so $M(R)$ equals its leading coefficient $B$.

The only possible roots of unity of $F_m$ are $1$ and $-1$. Indeed if $e^{2iu}$ is a root of unity with $0<u<\pi$ and $u\ne\pi/2$, then $\cos u\ne0$. The derivative condition forces $\cos(mu)\ne0$ as well. It would give $\tan(mu)=m\tan u$ at the rational angle $u/\pi$, excluded by Van Cyr's theorem. Thus every cyclotomic factor of $R$ divides $T^{2a}-1$ when taken without multiplicity. None can vanish at $x$ since its order exceeds $2a$. Every irreducible factor of $R$ that vanishes at $x$ therefore has a nontorsion root whose conjugates all have modulus one. By Kronecker's theorem that root cannot be an algebraic integer. Binary words of any one length have distinct values there, since the nonzero difference of two such words has leading coefficient of magnitude one. [Van Cyr, Theorem 1](https://arxiv.org/abs/1103.5072) · [Kronecker's theorem](https://www.sciencedirect.com/science/article/pii/S0723086905000022)

## The uniform loss in passing to the prime field

Let $\Delta_j(R)$ be the Gram determinant of the coefficient vectors of $R,TR,\ldots,T^{j-1}R$. Since $R$ has four terms, for $t\le q$ the sparse determinant estimate gives
~~~math
       \ln\sqrt{\Delta_{t-1}(R)}
       \le (t-1)\ln B + C b\ln(2+q/b)
~~~
with absolute $C$. Choose $t=\lfloor q-2C b\ln(2+q/b)/\ln B\rfloor$. Increasing $C$ to at least one if needed, $b\le t\le n$ as soon as $q/b$ exceeds an absolute constant, and $\sqrt{\Delta_{t-1}(R)}\le p$. The marked-factor transfer theorem therefore gives a single irreducible factor $P$ of $R$ vanishing at $x$ such that each modular fiber of the length-$t$ binary word contains at most $\exp(C' b\ln(2+t/b))$ distinct word values at a root of $P$. At this root all words are distinct, by the preceding section, so the same bound counts words in the modular fiber itself. [Sparse Gram estimate](a-uniform-mahler-estimate-for-the-gram-determinants-of-sparse-relations.md) · [Marked-factor transfer theorem](how-many-distinct-algebraic-word-values-can-merge-in-one-prime-residue.md)

Divide by $2^t$ and use $\ln B\ge\ln2$. This yields (2) at width $t$ with an absolute implied constant. Adding the remaining independent bits cannot increase the largest endpoint probability. Its reciprocal bounds the support size from below. Finally $b\ln(2+q/b)=o(q)$ when $b=o(q)$, proving the stated asymptotic. It gives exponential growth at the original width for fixed $m$. For unbounded $m$ the exponent relative to $n$ can still tend to zero.
