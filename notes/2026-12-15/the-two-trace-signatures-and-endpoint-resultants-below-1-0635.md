# The two trace signatures and endpoint resultants below 1.0635

Let $P$ be the minimal polynomial of a nontorsion unit $\alpha$ of degree 56, with $M(\alpha)\le2127/2000=1.0635$. Its roots are stable under taking powers in the sense that no quotient of different roots is a root of unity. Indeed a smaller stable degree would give the same measure in degree at most 28, contradicting the low-degree census. Write $P(X)=X^{28}Q(X+X^{-1})$, $\beta=\alpha+\alpha^{-1}$, $F=\mathbb Q(\beta)$, $L=\mathbb Q(\alpha)$ and $I=[\mathcal O_F:\mathbb Z[\beta]]$. Then $F$ has ordinary class number one, $\mathcal O_L=\mathcal O_F[\alpha]$, and exactly two possibilities remain.

* One root expands. After reflection if necessary this root is a Salem number. The field $F$ is totally real, $I=1$, and the signed pair $(Q(2),Q(-2))$ is $(-1,p)$ or $(-p,1)$ for a prime $p\equiv3\pmod4$ below 140.
* A nonreal conjugate pair consists of the only expanding roots. The trace field $F$ has one conjugate pair of nonreal embeddings. Either $Q(2)=Q(-2)=1$ and $I\le3$, or $I=1$ and the unordered pair of endpoint values is $`\{1,p\}`$ for a prime $p\equiv1\pmod4$ below 140.

In the prime cases $L/F$ has relative discriminant of absolute norm $p$. With both endpoints one, $L/F$ is unramified at every finite prime. This reduces the next degree-56 bound to Salem and complex Salem numbers with specified integral orders. The existence of a degree-56 example below this threshold remains open. [Unconditional degree-56 lower bound and class-product descent](a-degree-56-measure-bound-from-weighted-confluent-rows.md) · [Exact certificate](verify_degree_56_trace_endpoints.py)

## Grouping just the real expanding roots

Use the same powers and multiplicities as in the weighted-row proof, with $d=56$, $N=d\sum m_j$, $U=\sum j m_j$, $C=2NU$ and $V=\sum m_j^2$. Use the symmetric normalized squared row weights with raw logarithms $-5y_l^2-9y_l^8-21y_l^{32}$, where $y_l=(2l+1-N)/N$. Put $h=\ln(2127/2000)$. Denote the previous neutral-volume correction by $E$, the Poitou lower bound for the trace log root discriminant by $\delta$, and the paired saving at a general positive log radius $t$ by $f(t)$. If there are $k$ expanding roots and $c$ nonreal trace pairs, then $s=k-2c$ of the expanding roots are real. [Scalar comparison and correction](a-degree-56-measure-bound-from-weighted-confluent-rows.md#two-or-more-expanding-roots)

For a real expanding root, combine the two nodes at power one as before and group the twelve signed prime powers with $j>1$ into one volume. All the powers have the same angle. In the log squared volume of the latter group separate the term

~~~math
              D(t)=2\sum_{a\lt b}m_am_b\ln\bigl(2\sinh((b-a)t/2)\bigr),
~~~

where $a,b$ range over both signs of $5,7,11,13,17,19$, with the prescribed multiplicities on both signs. The exponential prefactors cancel by symmetry. The residual log squared volume $J(t)$ is convex, with limiting value $\ell^w_{\sum_a m_a}$ at zero. The Schur formula shows that $J'(t)\le2N\sum_{j>1}j m_j$ because the exponent of each Schur variable is at most $N-\sum_a m_a$. Thus $2Nt\sum_{j>1}jm_j-J(t)$ is increasing. The endpoint and convexity assertions use only the positivity of the weights in Cauchy–Binet. [Real-group Vandermonde and Schur formula](a-degree-56-measure-bound-from-weighted-confluent-rows.md#one-expanding-root)

The verifier evaluates $J$ at the same seven knots between zero and $h$. On a cell it uses the chord at the left endpoint in the increasing term and subtracts $D$ at the right endpoint. Adding the separate power-one saving and taking the larger of this estimate and the old estimate gives a lower bound for the full saving $f_R(t)$ at a real root. Let $m_R$ and $m_C$ be certified lower bounds on $f_R(t)/C-bt$ and $f(t)/C-bt$ throughout $0<t\le h$. The assumption $H=\ln M\le h$ requires

~~~math
                        h\ge B(\delta)+E+bh+s m_R+2c m_C.             \tag{1}
~~~

Indeed the tilted terms sum to $bH$ and $b<1$. The verifier uses $b=0.46$ for $k=1$, $b=0.042$ for $2\le k\le4$, and zero for larger $k$. It checks every cell at each signature. Only $(k,c)=(1,0),(2,1)$ survive. Even for these two, adding $V\ln(140)/C$ to the right side would exclude them.

## The arithmetic left after the archimedean comparison

For a positive power $j$ in the profile let $P_j,Q_j$ be the minimal polynomials of $\alpha^j$ and $\beta_j=\alpha^j+\alpha^{-j}$. Both fields are preserved, since conjugates of $\alpha^j$ remain distinct and two trace values agree only for reciprocal nodes. Set $A=|Q(2)Q(-2)|$. Factoring $P_j$ into its reciprocal quadratics gives

~~~math
 |\mathrm{disc}(P_j)|=|\mathrm{disc}(Q_j)|^2
                       |N_{F/\mathbb Q}(\beta_j^2-4)|
                 \ge |\mathrm{disc}(F)|^2 I^4 A.
~~~

Indeed $\beta_j\in\mathbb Z[\beta]$ by the Chebyshev recurrence. Moreover $(\alpha^j-\alpha^{-j})/(\alpha-\alpha^{-1})$ is an integral polynomial in $\beta$ and is nonzero. The discriminant identity follows because two monic reciprocal quadratics at distinct trace values have resultant equal to the square of the trace difference. Every slope therefore improves (1), in total, by $V\ln(I^4A)/C$. This proves $I^4A<140$.

If the ordinary class number of $F$ were greater than one, its Hilbert class field would have degree at least 56 over $\mathbb Q$, the same real-embedding fraction and the same root discriminant. In Poitou's bound at $y=7/25$ this improves $\delta$ by at least $6\pi/(5\cdot28\sqrt y)$, since the only degree-dependent term is $-12\pi/(5[F:\mathbb Q]\sqrt y)$. The resulting gain $dV/C$ times that increment already excludes both surviving signatures. Here the ordinary Hilbert class field splits every real place. [Poitou, equation (26)](https://www.numdam.org/article/SDPP_1976-1977__18_1_A6_0.pdf#page=16) · [Hilbert class field and real places](https://www.jmilne.org/math/CourseNotes/CFT.pdf)

There is a further cost whenever a prime $p$ divides a nonzero endpoint value $Q(a)$, $a=2,-2$. If $p\nmid I$, reduction at $a$ supplies a prime of $F$ of norm $p$ by the factorization theorem for primes in a monogenic order. If instead $p$ divides $Q(a)$ just once, the same conclusion follows from the norm of the integral ideal $(\beta-a)$. Distinct endpoint residues modulo $p$ give distinct prime ideals, since a prime containing both $\beta-2$ and $\beta+2$ lies above two. Let $n_p$ count the distinct primes established in this way. Keep the first eight positive prime-power terms of Poitou's unconditional formula, setting

~~~math
 L(p)=\frac{4\ln p}{28}\sum_{m=1}^8
      \frac{\big[3(\sin z-z\cos z)/z^3\big]^2}{1+p^m},
      \qquad z=m\sqrt{7/25}\ln p .
~~~

The bound for the trace log root discriminant increases by $\sum_p n_p L(p)$. Therefore $I^4 A\exp(56\sum_p n_p L(p))<140$. [Poitou, unconditional prime-ideal terms in (8)](https://www.numdam.org/article/SDPP_1976-1977__18_1_A6_0.pdf#page=9)

Finally, $Q(2)\equiv Q(-2)\bmod4$. With one real expanding root, reflect it to be positive, so that $Q(2)<0<Q(-2)$. With just one expanding complex pair both endpoint values are positive. Enumerating the endpoint integers and $1\le I\le3$ in the last inequality leaves only the unit and prime cases stated above. In both cases $(\beta^2-4)$ is squarefree as an ideal because its absolute norm is one or a rational prime. Since it is the relative discriminant of the basis $1,\alpha$, the relative index is trivial and the final discriminant assertions follow.
