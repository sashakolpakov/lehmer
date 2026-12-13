# A two-dilate expansion test on the original prime cycle

Write \(S_m(t)=\{\sum_{j=0}^{m-1} b_jt^j:b_j\in\{0,1\}\}\). Throughout, a set of primes has density zero if its count up to \(X\) is \(o(\pi(X))\). Consider the following assertion involving only prime fields.

> There exist an integer \(r\ge3\) and a real \(0<\kappa<1\) such that, outside a set of primes of density zero, **every** \(x\in\mathbb F_p^\times\) of multiplicative order \(>p^{1/3}\) satisfies
> \[
>               |A+xA|>|A|^{1+\kappa},
>          \qquad A=S_m(x^r),\quad m=\lfloor(\log_2 p)/r\rfloor .          \tag{1}
> \]

This assertion is equivalent to Lehmer's conjecture. The same is true if (1) is replaced by \(|A+xA+\cdots+x^{r-1}A|>|A|^2\) for some fixed \(r\ge3\). A proof of the latter assertion for a particular \(r\) would imply the explicit logarithmic Mahler gap \((\ln3)/r\). We give unconditional estimates for the exceptional multipliers and for accidental modular relations below. A subsequent individual-prime argument gives the stride-five inverse with threshold \(23/20\) at every sufficiently large prime. [Individual-prime bound](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md)

## From growth of the full list to two dilates

Put \(Q=A+xA+\cdots+x^{r-1}A=S_{rm}(x)\). This identity partitions the ordinary binary sites by their exponent modulo \(r\). Suppose Lehmer holds. The finite-field counting theorem gives a \(\delta>0\) such that outside a set of primes of density zero every \(x\) of order \(>p^{1/3}\) has full natural-width support of size \(>p^\delta\), for all sufficiently large \(p\). The order threshold here eventually exceeds the theorem's polylogarithmic threshold. Truncating to \(rm\) sites loses a factor at most \(2^{r+1}\), and \(|A|\le2^m\le p^{1/r}\). Choose \(r>2/\delta\). Then \(|Q|>|A|^2\). [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

Here is a direct bound that applies at each prime. Write \(K=|A+xA|/|A|\). The set \(A\) is a translate of \(-A\), by complementing all its bits. With \(L_j=\sum_{i<j}x^i A\), the Ruzsa triangle inequality gives, for finite nonempty \(X,U,V\),
\[
 |X+U+V|\le |X+U|\ |V+U-U|/|U|.
\]
Indeed apply the triangle inequality to \(X\), \(-U-V\) and the intermediate set \(-U\). Plünnecke–Ruzsa with base \(xA\) gives \(|2A-A|\le K^3|A|\). The triangle inequality with intermediate \(A\), together with the symmetry of \(A\), gives \(|A-A+xA|\le |2A-A||A+xA|/|A|\le K^4|A|\). Starting from \(L_2\), apply the displayed inequality with \(U=x^{j-1}A\), \(V=x^j A\), \(X=L_{j-1}\). We obtain
\[
                 |Q|\le |A| K^{\,4r-7}.                                  \tag{2}
\]
Thus \(|Q|>|A|^2\) implies (1) with \(\kappa=1/(4r-7)\). [Consecutive-dilate estimate, (4)](what-one-slow-doubling-determines-about-all-binary-collisions.md#chaining-consecutive-blocks)

## What a sequence of small units forces at actual primes

Let \(H=\ln M(\alpha)>0\) for a nontorsion algebraic unit. We may replace it by a unit of the same \(H\) for which all positive powers generate its field. In the set of distinct conjugates identify two if their ratio is a root of unity. Galois symmetry gives every class the same size. The products of the members of the respective classes are conjugate algebraic units. The ratio of two different products cannot be torsion, since it is the corresponding class-representative ratio raised to the class size times a root of unity. Their absolute values give the same total logarithmic Mahler measure as the original conjugates. Choose one product as the new \(\alpha\). Now \(\ln M(\alpha^r)=rH\). [Power-field reduction](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#simultaneous-power-substitutions-and-units-on-the-same-rational-line)

For a fixed such unit of degree \(d\), the norm packing bound gives \(|S_{rm}(\alpha)|\le e^{rmH}(C rm)^d\). Indeed the embedding box has coordinate radii \(rm\max(1,|\sigma\alpha|)^{rm-1}\), with each pair of complex coordinates counted twice, and a nonzero integral difference has absolute norm at least one. At the same time
\[
               \ln|S_m(\alpha^r)|\ge m I(rH),\qquad
 I(h)=v\,\operatorname{arctanh}(v)-h,\quad v=\sqrt{1-e^{-2h}} .
\]
This follows from the finite binary peak bound on the powered unit. In particular \(I(h)/h\to1\) at zero and \(2I(h)>h\) for \(0<h\le\ln3\). Alternatively the limit suffices for the equivalence. Consequently for any fixed \(r,\kappa>0\), sufficiently small \(H>0\) gives
\[
    |S_{rm}(\alpha)|<|S_m(\alpha^r)|^{1+\kappa}
                       \qquad\text{for all sufficiently large }m .         \tag{3}
\]
The square inequality already holds strictly when \(0<rH\le\ln3\). [Finite peak estimate and explicit bound at \(\ln3\)](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Take primes splitting completely in the fixed field's normal closure, a positive proportion by Chebotarev. At \(H<\ln2\), a nonzero signed difference has norm at most \((rm)^d e^{(rm-1)H}<p\) for all sufficiently large \(p\). Thus the whole binary partition survives at each marked root. For \(p\in[X,2X]\), a marked root of order at most \(p^{1/3}\) would force \(p\) to divide one of the nonzero norms of \(\alpha^j-1\), \(j\le(2X)^{1/3}\). The logarithm of the product of their absolute values is \(O_\alpha(X^{2/3})\), since each is at most \(2^d e^{jH}\). Removing those primes leaves a positive proportion in every large dyadic interval. At all remaining primes (3) contradicts (1), since \(A+xA\subseteq Q\). A failure of Lehmer supplies such a fixed small unit for each proposed \(r,\kappa\). Monic polynomials with nonunit constant and primitive nonmonic polynomials already have \(M\ge2\).

## Exceptional multipliers and exceptional primes

Fix \(r,\kappa\) as in (1). At **every** sufficiently large prime,
\[
 \#\{x\ne0: |A+xA|\le|A|^{1+\kappa}\}
 \ \le\ \frac{rm}{2^{-(1+\kappa)m}-2^{-2m}}
 \ \ll_{r,\kappa}(\ln p)p^{(1+\kappa)/r}.                               \tag{4}
\]
To prove this, sample two independent uniform binary words on the \(2m\) sites of the first two residue classes modulo \(r\). For a given \(x\), Cauchy–Schwarz bounds their collision probability below by \(1/|A+xA|\). Identical words have probability \(2^{-2m}\). Each pair of different words gives a nonzero signed polynomial of degree less than \(rm\), so the sum over \(x\) of the nonidentical collision probabilities is at most \(rm\). This proves (4). The same argument on all \(rm\) sites bounds the number failing the square test by \(rm/(2^{-2m}-2^{-rm})\). Either estimate allows one exceptional multiplier at every prime.

More can be said about the specific multipliers in (4). Outside
\[
                   X^{\,(1+\kappa+2\log_2 3)/r+o(1)}                      \tag{5}
\]
exceptional primes in \([X,2X]\), **every** failing multiplier of order \(>p^{1/3}\) has a nontorsion algebraic unit lift \(\alpha\) satisfying \(\mathbb Q(\alpha)=\mathbb Q(\alpha^r)\) and preserving both \(|A|\) and \(|A+xA|\) exactly at this same width. The exponent is below one for \(r\ge6\) and all \(0<\kappa<1\), and already for \(r=5\) and \(\kappa<4-2\log_2 3\).

Fix one of the at most two widths in a dyad. Call a marked monic irreducible factor \(D\) faithful if it divides every signed two-lane test \(G\) vanishing at \(x\). Conversely \(D\mid G\) implies \(G(x)=0\). There are at most \(3^{2m}\) tests \(G(T)=P'(T^r)+T V'(T^r)\). Let a random host \(F\) be the difference of two independent fair two-lane words as in (4). At a failing mark, the event \(F\ne0,\ F(x)=0\) has probability at least \(2^{-(1+\kappa)m}-2^{-2m}\).

For every prime admitting a failing high-order mark with no faithful factor choose one such \(x\). For a fixed nonzero realization \(F\), strip its initial powers of \(T\). At each chosen mark where \(F(x)=0\), some monic irreducible factor \(D\mid F\) is marked at \(x\) and fails faithfulness. A test \(G\) witnessing this gives a nonzero integer resultant divisible by \(p\). Its absolute value has logarithm \(O(rm\ln(2rm))\), since \(\ln M(D)\le\ln M(F)\le\ln(2m)\) and \(|G(z)|\le2m\max(1,|z|)^{rm}\). Summing over the at most \(rm\) factors of this **fixed** host and all tests gives at most \(3^{2m}(rm)^{O(1)}\) such primes. Average over the random host and divide by the preceding lower bound on its probability of a nonidentical collision at each chosen mark. Summing the two widths proves (5).

Outside that exception set choose a faithful marked factor from a signed host. Its root \(\alpha\) is a unit by the leading and trailing coefficients. It is nontorsion since a cyclotomic factor of degree \(<rm\) would force \(\operatorname{ord}_p(x)\le2(rm)^2\), by \(\varphi(k)^2\ge k/2\). The map \(A\times xA\to A+xA\) has a collision between different endpoint pairs since \(|A|\ge2\) and \(\kappa<1\). This gives a signed test \(P(T^r)-T V(T^r)\) with \(V(x^r)\ne0\). By faithfulness \(\alpha=P(\alpha^r)/V(\alpha^r)\), and the denominator is nonzero since \(D\) is marked. This proves the field equality. Faithfulness also gives the complete equality partition on both binary lanes, including either one separately. Algebraic failures of (1) survive this sieve.

## Degree and measure of the individual lift

The exact partition gives quantitative bounds from the two observed cardinalities. Write \(a=|A|\), \(K=|A+xA|/a\), \(d=[\mathbb Q(\alpha):\mathbb Q]\), and \(H=\ln M(\alpha)\) for the lift outside (5). Then
\[
 \min(d,m)\ln(3/2)\le\ln K,\qquad
 rm I(H)\le \ln a+(4r-7)\ln K.                                           \tag{6}
\]
For the first bound work at the lift. Since \(\alpha^r\) has degree \(d\), the second lane contains a rationally independent cube of dimension \(t=\min(d,m)\). Write this lane as \(V+C_t\) by reserving those generators. Thus \(|V|\ge a/2^t\). The discrete Brunn–Minkowski inequality for adding a binary cube gives
\[
        |A+V+C_t|^{1/t}\ge a^{1/t}+|V|^{1/t}\ge(3/2)a^{1/t}.
\]
Here \(A\) denotes the first native lane. For the second bound apply (2) at the lift to bound the full native support on \(rm\) sites by \(aK^{4r-7}\), and apply the finite binary peak estimate at \(\alpha\) for the lower bound on that support. Only the two observed lanes need faithful reduction. [Cube inequality, (4)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

In particular if \(K\le a^\kappa\) with \(\kappa<\log_2(3/2)\), this individual source has \(d\le\kappa m/\log_2(3/2)\). Also \(I(H)\le(1+(4r-7)\kappa)(\ln2)/r\). For instance take \(\kappa=e^{-r}\). For sufficiently large \(r\), monotonicity and the small-\(H\) expansion of \(I\) first give \(H=O(1/r)\). The uniform native binary support bound then gives \(\ln |S_{rm}(\alpha)|/(rm)\ge H-Ce^{-c/H}\). Substitution into the second argument of (6) yields the sharper necessary condition
\[
                         H\le \frac{\ln2}{r}+C'e^{-c'r}.                  \tag{7}
\]
These bounds apply to each surviving failure on the same prime. The upper degree bound still grows with \(p\) at a fixed stride. [Uniform binary support bound](../../solved-conjectures/research/lehmer-mahler-measure/feedback-signs-and-exponential-recovery-of-prescribed-factors.md)

For a concrete instance take \(r=5\), \(\kappa=1/5000\). Outside at most \(X^{0.835+o(1)}\) primes in \([X,2X]\), any \(x\) of order \(>p^{1/3}\) for which
\[
              |A+xA|\le |A|^{5001/5000},\qquad A=S_m(x^5),
\]
produces a nontorsion unit of Mahler measure **strictly below \(7/6\)**. Indeed (6) gives \(I(H)\le (5013/25000)\ln2\). At \(H=\ln(7/6)\), the first four terms of the positive expansion of \(I\) give
\[
 I(\ln(7/6))>
 \sum_{j=1}^4 \frac{(13/49)^j}{2j(2j-1)}
 =\frac{674210069}{4842432840}
 >\frac{5013}{25000}\frac{347}{500}
 >\frac{5013}{25000}\ln2 .
\]
The last comparison follows already from the degree-seven exponential partial sum at \(347/500\). Monotonicity proves the claim. At any specified prime the sufficient lifting check is finite: take the monic rational gcd of all nonzero signed two-lane returns after removing initial powers, and test its irreducible factors at \(x\bmod p\). Any marked factor of this gcd is faithful and gives the stated bound even without consulting the exceptional-prime estimate.

## The exact transition at a positive Salem or Pisot source

Fix a positive Salem or Pisot number \(1<\beta<2\), put \(b=\beta^r\) and \(A_m=S_m(b)\). At this one source, two-lane expansion has the following exact threshold, valid also along all sufficiently large reducing primes at the stated widths:
\[
 \liminf_{m\to\infty}\frac{\ln|A_m+\beta A_m|}{\ln|A_m|}>1
                          \quad\Longleftrightarrow\quad b>2.               \tag{8}
\]
Indeed the two-lane alphabet in base \(b\) is \(D=\{0,1,\beta,1+\beta\}\). Its largest consecutive real gap is one and its diameter is \(1+\beta\). If \(b\le 2+\beta\), the full \(m\)-digit set has gaps at most one. To see this, thicken the previous finite set by \([0,1]\) and translate its resulting interval by \(b^jD\) at step \(j\). These intervals meet since \(b^j\le1+(1+\beta)\sum_{i<j}b^i\). Thus the support size is at least \((1+\beta)b^{m-1}\). The single expanding embedding gives the matching upper bound \(b^m(C_\beta rm)^d\) by norm packing. If \(b\ge2+\beta\), the three digits \(0,1,1+\beta\) give \(3^m\) distinct values. The least difference between two leading digits is one, and the lower tail has diameter strictly smaller than the place value of the leading difference.

Meanwhile \(\lim_m m^{-1}\ln|A_m|=\min(\ln b,\ln2)\), using the gap-one argument for the binary alphabet if \(b\le2\) and leading-digit separation if \(b\ge2\). This proves (8). In particular the exact limiting ratio for \(2<b\le2+\beta\) is \(\log_2 b\). Above \(2+\beta\) the lower limit is at least \(\log_2 3\). The finite ternary lower bound also works if an arbitrary complex conjugate \(z\) satisfies \(|z|>1\) and \(|z|^r\ge2+|z|\). Choose a sign so that \(\operatorname{Re}(\pm z)\ge0\). The three digits \(0,1,1\pm z\) have mutual distances at least one and diameter at most \(1+|z|\). Changing sign on the entire second lane only translates its binary support, and leading-digit separation now uses the triangle inequality in \(\mathbb C\).

## A lower bound on the stride in each test

Let \(\lambda=1.1762808\ldots\) be the positive Salem root of Lehmer's polynomial. The full count satisfies \(\lim_m m^{-1}\ln|S_{rm}(\lambda)|=r\ln\lambda\) by the binary gap and packing bounds. Its high-order prime reductions therefore violate the square test for every \(3\le r\le8\). For \(3\le r\le4\), (8) gives a logarithmic ratio tending to one, so these primes violate (1) for every \(\kappa>0\). At \(r=5\), however, \(2<\lambda^5<2+\lambda\) and the ratio tends to \(5\log_2\lambda=1.17116\ldots\). Thus every candidate stride for (1) can be tested with some positive \(\kappa\) for which the exponent in (5) is strictly less than one.

The known estimates for algebraic sums of dilates give a sharp multiplier-dependent linear lower bound for arbitrary finite sets. Here the sought improvement is a fixed power of the size of the particular two-lane binary set, valid for all high-order marks at almost all primes. [Conlon and Lim, sums of algebraic dilates](https://arxiv.org/abs/2508.18586) [Conlon and Lim, sums of dilates over groups of prime order](https://arxiv.org/abs/2409.17112)
