# Testing one half after choosing a fractional power of the multiplier

Write \(Q=\ln X\), \(q=\ln p\) for \(X<p<2X\), and use the single-target digit cap \(K_p=\lceil A_0\sqrt{\ln(2q)}\rceil\) with the absolute constant \(A_0\) of the all-order covering theorem. Let \(L_p(y)\) be the first width at which the digits \(0,\ldots,K_p\) on \(1,y,\ldots\) represent \(1/2\bmod p\). Write \(h_*\) for the infimum of the positive logarithmic Mahler measures of algebraic units. [Single-target extremal time, (9)](the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md#one-prescribed-residue-suffices)

Choose integer parameters \(U=U(X)\to\infty\) and \(S=S(X)\). Put
\[
 M=\operatorname{lcm}(1,\ldots,U),\qquad M\le S,\qquad
 S\ln K=o(Q),\qquad K=\max_{X<p<2X}K_p.
\]
In particular \(U=O(\ln Q)\). Starting at \(x\), allow all choices
\[
       y^v=x^a,\qquad |a|\mid M,\quad 1\le v,\quad
                         Mv/|a|\le S.                                 \tag{1}
\]
Here \(a\ne0\), and the solver may choose any available residue root. For example \(U=\lfloor c\ln Q\rfloor\), \(0<c<1\), and \(S=M\lfloor Q^b\rfloor\), \(0<b<1-c\), permit every \(1\le |a|\le U\), \(v\le Q^b\) as well as the larger individual budgets in (1). The identity choice is always available.

Let \(T_p(x)=\min_y L_p(y)\) over (1). At each prime allow deletion of any fixed multiple of \(Q/(S\ln K)\) centers of order greater than \(\sqrt p\). Then
\[
 \lim_{X\to\infty}\ 
 \max_{\substack{X<p<2X\\ x\ {\rm remaining},\ \operatorname{ord}_p(x)>\sqrt p}}
                     \frac{T_p(x)}{\ln p}
                    =\frac1{h_*},                                     \tag{2}
\]
including \(+\infty\) when \(h_*=0\). The limit holds after deleting \(o(1/\ln U)\) of the primes in each dyad. The same limit holds if the solver is required to use a branch of order greater than \(\sqrt p\).

More precisely, for each fixed \(C>0\) and fixed unit \(\beta\) with \(0<H=\ln M(\beta)<1/C\), a fraction \(\gg_{\beta,C,A_1}1/\ln U\) of every large dyad has more than \(A_1 Q/(S\ln K)\) centers at which **every branch** in (1) misses the half at \(\lceil C\ln p\rceil\). At each such center the choices include \(\gg_{\beta,C,A_1}S\) distinct actual multipliers. Every available branch has order greater than \(\sqrt p\). At the untwisted centers constructed below one can take \((1-o(1))S\) distinct branches of exactly the center's order. This is a simultaneous obstruction against a choice made after seeing the center and the prime.

## A group of order coprime to all the numerators

Here is the prime-counting detail for an arbitrary fixed nontorsion unit \(\beta\), of degree \(d\). For each fixed positive integer \(D\), a fraction \(\gg_{\beta,D}1/\ln U\) of the dyadic primes satisfies \(p\equiv1\bmod D\) and admits a reduction \(z\) with order \(t>\sqrt p\) and \((t,M)=1\). On removing \(o(1/\ln U)\) of the primes we may also require
\[
                        \sum_{\substack{\ell>U\\\ell\mid p-1}}
                                     1/\ell=o(1).                      \tag{3}
\]
In (3) and in the sieve below \(\ell\) ranges over primes.

For details put \(F=\mathbb Q(\beta)\). Choose compatible roots of \(\beta\) and of unity in the algebraic closure. The associated affine Galois image over \(F\) is open in \(\widehat{\mathbb Z}\rtimes\widehat{\mathbb Z}^{\,\times}\). Indeed the images modulo \(m\) have sizes \([F(\mu_m,\beta^{1/m}):F]\gg_\beta m\varphi(m)\) at every \(m\). The indices of the inverse images of these finite images are thus bounded. Taking the decreasing sequence of factorial moduli proves the assertion, and the image contains a full principal congruence subgroup of some level \(m_0\). [Uniform Kummer degree bound and its hypotheses](the-sharp-prime-tail-for-all-short-power-preimages-of-a-fixed-unit.md#small-divisors-of-the-index)

Let \(\mathcal P\) consist of the prime divisors of \(2D m_0\operatorname{disc}(F)\). Fix \(k_\ell\ge\max(1,v_\ell(D),v_\ell(m_0))\) for each \(\ell\in\mathcal P\). In the affine image take zero translation and linear part \(1+\ell^{k_\ell}\) at these primes, the identity elsewhere. The finite Frobenius condition given by the conjugacy class of its restriction modulo \(\prod_{\ell\in\mathcal P}\ell^{k_\ell+1}\) has fixed positive density over \(F\). At every qualifying degree-one place it gives \(v_\ell(p-1)=k_\ell\) and a fixed \(\ell^{k_\ell}\)-th root of \(\beta\). Therefore \(\ell\nmid t\), and \(D\mid p-1\). The normal closure over the rationals of this fixed extension ramifies only in \(\mathcal P\), by the discriminants of the unit binomials and their conjugates.

For all remaining primes \(\ell\le U\) exclude \(p\equiv1\bmod\ell\). The squarefree sieve moduli divide a product of size \(\exp(O(U))=Q^{O(1)}\). They are coprime to the discriminant of the fixed normal field, so the cyclotomic extensions for them are linearly disjoint from it. The fixed-field Chebotarev–Bombieri–Vinogradov estimate and inclusion–exclusion give the former degree-one place count times \(\prod_{\ell\le U,\ \ell\notin\mathcal P}(1-1/(\ell-1))\), with error \(O_{\beta,D,A}(X/Q^A)\) for every fixed \(A\). One can count the qualifying places as a rational conjugacy-invariant sum of fixed-point counts in the fixed normal field. Mertens' theorem gives a positive constant times \(1/\ln U\), and each rational prime accounts for at most \(d\) degree-one places. The primes for which a reduction of the fixed unit has order \(\le\sqrt p\) have fraction \(Q^{-\delta+o(1)}\) with an absolute \(\delta>0\), by the norm product and Ford's divisor-interval upper bound. Finally, in (3) primes \(U<\ell\le Q^2\) have total expected contribution \(O(\sum_{\ell>U}1/(\ell(\ell-1)))=O(1/U)\) by Brun–Titchmarsh. Larger divisors of an individual \(p-1\) contribute \(O(1/(Q\ln Q))\). Markov at \(U^{-1/3}\) proves (3). [Fixed-field sieve over all moduli in this range](when-every-short-period-fails-to-remove-disjoint-binary-representations.md#the-order-after-removing-small-divisors) · [Quantitative order cutoff](the-prime-count-of-radicals-that-miss-one-prescribed-residue.md#detecting-the-neutral-conjugate-correction-in-the-prime-mean)

## One seed obstructs the whole set of choices

For some \(c_0=c_0(\beta,C)>0\), apart from \(O(Q^{-2})\) of the dyadic primes, every root \(w^e=z\) or \(w^e=z^{-1}\), for every \(e\le c_0Q/\ln K\) and every reduction \(z\), misses the half at width \(\lceil C\ln p\rceil\). Indeed the subcritical radical bound applies both to the fixed seed and its inverse, of the same measure and degree. One may use any fixed \(c_0<(1-CH)/d\). That estimate uses only distinct native endpoint counts and places no irreducibility condition on the radical. [All roots in the subcritical interval, (1)–(3)](where-radicals-of-one-unit-first-hit-the-prescribed-half.md)

Choose \(R=\lfloor c_0Q/(S\ln K)\rfloor\to\infty\). For each \(1\le j\le R\) coprime to \(t\), let \(x_j\) be the unique \((Mj)\)-th root of \(z\) in its cyclic subgroup. There are \((1-o(1))R\) choices by (3) and the union bound on multiples of a prime. For every \(\xi\in\mu_D(\mathbb F_p)\) use the center \(x=\xi x_j\). Eventually \(D\mid M\), so \(x^{Mj}=z\). These \(D(1-o(1))R\) centers are distinct: \(x^M=x_j^M\) has order \(t>R\) and determines \(j\) from \((x^M)^j=z\). Now every branch in (1) satisfies
\[
                       y^{j Mv/|a|}=z^{\operatorname{sgn} a}.
\]
The exponent is at most \(jS\), giving the asserted miss and forcing the branch order to be at least \(t\). Take \(D>2 A_1/c_0\) for the deletion claim.

There are also many distinct choices of \(y\). Each \(1\le E\le S\) specifies the reduced pair \(a=M/(M,E)\), \(v=E/(M,E)\). Thus \(Mv/a=E\). For \((E,tD)=1\), the power \(v\) acts invertibly in \(\langle z,\mu_D\rangle\). The branch in this group projects to the unique \((jE)\)-th root of \(z\) in the direct factor \(\langle z\rangle\). These projections are distinct since \(S<t\). At least \((\varphi(D)/D-o(1))S\) of the integers \(E\) qualify by (3), since all prime divisors of \(D\) are eventually at most \(U\). Without the twist one only needs \((E,t)=1\), giving \((1-o(1))S\) branches of order \(t\). For (2), each \(C<1/h_*\) admits a fixed seed with \(CH<1\). In the opposite direction the identity branch and the all-prime covering upper bound give \(T_p(x)\le\lceil q/h_*\rceil\) when \(h_*>0\).

## A finite test and a bound on simultaneous hits by one word

There is a direct implication at every prime for a base \(z\) specified only as a field element. For an integral digit word put \(F(T)=1-2U(T)\) and \(\mathcal N_eF(Z)=\operatorname{Res}_T(T^e-Z,F(T))\). This is an integral polynomial of degree at most \(\deg F\), congruent to the constant one coefficientwise modulo two. If \(F(y)=0\) and \(y^e=z\), it vanishes at \(z\). On \(|Z|=1\), writing \(F=\sum_{a<e}T^a F_a(T^e)\), orthogonality and the geometric-mean bound give
\[
 |\mathcal N_e F(Z)|\le
 \left(\sum_{a<e}\|F_a\|_1^2\right)^{e/2}.
\]
The same upper bounds every coefficient by circle integration. Consequently a missing signed half at \(z\) rules out **every** preimage word for which \((1+(\sum_a\|F_a\|_1^2)^{e/2})/2\) is at most the tested signed cap. This finite statement also applies to short words on arbitrary prescribed supports.

For a fixed seed one gets an additional multiplicity bound without any prime deletion. Let \(u\) count the unit-circle conjugates and \(P\) be the minimal polynomial. At width \(J\), digit cap \(K\ge1\), one word can hit the half at no more than
\[
 \left\lfloor
  \frac{(J-1)H+de\ln(C_\beta K\sqrt{\min(e,J)})
              +ue\ln(1+J/e)}{\ln p}
 \right\rfloor                                                     \tag{3a}
\]
distinct roots of \(P(T^e)\) at any odd prime. In fact each distinct root hit contributes its own factor \(p\) to the nonzero integer \(\operatorname{Res}(P(T^e),F)\), by the nullity of multiplication by \(F\) in the reduced quotient and Smith normal form. At a conjugate \(\beta_i\) the squared mean of \(|F|\) on its \(e\)-th roots is \(\sum_{a<e}|\beta_i|^{2a/e}|F_a(\beta_i)|^2\). For an off-circle conjugate the geometric series bounds each nonzero summand's square root by \(C_\beta K\max(1,|\beta_i|^{(J-1)/e})\). On the circle it is at most \(3K(1+J/e)\). At most \(\min(e,J)\) summands occur. Multiplication over the conjugates gives (3a). In particular the strict inequality in (3a)'s numerator against \(\ln p\) gives an all-prime version of the common-seed exclusion, at a shorter range of exponents. For \(K\asymp\sqrt{\ln Q}\), \(J=\lceil C\ln p\rceil\) and any \(c_1<2(1-CH)/d\), it works uniformly through \(e\le c_1 Q/\ln Q\). Here the neutral cost is \(O_{\beta,C}(Q\ln\ln Q/\ln Q)=o(Q)\), and \(e\ln(e)/2\) supplies the leading cost.

## How frequent can the centers above one fixed seed be?

For every fixed nontorsion unit \(\beta\), the fraction of dyadic primes admitting any reduction \(z\) and any \(M\)-th root of \(z\) is \(\asymp_\beta1/\ln U\). The lower bound above allows an \(M\)-th root of exactly the same order as \(z\), greater than \(\sqrt p\). For the upper bound put \(V=\min(U,(\ln Q)/5)\) and take \(s\) to be the product of primes \(\ell\le V\) outside \(m_0\). The affine image modulo \(s\) is the whole affine group since the full principal congruence subgroup of level \(m_0\) projects onto it. A uniformly random affine map on \(\mathbb F_\ell\) has a fixed point with probability \(1-1/\ell\): only the \(\ell-1\) nonidentity translations fail. By the Chinese remainder theorem the fraction of group elements with a fixed \(s\)-th root is therefore \(\prod_{\ell\mid s}(1-1/\ell)\ll_\beta1/\ln U\).

In \(E=F(\mu_s,\beta^{1/s})\) the degree is \(O_\beta(s^2)\) and the root discriminant is \(O_\beta(s^2)\). The cyclotomic compositum costs at most one factor \(s\) in root discriminant and the unit binomial discriminant over it costs at most another \(s\). Thus \(\ln(|\operatorname{disc}E|[E:\mathbb Q]^{[E:\mathbb Q]})\le Q^{2/5+o(1)}\). The effective classwise Chebotarev upper bound over \(F\), including a possible real exceptional zero, costs at most an absolute constant times the conjugacy class's relative size in units of \(X/Q\). Summing over the classes with a fixed point yields the asserted upper on degree-one places, which also bounds the number of rational primes. An \(M\)-th root supplies such a fixed point since \(s\mid M\). This upper bound concerns centers arising from the specified seed. The equivalence (2) permits centers from every source. [Classwise Chebotarev upper and radical discriminant estimate](how-often-one-fixed-unit-has-radicals-of-all-small-orders-at-the-same-prime.md#uniformity-for-the-growing-extension)
