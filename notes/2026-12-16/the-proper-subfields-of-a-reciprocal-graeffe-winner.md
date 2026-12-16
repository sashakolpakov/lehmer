# The proper subfields of a reciprocal Graeffe winner

Let $P$ be a monic irreducible polynomial of a nontorsion algebraic unit $\alpha$, let $d=\deg P$ and write $K=\mathbb Q(\alpha)$ and $H=\log M(P)$. For $n\ge1$, give $P$ the score $2^d L(P^{[n]})$, where $L$ is the sum of absolute coefficients and $P^{[n]}$ raises all roots to their $n$th powers, retaining multiplicity. Suppose $P$ attains the minimum score over all such polynomials at some width $n$.

For every fixed $b\ge5$ and $\epsilon>0$, power-stable units whose splitting groups exclude the alternating group $A_b$ as a section satisfy $H\gg_{b,\epsilon}d^{1-\epsilon}$. Here power stability means that every positive power generates the same field; a section is a quotient of a subgroup. Selecting a primitive extension at a prescribed index in a tower gives this exponent. The earlier primitive-block argument gave a square-root degree bound up to logarithms and a positive gap for the solvable class. Earlier work also established finiteness of the bounded measure spectrum under the broader restriction of bounded degrees of alternating composition factors. [Earlier solvable bound](../../research/lehmer-mahler-measure/mahler-gap-for-solvable-splitting-fields.md) · [Natural alternating blocks](../../research/lehmer-mahler-measure/reduction-to-natural-alternating-blocks.md) · [Earlier bounded-spectrum theorem](../../research/lehmer-mahler-measure/alternating-composition-factors-and-the-degree-of-block-field-measures.md)

If $P$ is reciprocal and $H\le A$, then every proper subfield $F$ of $K$, apart from the trace field $K^+=\mathbb Q(\alpha+\alpha^{-1})$, satisfies

~~~math
 [F:\mathbb Q]\,[F\cap\mathbb Q^{\rm ab}:\mathbb Q]
 \le C A^2\big(\log(16d^2)\big)^{\kappa_2}.
 \tag{1}
~~~

Here $C$ and $\kappa_2$ are absolute effective constants and $\mathbb Q^{\rm ab}$ is the maximal abelian extension of $\mathbb Q$. For instance, for each fixed $\epsilon>0$, all sufficiently large degrees exclude a second subfield of degree at least $d^\epsilon$. This includes subfields of the trace field. The bound applies at every width. The degree-ten benchmark of log measure $a$ gives $H\le a+20(\log 2)/n$ for every winner, so one can use a common $A$ across widths. [Graeffe score and benchmark bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## Two conjugates over a subfield

Every winner generates the same field as each of its positive powers. For completeness, a winning degree $d$ has strictly smaller measure than any nontorsion unit of degree at most $d/2$. Otherwise the smaller-degree unit has score at most $2^d e^{nH}$, whereas $P$ has strictly larger score. The strict inequality follows from $L(P^{[n]})>M(P)^n$ by averaging its boundary log modulus, which is strictly below $\log L(P^{[n]})$ on an open arc. If $K_0=\mathbb Q(\alpha^k)$ were proper, $N_{K/K_0}(\alpha)$ would be a unit of degree at most $d/2$ and measure at most $M(P)$ by grouping embeddings in fibers. Its $k$th power is $(\alpha^k)^{[K:K_0]}$, so it is nontorsion. This proves power stability. In particular distinct conjugates cannot differ by a root-of-unity factor.

For a conjugate $\beta$ other than $\alpha$ and $\alpha^{-1}$ the pair $(\alpha,\beta)$ is multiplicatively independent. Indeed an equality of powers up to torsion forces the absolute values of the two nonzero exponents to agree, by equality and positivity of the absolute logarithmic Weil heights. Hence $\beta$ would be a torsion multiple of $\alpha$ or $\alpha^{-1}$, both of which are conjugates. Power stability excludes both possibilities.

Write $m=[K:F]$ and $s=[F:\mathbb Q]$. If all $F$-conjugates of $\alpha$ belong to $\{\alpha,\alpha^{-1}\}$, properness gives $m=2$ and their sum lies in $F$. Reciprocity gives $[K:K^+]=2$ by inversion, so $F=K^+$. In any other case choose an $F$-conjugate $\beta$ as in the preceding paragraph.

For multiplicatively independent $\gamma_1,\ldots,\gamma_r$ put $D=[\mathbb Q^{\rm ab}(\gamma_1,\ldots,\gamma_r):\mathbb Q^{\rm ab}]$. Delsinne's relative height bound gives effective constants $c_r>0,\kappa_r>0$ depending only on $r$, such that the product of the absolute logarithmic Weil heights is at least $c_r/(D(\log(16D))^{\kappa_r})$. The cited theorem gives both constants explicitly and permits every multiplicatively independent tuple. [Amoroso and David, Theorem 2.1, quoting Delsinne](https://iris.unito.it/retrieve/handle/2318/1944882/1212251/LacGal12.pdf#page=4)

Apply this with $r=2$ to $(\alpha,\beta)$. Both heights equal $H/d$. Set $s_{\rm ab}=[F\cap\mathbb Q^{\rm ab}:\mathbb Q]$. The degree of $F\mathbb Q^{\rm ab}$ over $\mathbb Q^{\rm ab}$ is $s/s_{\rm ab}$. Over that compositum each of the two entries satisfies the same polynomial of degree $m$ over $F$. Consequently $D\le sm^2/s_{\rm ab}=d^2/(ss_{\rm ab})$. Substituting this and $H\le A$ into the height bound gives (1) with $C=1/c_2$.

The pair bound also controls individual conjugates of the trace $t=\alpha+\alpha^{-1}$. For any distinct trace conjugate $t'$, choose a conjugate $\beta$ of $\alpha$ with $\beta+\beta^{-1}=t'$. Since $\beta$ satisfies a quadratic over $K^+(t')$, the relative abelian degree of the pair is at most $[\mathbb Q(\alpha,\beta):\mathbb Q]\le 2d[K^+(t'):K^+]$. The pair lower bound therefore gives

~~~math
 [K^+(t'):K^+]\ge \frac{c_2 d}{2H^2(\log(16d^2))^{\kappa_2}} .
~~~

For bounded $H$ and sufficiently large $d$, the trace field has trivial automorphism group, since an automorphism moving its generator $t$ would give a second trace conjugate inside the same field. The same argument on $K$ shows its automorphism group consists exactly of the identity and inversion. In particular, among reciprocal winners with a Galois trace field and bounded measure, the possible degrees are effectively bounded.

## Several conjugates over the same subfield

More generally, take any $r$ multiplicatively independent $F$-conjugates of $\alpha$. Their relative degree $D$ is at most $(s/s_{\rm ab})m^r$. Each height is $H/d$, so the same argument gives

~~~math
 s^{r-1}s_{\rm ab}\le c_r^{-1}H^r\big(\log(16d^r)\big)^{\kappa_r}.
 \tag{2}
~~~

There is also a lower bound on the splitting degree *over this particular subfield*. Write $N_F$ for the splitting field over $F$ of the minimal polynomial of $\alpha$ over $F$. Since the selected tuple lies in $N_F$,

~~~math
 [N_F\mathbb Q^{\rm ab}:F\mathbb Q^{\rm ab}]
 \ge \frac{c_r s_{\rm ab} d^r}
 {s H^r (\log(16d^r))^{\kappa_r}} .
 \tag{3}
~~~

If the rank modulo torsion of the group generated by the $m$ roots is $\rho$, those roots give $m$ distinct vectors in a free lattice of rank $\rho$ by power stability. The Galois action over $F$ permutes them transitively, and its finite image in $\mathrm{GL}_\rho(\mathbb Z)$ has at most $3^{\rho^2}$ elements by injection under reduction modulo three. Thus $m\le3^{\rho^2}$. Along any sequence of growing-degree reciprocal winners with $H\le A$, choose any proper $F\ne K^+$ at each degree. Inequality (1) forces $m$ to infinity uniformly, so for every fixed $r$ enough independent roots exist eventually. It follows from (1) and (3) that the relative splitting degree after adjoining all roots of unity exceeds $d^B$ eventually for every fixed $B$. This includes changing base fields $F$. [Finite integral group bound, Amoroso and David, Lemma 2.2](https://iris.unito.it/retrieve/handle/2318/1944882/1212251/LacGal12.pdf#page=5)

## Orbits of the commutator subgroup

For the absolute splitting field $N$ and $G=\operatorname{Gal}(N/\mathbb Q)$, the maximal abelian subfield of $N$ is $N\cap\mathbb Q^{\rm ab}=N^{G'}$, where $G'$ is the commutator subgroup. Thus $D$ for any ordered tuple of roots is exactly the size of its $G'$-orbit. Every multiplicatively independent $r$-tuple has orbit size at least

~~~math
 \frac{c_r d^r}{H^r (\log(16d^r))^{\kappa_r}} .
~~~

The global lower bound on $|G'|$ can be sharpened using the varying-rank result of Amoroso and David. If $e$ is the exponent of the torsion subgroup of the multiplicative group generated by the conjugates, power stability gives $\mathbb Q^{\rm ab}(\alpha^e)=\mathbb Q^{\rm ab}(\alpha)$. Their Proposition 2.4 then gives $H/d\ge(16|G'|)^{-C_0/(\log\log(16|G'|))^{1/3}}$ with an effective absolute $C_0$. In fact the normal closure of $\mathbb Q^{\rm ab}(\alpha)$ over $\mathbb Q^{\rm ab}$ is generated by the $G'$-conjugates of $\alpha$, so its degree is **at most** $|G'|$. Substitution of $|G'|$ weakens the bound since $t/(\log t)^{1/3}$ increases for $t\ge\log16$. Taking logarithms first gives $\log(16|G'|)\gg_A \log d$ at large $d$, then

~~~math
 |G'|\ge d^{c_A(\log\log d)^{1/3}} .
~~~

This excludes any family with commutator size polynomial in the degree from unbounded-degree winners without assuming a positive measure gap. [Amoroso and David, Proposition 2.4](https://iris.unito.it/retrieve/handle/2318/1944882/1212251/LacGal12.pdf#page=5)

In particular, fix $\epsilon,B>0$. At each of infinitely many widths tending to infinity, suppose there is a reciprocal winner satisfying either of two conditions. The first is that some proper subfield other than $K^+$ has degree at least $d^\epsilon$. The second is that $|G'|\le d^B$. Then the unrestricted infimum of log measures is attained and is strictly positive. Indeed all those winners have bounded degree by the estimates above, and bounded measure by the benchmark. Their integer coefficients consequently lie in finitely many boxes, so one polynomial recurs. Its log score divided by width tends to its positive log measure, whereas the unrestricted normalized minimum tends to the infimum. A first drop among the remaining field types is still possible. [Limit of the unrestricted score and attainment](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

## A positive gap for splitting fields with restricted sections

Fix an integer $b\ge5$. Among nontorsion algebraic units whose splitting group has no section isomorphic to the alternating group $A_b$, the infimum of $\log M$ is positive and attained. A section means a quotient of a subgroup. In particular there is an attained positive gap among units with solvable splitting group. For growing-degree reciprocal winners of bounded measure, the splitting groups of their **trace polynomials** eventually contain $A_b$ as a section for every fixed $b$.

In fact every power-stable nontorsion unit in this class satisfies, for each fixed $\epsilon>0$,

~~~math
 \log M(\alpha)\gg_{b,\epsilon} d^{1-\epsilon}.
 \tag{4}
~~~

Thus the degrees at any fixed measure cap are bounded, without reciprocity or a winning hypothesis. The proof uses one primitive step in a tower. The Babai–Cameron–Pálfy theorem gives $|U|\le k^{C_b}$ for every primitive permutation group $U$ of degree $k$ with no $A_b$ section. Increase $C_b$ to at least one. For solvable primitive groups Pálfy's bound permits $C_b=4$ independently of the degree. [Babai, Cameron and Pálfy](https://www.sciencedirect.com/science/article/pii/0021869382903234) · [Statement in terms of excluded sections, Burness and Shalev, introduction](https://arxiv.org/pdf/2012.12818#page=1) · [Pálfy's solvable bound](https://doi.org/10.1016/0021-8693(82)90281-2)

Fix $r\ge2$, put $m_0=3^{r^2}$ and first suppose $d\ge m_0$. Choose a maximal chain from $K$ down to $\mathbb Q$ and take the first crossing $F\subsetneq E$ where $[K:E]<m_0\le[K:F]$. No field lies strictly between $F$ and $E$. Thus the group $U$ of the normal closure of $E/F$ acts primitively on its $k=[E:F]$ embeddings, since intermediate fields correspond to subgroups between a point stabilizer and $U$. This group is a section of the absolute splitting group of $\alpha$, by restricting first to automorphisms fixing $F$ and then to the relative normal closure. In particular $|U|\le k^{C_b}$.

The $[K:F]$ distinct $F$-conjugates of $\alpha$ have multiplicative rank at least $r$: power stability and the finite integral group argument above bound the orbit size by $3^{\rho^2}$ at rank $\rho$. Select $r$ independent conjugates. The image of $E$ under each of their embeddings lies in the same relative normal closure of $E/F$, whose degree over $\mathbb Q$ is $[F:\mathbb Q]|U|$. Adjoining each selected conjugate costs at most $[K:E]<m_0$. Their resulting joint degree, and hence also their joint degree $D$ over $\mathbb Q^{\rm ab}$, is at most $m_0^r[F:\mathbb Q]k^{C_b}\le m_0^r d^{C_b}$. All heights are $H/d$. Substitution into Delsinne's product inequality proves

~~~math
 H\gg_{b,r} \frac{d^{1-C_b/r}}{(\log(16d))^{\kappa_r/r}}.
~~~

For each $\epsilon>0$ take $r>2C_b/\epsilon$ and absorb the fixed logarithmic power, obtaining (4) at large degree. Bounded degrees are covered by finiteness of the units of bounded measure and Kronecker's theorem. In the solvable case $r=5$ already suffices for an effective degree cutoff at every fixed measure cap, since the constants in the height bound are effective.

For reciprocal sources the full splitting field is obtained from the trace splitting field by adjoining square roots, one for each quadratic with a conjugate trace and constant coefficient one. The kernel of the map on Galois groups is elementary abelian of exponent at most two. If a subgroup of the full group surjects onto $A_b$, its intersection with this kernel has abelian normal image in the nonabelian simple group $A_b$, hence trivial image. The section therefore also occurs in the trace splitting group. This proves the assertion about trace polynomials.

In fact **only finitely many distinct log measures occur below any fixed cap** in each class, even when the original units have unbounded degrees. Choose $k\ge1$ minimizing $e=[\mathbb Q(\alpha^k):\mathbb Q]$ among all positive powers. Set $F=\mathbb Q(\alpha^k)$, $m=[K:F]=d/e$ and $\gamma=N_{K/F}(\alpha)$. Each of the $m$ embeddings over $F$ sends $\alpha$ to a $k$th root of the same value, so $\gamma^k=(\alpha^k)^m$. For every $t\ge1$ the field generated by $\gamma^{kt}=\alpha^{kmt}$ is contained in $F$ and has degree at least $e$ by minimality, hence equals $F$. It follows that $\mathbb Q(\gamma^t)=F$ for every $t\ge1$. Equality of heights under powers gives $h(\gamma)=m h(\alpha)$ and therefore $\log M(\gamma)=e h(\gamma)=d h(\alpha)=\log M(\alpha)$. The unit $\gamma$ is power stable and nontorsion. Its splitting field is contained in the original normal closure, so its splitting group is a quotient and belongs to the same class. [Earlier exact norm descent](../../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#congruences-between-powers-and-their-binary-zonotopes)

Apply (4) to these power-stable representatives below the given cap. Their degrees and then their integer coefficients are bounded, giving finitely many minimal polynomials. This recovers finiteness of the entire bounded measure spectrum in this class. Each class contains the golden ratio, so the finitely many values at most its measure form a nonempty set with a positive log minimum by Kronecker. This gives the claimed attainment without evaluating the minimum or bounding it uniformly in $b$.

## An explicit constant for the solvable class

Every nontorsion algebraic unit with solvable splitting group satisfies $\log M>10^{-152}$. By exact descent it suffices to treat power-stable units. Use $r=5$, $m_0=3^{25}$, and write $B=3^{125}$. In the notation of the published product-of-heights bound set

~~~math
 C=50^5\exp(192000\cdot 51840^{10}),\qquad
 \kappa=15\cdot 51840^5.
~~~

These are $c_2(5)$ and $\kappa_2(5)$ in Amoroso–David, Theorem 2.1, where $C$ occurs in the denominator. For $d\ge m_0$, the five independent conjugates constructed above give $D\le B d^4$, so

~~~math
 H^5\ge \frac{d}{C B(\log(16B d^4))^\kappa}.
 \tag{5}
~~~

Direct minimization eliminates $d$ from (5). For $z=\log(16B d^4)>0$, the factor $d/z^\kappa=(16B)^{-1/4}e^{z/4}z^{-\kappa}$ is bounded below by $(16B)^{-1/4}(e/(4\kappa))^\kappa$, since the latter expression comes from $z=4\kappa$. For $2\le d<m_0$, Voutier gives $H>2/(26\log3)^3$. Thus the minimum of this last constant and the fifth root of $(CB)^{-1}(16B)^{-1/4}(e/(4\kappa))^\kappa$ is an explicit positive bound. [Rank-five constants, Theorem 2.1](https://iris.unito.it/retrieve/handle/2318/1944882/1212251/LacGal12.pdf#page=4) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Keeping the degree in (5) gives the stated stronger decimal bound. Put $t=\log d$ and $T=3\cdot10^{52}$. Integer arithmetic gives $\log(CB)<2.71\cdot10^{52}$ and $\kappa<6\cdot10^{24}$. For $t\ge T$ one has $\log(16B d^4)\le 5t$. The log of the right side of (5) is therefore at least $t-\log(CB)-\kappa\log(5t)$. This is positive at $T$, where $\log(5T)<125$, and has positive derivative thereafter. Thus $H>1$ throughout this range. In particular every measure at or below the degree-ten benchmark in the solvable class occurs at stable degree $d<\exp(3\cdot10^{52})$. For $e\le t\le T$, Voutier's main theorem gives

~~~math
 H>\tfrac14(\log t/t)^3\ge\tfrac14(\log T/T)^3
   >\tfrac14(120/(3\cdot10^{52}))^3>10^{-152}.
~~~

The middle inequality uses monotonicity on $t\ge e$. If $t<e$, then $d\le15$, and Voutier's $2/(\log(3d))^3$ bound is again larger. A nontorsion algebraic unit has degree at least two. This establishes the decimal bound without enumerating any polynomials. [Voutier's explicit height theorem](https://arxiv.org/pdf/1211.3110#page=3)

This gives exponential ordinary subset-sum growth at every sufficiently large prime in the corresponding short-collision family. More precisely take $n=\lceil\log_2 p\rceil$, $l=\lfloor\sqrt{\log n}\rfloor$, and $m=\lfloor(\log n)^2\rfloor$. Write $S_j(x)$ for the ordinary subset sums of $1,x,\ldots,x^{j-1}$ in $\mathbb F_p$. Require $\operatorname{ord}_p(x)\ge n$, $|S_l(x)|<2^l$, and $|S_m(x)|\le\exp(am+\sqrt m)$, with $a$ the log measure of the degree-ten benchmark. If one marked irreducible unit factor of an $l$-bit collision has splitting group without an $A_b$ section, then $|S_n(x)|\ge\exp(c(b)n)$ for some $c(b)>0$, independent of the prime, the polynomial and the multiplier. Indeed the marked factor has $d<l$ and $H<0.16237$ by the short-collision lift. Its class gives $H\ge h_b>0$ by the preceding result. Every nonzero native signed difference of width $n$ has log norm at most $d\log n+(n-1)H<\log p$ for large $p$, so the full binary equality pattern lifts. The reflected Gaussian estimate at the lifted source gives $\log|S_n(x)|/n\ge A_3(H)\ge A_3(h_b)>0$, with $A_3$ the increasing function in the linked proof. [Short-collision filter, height bound and reflected Gaussian estimate](a-shorter-fourier-window-for-the-first-drop-after-a-binary-collision.md#a-source-determined-by-a-short-ordinary-collision)

For a solvable marked factor one may take $c=10^{-153}$ in this finite binary estimate. Indeed put $S(v)=\sum_{j\in\mathbb Z}e^{-vj^2}$. The reflected Gaussian function is $A_3(h)=\tfrac13\log(S(1/3)/S(e^{6h}/3))$. Retaining just the two $j=\pm1$ terms in the difference of these sums and using $S(1/3)\le1+\sqrt{3\pi}$ by integral comparison gives

~~~math
 A_3(h)\ge \frac{2e^{-1/3}}{3(1+\sqrt{3\pi})}
           (1-e^{-(e^{6h}-1)/3})\ge h/10
             \qquad (0<h\le1/2).
~~~

Here $\log(u/v)\ge(u-v)/u$ for $u\ge v>0$, $e^{6h}-1\ge6h$ and $1-e^{-2h}\ge 2h/(1+2h)\ge h$. The displayed prefactor exceeds $1/10$, since $e^{-1/3}>2/3$ and $\sqrt{3\pi}<10/3$. Apply monotonicity at $h=10^{-152}$.
