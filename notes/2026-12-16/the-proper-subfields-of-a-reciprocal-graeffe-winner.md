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

## Splitting over a variable base or after fixing a tuple

Fix $s\ge0$, $b\ge5$ and $\epsilon>0$. For a power-stable nontorsion unit $\alpha$ with normal closure $N$, suppose a field $L\supseteq\mathbb Q^{\rm ab}$ satisfies

~~~math
 [L:\mathbb Q^{\rm ab}]\le d^s,\qquad
 \operatorname{Gal}(NL/L)\text{ has no section isomorphic to }A_b.
~~~

Then $H\gg_{s,b,\epsilon}d^{1-\epsilon}$. The same statement holds with solvability as the group restriction. An arbitrary number field $J$ can be used by taking $L=J\mathbb Q^{\rm ab}$; it suffices to bound its degree after adjoining all roots of unity. The earlier natural alternating block theorem already constrains the stabilizers along bounded-measure sequences. The estimate here gives a degree growth rate and allows the base to vary with the source. [Earlier independent alternating actions](../../research/lehmer-mahler-measure/independent-alternating-actions-on-all-blocks.md)

To prove it, fix $r\ge2$, $m_0=3^{r^2}$ and suppose $d\ge m_0$. Take the orbits of the conjugates of $\alpha$ under $\operatorname{Gal}(NL/L)$. If one such orbit, containing $\beta$, has size at least $m_0$, apply the chain argument for (4) to $L(\beta)/L$. Choose adjacent fields $F\subsetneq E$ in a maximal chain with $[L(\beta):E]<m_0\le[L(\beta):F]$. The primitive splitting group of $E/F$ is a section of $\operatorname{Gal}(NL/L)$: restrict to the subgroup fixing $F$, then to the normal closure of $E/F$ inside $NL$. Thus its order is at most $[E:F]^{C_b}$. The conjugates of $\beta$ over $F$ have rank at least $r$ by the integral group bound. Choose $r$ independent ones. Their relative joint degree over $L$ is at most $m_0^r[F:L][E:F]^{C_b}\le m_0^r d^{C_b}$. All intermediate towers here are finite even though $L$ contains $\mathbb Q^{\rm ab}$.

If every orbit over $L$ has size less than $m_0$, use $d\ge m_0$ to choose $r$ multiplicatively independent conjugates from the full orbit over $\mathbb Q$. Each satisfies a polynomial of degree less than $m_0$ over $L$, giving joint degree at most $m_0^r$ over $L$. In either case Delsinne applies to a tuple of absolute Weil height $H/d$ whose joint degree over $\mathbb Q^{\rm ab}$ is at most $m_0^r d^{s+C_b}$. Consequently

~~~math
 H\gg_{s,b,r}\frac{d^{1-(s+C_b)/r}}{(\log(16d))^{\kappa_r/r}}.
~~~

Choose $r>2(s+C_b)/\epsilon$ and absorb the logarithm as in (4). The same proof gives $C_b=4$ for a solvable relative splitting group.

There is a class to which this bound transfers without power stability. Fix a nonnegative integer $s$. Suppose the subgroup of $\operatorname{Gal}(N/\mathbb Q)$ fixing some tuple of at most $s$ conjugates of $\alpha$ has no $A_b$ section. This includes a solvable pointwise stabilizer. Then the log measures in this class have only finitely many values below any fixed cap, with an attained positive minimum. For a power-stable representative take $L$ generated by that tuple over $\mathbb Q^{\rm ab}$, with $[L:\mathbb Q^{\rm ab}]\le d^s$. Its relative splitting group embeds by restriction into the rational pointwise stabilizer. One can equivalently impose the stabilizer condition over $\mathbb Q^{\rm ab}$: the absolute stabilizer modulo its intersection with the commutator subgroup is abelian, which cannot supply a nonabelian simple section missing from the intersection.

For the descent, use the minimizing $k$ and the conjugates $\gamma_i$ of the stable norm obtained from the chosen conjugates $\alpha_i$. Put $L_0=\mathbb Q^{\rm ab}(\gamma_i:\,i\text{ chosen})=\mathbb Q^{\rm ab}(\alpha_i^k:\,i\text{ chosen})$. The extension $L/L_0$ obtained by adjoining the $\alpha_i$ is Galois abelian: it splits the binomials $X^k-\alpha_i^k$ over a field containing the $k$th roots of unity, and each automorphism is determined by its tuple of root-of-unity multipliers. Now $\operatorname{Gal}(N\mathbb Q^{\rm ab}/L_0)$ extends the group fixing $L$ by an abelian group. In an extension with abelian quotient, a subgroup surjecting onto a nonabelian simple group must still surject when intersected with the kernel. Hence the excluded section stays absent; solvability also passes through this extension. The splitting group of the stable conjugates over $L_0$ is a quotient. Since $[L_0:\mathbb Q^{\rm ab}]\le (\deg\gamma)^s$, the near-linear bound applies in the stable degree, with the same measure. The finiteness and attainment argument now applies within this stabilizer class. Arbitrary bases from the variable-base theorem require their own degree control after descent.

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

## Exponential ordinary subset-sum growth at every prime in the short-collision family

At every sufficiently large prime $p$, the group condition may be imposed after fixing a tuple. Take $n=\lceil\log_2 p\rceil$, $l=\lfloor\sqrt{\log n}\rfloor$, and $m=\lfloor(\log n)^2\rfloor$. Write $S_j(x)$ for the ordinary subset sums of $1,x,\ldots,x^{j-1}$ in $\mathbb F_p$. Require $\operatorname{ord}_p(x)\ge n$, $|S_l(x)|<2^l$, and $|S_m(x)|\le\exp(am+\sqrt m)$, with $a$ the log measure of the degree-ten benchmark. If the splitting group of one marked irreducible unit factor of an $l$-bit collision has a tuple of at most $s$ roots with pointwise stabilizer without an $A_b$ section, then $|S_n(x)|\ge\exp(c(b,s)n)$ for some $c(b,s)>0$, independent of the prime, the polynomial and the multiplier. Indeed the marked factor has $d<l$ and $H<0.16237$ by the short-collision lift. Its stabilizer class gives $H\ge h_{b,s}>0$ by exact descent. Every nonzero native signed difference of width $n$ has log norm at most $d\log n+(n-1)H<\log p$ for large $p$, so the full binary equality pattern lifts. The reflected Gaussian estimate at the lifted source gives $\log|S_n(x)|/n\ge A_3(H)\ge A_3(h_{b,s})>0$, with $A_3$ the increasing function in the linked proof. [Short-collision filter, height bound and reflected Gaussian estimate](a-shorter-fourier-window-for-the-first-drop-after-a-binary-collision.md#a-source-determined-by-a-short-ordinary-collision)

For a solvable marked factor one may take $c=10^{-153}$ in this finite binary estimate. Indeed put $S(v)=\sum_{j\in\mathbb Z}e^{-vj^2}$. The reflected Gaussian function is $A_3(h)=\tfrac13\log(S(1/3)/S(e^{6h}/3))$. Retaining just the two $j=\pm1$ terms in the difference of these sums and using $S(1/3)\le1+\sqrt{3\pi}$ by integral comparison gives

~~~math
 A_3(h)\ge \frac{2e^{-1/3}}{3(1+\sqrt{3\pi})}
           (1-e^{-(e^{6h}-1)/3})\ge h/10
             \qquad (0<h\le1/2).
~~~

Here $\log(u/v)\ge(u-v)/u$ for $u\ge v>0$, $e^{6h}-1\ge6h$ and $1-e^{-2h}\ge 2h/(1+2h)\ge h$. The displayed prefactor exceeds $1/10$, since $e^{-1/3}>2/3$ and $\sqrt{3\pi}<10/3$. Apply monotonicity at $h=10^{-152}$.

## One relation of linear width at an arbitrary eligible multiplier

Fix $C>0$, $K_0\ge1$, $b\ge5$ and a nonnegative integer $s$. For every sufficiently large prime $p$ take $x$ of order at least $n=\lceil\log_2 p\rceil$. Suppose a nonzero $W\in\mathbb Z[T]$ satisfies

~~~math
 W(x)=0\pmod p,\qquad \deg W\le Cn,\qquad
 \|W\|_{\mathbb T}:=\max_{|z|=1}|W(z)|\le K_0.
~~~

Assume each monic irreducible nontorsion unit factor of $W$ that vanishes at $x$ modulo $p$ has a tuple of at most $s$ conjugates whose pointwise stabilizer has no $A_b$ section. This includes the case in which $W$ has solvable splitting group. Then

~~~math
 |S_n(x)|\ge \exp(c(C,K_0,b,s)n),\qquad c(C,K_0,b,s)>0 .
~~~

For a signed relation with a fixed bound on its number of terms the coefficient one-norm gives the required circle norm directly. The width may be a fixed multiple of the original prime width. This test assumes neither a collision in a short prefix nor an upper bound on the number of sums at any auxiliary width.

In fact, allowing $\|W\|_{\mathbb T}$ to vary, put $g=n^{-1}\log |S_n(x)|$. Along any sequence as above with $p\to\infty$ and $g\to0$, one necessarily has

~~~math
 \log \|W\|_{\mathbb T}\ge(\log2-o(1))\frac{\log(1/g)}{g}.
 \tag{6}
~~~

To see this, the all-prime inverse estimate supplies a monic irreducible nontorsion unit polynomial $P$ vanishing at $x$ modulo $p$, of degree $d$ and log measure $H$, with $H\le g+O(e^{-c/g})$ and $d/n\le(1+o(1))g/\log(1/g)$. For the latter inequality use its simultaneous bound on $H$ and the degree with any fixed parameter greater than two, and $H\ge0$. Since $H\to0$, the positive gap for the given stabilizer class ensures that $P$ cannot divide $W$ at sufficiently late terms. Their resultant is a nonzero integer divisible by $p$. The maximum modulus principle applied both to $W$ and to its reversal gives $|W(z)|\le\|W\|_{\mathbb T}\max(1,|z|)^{\deg W}$. Thus

~~~math
 \frac{\log p}{n}\le \frac{d}{n}\log\|W\|_{\mathbb T}+ C H.
~~~

The left side tends to $\log2$, giving (6). It contradicts a fixed circle norm bound along any such sequence, which proves the uniform positive exponent. [All-prime inverse estimate with simultaneous height and degree control](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For dense signed relations of degree at most $Cn$ the norm is at most $Cn+1$. Every sequence of these eligible inputs satisfies $\liminf g\log n/\log\log n\ge\log2$. To verify this, a violating subsequence would have $g=O(\log\log n/\log n)$ and hence $\log(1/g)\ge(1-o(1))\log\log n$, contradicting (6). More generally the same argument gives a lower limit of at least $(\log2)/\theta$ if $\|W\|_{\mathbb T}\le n^{\theta+o(1)}$ for a fixed $\theta>0$.

## A finite list up to power substitution, and one marked polynomial of linear degree

The previous Kummer decomposition already gives the degree equality for a suitable power and bounds the cyclotomic part of its degree. It was used to find a short signed return at a bounded stable degree. Here its circle norm consequence allows one marked factor of linear degree to force exponential growth of the original binary sums at every prime. [Earlier Kummer decomposition, (3) and (4)](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field) · [Earlier application to short signed returns](counting-slow-multipliers-without-sparse-returns-across-all-subfull-orders.md#a-signed-return-at-a-bounded-stable-degree)

For a monic irreducible nontorsion unit polynomial $Q$ put $D=\deg Q$, $J=\log M(Q)$, and let $e=\min_{k\ge1}[\mathbb Q(\alpha^k):\mathbb Q]$ for a root $\alpha$. With an absolute constant $c_2>0$ there exist a positive integer $a$ and a monic irreducible unit polynomial $R$ such that

~~~math
 Q(T)=R(T^a),\qquad \log M(R)=J,\qquad
 \deg R\le \frac{J}{c_2}\,
             \frac{e(\log(2e))^4}{(\log\log(5e))^3}.                 \tag{7}
~~~

In particular at any fixed caps on $e$ and $J$ all such $Q$ are power substitutions of a finite list of polynomials. The list can also be taken to be the canonical polynomials obtained by dividing all exponents in the support of $Q$ by their greatest common divisor. This greatest common divisor is a multiple of $a$, so this last reduction can only lower the degree.

Choose $k$ attaining $e$ and set $F=\mathbb Q(\alpha^k)$ and $B=F\mathbb Q^{\rm ab}$. The extension $B(\alpha)/B$ splits $T^k-\alpha^k$ since $B$ contains all roots of unity. Its Galois group embeds into the cyclic group of $k$th roots of unity by $\sigma\mapsto\sigma(\alpha)/\alpha$. Put $a=[B(\alpha):B]$. Every element of the image has order dividing $a$, so $\alpha^a\in B$. Base extension to $B$ gives the first inequality in
$ a\le [\mathbb Q(\alpha):\mathbb Q(\alpha^a)]\le a $.
The second follows from the binomial equation. Thus if $R$ is the minimal polynomial of $\alpha^a$, the polynomial $R(T^a)$ has degree $D$ and vanishes at $\alpha$, proving equality with $Q$. Also $J=(D/a)h(\alpha^a)=(\deg R)h(\alpha^a)$.

The element $\alpha^a$ belongs to $F(\zeta)$ for some root of unity $\zeta$. Proposition 5.2 of Amoroso and Zannier bounds its Weil height below by $c_2(\log\log(5e))^3/[e(\log(2e))^4]$ since it is nontorsion. This gives (7). The coefficient bound $|[T^j]R|\le \binom{\deg R}{j}\exp(J)$ now yields the finite list. In particular the circle norm of the original polynomial satisfies
$\log\|Q\|_{\mathbb T}=\log\|R\|_{\mathbb T}\le J+(\deg R)\log2$.
[Amoroso and Zannier, Proposition 5.2](https://iris.unito.it/retrieve/handle/2318/1944877/1212225/AbelianoLMS2.pdf#page=13)

Fix $C,A>0$ and a positive integer $D_0$. At every sufficiently large prime $p$, put $n=\lceil\log_2 p\rceil$ and take any $x\in\mathbb F_p^\times$. If even one monic irreducible nontorsion unit polynomial $Q$ with $Q(x)=0\bmod p$ satisfies

~~~math
              \deg Q\le Cn,\qquad J\le A,\qquad e\le D_0,
~~~

then $|S_n(x)|\ge\exp(c(C,A,D_0)n)$ for a uniform $c(C,A,D_0)>0$. In fact the finite list in (7) gives a bounded circle norm and a positive lower bound on $J$ by Kronecker. To obtain the order needed for lifting, set $r=\operatorname{ord}_p(x)$, $r'=\operatorname{ord}_p(x^a)\le r$ and $u=\deg R$. The polynomials $R$ and $T^{r'}-1$ share a modular root. Their resultant is a nonzero integer since $R$ is irreducible and nontorsion. Bounding each conjugate factor in the resultant by $2\max(1,|z|)^{r'}$ gives

~~~math
                 \log p\le u\log2+r'J\le u\log2+rA .               \tag{8}
~~~

With $u$ bounded, this implies $r\ge(\log p-O(1))/A$. The largest number $b$ of sites with distinct binary sums satisfies $b\log2\le ng$. On a hypothetical sequence with $g\to0$, one therefore has $r>Kb$ for the absolute constant in the measured-rank lifting theorem. This is the precise order condition used in obtaining the inverse bounds above. They give a marked polynomial $P$ of log measure tending to zero, hence distinct from $Q$. Applying the resultant argument for (6) to $W=Q$ contradicts its bounded circle norm. [Lifting when the order exceeds a constant times the measured rank](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

There is also a consequence for unbounded $D/n$ at fixed $A,D_0$. Along every slow sequence with such a mark, (8) still gives $r>Kb$. The inverse estimate gives $\deg P=o(n)$ and $\log M(P)\le (1+o(1))g$. Therefore $\log p\le(\deg P)\log\|Q\|_{\mathbb T}+D\log M(P)$ implies $\liminf gD/n\ge\log2$. In particular, uniformly in $D$ and in the order of $x$, one has $\log |S_n(x)|\ge c(A,D_0)\min(n,n^2/D)$ for every sufficiently large prime. A sequence violating this for constants tending to zero would satisfy both $g\to0$ and $gD/n\to0$, a contradiction.

For any fixed $b,s$ the same positive growth conclusion follows from $J\le A$, $\deg Q\le Cn$, and a pointwise stabilizer of at most $s$ roots of $Q$ having no $A_b$ section. Indeed the stable norm representative of $Q$ has degree $e$ and measure $J$. The stabilizer descent and the near-linear estimate above bound $e$ in terms of $b,s,A$. This gives a criterion at one marked irreducible factor, with no restriction on its coefficients or on the other factors of a given relation.

There is a necessary bound for arbitrary stable degree. Along any sequence of nonzero multipliers with $g\to0$, if a marked $Q$ satisfies $\deg Q\le Cn$ and $\eta\le J\le A$ for fixed $\eta,A>0$, then

~~~math
 \frac{e(\log(2e))^4}{(\log\log(5e))^3}
      \ge \left(\frac{c_2}{A}-o(1)\right)\frac{\log(1/g)}g .
~~~

If $r>Kb$, then $J\ge\eta$ separates $Q$ from the inverse polynomial $P$, so (6) and the circle norm bound give $u\ge(1-o(1))\log(1/g)/g$. If $r\le Kb$, then $r=O(ng)$, so (8) gives $u\ge(1-o(1))n$. Every sum of $n$ two-element sets in $\mathbb F_p$ has size at least $\min(p,n+1)$ by Cauchy–Davenport. Thus $g\ge\log(n+1)/n$ and $\log(1/g)/g\le n$ for large $n$. The same lower bound for $u$ follows at these orders. Combining with (7) proves the estimate in both cases.

An absolute degree cap can be replaced by a cap on the minimum degree of a power **over the cyclotomic field**. Write $e_{\rm ab}=\min_{k\ge1}[\mathbb Q^{\rm ab}(\alpha^k):\mathbb Q^{\rm ab}]$. Choose $k$ attaining this minimum and take $B=\mathbb Q^{\rm ab}(\alpha^k)$ in the same Kummer argument. The order $a$ of the Galois group divides $k$. As $\alpha^a\in B$ and $\alpha^k$ is a power of $\alpha^a$, one has $\mathbb Q^{\rm ab}(\alpha^a)=B$. With this choice of $a$, the minimal polynomial $R$ of $\alpha^a$ still satisfies $Q(T)=R(T^a)$. Rovera's Theorem 1.2 gives an explicit coefficient for the relative height bound over the rational cyclotomic field. It corrects the numerical coefficient in the rational specialization of Amoroso–Delsinne, Theorem 1.3. The earlier Kummer application used an unspecified positive absolute coefficient, for which the corrected bound suffices. Applying it to this power gives

~~~math
 \deg R\le 1.4\cdot10^{42}\,J\,e_{\rm ab}
       \left(\frac{\log(2e_{\rm ab})}{\log\log(5e_{\rm ab})}\right)^4 .
~~~

This bound also applies to the canonical polynomial formed by dividing all support exponents by their greatest common divisor. The finite list argument and (8) transfer both all-order growth bounds to a fixed cap on $e_{\rm ab}$. For a slow sequence with a mark of log measure in $[\eta,A]$ and degree at most $Cn$, the right side of this display must be at least $(1-o(1))\log(1/g)/g$, by the preceding two order cases. [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2)

## A bound on each binary atom and on the short exponential sum

Let $p$ be sufficiently large, $x\in\mathbb F_p^\times$ and $n=\lceil\log_2p\rceil$. For independent fair bits $\xi_i$ write $E_j=-\log\max_y\Pr(\sum_{i=0}^{j-1}\xi_i x^i=y)$ and $z=E_n/n$. Suppose $Q$ is any monic irreducible nontorsion unit polynomial with $Q(x)=0\bmod p$. Put $D=\deg Q$, $J=\log M(Q)$ and $K=\|Q\|_{\mathbb T}$. Then, with an absolute implied constant,

~~~math
 z\gg \min\left\{1,J,\frac nD,\frac{\log(2+\log K)}{\log(2K)}\right\}.
 \tag{9}
~~~

Here $J,K,D$ may all vary and $x$ may have any order. The earlier observed-atom argument treated a polynomial relation with no algebraic unit among its roots. Its estimates also handle a marked irreducible unit once its measure is retained in (9). [Lifting with the observed atom, (3) and (4)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Indeed, for sufficiently small $z$ that argument supplies a marked monic irreducible unit $P$, possibly cyclotomic, with
$H_P=\log M(P)\ll z$ and $d_P=\deg P\ll nz/\log(2+1/z)$.
If $P=Q$, then $J\ll z$. Otherwise $p$ divides their nonzero resultant. Bounding $Q$ at each root of $P$ as in (6) gives

~~~math
  \log p\le d_P\log K+D H_P.
~~~

Since $(\log p)/n\to\log2$, at least one of $Dz/n$ and $z\log K/\log(2+1/z)$ exceeds an absolute positive constant. For the second term, put $u=\log K$. If $u$ is bounded this gives a constant lower bound on $z$. If $u$ is large and $z\le u^{-1/2}$, it gives $zu\gg\log u$. For $z>u^{-1/2}$ the same lower bound follows directly. This proves (9).

For the finite lists obtained from (7), or from its relative-degree form, (9) bounds the largest atom by $\exp[-c\min(n,n^2/D)]$ at every order. In fact along any sequence of such marks with $z\to0$ one has $\liminf zD/n\ge\log2$. To recover that coefficient, let $E_{\alpha}$ be the negative log of the largest atom at a complex root $\alpha$ of the inverse polynomial $P$. In the observed-atom proof every modular fiber maps to at most $\exp(n C(1+w)e^{-2w})$ native values, with $w=(\log2)(\log p)/(8E_n)\asymp1/z$. A largest modular atom therefore gives $E_{\alpha}/n\le z+o(z)$. The native atom inequality gives $I(H_P)\le E_{\alpha}/n$ with $I(h)/h\to1$ as $h\downarrow0$. This yields $H_P\le(1+o(1))z$, including the case $H_P=0$. The finite list gives $J$ bounded away from zero and $K$ bounded above. Hence $Q\ne P$ eventually, $d_P=o(n)$ and the resultant inequality gives the asserted lower limit. [Native atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

More generally, every marked irreducible nontorsion unit polynomial with $D\le Cn$ and $K\le K_0$ gives $E_n\ge c(C,K_0)n$, without a stable-degree or Galois condition. Parseval bounds the squared coefficient sum by $K_0^2$, so at most $K_0^2$ of its integer coefficients are nonzero. Dobrowolski's lower bound for the measure in terms of the number of nonzero coefficients supplies the positive lower bound for $J$ in (9). This use of sparsity concerns $Q$ itself. [Dobrowolski, theorem on p. 186](https://doi.org/10.4153/CMB-1991-030-5)

These atom estimates apply to the original near-maximal frequency count. For $x\ne1$ and $2\le t\le n$, let $N_t$ count the frequencies $h\in\mathbb F_p$ for which $|\sum_{j<t}\exp(2\pi i h x^j/p)|\ge t-1$. The adjacent-phase inequality and decomposition into independent blocks give

~~~math
 \frac{N_t}{p}\le e^4\exp(-E_{t-1})
       \le e^4\exp\left(-\frac{E_n}{\lceil n/(t-1)\rceil}\right).
~~~

For the second inequality, a word of length $n$ consists of $\lceil n/(t-1)\rceil$ blocks of length at most $t-1$. Their individual largest atoms are at least $\exp(-E_{t-1})$, since adjoining independent sites can only decrease the largest atom, and translating the starting exponent only scales the sums. The product of the largest block probabilities contributes to one endpoint. Thus every class above with $D\le Cn$ and a uniform bound $E_n\ge cn$ satisfies $N_t\le p\exp[-(c-o(1))t]$ at $t=\lfloor\log_2 n\rfloor$. In such a class $x=1$ is excluded at large $p$, since its word has at most $n+1$ sums. [Adjacent-phase inequality](../2026-12-14/when-binary-subset-sums-fill-a-cyclic-modulus-at-a-root-of-two.md#near-maximal-frequencies-at-the-original-prefix)
