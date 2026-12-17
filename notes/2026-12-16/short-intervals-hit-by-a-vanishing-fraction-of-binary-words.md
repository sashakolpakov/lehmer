# Short intervals hit by a vanishing fraction of binary words

Put $n=\lceil\log_2p\rceil$ for a prime $p$. Let $x\in\mathbb F_p^\times$ have order at least $n$, let $Z=\sum_{i=0}^{n-1}e_i x^i$ for independent fair bits, and let $S$ be its support. Take any polynomial $f$ of fixed degree $D\ge1$ and any arithmetic progression of nonzero step and length $M\le p^{1-\delta}$, with $0<\delta<1$ fixed. Write $\eta$ for the probability that $f(Z)$ lies in this progression. The coefficients, step and location may all depend on $p,x$.

* If $\eta(n/\log n)^{1/2^D}\to\infty$ along a sequence, every sufficiently late $x$ comes from a fixed finite list of algebraic numbers depending only on $\delta$. In particular $|S|\ge\exp(c_\delta n)$, with $c_\delta>0$ independent of the degree and the probability. Thus a shrinking fraction of ordinary words suffices for an exponential bound at the original multiplier.
* Put $A_D=3\cdot2^D-4$. If $\eta(n/\log n)^{1/(D A_D)}\to\infty$, there is a nonzero scalar $v$ such that **all** $vZ^D$ have centered representatives of magnitude $M p^{o(1)}$. Consequently the optimal interval exponent under this shrinking probability is exactly the one obtained by requiring every value of the monomial to lie in the progression. This applies, for example, to every $\eta\ge(\log p)^{-s}$ with fixed $s<1/(D A_D)$.

The sparse-window argument at the end extends the complete-image conclusion to the probability range of the first assertion. A separate argument with the discrete inverse Littlewood–Offord theorem reaches every fixed inverse power of $n$, with the recovered list then depending on that power. [Inverse-polynomial mass theorem](inverse-polynomial-mass-in-short-progressions-of-polynomial-word-values.md)

The proof uses additive relations among the bit patterns that hit the interval. It gives one integer multiplier for every window of bits, including when the groups that encode those relations have different torsion. [Earlier interval bound and sharp exponent at fixed mass](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md#the-exact-exponent-for-fixed-positive-mass)

## A concentration lemma with an integer multiplier

For every $D\ge1$ and $0<\theta\le1$ there are integers $r_D(\theta),U_D(\theta)\ge1$ with
~~~math
 r_D(\theta)+\log(2U_D(\theta))\le C_D\theta^{-A_D}.
~~~
Suppose a multilinear polynomial $F$ of degree at most $D$ on fair bits, with coefficients in a finitely generated abelian group $G$, has an atom of probability at least $\theta$. Then the degree-$D$ monomials $I$ whose coefficient $a_I$ satisfies $U_D a_I\ne0$ have no matching of size $r_D$. A matching here is a collection of pairwise disjoint sets of variable indices. Group-valued polynomials only use addition and scalar multiplication by integers. The model includes torsion of arbitrarily high prime-power order.

For the linear case, if at least $h$ coefficients have order greater than $m$ (allowing infinite order), every atom has mass at most $C/\sqrt h+2/m$. Indeed Fourier inversion on the compact character group followed by Hölder's inequality bounds any atom by the geometric mean, over those $h$ coefficients $a$, of the integrals of $|\cos(\pi\chi(a))|^h$. We regard a character as taking values in $\mathbb R/\mathbb Z$. The values $\chi(a)$ under Haar measure are uniform on the circle or on the cyclic grid of size $\operatorname{ord}(a)$. The circle integral is $O(1/\sqrt h)$ by Gaussian comparison, and monotonicity on each half circle bounds the grid error by $2/\operatorname{ord}(a)$. This proof also bounds a sum with coefficients multiplied by independent differences of bits, by conditioning on the second bits. Take $m=\lceil C'/\theta\rceil$, $U_1=\operatorname{lcm}(1,\ldots,m)$ and $r_1=\lceil C'/\theta^2\rceil$ with $C'$ large enough. Every coefficient surviving multiplication by $U_1$ has order greater than $m$.

For the induction let $u=U_{D-1}(\theta^2/4)$, $r=r_{D-1}(\theta^2/4)$. Choose
~~~math
 m=\lceil C'/\theta^2\rceil,\quad h=\lceil C'/\theta^4\rceil,\quad
 U_D=u\operatorname{lcm}(1,\ldots,m),\quad r_D=2hr .
~~~
If there were a matching of size $2hr$, designate one variable $y_i$ from each of its monomials. Write $Y$ for these designated bits and $X$ for all the others. Subtracting the target atom, Cauchy–Schwarz conditional on $X$ gives
~~~math
 \Pr\{F(X,Y)-F(X,Y')=0\}\ge\theta^2
~~~
for an independent copy $Y'$. For fixed $Y,Y'$ the difference has degree at most $D-1$ in $X$. In each matching monomial delete its designated variable, leaving a set $I_i$ of size $D-1$. Its coefficient in the difference is $b_i=\sum_j a_{ij}(y_j-y'_j)$, with $a_{ij}$ the original coefficient on $I_i\cup\{y_j\}$. Its diagonal satisfies $\operatorname{ord}(u a_{ii})>m$.

Partition the matching into $2r$ blocks of $h$ rows. In one block $J$, the vector $(ub_i)_{i\in J}$ is a linear polynomial in independent differences, valued in $G^J$. Its column at each $j\in J$ has order greater than $m$ by its diagonal coordinate. The linear bound gives probability at most $C/\sqrt h+2/m<\theta^2/8$ that this entire block is zero. If fewer than $r$ coefficients $ub_i$ survive, at least half the blocks are zero. Markov's inequality makes this event have probability less than $\theta^2/4$. Otherwise the $r$ surviving $I_i$ are disjoint and induction bounds the conditional atom by $\theta^2/4$. This contradicts the preceding lower bound. The size estimate follows from $A_1=2$, $A_D=4+2A_{D-1}$ and $\operatorname{lcm}(1,\ldots,m)\le m!$. For related real-coefficient matching estimates see [Meka, Nguyen and Vu](https://theoryofcomputing.org/articles/v012a011/).

## Recovering small readings with one common multiplier

Normalize the target interval to $[0,M)$ by an affine change of $f$. In a complete block of $L$ consecutive bit positions, freeze outside bits to obtain a section $E\subseteq\{0,1\}^L$ of density at least $\eta$. Put $N=\sum_{j=0}^D\binom Lj$. For each $z\in E$, form its vector $w(z)\in\mathbb Z^N$ of squarefree monomial evaluations through degree $D$, including the constant. Let $\Lambda$ be the integer span of those vectors and put $G=\mathbb Z^N/\Lambda$. The group-valued polynomial whose coefficients are the images of the standard basis vectors $v_I$ evaluates to zero on $E$. By the lemma a set of at most $D r_D(\eta)$ sites meets every degree-$D$ monomial with $U_D v_I\notin\Lambda$. We may take the union of a maximal matching.

For all other degree-$D$ monomials, $U_D v_I$ is an integer combination of evaluation rows with sum of absolute coefficients at most
~~~math
             \exp\big(O(N\log(2N)+\log(2U_D))\big).
~~~
To see the bound, take a row basis of the rational span chosen among the rows, and let $\Lambda_0$ be its integer span. The finite group $\Lambda/\Lambda_0$ has size at most $N^{N/2}$ by Hadamard and the lower bound one for the covolume of any integer lattice in its real span. A shortest path in its Cayley graph writes the class of $U_D v_I$ using at most this many signed rows. Express the remaining vector in the row basis via a nonsingular integer minor. Its determinant has absolute value at least one, and cofactor bounds give the claimed size. This controls the cost inside each block while the multiplier $U_D$ is the same across all blocks.

Apply the integral identity to the multilinear representative of $f(Z)$ in the block. Each row evaluation on $E$ is in $[0,M)$ modulo $p$. At $D$ distinct original sites $I$, the degree-$D$ coefficient is $D!a_D x^{\sum_{i\in I}i}$, with $a_D$ the leading coefficient of the normalized polynomial. We obtain simultaneous integer readings of $v_0 x^k$ of magnitude at most $M\exp(O(N\log(2N)+\log(2U_D)))$, where $v_0=U_D D!a_D$ and $k$ is the sum of the sites of any allowed $I$.

For a run $j,\ldots,j+D$ of unremoved sites, omitting one site gives readings throughout $Dj+\binom D2+[0,D-1]$. These intervals are adjacent as $j$ advances. In each aligned interval of $DL$ exponents for a complete bit block at most $O_D(r_D(\eta))$ exponents lack readings, accounting also for starts crossing its end. Only $O_D(L)$ exponents at the two ends of the full list need separate treatment.

Under the hypothesis of the second assertion choose $L$ with $\eta^{-A_D}=o(L)$ and $L=o((n/\log n)^{1/D})$. Then $N\log(2N)+\log(2U_D)=o(n)$, so $U_D<p$ for large $p$ and $v_0\ne0$. The readings have magnitude $M p^{o(1)}\le p^{1-\delta/2}$, and only $o(n)$ in the first $n$ exponents are missing. The recovery theorem for integer readings with erasures puts $x$ on a finite list of irreducible integer polynomials depending only on $\delta$. Each complete exponent block contains a run of consecutive known readings of length at least the maximum degree on that list, since only $o(L)$ readings are missing. Propagate the recovered recurrence forward and backward from one such run in each block, and use the first and last runs for the remainders. Each site costs at most $O_D(L)$ steps. The finite list bounds all coefficient costs, and a common power of its leading and constant coefficients clears all denominators at cost $\exp(O_{D,\delta}(L))=p^{o(1)}$. Their reductions are units for large $p$. This gives one nonzero scalar $v$ with $|v x^k|_p\le M p^{o(1)}$ at every $0\le k\le D(n-1)$. The $n^D$ terms in the power $Z^D$ preserve this bound up to another $p^{o(1)}$ factor. [Finite-list recovery and positive binary growth](recovering-a-bounded-degree-multiplier-from-integer-readings-with-erasures.md)

In particular, for $T_p=(\log_2p)(\log_2\log_2\log_2p)$, let $m(p,x)$ be the least length of a progression containing at least the prescribed fraction $\eta(p)$ for some polynomial of exact degree $D$. In the range of the second assertion,
~~~math
 \limsup_{p\to\infty}\max_{\operatorname{ord}_p(x)\ge T_p}
     \frac{\log(p/m(p,x))}{\log p}
       =\sup_P \frac{(1-D\log_2 M(P))_+}{\deg P},
~~~
over minimal polynomials of nontorsion algebraic units. Indeed any subsequence with positive length deficit is covered by the preceding argument at a fixed smaller $\delta$. Its exponent is bounded by that for the complete monomial image, and every complete image also meets the mass requirement. The all-words theorem supplies the displayed value. [Complete-image exponent](polynomial-images-of-ordinary-subset-sums-in-short-progressions.md#the-exact-exponent-for-fixed-positive-mass)

## A larger probability range for the exponential support bound

For $D=1$ the argument just given still works on a contiguous block of $n-o(n)$ original sites. Start the index at zero after extracting its initial power of $x$, and count the missing sites of the full $n$-term list as erasures. For fixed $D\ge2$, put $q=2^{D-1}$. Choose $k=o(n)$ with $k\eta^{2q}\to\infty$. This is possible in the stated range. Split off $D-1$ consecutive initial blocks of $k$ sites each and keep the remaining long word. Denote their independent sums by $X_1,\ldots,X_{D-1}$ and the final word by $Y$. For each $X_j$ take a second independent sample $X'_j$.

The probability that *all* $q$ sums obtained by independently choosing $X_j$ or $X'_j$ land after applying $f$ to the total with $Y$ in the target is at least $\eta^q$. Indeed condition on $Y$ and apply the box inequality for nonnegative indicators on a product of $D-1$ spaces. At each duplication of one coordinate, Jensen's inequality applied to its conditional mean squares the preceding lower bound. Averaging over $Y$ gives the assertion. Each event $X_j=X'_j$ has probability $O(k^{-1/2}+p^{-1})$ by the linear Fourier bound, since all the coefficients have order $p$ in the additive group. Their union costs $o(\eta^q)$. Thus one can freeze pairs with every difference nonzero so that the simultaneous event in $Y$ has probability at least $\eta^q/2$.

The signed difference of the $q$ values is an affine function of $Y$ with slope $D!a_D\prod_j(X'_j-X_j)\ne0$. On the simultaneous event this function lies in an interval of length $O_D(M)$. By hypothesis $(\eta^q/2)\sqrt{n/\log n}\to\infty$. Apply the linear case on the remaining long word with any fixed slightly smaller exponent deficit. Finite-list recovery and the order condition now give $|S|\ge\exp(c_\delta n)$ at the original multiplier. This proves the first assertion. The uniform growth problem still includes multipliers for which every such short interval has even smaller probability.

## Recovering the full monomial image from separated windows

In fact the finite-list conclusion in the preceding section gives the exact interval exponent throughout the same probability range. For every fixed $D\ge1$,

~~~math
 \eta(n/\log n)^{1/2^D}\longrightarrow\infty
 \quad\Longrightarrow\quad
 \max_{z\in S}|v z^D|_p\le M p^{o(1)}
 \quad\text{for some }v\in\mathbb F_p^\times.                         \tag{3}
~~~

This includes $\eta\ge n^{-s}$ for every fixed $s<2^{-D}$. The linear case was proved above. For $D\ge2$ use the resulting finite list to fix a primitive relation $P(x)=0\bmod p$ with degree $d$ and coefficients bounded in terms of $\delta$ alone. Its leading and constant coefficients are nonzero and prime to sufficiently large $p$. It suffices to recover $d$ consecutive integer readings in each of a growing number of separated windows.

In a window of $L$ consecutive bits, freeze the outside bits at values giving a section $E$ of density at least $\eta$. Consider the rational multilinear polynomials through degree $D$ vanishing on $E$. There is one polynomial in this space whose nonzero degree-$D$ coefficients include every monomial occurring in degree $D$ anywhere in the space. This follows by avoiding finitely many proper hyperplanes. Call those monomials the edges of a hypergraph and take the union $J$ of a maximal matching. When there are no edges, take $J=\varnothing$. Every degree-$D$ monomial avoiding $J$ has its coefficient functional in the rational span of the evaluation rows on $E$.

For $D\ge3$ the real polynomial atom bound at matching size $k$ is $k^{-1/2+o_D(1)}$ as $k\to\infty$. Indeed pass from bits to independent signs and scale to make the nonzero top coefficients have magnitude at least one. The interval bound then controls the atom at zero. Since $\eta\ge n^{-1/2^D}$ eventually, $|J|\le n^{2^{1-D}+o_D(1)}$. Choose $L=\lfloor n^a\rfloor$ with $2^{1-D}<a<1/D$. Thus $|J|=o(L)$ and $L^D\log(2L)=o(n)$. [Meka, Nguyen and Vu, Theorem 1.6](https://theoryofcomputing.org/articles/v012a011/v012a011.pdf#page=3)

For $D=2$, an exact quadratic atom on $k$ disjoint nonzero quadratic monomials has mass at most $C/\sqrt{k}$. Fixing fewer than $k$ bits leaves one of these monomials untouched with its original nonzero coefficient, so the polynomial remains nonconstant. This verifies the robust-dependence hypothesis of the sharp quadratic theorem. Hence $|J|=O(\eta^{-2})$. Condition (3) permits $L$ with $\eta^{-2}=o(L)$ and $L=o((n/\log n)^{1/2})$, giving the same two estimates. [Kwan and Sauermann, Theorem 1.1](https://www.cambridge.org/core/journals/compositio-mathematica/article/resolution-of-the-quadratic-littlewoodofford-problem/39B771834C29F128E37F15BEB034B132)

Set $N=\sum_{j=0}^D\binom Lj$. Choose $t\to\infty$ so slowly that $tN\log(2N)=o(n)$ and $tL=o(n)$. Use $t$ windows with starts $\lfloor j(n-L)/(t-1)\rfloor$, $0\le j<t$. In each window choose **one** basis of evaluation rows and a nonsingular square minor on pivot columns of that basis. Write $u_j$ for its absolute determinant. Cramer's rule expresses $u_j$ times every allowed coefficient functional as an integral combination of the same basis rows, of coefficient one-norm at most $N^{1+N/2}$ by Hadamard. Equality on the pivot columns gives equality on all columns because both sides are in the row span. In particular $1\le u_j\le N^{N/2}$. The product $U=\prod_j u_j$ satisfies $\log U=o(n)$ and is prime to $p$ eventually.

As in the earlier integral argument, multiply the local coefficient readings by $U/u_j$ to obtain readings with the common scalar $w=U D!a_D$ of size at most $M\exp(O(tN\log(2N)))=M p^{o(1)}$. In each aligned exponent interval, all but $O_D(1+|J|)=o(L)$ of its $DL$ exponents have such readings. Thus each window supplies $d$ consecutive readings. The distance from any exponent in $[0,D(n-1)]$ to a supplied run is at most $H=O_D(L+n/t)=o(n)$, increasing $H$ to an integer if needed.

From the closest run propagate $P$ forward or backward. At each step the sum of absolute coefficients increases the size by at most a fixed factor, and the only denominators introduced are powers of the leading coefficient $a$ or constant coefficient $b$ of $P$. One common integer $(|ab|)^H$ clears every such denominator and increases sizes by $\exp(O_\delta(H))=p^{o(1)}$. The readings from different runs may be chosen independently because after reduction they all equal the corresponding power times $v=(|ab|)^H w\ne0$. This gives $|v x^k|_p\le M p^{o(1)}$ at every required exponent. Expanding $Z^D$ costs at most another factor $n^D$, proving (3). The upper bound for the interval exponent follows at each fixed positive deficit, and the lower bound in the all-words theorem applies at probability one. Thus the displayed exact exponent above holds throughout (3).
