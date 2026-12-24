# All fixed powers for signed returns after removing short zero subsums

Let $p>2^{n-1}$ be an odd prime, $x$ of order at least $n$ modulo $p$, and $d$ the largest number of sites in $[0,n)$ on which the powers of $x$ have distinct binary subset sums. Put $\delta=d/n$.

Fix integers $K\ge1$ and $A\ge4$. A word has digits in $[-K,K]\cap\mathbb Z$. Its weight $`|v|`$ counts nonzero digits. A return satisfies $`\sum_j v_j x^j=0`$. A subword here keeps some of the nonzero digits unchanged and sets all others to zero. A primitive return is nonempty and contains no proper nonempty returning subword.

Write $Z(z)$ for the sum of $`z^{|v|}`$ over all returns. Write $`R_A(z)`$ for the same sum **excluding every word with a nonempty returning subword of weight below $A$**. Both include the empty word. Let $`\mathcal P_{<A}`$ be the primitive returns of weight below $A$.

**Theorem.** For $\delta$ sufficiently small in terms of $K,A$ and $`0<\lambda\le1`$, put $z=\lambda\delta$. Then

~~~math
    \boxed{\begin{aligned}
         \ln R_A(z)&\ll_{A,K} d\lambda^A,
         \\ \ln Z(z)&\le \sum_{v\in\mathcal P_{\lt A}}z^{|v|}
                                  +O_{A,K}(d\lambda^A).
    \end{aligned}}                                                     \tag{1}
~~~

The short primitive returns occupy only $`O_{A,K}(1)`$ translation classes. The second estimate can be sharpened to within $`O_{A,K}(d\lambda^A)`$ in both directions by using the log count of distinct words formed from disjoint short primitive returns, as shown below. The constants depend on $A$. No conclusion about an interval of zero limiting pressure or a uniform lower bound on $\delta$ follows here.

For every fixed alphabet we get $`\ln Z(z)\ll_K d\lambda^4`$, and **for signed binary differences** ($K=1$) we get $\ln Z(z)\ll d\lambda^6$. These follow from (1) at $A=4,6$ respectively by the short exclusions proved below. For $K=1$ and every fixed $A\ge6$, the full estimates imply

~~~math
        \frac{\ln Z(\lambda\delta)}d\ll_A\lambda^A+\delta^5\lambda^6,
        \qquad \frac{\mathbb E D(J)}d\ll_A\lambda^A+\delta^5\lambda^6
~~~

where $D(J)$ is defined below. Thus, after taking an upper limit as $\delta\to0$, both normalized quantities decay faster than every fixed power of $\lambda$ as $\lambda\downarrow0$.

## The loss on a random sample

On a mask $J$ obtained by sampling each site independently with probability $z$, let $D(J)$ be the minimum number of sites one must delete to make all readings with digits in $[0,K]\cap\mathbb Z$ distinct. Let $`D_{<A}(J)`$ be the minimum number to hit all returns of weight below $A$ other than the empty word. For the same inputs,

~~~math
       \boxed{\displaystyle
         \ln\mathbb E\exp(D(J)-D_{\lt A}(J))\ll_{A,K}d\lambda^A.}        \tag{2}
~~~

Indeed perform an optimal deletion for the short returns. On what remains take any maximal disjoint packing of nonempty returns. Deleting their union suffices. Their union with its digits is itself a return counted by $`R_A`$, since no short return remains on the mask. Thus the exponential of the extra cost is bounded by the sum of $`e^{|v|}`$ over all returns counted by $`R_A`$ supported in $J$. Its expectation is $`R_A(ez)`$, proving (2) by (1), with the unrestricted bound when $e\lambda>1$. This uses [the packing argument](../2026-12-22/the-fraction-of-a-random-set-lost-to-subset-collisions.md) after the first deletion. The proof works with any chosen minimum deletion and includes an exponential tail by Markov. In particular

~~~math
      \mathbb E D(J)\le \sum_{v\in\mathcal P_{\lt A}} z^{|v|}
                                     +O_{A,K}(d\lambda^A).
~~~

## A pressure estimate on lists with no short relations

We first work on any sublist $\mathcal I$ of the concatenation of $B$ lists

~~~math
                  (c_i x^j)_{0\le j\lt n},\qquad c_i\ne0
                        \quad (1\le i\le B).
~~~

The multipliers are arbitrary and may depend on the input. Write $`a_j`$ for the resulting entries indexed by sites $j\in\mathcal I$, and $`Z_{\mathcal I,K}`$ for their signed return sum. In this section $d,\delta$ always refer to the original single list.

**List estimate.** There is an integer $W=W(A,K)$ independent of $B$ such that if no nonzero integer relation on at most $A+1$ sites has coefficient magnitudes at most $W$, then

~~~math
                 \ln Z_{\mathcal I,K}(\lambda\delta)
                              \ll_{A,K,B} d\lambda^A.                  \tag{3}
~~~

We can require $n$ sufficiently large in terms of the fixed parameters. It matters that we can choose the forbidden coefficients before bounding the number of lists.

Write $P(b)$ for this assertion with exponent $b$ on the right, allowing $W$ to depend on $b$ as well, for every fixed alphabet. Put $N=A+2$. We prove

~~~math
             P(2),\qquad P(b)\Longrightarrow P(b+1/(2N))
                                         \quad(2\le b\lt A).             \tag{4}
~~~

The starting estimate follows by [the exponential and Hölder argument](near-cubic-pressure-for-every-fixed-digit-alphabet.md#induction-over-the-exponent). Each of the $BK$ harmonic lists can be completed to length $n$ by positivity of the Fourier coefficients in the exponential. Its nonzero multiplier leaves the translated dissociated set estimate unchanged. For large $\lambda$ use the bound $2KB n\lambda\delta$ on the logarithm. Thus (4) implies (3) in finitely many steps.

Fix $b,K$ in the step of (4). Take $\lambda$ sufficiently small and put

~~~math
   u=\lambda^{1/N},\qquad r=2\lambda\delta/u,\qquad
   T=2N^2,\qquad \tau=1/(4N),\qquad
               h_s=u^{(A+1-s)(1-\tau)}\quad (0\le s\le A+1).
~~~

Use independent masks $J$ of density at most a fixed multiple of $r$ and write $`Q_J(v)`$ for the mean of $`\cos\theta_v`$, $`\theta_v=2\pi yv/p`$, relative to uniform $y$ modulo $p$ tilted by

~~~math
           \exp\left(4u\sum_{j\in J}\sum_{m=1}^K \cos\theta_{m a_j}\right).
~~~

We use two facts from [the independent mask estimates](near-cubic-pressure-for-every-fixed-digit-alphabet.md#high-moments-on-an-independent-mask).

* Uniformly for $v\ne0$, $`\mathbb E Q_J(v)\ll\lambda`$. This applies also to the multiset sum of any fixed number of independent masks and any fixed number of repetitions of each. Indeed in [the Poisson averaging proof](a-uniform-power-saving-for-sparse-signed-returns.md#random-masks-and-a-uniform-bound-on-all-character-means) increase the coupling by a fixed factor for repetitions. The total nonconstant coupling per site after averaging is still $O(ru)$. Translate all lists by the same exponent and extend **each** to twice its length, using Hölder with the original dissociated set on all harmonic lists. This introduces only constants depending on $B,K$ and the fixed density and multiplicity bounds.
* If $F$ is an increasing nonnegative function of an independent mask, with each increment at most $D$, then for any fixed power of two $q$,

~~~math
                   \|F\|_{L^q(v)}\ll_q D+\mathbb E_{q^2 v}F          \tag{5}
~~~

where the argument is the mask density. This is [the moment inequality (4)](near-cubic-pressure-for-every-fixed-digit-alphabet.md#high-moments-on-an-independent-mask). Every enlarged density below is a fixed multiple of $r$, so can be taken below one.

## A maximum over any fixed number of independent tests

Here is the moment argument needed when the list length grows. Let $`B_1,\ldots,B_s`$ be independent masks with independent coordinates, and let $J$ be an independent random object. For a nonnegative array $`D(j_1,\ldots,j_s;J)`$ put

~~~math
       G=\mathbb E_J \max_{j_1\in B_1,\ldots,j_s\in B_s}
                                             D(j_1,\ldots,j_s;J).
~~~

Empty maxima are zero. Then for any fixed power of two $q$,

~~~math
       \boxed{\displaystyle
          \|G\|_q\ll_{s,q}
             \sum_{U\subseteq[1,s]}
             \sup_{j_U}\mathbb E_{J,B_{U^c}}
                    \max_{j_l\in B_l,\ l\notin U}D(j_1,\ldots,j_s;J).} \tag{6}
~~~

An empty set of maximization indices means evaluation at the specified tuple. This bound takes the supremum over the fixed indices **after** the remaining expectation.

Prove this by induction on $s$, starting at zero. For $U\subseteq[1,s]$ let

~~~math
       G_U=\max_{j_l\in B_l,\ l\in U}\mathbb E_J
                           \max_{j_l\in B_l,\ l\notin U} D .
~~~

Thus $`G_\varnothing=G`$, $`G_U\le G`$, and $`G_{[1,s]}`$ is bounded by the term with all indices fixed in (6). Given $l\notin U$, consider only the randomness of $`B_l`$. Each drop of $`G_U`$ under deletion of a single member of $`B_l`$ is at most $`G_{U\cup\{l\}}`$. Their sum is at most $`G_U`$. Indeed fix a maximizing outer tuple before deletion. For each $J$ only a unique maximizing choice in the $`l`$th slot can cause a drop in the inner maximum. Integrate and use this same outer tuple after each deletion.

Use the independent-coordinate variance inequality in deletion form on $`G_U^a`$ for $a=q/2$ when $q\ge2$. With $`\mathbb E_l`$ denoting expectation in $`B_l`$ it gives

~~~math
      \mathbb E_l G_U^q\le(\mathbb E_l G_U^a)^2+
                          a^2\mathbb E_l[G_{U\cup\{l\}}G_U^{q-1}].
~~~

Hölder and induction on the power of two bound the conditional $q$-norm by $`O_q(\mathbb E_l G+\|G_{U\cup\{l\}}\|_{L^q(B_l)})`$. Taking the norm in the other masks, the term $`\mathbb E_l G`$ is controlled by the induction on $s$. Simply include $`B_l`$ in the environment $J$ and maximize over its slot inside the array. The right-hand terms of this smaller problem occur in (6). Descend from the full $U$ to the empty set to prove (6).

## Successive neighbor tests

Fix an incoming site $i$, and $`c=k a_i`$ with $1\le k\le KT$. Omit $i$ from all masks in this section. For $s$ slots and bound $D$ use the maximum

~~~math
       R_s(D)=\max Q_J\left(c+\sum_{l=1}^s m_l a_{j_l}\right),
                     \qquad j_l\in B_l,\quad |m_l|\le D .
~~~

The multipliers $`m_l`$ are integers, including zero. Slots may coincide. At $s=0$ take the single value $`Q_J(c)`$. Set $`D_s=(s+1)KT`$. Require

~~~math
                  W\ge KT+A(D_A+KT).
~~~

Thus every tested label for $s\le A$ and $`D\le D_s+KT`$ is nonzero, even after coincidences, since the incoming site has been omitted. For independent masks and any fixed power of two $q$, use a harmonic alphabet through $\max(D,K)$ on the test masks at coupling $4u$ solely to bound the first moment. This is allowed since the Poisson estimate holds at any fixed alphabet. We have

~~~math
                    \left\|\mathbb E_J R_s(D)\right\|_q
                                     \ll_q\lambda/u^s .               \tag{7}
~~~

Indeed apply (6) to the array maximized over the finitely many coefficient choices. After fixing any subset of the indices, fix their coefficients as well and sum over the boundedly many choices. The remaining first target is nonzero. Add one copy of each maximizing test site with the enlarged alphabet, then the rest of the test masks. Each copy contributes at least $2u e^{-4\max(D,K)u}$ times the previous mean at the shifted label by positivity of the Fourier coefficients and the bound on the normalizer. This works also for a zero shift or repeated site. The first moment at the first target is $O(\lambda)$ after all the additions. This proves (7).

Say an event is negligible if its probability is $`O_M(u^M)`$ for every fixed $M$, with constants depending also on the other fixed parameters. We claim the following bounds by backward induction for $A\ge s\ge0$.

* For independent masks, $`R_s(D_s+KT)\le h_s/4`$ outside a negligible event.
* For $s\ge1$ we have $`R_s(D_s)\le h_s`$ outside a negligible event even with the last mask $`B_s`$ replaced by $J$.

For the first assertion, at $s=A$ use the deterministic bound $4Ku$ on a single increment in $J$, from differentiating and bounding each covariance by one. At $`s<A`$, on all subsets of a mask satisfying the second assertion at $s+1$, the increments are at most $`4Ku h_{s+1}`$. Indeed differentiating a cosine mean gives the covariance with the inserted harmonic. The product of cosines bounds this by the maximum of the two neighboring means, which is controlled by the next test since $`D_s+KT=D_{s+1}`$. We use monotonicity of the means and of the maximum in the active sites. Both cases give the increment bound $`4Ku h_{s+1}`$ since $`h_{A+1}=1`$.

With other masks fixed, replace the maximum as a function $F$ of $J$ by

~~~math
          \min_{I\subseteq J}\big(F(I)+4Ku h_{s+1}|J\setminus I|\big).
~~~

This increasing function has the stated increment bound everywhere and equals the original off the negligible event. Apply (5) conditionally in $J$, then (7) at the increased density, and restore the negligible event using $0\le F\le1$. It follows that

~~~math
       \|R_s(D_s+KT)\|_q\ll_q u h_{s+1}+\lambda/u^s\ll u^\tau h_s .
~~~

Markov at arbitrarily large fixed orders proves the first assertion.

For the second assertion, write $`L_j(J)`$ for the test with the last index fixed at $j$, using $`D_s`$, and $`L'_j(J)`$ for the enlarged test using $`D_s+KT`$. A witness $j\in J$ with $`L_j(J)>h_s`$ satisfies

~~~math
                         L'_j(J\setminus\{j\})>h_s/4.                \tag{8}
~~~

Indeed expand the exponential at site $j$ in harmonics. Its coefficients sum to $e^{4Ku}$ and those of order above $KT$ in absolute value have sum $`O_K(u^{T})`$ by the Taylor expansion. The denominator for insertion is at least one by positivity. Shifting the tested label by an allowed harmonic changes only the last coefficient, even if other slots coincide with $j$. This gives $`L_j(J)\le e^{4Ku}L'_j(J\setminus\{j\})+O_K(u^T)`$, proving (8).

For completeness let $v$ be the density of $J$ and let $Y$ count all indices with $`L'_j(J)>h_s/4`$. Testing independently at density $v$ sees one with probability at least $(1-e^{-1})\min(1,vY)$. Its expectation is negligible by the first assertion. Discard $vY\ge1$. For any witness as in (8) the smaller mask still has $`vY<1`$ by monotonicity. Summing probabilities over the possible deletions bounds the remaining probability by
$`\frac v{1-v}\mathbb E[Y\mathbf1_{vY<1}]`$, which is negligible. This completes the induction. In particular at density $r$,

~~~math
           \left\|Q_{J\setminus\{i\}}(k a_i)\right\|_q
                            \ll_q h_0\qquad (1\le k\le KT)            \tag{9}
~~~

for each fixed power of two $q$.

## The rank and the contour shift

Sample a mask $J$ at density $r$ in the full list $\mathcal I$. In its integer relation lattice minimize log covolume plus a fixed price times codimension, taking greatest rank in ties. Let $l$ be this rank, $M$ the minimizing lattice, and $\Pi$ projection off its span. The [sampled rank estimate](near-cubic-pressure-for-every-fixed-digit-alphabet.md#bounding-the-sampled-rank-using-a-larger-fixed-alphabet) gives

~~~math
                  \mathbb E_r l\ll d(\lambda/u)^b .                  \tag{10}
~~~

More precisely take the price in the [projection comparison](near-cubic-pressure-for-every-fixed-digit-alphabet.md#projection-and-insertion-with-several-digits) large enough to give error $`O_K(|J|u^T)`$ in the log count. The exponent there grows as a positive constant depending on $K$ times the exponential of twice the price. For a larger fixed alphabet $K'$ depending only on this price, the rounding and volume argument there gives at least $e^l$ words in $M$ with digits bounded by $K'$. Hence $`\mathbb E_r l\le\ln Z_{\mathcal I,K'}(r)`$ and $P(b)$ gives (10). Increase $W$ to meet its requirement for $K'$. None of these choices depends on $B$.

Call a site exceptional if $`1-\Pi_{ii}>(10KT)^{-2}`$, also calling every site exceptional if $M$ is nonsaturated in the ambient integer lattice. The number is $`O_{K,T,B}(l)`$ by the trace, or because in the nonsaturated case the determinant is at least $p$, forcing $`l\gg_{K,T} n`$ while $`|J|\le Bn`$.

As in the same projection comparison, insert the sites in any order on the character torus of $\mathbb Z^J/M$ or directly on the prime group if nonsaturated. The one-site exponential with couplings $4u$ divided by its constant Fourier coefficient dominates the return factor $`1+2u\sum_{m=1}^K\cos(m\theta)`$ coefficientwise. Its positive-frequency coefficients sum to $`O_K(u)`$ and those above $KT$ cost $`O_K(u^T)`$. Writing $`q_i(k e_i)`$ for the mean cosine at the incoming coordinate with the preceding couplings, the insertion bound gives

~~~math
     \ln Z_{J,K}(u)\le O_K(|J|u^T)
                    +O_K(u)\sum_{i\in J}\sum_{k=1}^{KT}q_i(k e_i),
       \qquad q_i(k e_i)\le Q_{J\setminus\{i\}}(k a_i).
~~~

The last inequality uses monotonicity and restriction to the modular characters.

For a regular site set $`w_j=\Pi_{ij}/\Pi_{ii}`$. This direction vanishes on $M$, $`w_i=1`$ and $`\sum_{j\ne i}w_j^2\le 2(10KT)^{-2}`$. Shift the angles by $`\mathrm i t w_j`$ with $t=T\ln(1/u)$. The integral of the complex character at $`k e_i`$ against the preceding exponentials is unchanged. Indeed average also over a real shift in the direction $w$ on a period, then move that contour by analyticity and periodicity. The direction is rational. Taking absolute values gives

~~~math
       q_i(k e_i)\le \exp\left(-kt+
              4u\sum_{j\ne i}\sum_{m=1}^K(\cosh(m t w_j)-1)\right)
                            \ll_{K,T} u^T\qquad (k\ge1).
~~~

The positive term is $`O_{K,T}(u^{4/5} t^2)=o(1)`$ since $`Kt\max_{j\ne i}|w_j|\le\ln(1/u)/5`$.

At exceptional sites apply Hölder over positions and masks, using (9), (10) and independence of membership of $i$ from the mask omitting it. We obtain

~~~math
 \begin{aligned}
  \ln Z_{\mathcal I,K}(\lambda\delta)
      &\le\mathbb E_r\ln Z_{J,K}(u)
      \\ &\ll_{q} nr u^T+u h_0\,[d(\lambda/u)^b]^{1-1/q}(nr)^{1/q}
      \\ &\ll_q nr u^T+d\,u^{N-(A+1)\tau}(\lambda/u)^{b-(b-1)/q}.
 \end{aligned}
~~~

The first inequality is the [change of density](near-cubic-pressure-for-every-fixed-digit-alphabet.md#projection-and-insertion-with-several-digits) from $r/2$ to at most $r$, since the positive Fourier factors multiply conditional inclusion odds by at most $1+2Ku$. Choose $q$ so large that $(N-1)(b-1)/q\le1/4$. The exponent of $\lambda$ in the last term is

~~~math
                b+\frac{N-b-(A+1)\tau-(N-1)(b-1)/q}{N}
                          \ge b+1/(2N).
~~~

The first term is smaller, proving (4) and the list estimate.

## Finitely many kinds of sums to test

We now remove the no-relation hypothesis. Call a symbol a nonempty word with its specified positions and digits. Its label is its sum in the prime group. Its type is the pattern of its digits after subtracting its first position from every position. Thus a symbol of type $F$ starting at $j$ has label $x^j F(x)$ with $F$ an integer polynomial. Distinct occurrences of one type have distinct anchors $j$. Its size is the number of occupied positions.

For small enough $\delta$, every relation of bounded coefficient one-norm on the original positions holds simultaneously at the same nontorsion algebraic unit $\alpha$ reducing to $x$. Here the bound on the one-norm is any fixed constant chosen in advance. Indeed the binary log count per site is at most $\delta\ln(\mathrm e/\delta)$, and the [common lift (3)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) applies to all the stated coefficients. Below it suffices to take the bound $K(A+1)A W$ with $W=W(A,1)$ from (3). The number of types may depend on $A,K$ but this coefficient bound does not depend on the number of types.

Suppose we have a bounded number of types of size below $A$, each with nonzero label. A relation on $2\le m\le A+1$ distinct symbols with integer coefficients of magnitudes from one through $W$ will be called minimal here if no nonempty proper subsum vanishes with these coefficients. There are boundedly many possibilities for their types, coefficients and **relative anchors**, uniformly in the input. Indeed fix the ordered types $`F_i`$ and coefficients $`b_i`$. For a relation with anchors $`j_i`$ we have

~~~math
        \sum_{i=1}^{m-1}\frac{-b_i F_i(\alpha)}
                              {b_m F_m(\alpha)}
                               \alpha^{j_i-j_m}=1 .
~~~

The denominators and numerators are nonzero by reduction. The lift applies after collecting the original positions, including when some supports overlap. The equation is nondegenerate since a zero subsum upstairs would remain zero modulo $p$. Use [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://arxiv.org/pdf/math/0409604#page=2) on the product of $m-1$ copies of the cyclic group generated by $\alpha$. In dimension $m-1$ its rank is $m-1$, so the solution count is bounded by $\exp((6(m-1))^{3(m-1)}m)$ independently of the coefficients. Each solution determines the integer differences because $\alpha$ is nontorsion. For $m=2$ uniqueness is immediate. In particular each individual symbol occurs in boundedly many such relations. The same argument with singleton types and unit coefficients gives $`O_{A,K}(1)`$ translation classes for $`\mathcal P_{<A}`$.

## Combining disjoint symbols

Start with all possible singleton symbols, allowing each nonzero digit through magnitude $K$. Enlarge the collection by the following rule. Take a minimal relation as above on symbols with **pairwise disjoint supports**. Form their union with its original digits unchanged. The auxiliary coefficients of the relation are used only for selecting the symbols. The label of their union is their ordinary sum. If the size is below $A$ and the label is nonzero, include this new symbol. If the size is at least $A$, record the union separately as a large symbol, allowing a zero label in this case. Do not use large symbols for further combinations.

There are $`O_{A,K}(1)`$ types throughout, including large ones. To see this, construct the small symbols in increasing order of size. Each new one combines strictly smaller ones, and their types and relative anchors have boundedly many choices by the preceding argument. Their union has a determined type. Record the large ones from the resulting finite list of small types by the same argument. Thus each collection contains $`O_{A,K}(n)`$ symbols. Take just one copy of each actual word.

For a return counted by $`R_A`$, start with its singleton symbols. Whenever there is a forbidden relation for (3) among the remaining symbols, take a minimal subsum and combine those symbols. The supports are disjoint by construction. A union of size below $A$ has nonzero label by the definition of $`R_A`$. Set any large union aside. Since the number of remaining symbols strictly decreases, at termination their labels have no forbidden relation. The large symbols set aside and the final small symbols together specify the original word. Resolve all choices in a fixed order, so this is an injection into such pairs of sets.

## Containing every admissible support with positive probability

On the universe of small symbols form a hypergraph with a forbidden edge for each support of a minimal relation in the stated range. Include also pairs of symbols with overlapping original positions. Its maximum degree is $`O_{A,K}(1)`$ by the relative anchor bound and the bounded sizes and number of types. Indeed a given position belongs to at most one symbol per choice of type and offset within that type. Each final set of small symbols above contains no edge.

There is a random set $U$ containing no edge such that for any fixed edge-free set $I$,

~~~math
                           \Pr(I\subseteq U)\ge c^{|I|}               \tag{11}
~~~

with $`c=c_{A,K}>0`$. Sample symbols independently at probability $1/2$ and remove all vertices in any fully sampled edge. It suffices to retain all of $I$ initially and exclude every outside vertex sharing an edge with $I$. There are only $`O_{A,K}(|I|)`$ such vertices.

For a fixed choice of the large symbols the required residual label $y$ is fixed. Each remaining symbol has weight at most $z$, meaning its contribution $`z^{|v|}`$ is at most $z$. By (11) the sum of contributions over admissible residual sets with label $y$ is bounded by the expectation of the following count on $U$,

~~~math
       \sum_{I\subseteq U:\ \sum_{j\in I}a_j=y}(z/c)^{|I|},
~~~

where $`a_j`$ now denotes the label of a symbol. For sufficiently small $\lambda$, this is at most $`Z_{U,1}(z/c)`$. Indeed allow both signs, then Fourier inversion with nonnegative factors $1+2(z/c)\cos\theta$ bounds every target count by the zero target count. Each $U$ is a sublist of boundedly many geometric lists of length $n$ with nonzero multipliers $F(x)$, with no relation forbidden by (3). Its log count is $`O_{A,K}(d\lambda^A)`$ by (3). For $\lambda$ bounded away from zero we can use the unrestricted original count directly.

Dropping all restrictions on the chosen large symbols now costs at most

~~~math
            \prod_{v\ \mathrm{large}}(1+z^{|v|})
                      \le \exp(O_{A,K}(n z^A))
                      \le \exp(O_{A,K}(d\lambda^A)).
~~~

This proves the bound for $`R_A`$. The large symbols could have any label because the residual bound was uniform in $y$.

Finally any return is the disjoint union of a word made from short primitive returns and a return counted by $`R_A`$, by repeatedly extracting a primitive returning subword of size below $A$. Write $`C_A(z)`$ for the count of **distinct** words made from disjoint short primitive returns, including the empty word. Then

~~~math
      C_A(z)\le Z(z)\le C_A(z) R_A(z),\qquad
              C_A(z)\le\prod_{v\in\mathcal P_{\lt A}}(1+z^{|v|}).
~~~

This proves both assertions of (1), as well as $`0\le\ln Z(z)-\ln C_A(z)\ll_{A,K}d\lambda^A`$.

## Short exclusions and root moments

The lift above is reciprocal with $\ln M(\alpha)=o(1)$ as $\delta\to0$. A two-term relation is impossible since no nonzero power of $\alpha$ is a rational unit. In a trinomial divide by one power to write $a X+b Y+c=0$ with $X,Y$ nonzero powers of $\alpha$ and $a,b,c$ nonzero integers. Applying inversion and multiplying the expressions for $-b Y$ and $-b/Y$ gives $a^2+c^2+ac(X+1/X)=b^2$. Thus $X$ has degree at most two. The relative norm of $\alpha$ down to $\mathbb Q(X)$ is a nontorsion unit, since raising it to the corresponding power gives $X^{[\mathbb Q(\alpha):\mathbb Q(X)]}$. Its Mahler measure is at most $M(\alpha)$ by grouping embeddings. This contradicts finiteness at bounded degree and bounded measure.

For $K=1$, if four signed powers sum to zero, so do their inverses by reciprocity. The monic polynomial with these four signed values as roots has zero coefficients of degrees three and one. Hence its roots come in opposite pairs, which is impossible for distinct exponents. The [uniform factor gap for signed five-term polynomials](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) also excludes five terms, since after removing the initial monomial the minimal polynomial of the lift would be a noncyclotomic factor of the signed polynomial, giving $M(\alpha)\ge 1+31/840000$. This proves the stated fourth and sixth power bounds.

For the roots $`\xi_{b,i}`$ of the [balanced signable set polynomials](the-rank-from-the-roots-of-the-signable-set-polynomial.md#including-the-number-of-splittings), the [circle count and annulus summation](a-uniform-power-saving-for-sparse-signed-returns.md#the-second-moment-and-its-tail) give, for each fixed $`0<s<6`$,

~~~math
          \frac1n\sum_i |\xi_{b,i}|^s
            \ll_s \begin{cases}
                  1 & s<1,
                  \\ 1+\ln(1/\delta)&s=1,
                  \\ \delta^{1-s}&1\lt s<6 ,
                \end{cases}
~~~

uniformly in $b\ge0$ for sufficiently small $\delta$. Indeed the count above $R\ge4/\delta$ is $O(d(\delta R)^{-6})$ by Jensen and the signed bound. Below this range it is $O(\min(n,n/R))$. The orders for $s\ge1$ match the annular lower estimates at fixed $b$.
