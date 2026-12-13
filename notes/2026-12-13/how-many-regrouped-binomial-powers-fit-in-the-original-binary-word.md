# How many regrouped binomial powers fit in the original binary word?

Let $F(T)=T^k\pm T^l$ with $0\le l<k$, and let a signed word mean a polynomial with coefficients $-1,0,1$. One possible way of using many distinct binary sums at $F(x)$ is to regroup its powers into directions $A_i(F(x))$ and realize each direction as an original signed word $W_i(x)$. Disjoint supports for the $A_i$ preserve the original binary independence at the image when that image list is dissociated. Disjoint supports for the $W_i$ allow all sums of the directions in a translate of the original binary cube. The following bounds also cover some overlapping supports. [Growth of the image powers](binary-walks-generated-by-sums-and-differences-of-two-original-powers.md)

## Formal identities allow only a bounded number of directions

For any nonmonomial integral Laurent polynomial $F$ with lowest two terms $aT^l+bT^{l+q}$, suppose $V=\pm T^z F^m U$ for two nonzero integral Laurent polynomials $U,V$ of coefficient height at most $B$. If $|a|=1$ then $m|b|\le2B$. If $|a|\ge2$ then $|a|^m\le B$. Indeed after removing the lowest monomial of $U$, the two coefficients of $F^mU$ at its bottom exponent and $q$ above it are $a^m U_0$ and $a^m U_q+m a^{m-1}b U_0$. The nonzero integer $U_0$ has magnitude at least one. Thus over the formal polynomial ring any common scalar copy of binomial powers in signed words has at most three distinct exponents, even after independent translations of the supports. This bound for individually signed outputs is attained by $1-T$, $(1-T)(1+T)$, and $(1-T)(1+T)^2$.

There is also a uniform bound under changes of the image directions. Let $A_i$ be nonzero signed polynomials with pairwise disjoint supports. Suppose there are signed Laurent polynomials $W_i\ne0$, arbitrary monomial shifts $s_i$, nonzero scalar factors $c_i$ and a common nonzero rational function $Q(T)$ over the rationals with
```math
               W_i(T)=c_i T^{s_i} Q(T) A_i(F(T)).
```
There are at most three rows if $l>0$, and at most four if $l=0$. For the first assertion it even suffices that the leading degrees $j_i=\deg A_i$ are distinct. To see this write $r=k-l$ and $F(T)=T^k+bT^{k-r}$ with $b=\pm1$. In the expansion of $A_i(F)$ at its highest power, all coefficient drops strictly between zero and $r$ vanish. Its coefficient at drop $r$, normalized by its leading coefficient, equals
```math
                         j_i b + {\bf1}_{l=0} e_i,
 \qquad e_i=[Y^{j_i-1}]A_i(Y)\,/\,[Y^{j_i}]A_i(Y)\in\{-1,0,1\},
```
with a missing coefficient interpreted as zero. Thus the same normalized coefficient for $W_i$ is the expression above plus the common normalized Laurent coefficient of $Q$ at drop $r$. Each result is between $-1$ and $1$. The largest and smallest $j_i$ therefore differ by at most two for $l>0$ and at most four for $l=0$. If there were five distinct degrees in the latter case they would be consecutive. The row of largest degree has $e_i=0$, because the next exponent already occurs in a different row. Its distance from the normalized expression for the lowest row would be at least three, a contradiction. The proof permits arbitrary changes in the positions and coefficients used inside each group.

## A finite-field bound on the multipliers admitting sparse regroupings

Take $n=\lceil\log_2p\rceil$, $0\le l<k<n$, and let both $W_i$ and $A_i$ have degree below $n$. Require $A_i(F(x))$ and $W_i(x)$ to be nonzero, and allow a common multiplier $c\in\mathbb F_p^\times$ and independently chosen integer shifts $|s_i|\le n$ with
```math
                    W_i(x)=c\, x^{s_i} A_i(F(x)).
                                                                    \tag{1}
```
For any $0<\eta\le1$ fixed, at every sufficiently large prime there are at most $n^{O(1/\eta)}$ nonzero multipliers $x$ admitting $m\ge\eta n$ rows with pairwise disjoint supports in each of the two alphabets. This count is simultaneous over the choices of $k,l$, sign, shifts and words. It suffices more generally to have distinct leading degrees of the $A_i$ and combined support size, counted with repetition, at most $2n$ across all words in both alphabets.

Indeed at least half the rows have support sum at most $4n/m\le4/\eta$. Among these choose two whose leading degrees differ by more than four. Eliminate $c$ from (1), and clear negative shifts, obtaining a polynomial in $T$ of degree $O(n^2)$. It is nonzero modulo $p$. Otherwise the normalized ratio of the two formal expressions $T^{-s_i}W_i(T)/A_i(F(T))$ at drop $r$ would agree modulo $p$. Their normalized coefficients from the preceding proof differ by a nonzero integer of absolute value at most $n+4<p$. The sparse word pairs, shifts and original pair of exponents have at most $n^{O(1/\eta)}$ choices. The root bound and a union over these choices give the count. This statement holds even when the ordinary word at $x$ has large support.

## The obstruction at a marked algebraic unit

At an algebraic unit $\alpha$ of degree $d$, let $H=\ln M(\alpha)$ and $\beta=F(\alpha)$. Suppose some embedding $\sigma$ gives $|\sigma\beta|\ge2$ or $0<|\sigma\beta|\le1/2$. All nontorsion units with sufficiently small absolute $H$ have this property for every $k>l\ge0$ and either sign. [Extreme conjugates of two-term images](binary-walks-generated-by-sums-and-differences-of-two-original-powers.md#binary-independence-at-the-algebraic-source-for-arbitrary-exponents)

In (1) replace $x,F(x),c$ by $\alpha,\beta$ and an arbitrary common nonzero field element. If the supports are disjoint in each alphabet, then
```math
                 m\ll 1+nH+d\ln(2+n/m)+n/m .                          \tag{2}
```
In fact it suffices that the total support size be at most $2n$ and that the largest exponents of the $A_i$ be distinct at an expanding embedding, or the smallest exponents distinct at a contracting one.

Keep at least half the rows with at most $s=\lceil4n/m\rceil$ terms in their two words combined. For real $R=|\sigma\beta|\ge2$ and a signed polynomial $A$ with at most $s$ nonzero terms and largest exponent $j$, the highest term dominates the remaining geometric series by at least $2^{1-s}R^j$. The absolute value is at most $2R^j$. At $0<R\le1/2$ the same two bounds hold with the smallest exponent $j$. Choose two kept rows whose extremal exponents differ by $v\ge m/2-1$. In the appropriate order the ratio of their values at $\sigma\beta$ has magnitude at least $2^{v-s}$.

For any two nonzero signed evaluations $W_i(\alpha),W_j(\alpha)$ on at most $s$ sites each, the magnitude of their ratio at $\sigma$ is at most $s^d e^{(n-1)H}$. Indeed bound the numerator at $\sigma$ by $s\max(1,|\sigma\alpha|^{n-1})$. The denominator has nonzero integral norm of magnitude at least one, so its inverse at $\sigma$ is bounded by the product of the same estimates at the other embeddings. Also $|\ln|\sigma\alpha||\le H$ since $\alpha$ is a unit. The independent shifts in (1) cost at most $2nH$ in the logarithm, and the common multiplier cancels. Comparing the two ratios proves (2).

## Sparse regroupings at low-rank prime multipliers

Write $b_n(x)$ for the maximum number of sites of the original list at which all binary subsums are distinct. There is a single set of primes of relative density one on which, simultaneously along every sequence of eligible marks with $b_n(x)=o(n)$, the maximum number of disjoint rows in (1) is $o(n)$. Eligibility means order greater than $2n^2$. This remains valid with overlapping supports if their combined size is at most $2n$ and both the smallest and largest exponents of the $A_i$ are pairwise distinct.

Here are explicit uniform choices in the sieve. At each dyadic width let $\eta_n=(\ln(2n))^{-1/4}$ and let $b\le c_0 n$ for a sufficiently small absolute $c_0$. Each such mark lifts to one of $\exp(O(1+b^2/n))$ marked unit polynomials with degree $d\ll b$, $H\ll b/n$ and $M(\alpha)<2$. Reduce $c_0$ so that both signs of every binomial image have an extreme conjugate as above. The constant in (2) is absolute. For $m\ge\eta_n n$, two rows on at most $s=\lceil4n/m\rceil$ terms suffice to give a cross polynomial that is nonzero at that marked unit whenever
```math
              m>C(1+b+b\ln(2+n/m)+n/m) .                              \tag{3}
```
Choose the extremal exponents at its particular embedding, which is why the overlapping-support formulation specifies both ends. All modularly nonzero original evaluations lift to nonzero algebraic integers. Distinct choices of row pairs can be included in a single sieve. [The measured-rank catalogue](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

After clearing shifts the cross polynomial is the difference of two products of a monomial, a sparse original word, and a sparse image word composed with $T^k\pm T^l$. Its degree is $O(n^2)$ and its coefficient one-norm is at most $2s^2 2^n$. Hence the logarithm of the absolute norm of any nonzero evaluation at $\alpha$ is $O(d(n+\ln(2s))+n^2 H)=O(n^2)$. Each prime at which the modular identity holds divides this norm. Count all choices of exponent pair, shifts, sparse words of support at most $\lceil4/\eta_n\rceil$, and catalogued sources using the rank ceiling $\lfloor c_0n\rfloor$. The number of resulting primes in the dyad is at most $\exp(O(1+c_0^2 n)+o(n))$. With $c_0$ small enough this is exponentially smaller than the number of primes in the dyad. Removing these primes leaves the asserted density-one set. Along $b=o(n)$ any fixed positive fraction $m/n$ eventually satisfies (3), proving the conclusion.

The formal bound concerns polynomial identities. The finite-field statements allow extra identities at the chosen multiplier. They place a restriction on transferring the growth at $x^k\pm x^l$ to $x$ by sparse disjoint changes of the two binary alphabets. Exponential growth at every eligible original multiplier remains open.

## The absolute height of every two-term image of a small unit

Write $h$ for the absolute logarithmic Weil height and $v=h(\alpha)=H/d$. There are absolute constants $H_0,c>0$ such that for $0<H<H_0$, all $k>l\ge0$ and both signs,
```math
     c(1+(k+l)v)\le h(\beta)\le\ln2+(k+l)v,
     \qquad \beta=\alpha^k\pm\alpha^l.                                 \tag{4}
```
The upper bound is the height inequality for sums. For the lower bound choose $H_0$ below Smyth's nonreciprocal gap. The field $\mathbb Q(\alpha)$ has an automorphism taking $\alpha$ to $\alpha^{-1}$, as the minimal polynomial is reciprocal. It takes $\beta$ to $\pm\alpha^{-(k+l)}\beta$. Height invariance and the quotient inequality therefore give $2h(\beta)\ge(k+l)v$. This controls all pairs with $(k+l)v$ bounded away from zero.

For small $(k+l)v$, the nontorsion unit $\gamma=\alpha^{k-l}$ has height tending to zero as $(k+l)v\to0$. Bilu's theorem puts a proportion bounded below of its conjugates in $|z\pm1|<1/8$, with the sign of $\beta$. The same proportion occurs over embeddings of $\mathbb Q(\alpha)$ since each conjugate occurs equally often. At most $lv/\ln2$ of those embeddings have $|\sigma\alpha^l|>2$, counting as a fraction of the full set. Thus an absolute positive fraction have $|\sigma\beta|<1/4$ for all sufficiently small $(k+l)v$. Their contribution to $h(\beta^{-1})=h(\beta)$ is bounded below. The sequential argument supplies absolute cutoffs since any violating sequence with $(k+l)v\to0$ would satisfy these estimates. [Smyth's nonreciprocal gap](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf) · [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For pure image powers and at most $s$ original sites in each of the two words being compared, (1) over the unit now bounds their exponent difference by
```math
       |i-j|\le\frac{4nv+2\ln s}{h(\beta)} .
```
Indeed this difference times $h(\beta)$ is the height of their quotient on the image side. Each original signed word has height at most $(n-1)v+\ln s$, and the ratio of the independent shifts costs at most $2nv$. This conclusion uses the actual algebraic values, including relations in the field.

## A height bound for regroupings with large gaps between terms

For an algebraic integer $\beta$ whose powers are binary dissociated at every width, write $R=h(\beta)>0$. For nonzero signed polynomials $A,B$ of degrees $J_A\ge J_B$ and at most $s$ terms each,
```math
       J_A-J_B\le \frac{2h(A(\beta)/B(\beta))}{R}
                      + C^s\big(1+\ln(2s)/R\big) .                     \tag{5}
```
Here $C$ is absolute. Sum over the Archimedean embeddings with their usual multiplicities and divide by the degree. Put $z_\sigma=\ln|\sigma\beta|$. The embeddings with $z_\sigma\ge R/4$ carry at least $3R/4$ in the average of $z_\sigma^+$, since $\beta$ is integral.

List the term offsets of $A$ downwards from its leading degree. Build a leading portion, starting at offset zero. If its current width is $w$, include the next offset $e$ whenever $e\le64(w+w_0)$, with $w_0=1+\ln(2s)/R$. When the process stops, $w\le128^s w_0$. The normalized value $\gamma$ of this leading portion, obtained by dividing by $\beta^{J_A}$, is nonzero by dissociation. It is a polynomial of degree at most $w$ in $\beta^{-1}$ with at most $s$ signed terms, so $h(\gamma)\le wR+\ln s$. In particular the mean of $\max(0,-\ln|\sigma\gamma|)$ is at most this value.

If there is a remaining tail, its first offset $e$ exceeds $64(w+w_0)$. Among the embeddings with $z_\sigma\ge R/4$ discard those with $-\ln|\sigma\gamma|>e z_\sigma/2$. The average of $z_\sigma$ lost this way is at most $2h(\gamma)/e<R/32$. On the others the normalized tail has absolute value at most $s e^{-e z_\sigma}\le|\sigma\gamma|/2$. If the tail is empty use all the embeddings with $z_\sigma\ge R/4$. The retained embeddings in either case carry at least $R/2$ in the weighted average, and at each one
```math
 \ln|A(\sigma\beta)/B(\sigma\beta)|
       \ge (J_A-J_B)\,z_\sigma + \ln|\sigma\gamma|-\ln(2s).
```
The logarithmic height of the quotient bounds the average of the right side over the retained embeddings, using the full degree for normalization. The negative contribution from $\gamma$ is at most $h(\gamma)$. This gives (5).

For the small units in (4), decrease $H_0$ if necessary so that binary dissociation also holds by the extreme-conjugate result. Apply (5) to two kept rows from (2) with the most widely separated leading degrees. By (1) over the number field the height of their quotient is at most $4nv+2\ln s$, including the shifts. Since $R\gg1$ and $s\le\lceil4n/m\rceil$, this gives the stronger estimate
```math
             m\ll \frac{nv}{R}+\frac{n}{\ln(2n)},
             \qquad R\asymp1+(k+l)v .                                  \tag{6}
```
Indeed the intermediate inequality is $m\le C_1 n v/R+\exp(C_2 n/m)$ with absolute constants. If the first term is smaller than $m/2$, then $m\ln(m/2)\ll n$, giving (6). This argument only needs distinctly placed leading degrees on the image side and the combined bound on the numbers of used sites in the two alphabets. For uniformly bounded support size $s$, the sharper term in (5) is a constant depending on $s$; in that case the number of rows is $O_s(1+nv/R)$.

The same upper bounds hold at every sufficiently large prime of a single relative-density-one set, for every eligible mark with $b_n(x)\le c_0n$, using the chosen marked unit in the heights. To see this, perform the earlier sparse resultant sieve once with $s\le\lceil4\ln(2n)\rceil$ instead. This costs only $\exp(O((\ln(2n))^2))$ in the count of word choices. If $m\ge n/\ln(2n)$, choose the two sparse rows with most widely separated leading degrees as in (5). Whenever their span exceeds the bound proved in (5) with the original-word height bound, the cross polynomial is nonzero at that source. At the retained primes it cannot vanish modularly. This proves (6) there as well, while smaller $m$ already satisfies (6). If each row uses at most a fixed $s$ sites on either side, the same two-row sieve applies at every span, even when $m<n/\ln(2n)$. In particular at $k\ge c_1n$ for any fixed $c_1>0$, only $O_{s,c_1}(1)$ such bounded-support rows can have distinct leading degrees and a common dilation at a retained low-rank mark.

## Varying the binomial at each multiplication

There is also an obstruction when the factors are allowed to change at every step. If a nonzero signed polynomial $W$ of degree less than $n$ is divisible over the integers by
```math
                    \prod_{i=1}^r(1\pm T^{a_i}),\qquad a_i\ge1 ,
```
then $r\ll\sqrt n$ with an absolute constant. Each minus factor vanishes at one, so there are at most $C\sqrt n$ of them by the Borwein–Erdélyi–Kós multiplicity bound for a signed polynomial. Remove a monomial first if the constant coefficient is zero. For the plus factors group exponents by $v=v_2(a_i)$. Every factor in this class contains $1+T^{2^v}$. With $r_v$ factors from the class, express $W=\sum_{a<2^v} T^a W_a(T^{2^v})$. Divisibility by $(1+T^{2^v})^{r_v}$ forces each $W_a(Y)$ to be divisible by $(1+Y)^{r_v}$ by uniqueness of the residue decomposition. Choose a nonzero $W_a$ and apply the multiplicity bound to $W_a(-Y)$, of degree at most $(n-1)/2^v$. Thus $r_v\ll\sqrt{n/2^v}$. The geometric series over $v$ proves the assertion. This applies to the difference in depth between any two signed positions in a product chain, including after monomial shifts, because each intervening binomial divides the later position with the indicated multiplicity. [Borwein, Erdélyi and Kós, multiplicity bound for restricted coefficients](https://www.cecm.sfu.ca/~pborwein/PAPERS/P122.pdf#page=6)

For an individual signed output the scale cannot be decreased below order $\sqrt{n/\ln n}$ uniformly. For a binary word $U$ retain its first $r$ integer moments $U^{(j)}(1)/j!$ for $0\le j<r$. Their number of possible tuples is at most $\prod_{j=1}^r(1+\binom nj)<2^n$ when $r=\lfloor c\sqrt{n/\ln n}\rfloor$ for a sufficiently small absolute $c$, by summing $j\ln n+\ln2$. Two words have the same tuple, so their nonzero signed difference is divisible by $(1-T)^r$.

If $W$ itself has coefficients zero or one, it is positive at one. No minus factor is possible and $2^r$ divides the positive integer $W(1)\le n$. The resulting $r\le\lfloor\log_2n\rfloor$ is sharp, since $\prod_{i=0}^{r-1}(1+T^{2^i})$ has each of its first $2^r$ coefficients equal to one.
