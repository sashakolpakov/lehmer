# The additive energy of all multipliers with a short binary collision

At a prime $p$ put $n=\lceil\log_2p\rceil$. Let $Y_n(x)$ count the ordinary subset sums of $1,x,\ldots,x^{n-1}$. Let $K_n(x)$ be the reciprocal probability that two independent fair choices give the same sum. Fix $0<\kappa<\ln2/(4\ln3)$ and put $m=\lfloor\kappa n\rfloor$. In the entire multiplicative group let $D$ consist of every multiplier $y$ satisfying at least one of the following conditions.

* Two distinct width-$`m`$ binary words agree at $y$.
* $K_n(y)\le\sqrt p/(\sqrt{\ln p}\ln\ln p)$.

There is a density-one set of primes on which, for all sufficiently large $p$, only $O(1)$ ordered quadruples in $D$ have equal nonzero pair sums and different unordered pairs. The constant is absolute. This includes all orders. The bound tests the entire set at once, so no condition on how the four entries were found is needed.

There is a consequence at the original multiplier. For absolute $c>0$ and sufficiently large absolute $L$, suppose $x$ has order at least $n$ and some $1\le |j|\le\sqrt p\exp(-Ln/\ln n)$ admits

~~~math
       x^j=b_1-b_2=b_3-b_4,\qquad b_i\in D,\qquad
       (b_3,b_4)\notin\{(b_1,b_2),(-b_2,-b_1)\}.
~~~

On density-one primes one then has $Y_n(x)>e^{cn}$. The earlier test for deficient multipliers inside the ratios of original binary differences allowed a larger short-collision width. The present result removes the ratio condition at the stated width. [Previous ratio test](additive-quadruples-among-ratios-with-a-binary-collision.md)

## Simultaneous lifting of the additive relations

Use dyads $X=2^{n-1}<p<2X$. Outside $o(X/\ln X)$ primes the square-root inverse supplies one list of $\exp(O(n/\ln n))$ monic unit polynomials of degree at most $n$ and bounded log Mahler measure $A$ for all the nonzero targets passing the second test. The estimate includes cyclotomic polynomials. The floor-width version applies because discarding one bit only decreases $K$. Add the at most $3^m$ nonzero signed polynomials of width $m$ from the first test, dividing out the initial power of the variable and fixing their leading sign to make them monic. All their nonzero roots are algebraic units of house at most two. Write $T=\max(e^A,2)$. [All-order square-root inverse and size of the list](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field)

The union $\mathcal U$ of all native nonzero signed-word roots and all units of log measure at most $A$ is invariant under conjugation and negation. Its elements have uniformly bounded house, and their absolute logarithmic heights tend to zero along every sequence of distinct elements. Indeed their degrees then tend to infinity by Northcott finiteness. In degree $d$ the second class has height at most $A/d$, and in the first class the height is at most $(1+\ln(d+1))/(2d)$. [Signed-root height estimate](one-ratio-with-a-late-first-binary-collision-and-its-relative-norm.md#a-uniform-bound-on-how-many-ratios-can-collide)

There are only finitely many quadruples of $\mathcal U$ having equal nonzero pair sums with different unordered pairs. Here is the finiteness argument. Such a relation has no proper vanishing subsum after giving its four entries the appropriate signs. In an infinite list of distinct tuples pass to a subsequence with each coordinate either fixed or pairwise distinct. Insert the fixed coordinates in the sum equation. By toric Bogomolov, the remaining tuples of sufficiently small height lie in a finite union of torsion translates of subtori contained in this equation. On any such translate the moving coordinates are roots of unity times characters of the subtorus. Group the terms by character, assigning the fixed entries the trivial character. By linear independence each group sums to zero. Primitivity forces a single group. If there was a fixed entry all characters must consequently be constant, and no coordinate can vary. Otherwise all four entries have the same modulus at a complex embedding. A nonzero sum of two points on a fixed circle centered at zero determines the unordered pair, since its midpoint determines the chord, including the coincident case. This again excludes the putative tuples. [Toric Bogomolov theorem](https://www.numdam.org/item/ASNSP_1996_4_23_4_779_0.pdf#page=2)

For each ordered four polynomials in the dyad's list, take the product of the nonzero values of $z_1+z_2-z_3-z_4$ over all choices of their roots. This is a nonzero rational integer by integrality and Galois invariance, even when some other choices gave zero. It has logarithmic absolute value at most $n^4\ln(4T)$. Delete its prime divisors. The total logarithmic size is at most $X^{4\kappa\log_2 3+o(1)}$, which is $o(X/\ln X)$. At each remaining prime fix a place on the common splitting field and lift the four residues using their respective labels. A factor reducing to zero must vanish upstairs. Nonzero sum and distinct unordered pairs survive in that direction. Thus every recorded relation is the reduction of a tuple in the single finite characteristic-zero list. This gives the asserted absolute bound, and summing the dyads preserves density one.

Changing $y$ to $-y$ permutes the words up to a common translation by complementing odd-indexed bits, so $D=-D$. Put $s=|D|$. For $s>0$, its number of ordered additive quadruples is $3s^2-3s+O(1)$. Identical and swapped pairs contribute $2s^2-s$, and the zero sum contributes a further $s^2-2s$. In particular there is an absolute $C$ such that each nonzero difference has at most $C$ representations as an ordered difference of two elements of $D$. Indeed by negation each representation is a pair sum, and all but at most a bounded number for a fixed nonzero sum must represent the same unordered pair.

For the power test form a fixed monic integer polynomial $B$ whose roots include all nonzero pair sums in the finite list of nontrivial native quadruples. Use the constant polynomial one if the list is empty. At sufficiently small $g=(\ln Y_n(x))/n$ the inverse theorem gives a marked nontorsion unit $\alpha$ reducing to $x$, with degree $d\le n$ and $H=\ln M(\alpha)\ll g$. The candidate polynomials number $\exp(O(n/\ln n))$ on the dyad at $H\le1$. If $B(\alpha^j)=0$ for nonzero $j$, the field $E=\mathbb Q(\alpha^j)$ has bounded degree. The unit $u=N_{\mathbb Q(\alpha)/E}(\alpha)$ is nontorsion since $u^j=(\alpha^j)^{[\mathbb Q(\alpha):E]}$. Its log measure is at most $H$, by the product over embeddings of the relative norm. Northcott finiteness and Kronecker's theorem exclude all such units at bounded degree and sufficiently small $H$. Therefore $B(\alpha^j)$ has a nonzero integral norm of log size at most $`d\ln\|B\|_1+|j|(\deg B)H`$, also when $j$ is negative. Summing these costs up to $J=\sqrt{2X}\exp(-Ln/\ln n)$ gives $\exp(O(n/\ln n))(nJ+J^2)=o(X/\ln X)$ for $L$ large. Outside their prime divisors the difference representations in the statement would lift, after negating $b_2,b_4$, to a nontrivial native equal pair sum giving $B(x^j)=0$. This contradicts the norm sieve at small $g$. [Inverse at small measured growth](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## A uniform bound for every translated binary word

On the same primes take arbitrary steps in the prime field and let $W$ be the sum of a fair independent binary choice at each step. Write $K=1/\Pr(W=W')$ for an independent copy. Then simultaneously for every translate $a$,

~~~math
                         \Pr\{a+W\in D\cup\{0\}\}\ll K^{-1/4}.
~~~

No order or small-growth restriction on the input word is needed. In particular this applies at the original multiplier $x$ with $K=K_n(x)$.

To see this, join $u$ to $v$ if $a+u+v\in D$. Distinct vertices on either side have at most $C$ common neighbors by the nonzero difference bound. For nonempty finite vertex sets $A,B$, summing pairs of incident edges at vertices of $B$ and applying Cauchy–Schwarz bounds their edge count by $`|B|+\sqrt C\,|A|\sqrt{|B|}`$. Interchanging the sides and using the smaller mixed term gives

~~~math
                  e(A,B)\ll |A|+|B|+(|A||B|)^{3/4}.
~~~

For independent variables $U,V$ with laws $\mu,\nu$, integrate this estimate on the nonempty level sets of the two laws. With $K_U=1/\sum\mu^2$, the integral of $`|\{u:\mu(u)>t\}|^{3/4}`$ over $t>0$ is $O(K_U^{-1/4})$. Indeed it equals the sum of the decreasingly rearranged masses times $i^{3/4}-(i-1)^{3/4}\ll i^{-1/4}$. Up to $\lceil K_U\rceil$ apply Cauchy–Schwarz and $\sum_{i\le k}i^{-1/2}\ll\sqrt k$, and on the tail use total mass one. The integrals of the two linear terms cost at most $`\|\mu\|_\infty+\|\nu\|_\infty`$. This proves

~~~math
  \Pr\{a+U+V\in D\}\ll (K_U K_V)^{-1/4}+K_U^{-1/2}+K_V^{-1/2}.
~~~

Adding zero to the target costs at most $(K_U K_V)^{-1/2}$ by Cauchy–Schwarz. Now split the bits of $W$ at the shortest prefix with $K_U\ge\sqrt K$. Every added bit increases inverse collision by a factor between one and two, by convexity and positivity of the mass function. Thus $K_U\le2\sqrt K$. The suffix satisfies $K_V\ge K/K_U$ since collisions of both independent parts imply collision of their sum. This proves the bound.

One can also fix the numbers of positive, negative and zero digits and draw the word uniformly among all placements with those counts. If at least two digits lie outside the most frequent class, at **every** $x$ of order at least $n$ the chance that any prescribed translate of its signed sum belongs to $`D\cup\{0\}`$ is $O(n^{-1/2})$, with an absolute constant. Subtract the most frequent digit from all coefficients, absorbing its total contribution in the translate. Expose all but two of the remaining nonzero digits by assigning labeled positions without replacement. The last two range over $N$ available powers with $N\ge n/3+2$. For either digit, multiplication by its nonzero coefficient gives $N$ distinct residues at every sufficiently large prime. Apply the unweighted edge estimate and discard the diagonal of positions, leaving $N(N-1)$ possible placements. At most one choice of the second position per first position adds to the zero target. The same bound holds on every ordinary Hamming sphere of radius $2$ through $n-2$ about any prescribed binary word. Flipping site $j$ now adds a prescribed sign times $x^j$. By passing to the complementary center, use a radius at most $n/2$. Given all but two flips there are at least $n/2$ available sites, and each signed power occurs at most twice. The same edge count bounds placements, with at most a factor four from these multiplicities. The theorem still leaves open whether a nontrivial power-difference representation must occur at a multiplier with small ordinary support.

## Completing three deficient multipliers to a fourth

On density-one primes choose any three nonzero residues $a,b,c$, with $a+b\ne0$, $`c\notin\{a,b\}`$, and $x=a+b-c\ne0$. For each of the three choose either the square-root collision bound above or a short collision of width $m_i\le n$. Put $s=\sum_i m_i$ over the entries tested by a short collision only, using cost zero for a square-root test. There is a fixed finite Galois-stable set $E$ of algebraic units such that every such completion simultaneously satisfies

~~~math
 x\text{ reduces from }E
 \qquad\text{or}\qquad
 K_n(x)\ge p\,3^{-s}\exp(-C n/\ln n).
~~~

In particular the completion of three square-root targets has $p^{1-o(1)}$ ordinary subset sums outside a bounded number of residues. For any fixed $\delta>0$, a single representation of this kind with $s\log_2 3\le(1-\delta)n$ and $\mathop{\mathrm{ord}}_p(x)\ge n$ gives an exponential lower bound for $Y_n(x)$, including at the exceptional residues.

Take $E$ to consist of all coordinates of the finite native quadruples obtained above. For the three given tests their combined list has at most $3^s\exp(O(n/\ln n))$ ordered choices of polynomial labels. Draw two independent fair full-width words and use their trimmed signed difference as the fourth label, disregarding identical words and constant nonzero labels. For each fixed draw and every deterministic triple of labels, the product over nonzero four-root factors has log size $O(n^4)$. If the fourth difference vanishes at a nonzero $x$ outside the reductions of $E$, the four residues lift to some four roots at one place. The resulting factor must be nonzero, since any native zero lifting the configuration has a nonzero pair sum and different unordered pairs and hence fourth coordinate in $E$. Its prime therefore divides one of the integers in the sieve.

For fixed widths and test types, the sum over dyadic primes of the probability of division of any sieve integer is at most $3^s\exp(C_0 n/\ln n)$ by averaging the prime counts over the draw. Remove primes where this probability exceeds $3^s X^{-1}\exp(C_1 n/\ln n)$ for $C_1>C_0+1$. Markov's inequality and a union over $O(n^3)$ possible width and type triples still remove $o(X/\ln X)$ primes. On every retained prime the collision probability at every completion outside $E$ is at most this threshold plus the identical-word probability $2^{-n}$. Inverting proves the assertion. Inside the reductions of $E$, apply the bounded-degree norm sieve above at $j=1$ to a fixed monic polynomial vanishing on $E$. It excludes every such eligible $x$ having sufficiently small $n^{-1}\ln Y_n(x)$, on the same density-one set after intersection.

## A fixed number of summands and the torsion obstruction

For every fixed $k\ge2$ the completion bound also holds for a primitive relation $y_1+\cdots+y_k-x=0$ in nonzero residues, provided that some ratio among the $k+1$ signed terms has order not dividing

~~~math
                       P_{k+1}=\prod_{\ell\le k+1,\ \ell\ {\rm prime}}\ell .
~~~

Primitive means that no nonempty proper subsum vanishes. Give the $k$ auxiliary entries the same choices of tests as before, adding only the widths of short-collision labels to $s$. Outside the reductions of a finite set $E_k$ the full-width bound is $`K_n(x)\ge p\,3^{-s}\exp(-C_k n/\ln n)`$. At eligible orders even the residues from $E_k$ give exponential growth. Thus a single such representation with $s\log_2 3\le(1-\delta)n$ suffices for exponential growth at $x$.

Indeed, for $t=k+1$ the same toric argument for $\mathcal U^t$ shows that there are only finitely many primitive native zero sums with at least one ratio that is not a root of unity. In an infinite sequence all terms on the selected translate must again be proportional to one character. The only new case has all pair ratios roots of unity. Divide by one term and apply Mann's theorem for a primitive rational relation of length $t$, which bounds every resulting order by divisibility into $P_t$. That power identity survives every reduction. Choose $E_k$ to contain the signed coordinates of the finite remaining tuples. A native lift of the measured relation is primitive because the reduced tuple is primitive. The hypothesis on orders excludes every lift of the torsion type. [Mann, On linear relations between roots of unity](https://doi.org/10.1112/S0025579300005210)

To transfer this assertion use the $k$ deterministic labels and one random signed difference as in the four-point proof. The product of nonzero sums over all their root choices is an integer of log size $O_k(n^{k+1})$. The possible deterministic tuples number at most $3^s\exp(O_k(n/\ln n))$, and there are only $O_k(n^k)$ width and test choices. Averaging over the random word, excluding identical words, and applying Markov as before proves the bound. For each fixed $k$ this gives a density-one set of primes. Taking a diagonal sequence of dyadic cutoffs also gives a single density-one set on which every fixed $k$ works eventually.

## A bound at every prime from relation degrees

Suppose $x$ has order at least $n$ and $x^j=y_1+\cdots+y_k$ in the algebraic closure of the prime field, with $j\ne0$. Let each $y_i\ne0$ have a signed relation of degree $A_i\ge1$ after trimming initial zeros and put $D_0=\prod_i A_i$. At every sufficiently large prime,

~~~math
       g=\frac{\ln Y_n(x)}n\gg_k
       \min\left\{\frac{\ln(2+D_0)}{D_0},\frac{n}{|j|D_0}\right\}.
~~~

This includes repeated targets, cancellation and arbitrary target orders. It holds also for a product of the targets or their inverses. Bounded relation degrees and $1\le|j|\le Cn$ therefore give a positive rate at every prime for fixed $k,C$. [Earlier two-target bound](which-sums-and-quotients-of-short-colliding-multipliers-can-be-powers-of-a-slow-multiplier.md#a-polynomial-for-all-sums-or-products-of-two-roots)

Form the monic integer polynomial $R(T)$ whose roots run over all sums of roots from the $k$ normalized signed labels, with multiplicities. Its degree is $D_0$ and the roots have modulus at most $2k$. For products use products of roots and the bound $2^k$, reversing labels for inverses. Reduction gives $R(x^j)=0$. At small $g$ take a marked nontorsion unit $\alpha$ as in the inverse theorem with $H\ll g$ and $d\ll ng/\ln(2+1/g)$.

If $R(\alpha^j)=0$, the unit $N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^j)}(\alpha)$ is nontorsion, of degree at most $D_0$ and log measure at most $H$. Voutier's lower bound for log measure in degree $d'$ exceeds an absolute constant times $\ln(2+d')/d'$ by the degree-height estimate at large degrees and finiteness in bounded degree. Thus $g\gg\ln(2+D_0)/D_0$. [Voutier, main theorem](https://arxiv.org/pdf/1211.3110#page=2)

Otherwise the nonzero integral norm of $R(\alpha^j)$ is divisible by $p$. The root modulus bound gives $\ln p\ll_k D_0(d+|j|H)$. Either $g\gg_k n/(|j|D_0)$ or $D_0g\gg_k\ln(2+1/g)$. The second gives $g\gg_k\ln(2+D_0)/D_0$, by separating $g\ge D_0^{-1/2}$ from its complement.
