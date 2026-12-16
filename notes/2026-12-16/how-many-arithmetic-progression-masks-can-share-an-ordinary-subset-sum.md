# How many arithmetic-progression masks can share an ordinary subset sum?

Let $n=\lceil\log_2p\rceil$, let $r=\operatorname{ord}_p(x)\ge n$, and let $Y$ count the subset sums of $1,x,\ldots,x^{n-1}$. Let $A_n$ be the number of distinct nonempty arithmetic progressions of sites in $[0,n)$, including each singleton once. Let $V_n$ count their different sums modulo $p$. At **every** prime with $Y\le e^{n/55}$ there is an absolute constant $C$ such that

~~~math
            A_n-Cn\le V_n\le A_n,\qquad
            A_n=n+\sum_{d=1}^{n-1}\sum_{j=1}^{\lfloor(n-1)/d\rfloor}(n-jd)
                =\tfrac12n^2\log n+O(n^2).                                 \tag{1}
~~~

In fact at most $Cn$ masks participate in any equality with a different progression mask, after increasing $C$ if necessary. More than $C$ distinct equal-pair patterns up to common translation therefore certify $Y>e^{n/55}$. Both progression lengths and both strides may vary between patterns. For each $2\le h\le7$, among all proper generalized progression masks of rank at most $h$, the fraction sharing their value with a different such mask is $O_h((\log n)^{-2})$.

## A bounded number of reduced products

Let $\alpha$ be any nontorsion element of a characteristic-zero field. Fix integers $a,b\ge0$. For each $z\ne0$, consider the representations

~~~math
          \alpha^s\frac{\prod_{i=1}^{a}(1-\alpha^{A_i})}
                          {\prod_{j=1}^{b}(1-\alpha^{B_j})}=z,             \tag{2}
~~~

where $s$ is an integer, the $A_i,B_j$ are positive integers, and no numerator exponent occurs in the denominator. Repetitions on one side are allowed. The number of ordered tuples $(s,(A_i),(B_j))$ is bounded by a constant depending only on $a+b$. In particular this constant is independent of all the exponents, $z$, and $\alpha$.

Clear the denominator and expand the two products into at most $2^a+2^b$ labeled terms. Partition them into minimal vanishing blocks. Within each block, division by the negative of a pivot term gives a nondegenerate unit equation. The monomial ratios lie in an image of $\langle\alpha\rangle^{1+a+b}$, so have joint rank at most $1+a+b$. The coefficients include the signs and $z$. The unit-equation theorem bounds uniformly the number of possible ratio tuples, and there are boundedly many partitions. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

We show that these ratios determine the exponents. Any integer vector in the kernel of their exponent differences would give the following identity in the Laurent polynomial ring, because each block acquires one common power of $T$:

~~~math
 \alpha^s T^{v_0}\prod_i(1-\alpha^{A_i}T^{v_i})
                   = z\prod_j(1-\alpha^{B_j}T^{w_j}).                    \tag{3}
~~~

All stationary binomials are nonzero. If two moving binomials $1-\alpha^A T^v$ and $1-\alpha^B T^w$ share a root in the algebraic closure, then $Aw=Bv$ by nontorsion. Separate the moving factors into classes by $A/v$. In one class write $(A,v)=(e k,f k)$ with $e>0$, $f\ne0$ coprime and $k>0$. Their factors are $1-X^k$ at $X=\alpha^eT^f$. This map on the nonzero scalars is onto and has nonzero derivative. The nonzero roots in the class therefore give the same multisets of roots, with multiplicity, for the numerator and denominator polynomials in $X$. Those polynomials have constant coefficient one, so they agree. Cancel common factors $1-X^k$. The coefficient at the least remaining exponent would record its nonzero signed multiplicity, forcing all $k$ to cancel. This would put the same positive exponent $ek$ on both sides of (2), which was excluded. Hence every binomial is stationary and (3) forces $v_0=0$. The difference of two exponent tuples with the same block ratios is such a kernel vector. This proves the uniform bound. The argument also covers an empty numerator or denominator.

## All collisions of two progression masks

At $Y\le e^{n/55}$ the original-prime inverse supplies a monic reciprocal irreducible polynomial $P$ with $P(x)=0\bmod p$, degree $D\le(\log p)/12$, and $H=\log M(P)<3/160$. A root $\alpha$ is a nontorsion unit and has the automorphism $\alpha\mapsto\alpha^{-1}$. There are no slow cases at $n\le255$. A nonzero native evaluation of an integer polynomial $F$ vanishing at $x$ would have norm divisible by $p$ and of absolute logarithm at most $D\log\|F\|_1+H\deg F$. [Fixed-scale inverse and norm estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

A progression of length $k\ge2$, step $d>0$ and start $i$ is represented by $T^i(1-T^{kd})/(1-T^d)$, with $i+(k-1)d<n$. Its denominator is nonzero at $x$ because $d<n\le r$. Its numerator is also nonzero there: otherwise the preceding norm estimate applied to $T^{kd}-1$ gives a contradiction since $kd\le2(n-1)$ and $\alpha$ is nontorsion. A singleton uses simply $T^i$.

For two progressions, clearing both denominators in the difference gives one-norm at most eight and degree at most $3(n-1)$; omit a denominator for a singleton. The norm bound is strictly below $\log p$. Thus equality of progression values modulo $p$ is equivalent to equality at $\alpha$. Inverting $\alpha$ shows that equal masks' sums have the same integer label $2i+(k-1)d$, twice their center, since their common value is nonzero.

Consider distinct equal masks of lengths $k,\ell\ge2$, first and second steps $d,e$, and let $s$ be the first start minus the second. Their ratio has the form (2) at $z=1$, with numerator exponents $kd,e$ and denominator exponents $\ell e,d$. A common exponent entails $kd=\ell e$ or $d=e$. After cancellation the equality takes the form $\alpha^s(1-\alpha^A)=1-\alpha^B$ with $A,B>0$. Inversion of this equation gives $B=A+2s$. Substitution gives $(\alpha^s-1)(1+\alpha^{A+s})=0$, hence $s=0$ and $A=B$. Together with the canceled equality these give identical masks. The same single-binomial argument excludes an equality of a singleton with a longer progression, and different singletons are distinct at order $r\ge n$.

It follows that every distinct equal pair has a reduced two-against-two representation in (2). Its tuple fixes the start difference, both strides and both lengths, up to the at most four assignments of the two numerator and two denominator entries. There are only absolutely boundedly many equal-pair patterns before translating them into $[0,n)$. Each pattern has at most $n$ translations. This proves the loss bounds in (1). The formula for $A_n$ counts $n-jd$ starts at length $j+1$, and summation over $d$ gives its asymptotic.

There is an exact loss formula. At the native $\alpha$, call a pair $(W,d)$ exceptional when a progression of span $W$ and step $d$ has the same sum as a strictly narrower concentric progression with integer sites. This property is invariant under translation. Distinct equal progressions cannot have the same span $W$: they would have the same start and clearing their denominators gives $(\alpha^d-\alpha^e)(1-\alpha^W)=0$. Thus every nonempty fiber in $[0,n)$ has a unique least-span mask. All translates of an exceptional mask in the window have their narrower partner inside that same window. The set $\mathcal E_\alpha$ of exceptional pairs is absolutely bounded in cardinality by the preceding native argument at all spans. Consequently

~~~math
                  A_n-V_n=\sum_{(W,d)\in\mathcal E_\alpha}(n-W)_+ .       \tag{4}
~~~

This gives a uniform bound on the number of summands. Earlier bounds controlled their spans at minimizing marks and restricted the centers and spans at slow primes. [Progression counts and the loss computation at the degree-ten example](../2026-12-12/counting-ordinary-sums-over-arithmetic-progressions-at-the-minimizing-multipliers.md)

## Ordinary masks from products of progressions

Take a product of $h$ geometric sums from the original list. Each factor has length $k_i\ge2$, step $d_i$ and start $s_i$. Thus $s_i+(k_i-1)d_i\le n-1$. Its product as an integer polynomial is

~~~math
      F(T)=T^s\prod_{i=1}^h\frac{1-T^{k_i d_i}}{1-T^{d_i}},
                            \qquad s=\sum_i s_i .
~~~

Cancel equal exponents between numerator and denominator. The reduced multisets and $s$ determine $F$, and conversely $F$ determines them by its lowest power and successive least unmatched binomial exponents. In particular telescoping factorizations of the same polynomial give one profile. Nonzero residues have at most $C_h$ different profiles at a slow prime whenever the following bounds allow transfer.

For a pair of products clear all their denominators. The difference has one-norm at most $2^{2h+1}$. Its degree is at most the larger of their polynomial degrees plus the sum of their steps on both sides. Hence if all lengths are at least $k\ge2$, the degree is at most $h(n-1)(1+2/(k-1))$. It suffices that

~~~math
       \frac{(2h+1)\log2}{12}
          +\frac{3h}{160\log2}\left(1+\frac2{k-1}\right)\le1 .          \tag{5}
~~~

This holds for $h\le4$ at all lengths, or $h\le6$ if all lengths are at least five. The nonzero denominators and the norm bound then give exact native equality on each modular fiber. Apply (2) to its nonzero native value, summing the uniform constants over the possible reduced numbers of factors.

If the whole exponent progression is inside $[0,n)$, its span and the sum of its steps are each at most $n-1$. The cleared degree is now at most $3(n-1)$, regardless of rank. Thus the transfer and uniform fiber bound hold through $h=7$, since $15\log2/12+9/(160\log2)<1$. For a proper progression all its exponent sums are distinct, so the coefficients of $F$ are binary and its value is one of the **original ordinary subset sums**. Distinct masks here mean distinct exponent sets, even when a mask has several descriptions. In one class of the twice-center $2s+\sum_i(k_i-1)d_i\bmod r$, an equality at $x$ also holds at $x^{-1}$. Both are distinct residue roots of $P$, so their evaluations give a surjection from the resultant quotient onto $\mathbb F_p^2$ and force $p^2$ to divide any nonzero resultant. This reaches $h=16$, since $33\log2/12+9/(160\log2)<2$. [Two-root transfer for binomial products](how-many-products-of-ordinary-sparse-sums-can-reach-one-residue.md#two-residue-roots-when-the-reciprocal-centers-agree)

For example at every slow prime there are $\asymp_h n^{h+1}(\log n)^h$ different ordinary endpoints from proper rank-$h$ progressions, for each fixed $1\le h\le7$ and large $n$. The upper bound counts starts and ordered choices of each pair $(d_i,k_i)$ with $(k_i-1)d_i<n$. For the lower bound choose $0<\epsilon<1/(h+1)$. For each $i$ choose a dyadic integer $D_i\in[n^{1-\epsilon},n/(16h)]$, an integer $d_i\in[D_i,2D_i)$, and $2\le k_i\le n/(4hD_i)$. Before choosing the lengths, discard step tuples solving any nonzero relation $\sum v_i d_i=0$ with all $|v_i|\le\lceil n^\epsilon\rceil+1$. For fixed $v$, conditioning on the other steps leaves at most one choice where $v_i\ne0$, a fraction at most $n^{-1+\epsilon}$. The discarded fraction is $O_h(n^{(h+1)\epsilon-1})=o(1)$ uniformly in the dyadic ranges. The retained tuples give proper progressions and no cancellations $k_i d_i=d_j$. The total span is at most $n/2$. Allow $0\le s\le n/4$ as start. There are $\gg_h n^{h+1}(\log n)^h$ choices, since the step and length ranges for each factor have product of order $n$ and there are $\gg_h\log n$ dyadic ranges. Each reduced profile has at most $(h!)^2$ such descriptions, and each value has at most $C_h$ profiles.

## Most bounded-rank masks have a unique residue

Fix $2\le h\le7$ and let $F,G$ be distinct proper progression masks of rank at most $h$ with the same residue. Their formal quotient is $T^v\prod_e(1-T^e)^{\ell_e}$. It specializes to one at $\alpha$ by the transfer just proved. The positive and negative parts of $\ell$ have the same total multiplicity $t\le2h$, since each geometric factor originally has one binomial in each part. Bound (2) at $z=1$ shows that, for this $\alpha$, all such quotient profiles use a common set $E$ of absolutely boundedly many exponents in terms of $h$. At the prime one can take $E$ to be precisely the union of the supports of the differences $\ell$ observed over all colliding pairs. All masks whose binomial exponents avoid $E$ have pairwise distinct residues. If $t=0$, nontorsion gives $v=0$ and the masks agree. The single-binomial argument in the proof of (1) excludes $t=1$. Hence $t\ge2$.

Consider a presentation of $F$ with exactly $h$ factors and no binomial cancellation. Its signed multiplicity vector $m$ has one-norm $2h$. Since that of $G$ is $m-\ell$ and has one-norm at most $2h$, at least $t$ of the original binomial occurrences must cancel when subtracting $\ell$. Indeed each canceled occurrence saves two from $\|m\|_1+\|\ell\|_1=2h+2t$. Thus at least two occurrences from the input factors of $F$ have exponent in $E$. If they come from different geometric factors, each affected pair $(d_i,k_i)$ has $O_h(n)$ choices: either $d_i$ or $k_i d_i$ is prescribed from $E$. If they come from one factor, both its exponents are in $E$ and it has $O_h(1)$ choices. The other pairs each have $O(n\log n)$ choices and the start has at most $n$.

A presentation with internal cancellation has $k_i d_i=d_j$ for some distinct $i,j$. Its two affected pairs together have $O(n(\log n)^2)$ choices, by summing $O(n/(k_i d_i))$ possible $k_j$ over $k_i d_i<n$. Thus these presentations number $O_h(n^h(\log n)^h)$ including starts. All presentations of smaller rank together have $O_h(n^h(\log n)^{h-1})$ choices. Summing the bounds gives at most $O_h(n^{h+1}(\log n)^{h-2})$ masks sharing a value with another mask of rank at most $h$. The preceding count of distinct masks gives the asserted fraction. No uniform bound is required on the sizes of the exponents in $E$.

These estimates cover unbounded side lengths. A collision fiber or a proportion of repeated masks exceeding the corresponding bound certifies exponential growth at the original multiplier. The unrestricted positive growth exponent remains open.
