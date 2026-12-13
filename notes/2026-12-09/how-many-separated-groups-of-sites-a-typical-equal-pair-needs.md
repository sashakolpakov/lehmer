# How many separated groups of sites a typical equal pair needs

Let the original sites be the powers with exponents in $[0,n)$. They can be taken at a nontorsion complex number, or in $\mathbb F_p$ with $n=\lceil\log_2 p\rceil$ and $\operatorname{ord}_p(x)>\sqrt p$ for sufficiently large $p$. An ordered disjoint equal pair of $j$-subsets is a signed zero sum with exactly $j$ signs of each kind. A primitive subsum uses the original signs and has no proper nonempty zero subsum. Such a subsum of weight $s$ has $c_R$ groups at spacing $R$ if cutting its sorted exponents at each successive difference greater than $R$ leaves $c_R$ pieces.

Write $E$ for the fair binary collision exponent and $v=E/n$. Along any sequence of the indicated primes with $v\to0$, take any $j$ in $[aE,bE]$ for fixed $0<a<b<\infty$. There are constants $\epsilon,\kappa>0$ depending only on $a,b$. Put $T=\lfloor\kappa/v\rfloor$, and use **all** the positive dyadic integer spacings through $T$, together with $T$ itself. For a uniformly chosen disjoint equal pair, with probability at least $1-\exp(-\epsilon j)$, every primitive decomposition has at least $\epsilon(2j)$ sites in subsums satisfying, at **each** of these spacings,
$$
 A(c_R-1)^5\ln(2c_R) >
 (c_R-1)\ln T+(s-c_R)\ln(T/R).                                      \tag{1}
$$
Here $A$ is absolute. The same subsums work at every tested spacing. In particular each of these subsums has $\gg(\ln T/\ln\ln(3T))^{1/4}$ successive gaps larger than $T$. At $R=1$, (1) also controls its number of consecutive runs in terms of its entire weight $s$. The probability bound holds if the equal pair is sampled subject to equality at the common marked nontorsion unit and the decompositions are still taken in the prime field.

## Counting the possible spacings

For a primitive pattern translate its least exponent to zero. At fixed $R$ the number of normalized patterns of weight $s$ with $c_R=c$ is at most
$$
 2^s\binom{s-1}{c-1} R^{s-c}\exp[A(c-1)^5\ln(2c)].                     \tag{2}
$$
Choose the $c$ ordered part sizes, all signs and the $s-c$ positive internal spacings in $[1,R]$. The resulting sum within each part, started at zero, is a prescribed field coefficient. For $c\ge2$ these coefficients are all nonzero by primitivity. With the first start fixed at zero, the remaining $c-1$ starts solve a prescribed-sum equation with nonzero target and no vanishing subsum on the left. Its coefficient-independent completion bound gives (2) in either field. For $c=1$ there are no remaining choices. [Prescribed-sum estimate (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

For a native algebraic unit one also has the following house-dependent alternative in (2). Put $h_*=\ln|\beta|>0$ at any expanding conjugate. The last exponential in (2) can be replaced, for $c\ge2$, by
$$
 (c!)^2(1+\ln c/h_*)^{c-2}. 
$$
Apply that embedding to the part coefficients. In any zero sum, the largest term has modulus at most $c-1$ times that of the second largest. There are at most $c(c-1)$ choices for their ordered labels. Once the two labels are prescribed, their exponent difference belongs to a real interval of length $\ln(c-1)/h_*$. Merge the pair by retaining one exponent and using this difference in its coefficient. The coefficient is nonzero while $c>2$, and primitivity is inherited by the merged equation. Two terms determine their exponent difference uniquely. Reversing the merges and translating the distinguished start back to zero recovers every solution. Taking the product of these bounds gives the assertion.

Call a primitive pattern admissible if the reverse weak inequality in (1) holds at at least one of the stated spacings. For $T\ge2$, its number of normalized weight-$s$ patterns is bounded by
$$
                            C_0^s T^{s-1}.                                \tag{3}
$$
At each spacing this follows by inserting the reverse of (1) into (2) and summing the binomial coefficients. There are $O(1+\ln T)$ tested spacings, absorbed into $C_0^s$ for $s\ge\ln(2+\ln T)$. For smaller $s\ge3$, apply the completion estimate to the entire signed pattern with one start fixed. For all sufficiently large $T$, $A(s-1)^5\ln(2s)\le(s-1)\ln T$ uniformly on this shorter range. Adjust $C_0$ for bounded $T$. Every pattern has weight at least three, since distinct sites have distinct powers even up to sign.

Write $D_{j,\mathrm{adm}}$ for the mean number of disjoint equal $j$-partners whose signed union admits an entirely admissible decomposition. If every primitive return has weight at least $\ell$, for $\ell=3$ or $5$, the following finite bound holds with absolute constants for $j\le c n/T$:
$$
 D_{j,\mathrm{adm}}^{1/j}\le C T^{2-2/\ell}(j/n)^{1-2/\ell}.             \tag{4}
$$
Indeed, every actual placed pattern has at most $n$ starts. Allow arbitrary collections of distinct placed patterns, dropping the disjointness condition for the counting upper bound. Each collection of disjoint patterns gives precisely one signed word. Products of $1+z^s$ over the actual placed patterns therefore bound the total weight of representable words. For $C_0Tz\le1/2$ this is at most $\exp(C nT^{\ell-1} z^\ell)$ by (3). Choose $z=c'(j/(nT^{\ell-1}))^{1/\ell}$ with small absolute $c'>0$. Divide the bound by $z^{2j}\binom nj$ and use $\binom nj\ge(n/j)^j$.

For all sufficiently slow eligible prime marks, one can use $\ell=5$ in (4). Their marked nontorsion unit has log measure $H=O(v)$, degree $d=O(E)$ and native collision exponent $E'\in[E,E+o(E)]$. For example, the fair native bound gives $H=O(v)$ from this transfer, and the first $\min(d,n)$ basis sites give $E'\ge\min(d,n)\ln2$. Smyth's nonreciprocal gap makes the marked polynomial reciprocal once $v$ is sufficiently small. Any nonzero native evaluation of a signed polynomial of weight at most four and width $n$ has nonzero integer norm at most $4^d e^{(n-1)H}<p$. Hence a modular return of this weight vanishes natively. Set $z_i=\pm\alpha^{e_i}$ with its prescribed signs. Reciprocity gives $\sum_i z_i=\sum_i z_i^{-1}=0$. For three sites the monic polynomial with roots $z_i$ has only its leading and constant terms, giving a torsion quotient. For four sites it is even, giving an opposite pair. Both contradict distinct powers of a nontorsion unit. [Marked-factor comparison](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#when-the-observed-gcd-contains-a-marked-factor) · [Smyth's gap and reciprocal factors](../../solved-conjectures/research/lehmer-mahler-measure/connected-binary-relations-in-a-prime-cycle.md)

## A positive fraction of the actual sites

Let $A_j$ be the number of ordered disjoint equal pairs, and take $z=\tau j/n$ with $\tau=e^{1/a}$. The prescribed disjoint-layer comparison and Stirling's formula give, uniformly in the stated range,
$$
 \ln(A_j z^{2j})\ge (2+2\ln\tau)j-E-o(j)\ge(2-o(1))j.                 \tag{5}
$$
The comparison applies because $E\gg n(\ln\ln n/\ln n)^3$, $j\asymp E$ and $v\to0$. The same lower bound holds for the number of pairs equal at the marked unit, using $E'=E+o(j)$. [Exact disjoint layers (1)–(3)](equal-sums-on-every-prescribed-disjoint-sparse-layer.md#exact-sizes-at-the-original-prime)

Choose $\kappa$ sufficiently small in terms of $a,b$. At this $z$ the generating product from (4) for admissible modular patterns, already with $\ell=3$, has logarithm at most $C n T^2 z^3\le j/4$, with $C_0Tz\le1/2$. Allow any extra signed set on at most $2\epsilon j$ sites. Its generating sum is at most $\sum_{m\le2\epsilon j}\binom nm(2z)^m\le\exp[C_\tau\epsilon\ln(1/\epsilon)j+o(j)]$, less than $e^{j/4}$ for fixed sufficiently small $\epsilon>0$. The product bounds all words from which deleting that many occupied signed terms leaves a disjoint union of admissible patterns, even when the sites to delete are chosen after seeing the word. Dividing by (5) proves the assertion, both for the prime law and for the law conditioned on native equality. In any decomposition that violates the claimed site count, deleting the nonadmissible subsums would give just such a word.

Estimate (4) bounds only the part accounted for by the specified separated patterns. Estimate (1) describes where the partners on a putative slow sequence must lie. The upper bound for the total number of partners uniform in all arities is still open. [The all-arity partner problem](how-many-disjoint-subsets-of-the-same-size-can-have-the-same-sum.md#the-uniform-counting-question)
