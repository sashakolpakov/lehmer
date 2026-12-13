# Reducing a two-class sumset failure to one unsplit prefix

Let $k\ge2$, let $x\ne0$ belong to a field, and take a prefix of $N\ge1$ powers starting at one. Write $A_j$ for the set of subset sums on the positions $0\le i<N$ with $i\equiv j\pmod k$, including zero. The class labels below belong to $\mathbb Z/k\mathbb Z$. Take $r$ coprime to $k$. For the single pair $A=A_j$, $C=A_{j+r}$ use the comparison
```math
             |A+C|^8>(|A||C|)^5.                                      \tag{P}
```
Only pairs with at least one occupied site are tested. At $N=km$ and $j=0,r=1$, one has $A=B=\Sigma_m(x^k)$ and $C=xB$. Thus (P) is exactly the original strict inequality $|B+xB|^4>|B|^5$. Its symmetric form continues to make sense after deleting positions from the ends of the two classes.

At six, **every failure of the original comparison gives a failure at the same prime on a shorter or equal prefix of a power of the same multiplier, on two adjacent residue classes whose signed relations admit no independent split**. At every sufficiently large prime this power remains eligible. The final pair contains at least 186 occupied sites. There is no additive or multiplicative loss in (P), including when the original comparison is an equality. [Original prime-field problem](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#keeping-just-two-of-the-residue-classes)

## Following one failed pair

A signed return gives a nonempty signed sum equal to zero on the occupied sites. It is minimal if no proper nonempty subword with the inherited signs vanishes. Let $g$ be the gcd of all index spacings within all minimal returns on the union of the two classes. At a failure of (P) there is at least one such return. In fact some minimal return uses both classes. Otherwise every signed collision decomposes into disjoint minimal returns within the separate classes. Adding the two class subtotals is then injective on $A\times C$, so the left side of (P) is $(|A||C|)^8$ with $|A||C|>1$. The spacing between sites of opposite classes in a mixed return is congruent to $\pm r\bmod k$, proving $\gcd(g,k)=1$.

Each minimal return lies in a single class modulo $g$. Decomposing collisions as above proves that a sum on the occupied sites uniquely determines its subtotals modulo $g$. The two singleton masks inherit that property. Define the score
```math
       E_{j,r}(x,N)=8\ln|A_j+A_{j+r}|-5\ln(|A_j||A_{j+r}|).
```
For $N_h$ the number of integers in $[0,N)$ congruent to $h\bmod g$, put $y=x^g$, $j_h=g^{-1}(j-h)\bmod k$ and $r'=g^{-1}r\bmod k$. We have the exact identity
```math
                 E_{j,r}(x,N)=\sum_{h=0}^{g-1} E_{j_h,r'}(y,N_h).        \tag{1}
```
Indeed the occupied powers in lane $h$ are $x^h y^t$ for $0\le t<N_h$ in the two indicated residue classes of $t$. Uniqueness of subtotals factors each of the three cardinalities into the product of the corresponding lane cardinalities. Taking logarithms proves (1).

If $g>1$, at least one occupied child fails. Empty children have score zero, and a child with just one nonempty class has positive score. A strictly negative parent has a strictly negative child. Each child is shorter because $g<N$ and $N_h\le\lceil N/g\rceil$. Iterating, one reaches a failed pair on $x^G$ at a width $L$, where $G$ is the product of the chosen strides and $G(L-1)\le N-1$. Its spacing gcd on the two classes is one. At six the offset is $\pm1\bmod6$ throughout. After removing unused sites at the ends and factoring out a common scalar, the occupied positions have alternating gaps one and five, with either first gap and either parity of the number of sites. This accounts for the end positions that a reduction using equal-length blocks would miss.

In particular there are only three forms of pair to consider for a sufficient test at six. Write $B_m(z)=\Sigma_m(z^6)$. For two classes of equal size the union, after an overall scalar, gives either $B_m(z)+zB_m(z)$ or $B_m(z)+z^5B_m(z)$. For unequal lengths it gives $B_{m+1}(z)+z^eB_m(z)$, with $e=1$ or $5$. Multiplying the latter set by $z^{-6m}$ reverses both lists and gives the same form at $z^{-1}$ with exponent $6-e$. Thus it suffices to use $e=1$ in the unequal case, allowing all eligible multipliers. Reversal also preserves all spacings in minimal returns. The number of positions in these three forms is unbounded.

## The comparison over all cyclic translates

There is also an exact identity for the product over all starting classes. Define
```math
 T_r(x,N)=4\sum_{j\bmod k}\ln|A_j+A_{j+r}|-5\sum_{j\bmod k}\ln|A_j|.
```
This is half the sum of the individual scores. At $N=km$ the numerator before raising it to its fourth power is $|B+x^rB|^{k-r}|B+x^{k-r}B|^r$ for $1\le r<k$. The product of the singleton sizes is $|B|^k$. [Product for the translated pairs](propagating-a-single-finite-failure-of-the-residue-class-sumset-test.md#a-test-using-just-two-classes-at-a-time)

Call a stride $1\le g<N$ independent if each sum of the full prefix determines all its subtotals in the classes modulo $g$. This gives the same property for any subset of the prefix. If there is a collision, the largest independent stride is the gcd of all index spacings in minimal nonempty signed zero subwords. A subword uses a subset of the original terms with their original signs. Write $g_N(x)$ for that gcd. A colliding prefix with $g_N(x)=1$ is called unsplit here. [Characterization by signed subwords](how-many-independent-residue-classes-an-inverse-power-contributes.md#reading-the-independent-residue-classes-from-the-subset-sums)

A fully dissociated prefix has $T_r=3N\ln2>0$. If $g$ is independent and $\gcd(g,k)>1$, positions in the classes $j$ and $j+r$ have disjoint residues modulo $\gcd(g,k)$. The map adding their two subtotals is injective, so $T_r=3\sum_j\ln|A_j|>0$. Thus at any failure all independent strides are coprime to $k$.

For such a stride write $N=gq+s$ with $0\le s<g$, put $y=x^g$, and take $r'\equiv g^{-1}r\pmod k$. Then
```math
 T_r(x,N)=(g-s)T_{r'}(y,q)+sT_{r'}(y,q+1).                      \tag{2}
```
Indeed, the indices in a fixed class $h\bmod g$ have the form $h+gt$. Their powers are $x^h y^t$, and their number is $q+1$ for $h<s$ and $q$ otherwise. The old residue $j$ becomes $g^{-1}(j-h)$ in the new list. Independent subtotals multiply the cardinalities for both the singleton and the two-class masks. Summing the logs over $j$ runs through every new starting class once for each $h$. This proves (2), including the end positions.

Starting at a failure, use $g=g_N(x)>1$ whenever possible. At least one child occurring with positive coefficient in (2) fails. A strict negative value gives a strictly negative child. Its width is strictly smaller, and width one always passes. Thus one reaches a colliding unsplit prefix of some $x^G$, where $G$ is the product of the strides taken (one if no step was needed). If its length is $L$, then
```math
           G(L-1)\le N-1,\qquad
           T_{G^{-1}r}(x^G,L)\le0,\qquad g_L(x^G)=1.
```
The width bound follows at each step from $g(\lceil N/g\rceil-1)\le N-1$. Minimal subwords persist at every larger width, so the spacing gcd at $x^G$ stays one there. The failed comparison is asserted at $L$. For $k=6$ the only coprime offsets are $1$ and $5$. They count precisely the same unordered pairs, so throughout the reduction the comparison itself is the one with offset one.

## The order at the same prime

Put $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$. Suppose the initial failure has $N\le a$ and $x$ of order at least $n$. A nontorsion algebraic unit $\alpha$ has exactly the same binary partition at width $a$ as $x$ and reduces to $x$ at a prime over $p$. For the terminal list put $\eta=\alpha^G$. All binary equalities at $x^G$ through width $L$ agree with those at $\eta$, since substituting $T^G$ into a word difference gives degree at most $G(L-1)<a$. This applies at every intermediate step as well. [Complete signed transfer](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

At a native failure of either test let $\beta=\eta^k$. If $\eta^r\notin\mathbb Q(\beta)$, each pair of classes adds injectively, since their offsets differ by $r$ or $r-k$ and their coefficients belong to $\mathbb Q(\beta)$. This gives positive scores on every occupied pair. Hence $\eta^r\in\mathbb Q(\beta)$, and Bézout gives $\mathbb Q(\eta)=\mathbb Q(\beta)$. In particular $M(\beta)=M(\eta)^k$, where $M$ is the multiplicative Mahler measure.

Here is how the two-class estimate applies at the unequal lengths. Let $m_j$ be the length of class $j$. Write $U_j$ for the sum of its powers with independent fair binary digits and $E_j$ for the collision probability of $U_j+U'_j$ with an independent copy, taking all copies independent. In the group generated additively by these powers the Fourier transform of $U_j$ is $\phi_j$. Parseval and Cauchy–Schwarz bound the collision probability of $U_j+U_{j+r}$ by
```math
 \int |\phi_j|^2|\phi_{j+r}|^2\le (E_j E_{j+r})^{1/2}.
```
In particular a pair survives (P) whenever $1/E_i>2^{5m_i/4}$ for each of its two nonempty classes. Summing the same bound gives $\sum_j\ln|A_j+A_{j+r}|\ge\sum_j\ln(1/E_j)$. Multiplying a class by its nonzero starting power preserves $E_j$. The fourth-moment bound for a class of length $b$ gives $1/E_j>2^{5b/4}$ if $b>0$ and $M(\beta)\ge263/100$, and $E_j=1$ at length zero. Since $|A_j|\le2^{m_j}$, every failure has $M(\eta)^k<263/100$. The two-class proof supplies the numerical inequality uniformly in $b$. [Fourth-moment bound](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md)

Let $R$ be the order of $x^G$. The nonzero integer norm of $\eta^R-1$ is divisible by $p$ and has absolute value at most $2^{\deg\eta}M(\eta)^R$. Since $\deg\eta\le\deg\alpha<a$, this proves
```math
                 R> \frac{k(\ln p-a\ln2)}{\ln(263/100)}
```
whenever the numerator is positive. In particular the reduced input stays eligible for every sufficiently large prime, uniformly for $k\ge2$. If the original order is odd, squarefree and above $p^{1/2+h}$ for some fixed $h>0$, the reduced order is still odd and squarefree and exceeds $\sqrt p$ for large $p$, since $G\le a$. At six Smyth's nonreciprocal bound forces reciprocity, and the degree theorem gives $\deg\eta\ge56$ because $(263/100)^{1/6}<1.176$. A collision then requires $L>56$ and $G\le(a-1)/56$. [Smyth’s bound](https://doi.org/10.1112/blms/3.2.169) · [Degree cutoff of Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

One can use the actual number of occupied sites in (P). Let $d=\deg\eta$, $b,c$ be the two class lengths, and $t=b+c$. Apply the independent-block subset-sum bound to segments of length $d$ and a final remainder in each class. If $u_i,v_i$ count these segments of length at least $i$ for the respective classes, the pair has at least $\prod_{i=1}^d(1+u_i+v_i)$ sums. Since $1+u_i+v_i\ge\sqrt{(1+2u_i)(1+2v_i)}$, its log size is at least $d(P(b/d)+P(c/d))/2$, where $P$ linearly interpolates $P(h)=\ln(2h+1)$ at nonnegative integers. Here $|b-c|\le1$, and the breakpoints in the length variable are integer multiples of $d$. Thus the bound equals $dP(t/(2d))$. The function $P(s)/s$ decreases. At $d=56$, $t=185$ the strict integer comparison $3^{156}5^{292}>2^{925}$ gives $dP(t/(2d))>5t\ln2/8$. Hence $d\ge56$, $t\le185$ forces (P). A terminal failure has $t\ge186$. At six this gives $L\ge554$ and $G\le(a-1)/553$. For the original equal-length pair the same argument gives $m\ge93$. [Independent-block counting lemma](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md#a-degree-bound-from-independent-blocks)

## A fixed-width witness and the quantifiers

Fix $k$. The following are equivalent for the cyclic comparison on the **entire** prescribed prefix of width $a$.

* At all sufficiently large primes, every eligible multiplier has $T_1(x,a)>0$.
* On a relative-density-one set of primes, every sufficiently large prime passes this same test on every multiplier of odd squarefree order above $\sqrt p$.
* Every nontorsion algebraic unit $\gamma$, every finite colliding width $L$ with $g_L(\gamma)=1$, and every $r$ coprime to $k$ satisfy $T_r(\gamma,L)>0$.

The third assertion implies the first by descent and transfer. The first implies the second immediately. For the converse, suppose a unit fails at some $L,r$. Choose arbitrarily large prime indices $\ell$ with $\ell r\equiv1\pmod k$. All sufficiently large such primes give full relative degree $\ell$ at a root $\zeta^\ell=\gamma$, by taking the norm to $\mathbb Q(\gamma)$ and using the divisibility of its fixed unit class modulo torsion. Thus stride $\ell$ is independent on the longer prefix of width $\ell L$. Formula (2) with $s=0$ gives $T_1(\zeta,\ell L)=\ell T_r(\gamma,L)$, including equality.

On dyads $(X,2X]$ with $X=2^{2^{\ell L}}$, all primes have $a=\ell L$. The high-order reduction theorem supplies a fixed positive proportion with a reduction of $\gamma$ of odd squarefree order above $\sqrt p$. Discarding $p\equiv1\pmod\ell$ costs a proportion $O(1/\ell)$. At the remaining primes the unique $`\ell`$th root has the same order. Its binary partition at width $a$ agrees with the native partition at $\zeta$ by the resultant bound $\ell\deg(\gamma)\ln a+a\ln M(\gamma)<\ln p$. This violates the density-one assertion. At six there is only one distinct offset to check even in the third assertion. The resulting finite-width inequality for unsplit units of unrestricted degree is open. [Prime family, full degree and uniform resultant estimate](propagating-a-single-finite-failure-of-the-residue-class-sumset-test.md#from-a-finite-witness-to-arbitrarily-large-primes)
