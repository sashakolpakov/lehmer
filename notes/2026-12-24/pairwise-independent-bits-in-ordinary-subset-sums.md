# Pairwise independent bits in ordinary subset sums

## An entropy bound at every odd prime

Let $p$ be an odd prime, $`x\in\mathbb F_p^\times`$ and $n\ge1$. Use natural logarithms. Put

~~~math
             Y(b)=\sum_{i=0}^{n-1} b_i x^i,\qquad
             S=\ln |Y(\mathbb F_2^n)|.
~~~

A bit in the input is read as the integer zero or one in the sum. Choose a word $b$ uniformly on an affine subspace $`V\subseteq\mathbb F_2^n`$ of dimension $m$. If every pair of bits is independent and each bit is fair, then

~~~math
        \boxed{\displaystyle
           \ln|Y(V)|\ \ge\ \mathsf H(Y(b))
                          \ \ge\ c(m/n)^3 S .}                         \tag{1}
~~~

Here $\mathsf H$ is Shannon entropy and $c>0$ is absolute. No assumption on the order of $x$ is needed. For example, choose a basis of $m$ fair bits and append any distinct parity functions of at least two basis bits, optionally complementing any coordinates. The estimate applies even if the number appended is a large fixed multiple of $m$.

Thus a uniform positive lower bound on the ordinary rate $S/n$ is equivalent to the same property for Shannon entropy divided by $n$ after restricting to **every** such affine space of dimension at least $\delta n$, for any fixed $`0<\delta<1`$. This applies to any family of prime inputs, including the $n$-bit primes with order at least $n$. The reverse implication follows from the unrestricted cube. One can also use only dimension $\lceil\delta n\rceil$ for large $n$, since there are enough distinct nonzero linear forms in that dimension.

More generally write $`b_i=\ell_i(z)+c_i`$ in binary arithmetic with $z$ uniform on $`\mathbb F_2^m`$ and $`\ell_i`$ linear. Let $`b_*`$ be the rank of the **nonzero linear forms that occur just once**, ignoring the constants $`c_i`$. Then (1) holds with $m/n$ replaced by $`\delta=b_*/n`$. Distinct nonzero forms are exactly the pairwise independence condition when every bit is fair. In particular if $`\ln|Y(V)|=o(S)`$, then $`b_*=o(n)`$ and $\dim V\le n/2+o(n)$, since the repeated forms have at most $n/2$ distinct values.

Both the occurrence condition and the use of Shannon entropy matter. At $n=p-1$ take a generator $x$ and put $l=n/2$, so $x^l=-1$ and $S=\ln p$. For $l$ independent bits followed by a copy of themselves the output is always zero. Instead follow the bits $`z_i`$ by $`z_i+t`$ in binary arithmetic, with one further independent fair bit $t$. These $n$ bits are pairwise independent but the zero output has probability at least one half. Thus a largest-atom version of (1) fails.

## An estimate when the number of equations is small

We first record the precise input for sparse systems of equations. On any $r$ selected positions let the bits be uniform subject to $h$ independent affine binary equations. For any prescribed value of the signed sum of the selected powers, its probability is at most

~~~math
                 \exp\left(-c_0\frac{(r-4h)_+}{n}S\right) .          \tag{2}
~~~

Indeed use [the signing estimate (1)](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#a-bound-in-every-affine-subspace) at exponent four, dropping the cardinality coordinate as in its [comparison with ordinary collisions](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#comparing-the-cost-to-ordinary-collisions). To spell out why this holds without an order condition, the columns there may be taken to be just $x^i$ in $`\mathbb F_p`$. Translation of the index interval acts by an automorphism and multiplication by four preserves the uniform character measure. The transform bound and the comparison to a noisy copy therefore give the exponent $`(r-4h)_+ A/((2n-1)16\ln3)`$ where $A$ is minus the log collision probability on the original full cube. By the [largest atom inequality (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $A\ge S/96$. This proves (2).

A direct use of this method on $V$ with exponent just above two requires the dimension to exceed half the number of sites. We next extract a sum to which (2) applies even at arbitrarily small positive dimension density.

## Selecting linear forms with one character average

Suppose $`\delta=b_*/n>0`$. Take a basis of the dual of $`\mathbb F_2^m`$ starting with $`b_*`$ independent forms that occur only once. Call the corresponding sites the selected basis sites. Put

~~~math
       t=\sqrt\delta/4,\qquad
       Q=2^a,\qquad 64/(\delta t)\le Q<128/(\delta t).
~~~

Construct a random linear map $\pi$ from the dual to $`\mathbb F_2\times\mathbb F_2^a`$ by specifying its values on the basis independently.

* Each of the first $`b_*`$ basis vectors receives first component one. For its second component use zero with probability $t$ and a uniform vector otherwise.
* Give the remaining basis vectors first component zero and independent uniform second components.

Keep sites with $`\pi(\ell_i)=(1,0)`$. Write $b'$ for the number of kept selected basis sites and $h'$ for the number of other kept sites. Then

~~~math
             \mathbb E b'\ge t b_*,\qquad
             \mathbb E h'\le n(t^3+1/Q).
~~~

Indeed any form using a remaining basis vector has uniform second component. A form supported on the first basis vectors can survive only if its weight is odd. Weight one is excluded for every other site by uniqueness, so at least three independent zero choices are needed to avoid a uniform summand. Thus

~~~math
              \mathbb E(b'-4h')\ge (1-1/4-1/16)t b_* .
~~~

Fix a map with $`b'-4h'\ge t b_*/2`$. On its kept sites the affine word has dimension at least $b'$ and hence codimension at most $h'$. Let $Z(z)$ be the signed sum on these sites, using the sign $`(-1)^{b_i}`$. Equation (2) gives

~~~math
                -\ln\max_y\Pr(Z=y)\gg \delta^{3/2} S .              \tag{3}
~~~

The estimate has used the full length $n$ throughout.

## Recovering the selected sum from ordinary sums

Let $`W(z)=\sum_i(-1)^{b_i}x^i`$. This is a fixed constant minus $2Y(b)$. Write $`\pi^*`$ for the transpose map, so $`\ell(\pi^* u)=u\cdot\pi(\ell)`$. Orthogonality over the binary group gives an identity in the prime field,

~~~math
             Z(z)=\frac{1}{2Q}
                  \sum_{u\in\mathbb F_2^{1+a}}
                         (-1)^{u_1}W(z+\pi^* u).                    \tag{4}
~~~

Here $`u_1`$ is the first component. The denominator is invertible at every odd prime. Formula (4) is valid even for a nonsurjective $\pi$.

Every translated input has the original uniform law. Hence the entropy of the tuple of $2Q$ ordinary readings is at most $`2Q\,\mathsf H(Y(b))`$, while by (3)–(4) it is at least $`c_1\delta^{3/2}S`$. Since $2Q\ll\delta^{-3/2}$, this proves (1) and its extension.

In particular the joint distribution of these readings has largest atom at most $`\exp(-c_1\delta^{3/2}S)`$. For any set $`D\subseteq\mathbb F_p`$ with $\Pr(Y(b)\in D)\ge1-1/(4Q)$, the union bound puts the whole tuple in $D^{2Q}$ with probability at least one half. Consequently

~~~math
                     2Q\ln |D|\ge c_1\delta^{3/2} S-\ln2 .
~~~

This shows how much of the ordinary count survives binary parity restrictions. The absolute lower bound for the original $S/n$ remains open.

## When the entire leading term survives

There is a sharper conclusion for many parity patterns at the [retained near-minimizers](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image). Take $n=2^j$, a prime of $n$ bits and $x$ of order at least $n$. Let $`s_j`$ be the minimum rate $S/n$ at this length. Assume $`i^3s_i\ge j^3s_j`$ through $`j<i\le2j`$, $`s_j\to0`$ and $`s=S/n\le(1+O(1/j))s_j`$.

Let $C$ be the space of all homogeneous parity checks on the direction space of $V$. For a set $I$ of positions write $C[I]$ for the subspace of checks supported inside $I$. Suppose there is a number $`0<\epsilon\le 1/4`$ with $s=o(\epsilon)$ and

~~~math
                   \dim C[I]\le(1/2-\epsilon)|I|
                          \qquad\text{for every }I.                 \tag{5}
~~~

Then, uniformly over the affine translates,

~~~math
          \boxed{\displaystyle
                 -\ln\max_y\Pr(Y(b)=y)=(1-o(1))S.}                  \tag{6}
~~~

For example one may prescribe the parity separately on any disjoint sets of at least three sites, including triples partitioning all but one or two sites. The checks can also overlap. For any cyclic binary linear code of dimension at least $(1/2+\epsilon)n$, every affine translate satisfies (5). In fact choose a coordinate basis for the check space, meaning a set of $\dim C$ sites whose values determine a check. Its cyclic translates are bases too. Each such basis meets $I$ in at least $\dim C[I]$ sites. The average intersection is $`|I|\dim C/n`$.

Thus the parity version of prescribing a count in every position class has a different answer from [prescribing the exact counts](full-coverage-with-prescribed-counts-in-every-position-class.md#the-cost-of-fixing-the-counts). With $k=\lfloor n/r\rfloor$ for sufficiently large fixed $r$, any prescribed vector of parities leaves log support $(1-o(1))S$, whereas the rounded half counts give $(1-1/r+o(1))S$.

To prove (6) lift to the algebraic unit $\alpha$ of log measure $H\sim s$ given by the [retained estimates](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). Equality of readings on the entire cube is preserved, and hence so are all atom sizes after restriction. Write $`v_i`$ for the integral power-basis columns of $\alpha^i$. Changing from bits to signs also preserves the atom sizes.

Take $L=(1/2-\epsilon)^{-1}$ and $a=(L-2)/(8L)=\epsilon/4$. For any complementary sets $I,J$, the dimension lost by projecting $C$ to $J$ is $`\dim C[I]\le |I|/L`$. Thus the [entropy inequality (6) for the checks](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#finding-the-sites-on-which-the-checks-are-spread-out) applies on **all** $n$ positions without first deleting any. As in the [Fourier inversion argument](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#fourier-inversion-on-the-affine-space), each atom is at most

~~~math
 \begin{aligned}
    \int_{\mathbb T^d}\prod_i
        (|\cos\theta_i|^L+|\sin\theta_i|^L)^{1/L}\,dy
       &\le \int_{\mathbb T^d}\exp\left(-a\sum_i(1-\cos(4\theta_i))\right)dy
       \\ &\le \int_{\mathbb T^d}
                \exp\left(-8a\sum_i\|v_i^{\mathsf T}y\|_{\mathbb R/\mathbb Z}^2\right)dy ,
 \end{aligned}
~~~

where $d$ is the degree, $`\theta_i=2\pi v_i^{\mathsf T}y`$ and the last step uses preservation of Haar probability by multiplication by four. The signs of the Walsh expansion coefficients are immaterial.

The [truncated Gaussian comparison (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) bounds the last integral by $`\exp(-n\Phi_{8a}(H))`$, since the half log Gram increments in this order are at least $H$ by [monic orthogonalization](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#simultaneous-powers-and-derivatives). Here $w=8a/(\exp(2H)-1)\to\infty$. In the definition of $\Phi$ the log ratio of integrals of $\exp(-t u^2)$ on $[-1/2,1/2]$ at $t=w,w+8a$ equals

~~~math
          \int_w^{w+8a}\frac{1+o(1)}{2t}\,dt=(1+o(1))H ,
~~~

by scaling and integrating the conditional second moment, uniformly for $t\ge w$. This also treats a vanishing gap $\epsilon$. Since $nH\sim S$ and every distribution on the original support has an atom of mass at least $\exp(-S)$, (6) follows.

## What failure at half dimension would force

Keep the retained hypotheses from (6) but impose no condition on the checks. Suppose $\dim V\ge n/2-o(n)$ yet $\mathsf H(Y(b))=o(S)$. Then there is a set of disjoint pairs of positions covering $n-o(n)$ sites with all of the following properties.

* Within each pair the bits are always equal or always complementary. The first bits of the pairs are jointly independent and fair.
* No single distance occurs in a positive fraction of the pairs, uniformly even for distances depending on $n$.
* Put $X=S-nH$. For every sequence $w$ with $wH/X\to\infty$, only $o(n)$ pairs have distance at least $w$.

In particular $X/H\ll n/\ln n$. The distances would have to escape every fixed finite set while remaining bounded in probability on this sublinear scale.

To prove the first assertion, (1) forces $`b_*=o(n)`$. Extend a basis of the forms occurring once using distinct repeated forms. There are $`l=\dim V-b_*\ge n/2-o(n)`$ new basis forms. Choose two occurrences of each and put $e=n-2l=o(n)$. These pairs have the claimed independence.

For the distance assertion, fix $g$ and one of the two signs (equal or complementary) and take the $a$ pairs of that type at distance $g$. Condition on the $e$ exceptional sites and on the bits of all other pairs. The first bits of the chosen pairs are uniform subject to at most $e$ affine checks, since the bits of the other pairs are independent of these first bits. Their contribution is a constant plus $1\pm x^g$ times the ordinary reading at the first sites. This scalar is nonzero. Indeed equality of binary readings at $x$ lifts to $\alpha$ through length $n$, and $\alpha^g=\pm1$ is impossible. Apply (2) after conditioning, changing signs back to bits. This gives

~~~math
              \mathsf H(Y(b))\ge c_0 (a-4e)_+ S/n ,
~~~

which is uniform in the type.

For the last assertion, partition the word into $r$ successive intervals of length at most $w$, taking $r=\lceil n/w\rceil$ for integral $1\le w\le n$. Let $`a_i`$ be the number of pairs starting in interval $i$ and ending in a later interval. Denote the interval readings by $`Y_i`$ with their original powers. We claim

~~~math
 \boxed{\displaystyle
     \mathsf H(Y(b))\ge
       \bigg(\sum_i a_i-4e\bigg)\Phi_{1/2}(H)-O((r-1)X).}           \tag{7}
~~~

Here $`\Phi_{1/2}(H)\sim H`$ as above. First condition on the exceptional sites and on the first bits of all pairs inside single intervals. The remaining $`\sum_i a_i`$ bits are uniform on an affine space of codimension at most $e$. Reveal these bits one interval of origin at a time. At step $i$ the new $`a_i`$ bits are uniform subject to $`q_i`$ checks with $`\sum_i q_i\le e`$, since the conditional dimensions add to the dimension of the remaining space. The conditional dimensions depend only on the linear maps.

In the entropy chain rule for $`(Y_i)_i`$, conditioning further on all the above data preceding step $i$ can only decrease the conditional entropies. It fixes all contributions to $`Y_i`$ except those from the new first bits. By the [integral signing bound (7)](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#simultaneous-powers-and-derivatives), their conditional entropy is at least $`(a_i-4q_i)_+\Phi_{1/2}(H)`$. Equality of the ordinary binary readings is preserved on each subset of sites by the same lift. Finally, the [fiber estimate for a sequence of intervals](ordinary-binary-words-on-many-separated-blocks.md#the-cost-of-each-gap) bounds the log number of possible tuples at any fixed total by $O((r-1)X)$, including when every gap is zero. This proves (7).

Every pair of distance at least $w$ crosses an interval boundary. When $wH/X\to\infty$ the error in (7) is $o(nH)$. Since $nH\sim S$, this proves the last assertion. For example, take $w=\lceil n/\sqrt{\ln n}\rceil$ by the [retained excess bounds](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). These necessary conditions leave open whether such pairs can in fact have entropy $o(S)$.
