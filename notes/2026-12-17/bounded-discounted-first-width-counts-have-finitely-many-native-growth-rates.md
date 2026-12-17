# Bounded discounted first-width counts have finitely many native growth rates

For a prime $`p`$ and a multiplier $`x\in\mathbb F_p^\times`$, let $`Y_j(x)`$ count the distinct binary subset sums of $`1,x,\ldots,x^{j-1}`$, with $`Y_0=1`$. Fix $`r=3/4`$, $`t=\ln(4/3)`$, and put

~~~math
 Z_{p,x}=\sum_{y\in\mathbb F_p}r^{T_y}
        =(1-r)\sum_{j\ge0}Y_j(x)r^j,\qquad
 n=\lceil\log_2p\rceil,\qquad g=\frac{\ln Y_n(x)}n ,
~~~

where $`T_y`$ is the first width representing $`y`$. Thus $`Z_{p,x}=pC_{p,x}(3/4)`$ for the first-width polynomial. For a nontorsion algebraic unit $`\alpha`$, use the same positive sum $`Z_\alpha=(1-r)\sum_{j\ge0}Y_j(\alpha)r^j`$, allowing infinity, and put $`h_\alpha=\lim_j j^{-1}\ln Y_j(\alpha)`$.

**Theorem.** Fix any finite $`B\ge1`$ and any $`0<\epsilon<1/2`$. Let $`\mathcal P_B`$ be the set of minimal polynomials of nontorsion units with $`Z_\alpha\le B`$. This is a finite set. For all sufficiently large primes and all $`x`$ of order at least $`p^{1/2-\epsilon}`$,

~~~math
 Z_{p,x}\le B
 \quad\Longleftrightarrow\quad
 P(x)=0\bmod p\text{ for some }P\in\mathcal P_B.                       \tag{1}
~~~

If (1) holds, the entire partition of binary words of width $`n`$ by their subset sum agrees with the partition at a complex root $`\alpha`$ of that $`P`$. In particular

~~~math
 g=h_\alpha+O_B\big(\ln(n+1)/n\big),\qquad h_\alpha>0.                 \tag{2}
~~~

For fixed $`B`$, the least of these finitely many rates is a uniform positive lower bound for $`g`$ on this class whenever the class is nonempty. The threshold in (1) may depend on $`B,\epsilon`$. In fact the pointwise assertions hold for any lower bound on order tending to infinity. The order cutoff displayed above also yields an exact prime density.

## Short relations and both directions of the classification

Take $`J`$ to be the first positive integer with $`(2r)^J>B`$. First widths give $`Z_{p,x}\ge r^JY_J(x)`$. The same holds at a native source by summing the first-arrival weights over its countable set of endpoints, or by monotonicity in the series for $`Z_\alpha`$. Thus any candidate has a collision among the first $`J`$ sites. Subtract two different words, discard an initial monomial, and normalize the sign. This yields a nonzero monic integer polynomial of degree less than $`J`$, constant coefficient of magnitude one and other coefficients in $`\{-1,0,1\}`$. There are finitely many possible irreducible factors, each the minimal polynomial of an algebraic unit. Cyclotomic factors can only give orders bounded by their finitely many indices. Discard these factors for the eligible marks. This argument also bounds the degree of each member of $`\mathcal P_B`$ by $`J-1`$.

At a root modulo $`p`$ of any candidate $`P`$ the map $`\mathbb Z[\alpha]\to\mathbb F_p`$ preserves all native word equalities. Thus $`Y_j(x)\le Y_j(\alpha)`$ at every width. Moreover at any fixed width equality holds at all sufficiently large primes for all its marks. There are only finitely many nonzero differences of native endpoints to check, and their nonzero integer norms have finitely many prime divisors. If $`Z_\alpha>B`$ some finite partial sum of its positive series exceeds $`B`$, also when the series diverges. This rules out that entire polynomial at all sufficiently large primes. If $`Z_\alpha\le B`$, the termwise upper bound on the support counts gives $`Z_{p,x}\le B`$ at every reduction. This proves (1), including equality at the threshold. Distinct candidates have disjoint sets of roots modulo every prime outside the divisors of their pairwise resultants.

For the selected polynomials, $`h_\alpha<t`$. Indeed submultiplicativity gives $`Y_j(\alpha)\ge e^{jh_\alpha}`$, so at $`h_\alpha\ge t`$ the series diverges. The native finite-word atom inequality gives $`h_\alpha\ge I(\ln M(\alpha))`$, where $`I`$ is increasing and $`I(\ln2)\ge3/8>t`$. Thus every selected polynomial has $`M(\alpha)<2`$. At the natural width a nonzero native word difference has nonzero integral norm bounded by $`n^{\deg P}M(\alpha)^{n-1}<p`$ for large $`p`$. This proves injectivity on all native endpoints at that width. The native packing inequality $`0\le\ln Y_n(\alpha)-nh_\alpha\le(\deg P)\ln(8n)`$ gives (2). A nontorsion unit has positive $`h_\alpha`$ by the same atom inequality and Kronecker's theorem. [Atom, packing and norm bounds](the-first-width-of-an-ordinary-residue-at-the-measured-support-rate.md#the-native-support-and-its-rate)

## Which primes occur and how small the positive rate can be

When the list is nonempty, take the splitting field of the product of $`\mathcal P_B`$ and let $`G`$ act on its distinct roots. The density of rational primes at which some eligible $`x`$ satisfies (1) is exactly

~~~math
       \frac{\#\{\sigma\in G:\sigma\text{ fixes at least one root}\}}{|G|}.
                                                                         \tag{3}
~~~

For an empty list the density is zero. Outside finitely many ramified or colliding roots, existence of a linear factor is the Frobenius fixed-point condition. Chebotarev gives its density, which is positive for a nonempty list. To impose the order bound, take a dyad $`X<p\le 2X`$ and a fixed root $`\alpha`$ in its own number field. A degree-one prime ideal giving order below the cutoff divides one of $`\alpha^k-1`$ for $`k\le(2X)^{1/2-\epsilon}`$. The log of the product of the absolute norms is $`O_\alpha(X^{1-2\epsilon}+X^{1/2-\epsilon})`$. Each such prime costs at least $`\ln X`$, so removing them over the finite list costs $`o(X/\ln X)`$. All linear factors come from degree-one prime ideals outside finitely many primes. The same fixed-point calculation with the roots of just one polynomial shows that each native rate in (2) occurs on a positive proportion of primes. [Frobenius density theorem and the order sieve](https://arxiv.org/pdf/1810.13363#page=4)

Both membership in (1) and the rates are arithmetic statements about the finite list. Formula (3) does not require a finite decision procedure for $`Z_\alpha=B`$. For fixed $`B`$ one can give a lower rate even without performing the membership test. Every surviving degree is below $`J`$. Voutier's lower bound on the logarithmic measure, the increasing function $`I`$ above, and $`I(s)/s\to1`$ at zero give absolute $`c>0`$ and, for all sufficiently large $`J`$,

~~~math
                      g\ge c\left(\frac{\ln\ln J}{\ln J}\right)^3 .     \tag{4}
~~~

Here $`p`$ is sufficiently large depending on $`B,\epsilon`$ as in (1). Bounded degrees are covered by the positive minimum in each finite degree range. [Voutier's degree bound](https://doi.org/10.4064/aa-74-1-81-95)

## The opposite regime at every prime

Without any order restriction, at every prime with $`g\le t/2`$ one has

~~~math
             Z_{p,x}\le C\,Y_n(x)^{\,1-t/\ln2},                       \tag{5}
~~~

with an absolute $`C`$. Indeed $`Y_{kn+s}\le Y_n^kY_s`$ for $`0\le s<n`$, by concatenation, and $`Y_s\le\min(2^s,Y_n)`$. Sum the blocks with ratio $`r^nY_n\le e^{-nt/2}`$. The remaining sum $`\sum_{s\ge0}\min(2^s,Y_n)r^s`$ is at most a constant times $`Y_n^{1-t/\ln2}`$, by splitting at $`\lfloor\log_2Y_n\rfloor`$ and summing two geometric series.

Consequently for every fixed $`B<\infty`$ and $`\kappa>0`$ the two classes $`Z_{p,x}\le B`$ and $`Z_{p,x}\ge p^\kappa`$ each have a positive exponential lower bound for $`Y_n(x)`$ at eligible large primes. On the second class either $`g>t/2`$ or (5) gives $`g\ge(\kappa\ln2-o(1))/(1-t/\ln2)`$. Along any sequence of eligible marks with $`g\to0`$ the discounted count must therefore tend to infinity while $`\ln Z_{p,x}/\ln p\to0`$. A uniform lower bound for growth in this intermediate regime remains open.

The bounded class occurs, for example, at reductions of the plastic number $`\theta`$, the real root of $`T^3-T-1`$. Its conjugate pair is inside the unit circle. The native supports have size $`Y_j(\theta)\asymp_\theta\theta^j`$. For the upper bound they lie in a fixed lattice with one embedding of size $`O_\theta(\theta^j)`$ and the others bounded. For the lower bound their real span has length $`(\theta^j-1)/(\theta-1)`$ and consecutive points have gaps at most one. This follows inductively by adjoining the translate by $`\theta^j`$, since $`\theta^j\le1+(\theta^j-1)/(\theta-1)`$. Thus $`Z_\theta<\infty`$ as $`\theta<4/3`$. The original growth at these reductions is $`g\to\ln\theta>0`$. At the other extreme $`x=2\bmod p`$ has $`Y_j(x)=\min(2^j,p)`$, giving $`Z_{p,2}\asymp p^{1-t/\ln2}`$ directly.

## A pointwise bound when the discounted count itself varies

There is an absolute $`c>0`$ such that at every sufficiently large prime and every mark of order at least $`n`$, setting $`J=1+\lfloor\ln Z_{p,x}/\ln(3/2)\rfloor`$ gives

~~~math
 g\ge c\max\left\{\frac{\ln Z_{p,x}}{\ln p},\quad
       \left(\frac{\ln\ln(e^e+J)}{\ln(e^e+J)}\right)^3\right\}.         \tag{6}
~~~

This includes varying $`Z_{p,x}`$ with one absolute constant and onset. The first term follows from (5) at $`g\le t/2`$ and $`Z_{p,x}\le p`$ otherwise. For the second term write $`f(u)=(\ln(e^e+u)/\ln\ln(e^e+u))^3`$. If $`J>\sqrt n`$, the all-prime dissociation estimate gives $`g\gg1/f(n)\gg1/f(J)`$. [All-prime rank at logarithmic width](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

If $`J\le\sqrt n`$, the short collision from the first section has a monic irreducible unit factor $`Q`$ marked at $`x`$. This factor cannot be cyclotomic. Indeed if it were $`\Phi_k`$, the order of $`x`$ would divide $`k`$, so $`k\ge n`$. The elementary bound $`k/\varphi(k)\le1+\log_2 k`$ gives $`\varphi(k)>\sqrt n`$ for all sufficiently large $`n`$. To see this bound, the $`i`$th smallest prime divisor of $`k`$ is at least $`i+1`$, and the product bounding $`k/\varphi(k)`$ telescopes. This contradicts $`\deg Q<J`$.

Write $`H=\ln M(Q)>0`$ and $`d=\deg Q`$. Parseval and Jensen applied to the signed host polynomial give $`H\le\tfrac12\ln J`$. Take $`\ell=\lfloor(\ln p)/(2\max(\ln2,H))\rfloor`$. Then $`\ell\le n`$ and $`d\ln\ell+\ell H\le\sqrt n\ln n+\tfrac12\ln p<\ln p`$ for all sufficiently large primes independently of the host. Thus the entire width-$`\ell`$ partition transfers from a root of $`Q`$ to $`x`$. The native atom inequality gives $`g\ge(\ell/n) I(H)\gg I(H)/\max(1,H)`$. At $`H\le1`$ this is $`\gg H\gg1/f(J)`$ by Voutier. At $`H>1`$ it is $`\gg1/\ln J\gg1/f(J)`$. This proves (6). Along any eligible sequence with $`g\to0`$, it implies $`\ln\ln Z_{p,x}\gg g^{-1/3}\ln(1/g)`$ and $`\ln Z_{p,x}\ll g\ln p`$. To obtain the first bound, invert $`\ln(e^e+J)/\ln\ln(e^e+J)\gg g^{-1/3}`$ and use $`J\asymp\ln Z_{p,x}`$ on this sequence.
