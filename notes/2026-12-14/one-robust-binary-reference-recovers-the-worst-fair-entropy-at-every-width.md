# One robust binary reference recovers the worst fair entropy at every width

For a fair $k$-bit word read at a nontorsion algebraic unit $z$, let $H_k(z)$ be its Shannon entropy in nats. Put $a_k=\min_z H_k(z)$. A discrete reading has entropy $k\ln2$ and otherwise a signed difference of length $k$ selects the minimal polynomial from a finite list, so the minimum exists. The number $a_k/(k\ln2)$ is precisely the fair-profile rate in the common-list game at relative stride $1/k$. [Fair-profile optimization and its integer fiber test](the-common-subset-list-rate-for-many-nearby-strides-of-any-fixed-relative-size.md#the-uniform-numerical-question)

For a given word $w$ let $b_k(w,z)$ be the number of $k$-bit words with the same reading as $w$. There is one computable normal infinite binary sequence $v$ such that, for every sufficiently large $k$ and **every** word $w$ differing from its $k$-bit prefix in at most $\lfloor k/(\ln k)^5\rfloor$ sites,
```math
       k\ln 2-\ln\max_z b_k(w,z)
                  = a_k\big(1+O((\ln k)^{-1/2})\big).                  \tag{1}
```
Almost every fair infinite sequence has this property. The reference and its corruptions are independent of the tested multiplier. At every colliding source of Mahler measure at most $\sqrt{23}$ the information of the prescribed endpoint approximates that source’s own $H_k(z)$ to the same relative accuracy. One ordinary integer gcd, described below, tests the maximum multiplicity associated to each such word and any specified multiplicity cutoff. A uniform positive rate for this gcd test on unbounded widths remains open.

## The worst exponent gcd is one at every finite width

Suppose the native polynomial is $P(T^h)$ of exponent gcd $h$. At a root $z$, the field degree over $\mathbb Q(z^h)$ is $h$ and $P$ is the minimal polynomial of $z^h$ with exponent gcd one. The fair word at $z$ reads as independent coordinates indexed by residue classes modulo $h$ evaluated at $z^h$. Its entropy is precisely the sum of the fair row entropies. Now concatenate independent consecutive blocks of those same lengths at $z^h$. Their full ordinary endpoint is a function of their individual endpoints, so
```math
                             H_k(z^h)\le H_k(z).
```
In particular the minimum over exponent gcd one equals $a_k$ exactly, before passing to large $k$. There is no need to discard factors with imprimitive exponent support in taking the minimum over *all* factors. The same concatenation argument applies to log support and negative log largest atom.

There is a finite partition statement behind the inequality. Write $z_0=z^h$, let $\ell_r$ be the length of residue class $r$ and set $s_r=\sum_{a<r}\ell_a$. Permute the $k$ positions by sending $s_r+j$ to $r+hj$ for $0\le j<\ell_r$. Call the resulting word $w'$. Define a linear map over $\mathbb Q(z_0)$ on the power basis by $L(z^r)=z_0^{s_r}$ for $0\le r<h$. Then $L(w'(z))=w(z_0)$ for every binary word, simply by expanding the two readings. Thus after this fixed coordinate permutation the native partition refines the primitive one on the whole cube and on every mask. A dissociated mask at $z_0$ stays dissociated after permutation at $z$. The same holds for the original weighted cap: each nonempty native fiber is a subset of the corresponding primitive fiber and permutation preserves each weight $2^{-|S|}$. Consequently at every finite width the worst maximal size of a passing mask, as well as the worst ordinary support, is attained at exponent gcd one. The permutation can depend on $h$, which matters if a single mask is required in advance. This minimum is over characteristic-zero units. If an eligible prime multiplier $x$ has its collision partition lifted to $z$, the passing mask constructed at $z_0$ transfers through the permutation to $x$. Using $x^h$ itself as an eligible input to the prime problem would additionally require checking its order: $`\mathop{\mathrm{ord}}_p(x^h)=\mathop{\mathrm{ord}}_p(x)/\gcd(h,\mathop{\mathrm{ord}}_p(x))`$. [Original weighted cap and finite-prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md)


## Testing one prescribed gcd as the width increases

Write $r_k(z)$ for the largest number of positions passing the original nonempty-subset cap at $z$. Fix any unbounded set of test widths and prescribe a positive integer $h(k)$ at each, with $k/h(k)\to\infty$ through these widths. Suppose that for some fixed $c>0$ every nontorsion algebraic unit whose minimal polynomial has exponent gcd **exactly** $h(k)$ satisfies $r_k(z)\ge ck$ at every sufficiently large test width. Then every nontorsion unit has logarithmic measure at least $c\ln(3/2)$. In particular the single schedule $h(k)=\lfloor\sqrt k\rfloor$ suffices. Conversely a uniform positive gap gives a positive fraction for every schedule by the all-width dissociated-site bound. [All-width dissociated sites](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

Here is the quantitative implication. Given any nontorsion unit of logarithmic measure $`H_*`$, there is a unit $\alpha$ of measure logarithm $`H\le H_*`$ whose minimal polynomial $P$ has exponent gcd one and for which $P(T^h)$ is irreducible for every integer $h\ge1$. To recall the construction, multiply the conjugates in one class modulo root-of-unity ratios. The resulting unit has logarithmic measure $`H_*`$ and every positive power generates the same field $K$. In the free abelian group of units of $K$ modulo torsion, divide this unit's class by its largest integral divisor and take a representative $\alpha$. Every positive power of $\alpha$ still generates $K$, and $`H\le H_*`$. If $\beta^h=\alpha$ and $e=[K(\beta):K]$, taking relative norms gives $[N(\beta)]^h=[\alpha]^e$ modulo torsion, so $h\mid e$. Since $e\le h$, the substitution is irreducible and its exponent gcd is precisely $h$. [Proof of the normalization](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride)

Hold this $\alpha$ and its degree $d$ fixed throughout all test widths. At width $k$, take $h=h(k)$ and use a root $\beta$ of $P(T^h)$. The $h$ rows have lengths $\ell$ equal to $\lfloor k/h\rfloor$ or $\lceil k/h\rceil$. Each row has at most $(6\ell)^d e^{\ell H}$ ordinary endpoints for $\ell\ge d$. Multiplying the row bounds and summing the nonempty weights of a passing mask gives
```math
      (3/2)^{r_k(\beta)}-1\le |S_k(\beta)|
           \le (6\lceil k/h\rceil)^{dh}e^{kH},
```
where $S_k$ denotes the set of all ordinary subset sums. The first inequality uses that the weight at each endpoint is at most one. After division by $k$, the logarithm of the polynomial prefactor is at most $d\ln(6\lceil k/h\rceil)/(k/h)\to0$. The assumed fraction implies $`c\ln(3/2)\le H\le H_*`$. The choice of $\alpha$ is made before taking the widths to infinity, so no degree-dependent uniformity is needed here. [Endpoint volume estimate](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff)

This locates the threshold for such a test. If $h(k)\ge\delta k$ for some fixed $0<\delta\le1$, then the first $\min(h(k),k)$ powers are already linearly independent over $\mathbb Q(\beta^{h(k)})$. This gives $r_k(\beta)\ge\delta k$ at those widths unconditionally. For a schedule with arbitrarily large $k/h(k)$ one may apply the implication along a subsequence on which this ratio tends to infinity, provided the fixed positive percentage holds there.

## One set of positions shared by finitely many cases

If $t$ classes cover the inputs and class $i$ has a uniform passing fraction $c_i>0$, a mask chosen separately for each input has passing fraction at least $\min_i c_i$. There is also a bound if a **single** mask is required for all the cases. Assume that at the given width $k$ class $i$ has one mask $A_i$ passing at every multiplier in that class. Some mask passes throughout the union and has size at least
```math
              \frac{\prod_{i=1}^t |A_i|}{(2k-1)^{t-1}}
               \ \ge\ 2^{1-t}k\prod_{i=1}^t c_i
               \qquad (|A_i|\ge c_i k).
```
Indeed keep $A_1$ fixed and shift the other masks by independent uniform integers in $[1-k,k-1]$. Each site of $A_1$ lies in shifted $A_i$ with probability $|A_i|/(2k-1)$. Some intersection reaches the displayed expectation. A subset of a passing mask still passes, and shifting powers multiplies each sum by an invertible scalar at the given input. Intersecting inside $A_1$ keeps every chosen exponent in the original window. This argument applies directly to prime cycles as well as algebraic units.

## Concentration simultaneously at all the relevant sources

For a fair word $W$ put $I_k(W,z)=k\ln2-\ln b_k(W,z)$. The binary information concentration inequality at any one source is
```math
  \Pr\big(|I_k(W,z)-H_k(z)|\ge t\big)
         \le 2\exp\big(-c\min(t^2/H_k(z),t)\big)
```
with an absolute $c>0$. It follows from entropy tensorization over the fair bits and applies to arbitrary additive readings. [Proof of information concentration](../2026-12-09/concentration-and-decoding-for-two-geometrically-shifted-binary-words.md#concentration-on-a-binary-fiber)

Write $M_0=\sqrt{23}$. For a colliding irreducible candidate of degree $d<k$ the first $d$ sites are independent, so $H_k(z)\ge d\ln2$. In the entropy bin $j\le H_k<j+1$ the number of distinct candidates with $M\le M_0$ is at most $\exp(C(j+1)/\ln(2+j))$ by the count of bounded-measure polynomials through degree $(j+1)/\ln2$. Moreover all colliding candidates satisfy
```math
               H_k(z)\gg k(\ln\ln k/\ln k)^3 .
```
Indeed the degree-dependent lower bound on logarithmic measure and the all-width dissociated site bound give this estimate even for negative log largest atom. In particular $\ln H_k\asymp\ln k$ uniformly. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md) · [All-width bound and degree-dependent estimate](how-long-a-second-binary-reading-must-be-to-distinguish-every-message.md#extending-an-arbitrary-message-by-one-binary-word)

Apply concentration with $t=A H_k/\sqrt{\ln k}$. For a sufficiently large fixed $A$ the exponential bound absorbs the entire catalogue at each bin. There are $O(k)$ bins. Every fixed binary mask flipped in $W$ preserves its law. The number of masks of size at most $r=\lfloor k/(\ln k)^5\rfloor$ is at most $\exp(O(k\ln\ln k/(\ln k)^5))$ by the binomial bound. Its logarithm is $o(\min_z H_k(z)/\ln k)$. A union bound thus gives, with failure probability at most $\exp(-k^{1/2})$ for large $k$,
```math
   |I_k(w,z)-H_k(z)|\le A H_k(z)/\sqrt{\ln k}
```
for every permitted flip mask and every source of measure at most $M_0$. Discrete readings satisfy this with equality of the two information quantities. Borel–Cantelli proves the assertion at every sufficiently large prefix of almost every tape.

For measure at least $M_0$, the explicit all-width selection bound retains at least $0.67k$ dissociated sites, so both $H_k$ and $I_k(w,z)$ are at least $0.67 k\ln2$, for **every** input word. For comparison the positive real root $\theta$ of $T^3-T-1$ has logarithmic measure $\ln\theta<\ln(4/3)$: its two other roots are nonreal of modulus $\theta^{-1/2}$. Its $k$-bit support has at most $\exp(k\ln\theta+O(\ln k))$ elements by the fixed-source lattice bound. In particular $a_k\le(\ln(4/3)+o(1))k<0.67k\ln2$. For large $k$ the minimizing source has bounded measure, and a good prefix has cost strictly below the large-measure cutoff at that minimizer. Minimizing $I_k$ over all sources now proves (1). [Explicit selection fraction](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md) · [Fixed-source lattice bound](two-binary-polynomial-divisibility-tests-at-each-original-width.md#what-one-width-proves-about-every-degree-up-to-a-cutoff)

For a computable reference the allowed finite tests can use rational tolerances comparable to $A/\sqrt{\ln k}$ and rational binomial radii at least $k/(\ln k)^5$ of the same order. Every relevant factor is obtained by factoring the nonzero signed differences through $k$; its Mahler measure is real algebraic and can be compared to $M_0$. The information comparisons at rational relative tolerance are decidable by raising the integer fiber products to integer powers, since the uniform-law entropy is a rational linear combination of logarithms of integers. Fix integer constants and a starting width beyond which the preceding summable failure bound holds, with total tail less than $1/4$. The bad events are finite unions of computable prefix cylinders. One can intersect the good events with the usual summable deviation tests for binary normality from a sufficiently late starting point, still leaving positive measure. The measure of good extensions of a given prefix is computable to arbitrary absolute precision by finite enumeration and the summable tails. At each step search for a child with a certified positive measure of good extensions. This gives a computable good normal tape; no claim about its running time is needed. [Prefix selection and normality tests](../../research/lehmer-mahler-measure/one-prescribed-sign-sequence-detects-all-slow-finite-power-sums.md#choosing-one-computable-word)

## Reading the exponent from a single univariate polynomial

Write $W(T)$ for the polynomial of $w$, and form
```math
       B_0(T,Z)=Z,\qquad
       B_{j+1}(T,Z)=B_j(T,Z)\,B_j(T,Z-T^j).
```
The factors of $B_k$ are $Z-U(T)$ over all $k$-bit words. Hence $(\partial_Z B_k)(T,W(T))$ is the nonzero product of $W(T)-U(T)$ for $U\ne W$. Normalize its leading sign and remove all monomial and cyclotomic factors with their full multiplicities, calling the remaining monic polynomial $A$. For example remove repeatedly the gcd with $T(T^L-1)$, where $L$ is the least common multiple of integers up to $2k^2$. Each cyclotomic factor of an individual difference has degree at most $k-1$, and its order $m$ satisfies $m\le2\varphi(m)^2$. Put $D=\deg A\le(k-1)(2^k-1)$ and let $s$ be its largest root multiplicity, with $s=0$ if $D=0$.

For each candidate $P$, the number of contributing differences divisible by it is exactly $b_k(w,z)-1$; no individual valuation exceeds $k-1$. Thus
```math
       \max_z b_k(w,z)\ \le\ 1+s\ \le\ k\max_z b_k(w,z).
```
For the reference words in (1), $k\ln 2-\ln(1+s)$ therefore recovers $a_k$ with the same relative error, since $\ln k=o(a_k/\sqrt{\ln k})$. In particular the normalized root multiplicity exponent approaches the supremum controlling the integer fiber game. A fixed margin in the bound $1+s\le2^{(1-\delta)k}$ on unbounded widths would establish the uniform gap.

A second polynomial recovers the exact fiber sizes at every finite width. For each individual difference $F=W-U$, make $F$ monic and take its monic squarefree part $F/\gcd(F,F')$ with monic gcd, using one for constant differences. Multiply these squarefree parts, then remove the monomial and cyclotomic factors with all their multiplicities as before; call the result $A_{\rm sf}$. Every nontorsion candidate $P$ now occurs in precisely one copy for each other word in the reference fiber, so
```math
     v_P(A_{\rm sf})=b_k(w,z)-1,\qquad
     1+s_{\rm sf}=\max_z b_k(w,z).
```
Here $s_{\rm sf}$ is the largest root multiplicity, set to zero for a constant product. Formula (2) below applies to $A_{\rm sf}$ as well, with its own degree $D$ and multiplicity $s_{\rm sf}$. Thus this version gives the exact worst information of the prescribed word before the asymptotic comparison in (1).

Here is one base for testing any cutoff $1\le j\le D+1$ by ordinary integer arithmetic when $D\ge1$. Write $A^{[i]}$ for the coefficient of $Y^i$ in $A(T+Y)$, and set
```math
      b=3+D^D5^{D^2}.
```
Then
```math
  s\ge j\quad\Longleftrightarrow\quad
      \gcd\big(A(b),A^{[1]}(b),\ldots,A^{[j-1]}(b)\big)\ge b-2.       \tag{2}
```
Every root of $A$ has modulus less than two by domination of a signed word's leading term. A common irreducible monic factor $P$ of the Hasse derivatives in (2) has $|P(b)|\ge b-2$ and divides all their evaluations. Conversely suppose there is no common root. The case $j=1$ cannot arise since $D\ge1$. For each distinct root $z$ of $A$ at least one of $A^{[i]}(z)$, $1\le i<j$, is nonzero. At most $(D+1)^{j-2}$ coefficient tuples in $`\{0,\ldots,D\}^{j-1}`$ solve the vanishing equation at this root, by fixing all but one coefficient. There are at most $D$ roots. Thus some integer linear combination $G$ with coefficients in that box vanishes at none. At every $z$, the expansion of $A(z+Y)$ as a product of $D$ linear factors gives $\sum_i |A^{[i]}(z)|\le5^D$. Consequently the nonzero integer resultant $`|\mathop{\mathrm{Res}}(A,G)|`$ is at most $D^D5^{D^2}<b-2$. It is divisible by the gcd in (2), by the integral resultant identity evaluated at $b$. This proves the equivalence for all cutoffs using the same base.


## Exact checks of the squarefree test

In nine bits the words numbered 275 and 200, least significant bit first, differ by $(T^2-T+1)(T^3-T-1)^2$. At $P=T^3-T-1$ the full fiber of 275 has size 13. The raw product has valuation 13, whereas the product of per-difference squarefree parts has valuation 12, exactly the number of other words. The following PARI/GP check also tests the actual maximum and the integer gcd on every word of widths two through four. A failed cutoff stays failed at all larger cutoffs because adding further integers to a gcd can only decrease it.
```gp
word(i,k)=sum(l=0,k-1,bittest(i,l)*x^l);
monic(F)=F/pollead(F);
sq(F)=monic(F/gcd(F,deriv(F)));
strip(F)=my(V=factor(F));prod(i=1,matsize(V)[1],if(V[i,1]!=x&&!poliscyclo(V[i,1]),V[i,1]^V[i,2],1));
check(k)=my(W=vector(2^k,t,word(t-1,k)));for(i=1,#W,my(A=strip(prod(j=1,#W,if(j==i,1,sq(W[i]-W[j])))),D=poldegree(A),V=factor(A),s=0);for(l=1,matsize(V)[1],my(P=V[l,1],f=#select(t->(t-W[i])%P==0,W));if(V[l,2]!=f-1,error("fiber valuation"));s=max(s,f-1));if(D<1,next);my(b=3+D^D*5^(D^2),T=A,g=abs(subst(A,x,b)));for(j=1,s+1,if((g>=b-2)!=(j<=s),error("integer gcd"));T=deriv(T)/j;g=gcd(g,subst(T,x,b))));1;
for(k=2,4,if(!check(k),error("small width")));
P=x^3-x-1;W=vector(512,t,word(t-1,9));i=276;
if(W[i]-W[201]!=(x^2-x+1)*P^2,error("repeated factor"));
v=select(j->(W[i]-W[j])%P==0,[1..512]);
raw=sum(t=1,#v,if(v[t]==i,0,valuation(W[i]-W[v[t]],P)));
sf=sum(t=1,#v,if(v[t]==i,0,valuation(sq(W[i]-W[v[t]]),P)));
if([#v,raw,sf]!=[13,13,12],error("squarefree correction"));
```
