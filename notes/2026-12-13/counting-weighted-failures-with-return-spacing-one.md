# Counting weighted failures with return spacing one

Fix $0<s\le1$ and $0<\beta<1$. For each integer $A\to\infty$, take primes $q$ in $(X/2,X]$, where $X=2^{2^A}$. On the list $1,x,\ldots,x^{A-1}$ let $B(q,x)$ be the largest number of retained positions for which, at every residue, the sum of $2^{-|S|}$ over the **nonempty** retained subsets $S$ with that sum is at most one. Include the zero residue in the test.

A signed return uses coefficients in $`\{-1,0,1\}`$ and gives zero. It is indecomposable if it is nonempty and none of the nonempty proper subsets of its signed terms gives zero. Define the spacing to be the gcd of all positive differences of exponents within all indecomposable returns on the list. Use zero if there are no returns. This is a finite test using only additions in the original group. Define $J_s(q)$ to count **distinct** $x\in\mathbb F_q^\times$ satisfying the three conditions

```math
       \mathop{\mathrm{ord}}_q(x)>q^{1/2+\exp(-A^\beta)},\qquad
       B(q,x)\lt sA,\qquad
       \text{spacing on the first }A\text{ positions}=1 .
```

For a nontorsion algebraic unit $\alpha$, let $b(\alpha)$ be its limiting optimal retained fraction, and define its intrinsic spacing by allowing all finite widths. Write $V(s)$ for the number of conjugacy classes having $b(\alpha)<s$ and intrinsic spacing one. Write $K(s)$ for the number with $b(\alpha)<s$ whose minimal polynomial has positive exponents of gcd one, as in (W8) of *Weighted subset sums of powers in a prime cyclic group*. Then

```math
       \lim_{A\to\infty}\mathbb E_q J_s(q)=V(s),\qquad
       V(s)<\infty\quad\Longleftrightarrow\quad K(s)<\infty .
```

The limit allows $+\infty$. Thus boundedness of this single ordinary prime mean on any unbounded subsequence is equivalent to finiteness of $K(s)$ at the same threshold. The finite count on the original list requires no recovered polynomial as input. The spacing test has appeared previously for binary image sizes. The equivalence here refers to the weighted optimum and includes every sufficiently large length. [Earlier spacing criterion for binary images](../2026-12-09/the-prime-mean-at-one-prescribed-binary-splitting-stride.md)

## The empty word and the prime mean

Let $C_\alpha(L)$ be the optimum with the empty word included, and $B_\alpha(L)$ the optimum without it. The full optimum is subadditive by restricting a valid set to consecutive blocks, since each block's weights use only subsets of the original set. Hence $\lim C_\alpha(L)/L=\inf_L C_\alpha(L)/L=b(\alpha)$. Also $\lim B_\alpha(L)/L=b(\alpha)$. To see the upper bound, fix a block width $l$. Every restriction violating the full cap has a fiber of weight at least $1+\epsilon_l$ with $\epsilon_l>0$ uniform over the finitely many masks of width $l$. If $r$ disjoint such blocks occur in a nonempty-valid mask, multiplying the witness families gives a full fiber of weight at least $(1+\epsilon_l)^r$. Removing the empty word costs at most one, so $(1+\epsilon_l)^r\le2$. At most a bounded number of full blocks can therefore violate. Divide by $L$, let $L\to\infty$, and then take the infimum over $l$. The reverse inequality follows from $C_\alpha(L)\le B_\alpha(L)$. In particular

```math
                     b(\alpha)\le C_\alpha(L)/L\le B_\alpha(L)/L .
```

At every sufficiently large prime, if $B(q,x)<sA$ then a nonzero ternary return exists on the prefix: a dissociated list itself satisfies the cap. Normalizing one such return to have leading coefficient one and nonzero constant term gives an irreducible marked factor $f$ with nonzero constant coefficient $\pm1$ and degree less than $A$. All ternary relations lift simultaneously in both directions at a root $\alpha$ of $f$. Indeed a resultant against any other signed word has absolute value at most $A^{3A/2}<q$, and a modular zero forces the resultant to vanish. The high order of $x$ excludes cyclotomic factors of degree less than $A$. Consequently all nonempty subset fibers, all indecomposable returns and their spacings agree at this width. A prime hit has intrinsic spacing one since its finite returns already certify gcd one. It has $b(\alpha)<s$ by the displayed inequality. In particular a source exactly on the boundary $b=s$ cannot supply a hit. [Short-width lifting including the order cutoff](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

Conversely fix finitely many conjugacy classes counted by $V(s)$. Each has finitely many signed returns certifying its intrinsic spacing. Every class eventually satisfies $B_\alpha(A)<sA$. At all sufficiently large reducing primes the fixed list's native ternary zeros are exactly the modular zeros for the whole width $A$, by the same resultant bound with its fixed polynomial. Its finite witnesses stay indecomposable. The distinct fixed polynomials have no common roots modulo these primes because their pairwise resultants are fixed nonzero integers. The prime mean of the number of roots of each polynomial at the stated order tends to one. This follows from Frobenius orbit counting, removal of orders below $2^A$ by resultants with $T^j-1$, and the density-one digit-injectivity exclusion up to the displayed threshold. These exceptions have vanishing effect for each fixed family. [Prime averaging and the quantitative order deletion](the-prime-mean-of-failures-propagated-from-one-polynomial.md#uniform-prime-averaging)

Thus the lower limit is at least the size of every fixed finite subfamily. If $V(s)$ is infinite this proves divergence. If it is finite, the lifting argument bounds every hit by the ordinary root count of those same fixed polynomials. Their unfiltered mean tends to $V(s)$, giving the reverse bound. The proof only averages finite sums.

## How many polynomials can give the same spacing-one source

Since $b(\alpha)<s\le1$, at least one native return exists. The intrinsic spacing $g$ is positive and finitely witnessed. Every return decomposes into indecomposable zero subsums by repeated removal. Each indecomposable part is supported on one residue class modulo $g$, so a collision holds precisely when its differences vanish on the individual classes. On a prefix of length $gL$ the endpoint set is therefore the direct product of $g$ length-$`L`$ endpoint sets at $\alpha^g$. For the full cap, a product mask is valid whenever each of its class masks is valid, since all full fiber weights then multiply and are at most one. Conversely each class restriction of a valid mask is valid. Hence $C_\alpha(gL)=g C_{\alpha^g}(L)$ and $b(\alpha^g)=b(\alpha)$. Dividing the exponent differences of the indecomposable witness words by $g$, after translating each to begin at zero, gives indecomposable words at $\alpha^g$ of joint gcd one. [Decomposition into residue classes and the finite gcd witnesses](../2026-12-09/a-single-radius-from-the-original-binary-partitions.md)

If the minimal polynomial of a source is $D(T^e)$ with $e>1$, then $1,\alpha,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\alpha^e)$ by the degree formula. Consequently every indecomposable return is contained in one residue class modulo $e$, ruling out spacing one. This proves $V(s)\le K(s)$.

For the reverse finiteness implication, every class counted in $K(s)$ maps to a spacing-one class $\gamma=\alpha^g$ with the same density. Fix the minimal polynomial $D$ of $\gamma$. The number of irreducible factors of $D(T^j)$ equals that of $D(T^{\gcd(j,L_D)})$ for a fixed integer $L_D$ depending only on $D$. All factors are simple. Each irreducible factor at $\gcd(j,L_D)$ therefore remains irreducible when $T$ is replaced by $T^{j/\gcd(j,L_D)}$: otherwise the number of factors would increase. If $j\nmid L_D$ every resulting factor has all its positive exponents divisible by an integer greater than one. Such a factor cannot be a precursor counted in $K(s)$. Only the finitely many divisors $j\mid L_D$ and their finitely many factors can contribute. This proves the claimed equivalence and a finite upper bound for $K(s)$ by summing these numbers of factors over the $V(s)$ visible classes. [Proof of periodicity of these factor counts](the-prime-mean-of-failures-propagated-from-one-polynomial.md#computing-the-limiting-constant-from-the-unit-group)

## A quantitative consequence of a finite measured mean

For every nontorsion algebraic unit $z$, if $V(s)<\infty$ then

```math
                 \ln M(z)\ge
                 \frac{s\ln(3/2)}{\lfloor V(s)/2\rfloor+1}.
```

Here $M$ denotes Mahler measure. To prove this, group the conjugates of $z$ according to whether their ratio is a root of unity. Take $\beta$ to be the product within one class. Its conjugates are exactly the products within these classes, no two of which have a root-of-unity ratio. Indeed the classes have equal size and each product is a root of unity times that power of a representative. It follows that $H=\ln M(\beta)=\ln M(z)$ and no positive power identifies distinct conjugates of $\beta$. [Power-stable products and distinct twists](how-powers-and-squarefree-twists-amplify-the-count-of-weighted-failures.md#a-different-failing-polynomial-for-every-pair-of-indices)

For each $k\ge1$ with $kH<s\ln(3/2)$, both $u=\beta^k$ and $u=-\beta^k$ have log measure $t=kH$. Their length-$`L`$ binary support size has upper exponential rate at most $t$ by packing the conjugate box. A passing mask of size $b$ requires at least $(3/2)^b-1$ sums, so $b(u)<s$. Also $t<\frac12\ln3$. The native binary atom estimate gives a lower exponential support rate $I(t)$ for every unit of log measure $t$, where $I$ is increasing and $I(2t)>t$ throughout this range. At $u^\ell$ the log measure is $\ell t$ for every integer $\ell\ge2$, since no conjugates merge. If an $\ell\ge2$ divided the intrinsic spacing of $u$, the product decomposition would identify its support rate with that of $u^\ell$. This contradicts $I(\ell t)\ge I(2t)>t$. Hence both signs have spacing one. [Binary atom estimate and the inequality for doubled measure](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

Different $k$ give different absolute logarithmic heights. At each $k$ the two signs are nonconjugate because different conjugates of $\beta$ never have root-of-unity ratio. Thus $V(s)$ counts at least two classes for each such $k$. Taking $k=\lfloor V(s)/2\rfloor+1$ proves the inequality. Boundedness of the measured prime mean at any fixed positive threshold remains open.

## A logarithmic gain when one real conjugate accounts for the measure

Let $\beta$ be a nontorsion unit such that $\beta$ or $\beta^{-1}$ has a real conjugate of absolute value $M(\beta)>1$. In particular this applies to every Salem number and every Pisot unit. It also applies when the power-stable product constructed above satisfies this condition, with the original log measure unchanged. Set $H=\ln M(\beta)$ and $T=s\ln(3/2)/H$. Then

```math
             V(s)\ge\sum_{\substack{j,k\ge1\\j\ {\rm squarefree}\\jk\lt T}}1
                    \ge \frac{6}{\pi^2}T\ln T-O(T)\qquad(T\ge2).
```

To see the source of the logarithm, put $K=\mathbb Q(\beta)$. The unique expanding real conjugate, or the unique expanding conjugate of the inverse, is alone in its class modulo roots of unity. Transitivity shows that all such classes are singletons, so $\mathbb Q(\beta^a)=K$ for every positive integer $a$.

The exponential rate of the number of binary sums at $\beta^a$ is exactly $\min(aH,\ln2)$. Indeed let $r=e^{aH}$. When $1<r\le2$, the real sums on $L$ sites run from zero to $(r^L-1)/(r-1)$ with all gaps at most one. To prove this, cover the interval through the maximum plus one by the unit intervals starting at each sum. When the next site is added, the shifted copy starts at $r^L\le1+(r^L-1)/(r-1)$, so the cover persists. Thus there are at least a constant times $r^L$ different sums. When $r\ge2$ the largest differing power exceeds the sum of all smaller powers, so all $2^L$ sums are distinct. A negative real conjugate gives a translate of the positive-real list of sums by complementing the bits on its negative-weight positions. If the expanding place belongs to the inverse, reverse all $L$ positions and scale by a common nonzero power to obtain the same cardinality. The ordinary conjugate-box upper bound and the trivial $2^L$ upper bound complete the rate equality.

For a squarefree $j$, choose a primitive $j$-th root of unity $\zeta_j$, taking $\zeta_1=1$. Write $D_j=[K(\zeta_j):K]$ and $\gamma=\zeta_j\beta^k$. Since $\gamma^j=\beta^{kj}$ generates $K$, $\mathbb Q(\gamma)=K(\zeta_j)$. Each conjugate of $\beta$ underlies exactly $D_j$ conjugates of $\gamma$, all with the same modulus at that place. Thus $\ln M(\gamma)=D_jkH\le jkH$. If $jk<T$, packing gives $b(\gamma)<s$.

To prove that $\gamma$ has spacing one, let $\ell$ be any prime and put $j'=j/\gcd(j,\ell)$. Split the list at $\gamma^\ell$ into the $j'$ classes of exponents modulo $j'$. The first $D_{j'}$ class weights are linearly independent over $K$. Indeed $\zeta_j^\ell$ is primitive of order $j'$, and multiplying each of its first $D_{j'}$ powers by the corresponding nonzero scalar from $K$ preserves independence. The common stride on these classes is $\beta^{k\ell j'}$, and every class subtotal before applying its weight lies in $K$. The chosen classes therefore give the lower binary support rate

```math
                 \frac{D_{j'}}{j'}\min(k\ell j'H,\ln2)
                 \quad\text{at }\gamma^\ell .
```

If $\ell\nmid j$, this exceeds $D_jkH$ because $kjH<\ln2$ and $\ell\ge2$. If $\ell\mid j$, it equals $\ell D_{j'}kH>D_jkH$, since $[K(\zeta_j):K(\zeta_{j'})]\le\ell-1$ by squarefreeness. In both cases the support rate at $\gamma^\ell$ exceeds the packing upper bound at $\gamma$. Thus $\ell$ cannot split all returns into separate residue classes. This proves spacing one.

Distinct pairs $(j,k)$ give different conjugacy classes. Equality of absolute logarithmic heights first forces equality of $k$. Comparing the conjugates of $\beta^k$ modulo roots of unity then forces the same underlying conjugate, and equality of the orders of the remaining twists gives the same $j$. Finally, the number of $k$ with $jk<T$ is $T/j+O(1)$ for each $j<T$. The identity $\mu^2(j)=\sum_{d^2\mid j}\mu(d)$ gives $\sum_{j\le T}\mu^2(j)=6T/\pi^2+O(\sqrt T)$, and partial summation gives $\sum_{j\le T}\mu^2(j)/j=(6/\pi^2)\ln T+O(1)$. This proves the claimed lower bound by counting classes that contribute directly to the measured prime mean.
