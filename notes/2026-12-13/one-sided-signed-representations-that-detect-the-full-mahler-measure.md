# One-sided signed representations that detect the full Mahler measure

Let $\alpha$ be a nontorsion algebraic unit. At width $n$, take any positive number $k$ of signed words on positions $1,\ldots,n-1$, each representing one:
```math
          \sum_{j=1}^{n-1}v_{aj}\alpha^j=1,\qquad v_{aj}\in\{-1,0,1\},
          \qquad 1\le a\le k.
```
Rows and sites may repeat. For this family count the net sign at each site, square these counts, and sum. Define
```math
 E_n(\alpha)=\inf_{k,v}\frac{1}{k^2}
              \sum_{j=1}^{n-1}\left(\sum_{a=1}^k v_{aj}\right)^2,
 \qquad E(\alpha)=\inf_{n\ge1} E_n(\alpha).                                 \tag{1}
```
An empty infimum is $+\infty$. At fixed width this is squared distance from zero to the convex hull of a finite set of integral ternary representatives. Rational weights suffice by repetition or approximation.

Write $H=\ln M(\alpha)$. Uniformly over the degree and signature,
```math
       e^{2H}-1\le E(\alpha)\le \frac{2H}{1-2H}\qquad(0\lt H<1/2).           \tag{2}
```
The lower bound applies to every $H$ and every finite width. More sharply, $E(\alpha)=M(\alpha)^2-1+O(H^3)$ as $H\downarrow0$, with an absolute implied constant. Thus a positive lower bound for the integer statistic (1) over nontorsion units is equivalent to Lehmer's conjecture in every reciprocal signature. Scattered expanding or contracting conjugates all contribute to this estimate. The uniform positive lower bound remains open.

## The averaged polynomial and its least possible norm

Take the mean row $b_j=k^{-1}\sum_a v_{aj}$. The rational polynomial $F=1-\sum_{j\ge1}b_jT^j$ is divisible by the minimal polynomial $P$ of $\alpha$. Since both constant terms have absolute value one, the other factor has Mahler measure at least one. Jensen's formula and the arithmetic-geometric mean bound on the circle give
```math
              M(P)^2\le M(F)^2\le\int_0^1|F(e^{2\pi i t})|^2\,dt
                         =1+\sum_{j\ge1} b_j^2.                             \tag{3}
```
This proves the lower bound without a word-length factor. Pairwise disjoint supports would give $\sum b_j^2=k^{-2}\sum_a |\mathop{\mathrm{supp}} v_a|$. Averaging signed column counts permits cancellation between different rows even when each individual representation is long. [Disjoint representations of one](disjoint-one-sided-representations-of-one-in-a-slow-power-list.md#zeros-of-a-polynomial-from-the-disjoint-rows)

There is an explicit analytic minimizer for the relaxation of (3). Form the finite Blaschke product $`B(T)=\prod_{P(z)=0,\,|z|<1}(T-z)/(1-\bar z T)`$. The product of the contracting radii is $M(\alpha)^{-1}$ since $\alpha$ is a unit. Every eligible $F$ equals $BG$ with $G$ in the Hardy space $H^2$ of square-summable Taylor coefficients and $G(0)=1/B(0)$. Multiplication by $B$ preserves the boundary norm. Orthogonality of constants and positive powers gives
```math
        \|F-B/B(0)\|_{H^2}^2
           = 1+\|b\|_2^2-M(\alpha)^2.                                     \tag{4}
```
The sharper estimate above consequently gives finite ensembles of genuine signed words whose mean polynomial approaches $B/B(0)$ to within $O(H^{3/2})$ in square-sum norm as $H\downarrow0$.

## Constructing the integer ensemble from binary fibers

Let $X=(X_0,\ldots,X_{n-1})$ consist of independent fair signs and observe $S=\sum_j X_j\alpha^j$. Conditional on $S$, take a second, independent word $X'$ from the same fiber. Write $m=\mathbb E[X\mid S]$ and
```math
      C=\mathbb E\,\mathop{\mathrm{Cov}}(X\mid S)=I-\mathbb E[mm^{\mathsf T}],
      \qquad D=(X-X')/2 .
```
Thus $0\le C\le I$ as quadratic forms and $\mathbb E[DD^{\mathsf T}]=C/2$. On the event $D_0\ne0$ the word with coefficients $-D_0D_j$ for $j\ge1$ represents one. The probability of this event is $C_{00}/2$. All probabilities are rational because the finite original word is uniform and conditioning is uniform within each fiber. The resulting conditional law can therefore be written as a finite tuple with equal weights. Provided $C_{00}>0$, its mean row and energy satisfy
```math
 b_j=-C_{j0}/C_{00},\qquad
 \sum_{j\ge1} b_j^2
   =\frac{(C^2)_{00}-C_{00}^2}{C_{00}^2}
   \le\frac{1-C_{00}}{C_{00}}.                                             \tag{5}
```
No dimension appears in this covariance inequality.

If $J_n$ is the mutual information of $X_0$ and $S$ in nats, then $1-C_{00}=\mathbb E m_0^2\le2J_n$ by the binary relative-entropy bound. Write $F_n$ for the Shannon entropy of $S$ at width $n$, with $F_0=0$. Conditional on $X_0$, the tail has the entropy of the width $n-1$ word, so $J_n=F_n-F_{n-1}$. Adding an independent final sign makes $J_n$ nonincreasing by data processing. Hence $J_n\downarrow h=\lim_n F_n/n$. Also $h\le H$: every algebraic word has each conjugate coordinate bounded by $n\max(1,|z|)^{n-1}$. The word values form a subset of a fixed order lattice in its embedding space. Unit cells around its points have bounded diameter, giving at most $C_\alpha(n+1)^{\deg P} M(\alpha)^n$ possible values. Substituting in (5) and passing to the infimum of widths proves (2).

There is a finite upper estimate throughout $H<\ln2$. Define $d(u)=((1+u)\ln(1+u)+(1-u)\ln(1-u))/2$ on $[0,1]$, with endpoint values by continuity. The function $t\mapsto d(\sqrt t)$ is increasing and convex by the nonnegative power series. Therefore $J_n\ge d(\sqrt{\mathbb E m_0^2})$. In (2) one may replace the right side by $q/(1-q)$ with $d(\sqrt q)=H$, for $0<H<\ln2$.

For the sharper error use the earlier approximation of the first posterior mean by its linear predictor $L_n$. For $t=1-e^{-2H}$ it gives $\mathbb E[m_0 L_n]=t$, $\mathbb E L_n^2\to t$, and $\limsup_n\mathbb E(m_0-L_n)^2=O(t^3)$ uniformly as $H\downarrow0$. Consequently $\limsup_n(1-C_{00})\le t+O(t^3)$. Formula (5) now gives the upper bound $t/(1-t)+O(t^3)=M(\alpha)^2-1+O(H^3)$. [Conditional-mean estimate and its proof](../../solved-conjectures/research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md#the-first-sign-and-its-linear-predictor)

The same finite-width construction works unchanged at any nonzero multiplier in a prime of odd characteristic. When representations exist, a bound $E_n(x)\ge c>0$ forces
```math
  \frac{1}{n}\ln |\Sigma_n(x)|
       \ge F_n/n\ge J_n
       \ge d\!\left(\sqrt{\frac{c}{1+c}}\right),
```
where $\Sigma_n(x)$ is the set of binary sums. This follows by solving (5) for $1-C_{00}$ and applying the binary information inequality. If $C_{00}=0$, the first sign is determined and $J_n=\ln2$, which also gives the bound. The same conclusion holds if there are no representations, in which case every sign fiber determines the first sign. For a nonempty row set $\mathcal R_n$, convex duality gives $`\sqrt{E_n}=\max_{\|u\|_2\le1}\min_{v\in\mathcal R_n}\langle u,v\rangle`$ by taking the nearest point of its convex hull to zero. Thus a single length-one weight vector which pairs positively and uniformly with every row suffices for the indicated exponential growth.

For the native infimum over widths one may require all rows to be distinct. Given any finite ensemble, each of its rows supplies a nonzero signed return after subtracting the constant one. Choose one such return $A$. Double every row occurrence into two and add $+T^{j_a}A$ and $-T^{j_a}A$ to the respective copies. Choose the $j_a$ to place the added supports strictly after all original positions and in disjoint intervals for different occurrences. All new rows are ternary and distinct, all still represent one, and the ensemble mean is exactly the old mean extended by zeros. The same distinctness requirement preserves the limit in (6), by carrying these finite native witnesses to sufficiently large reducing primes.

## Simultaneous targets at the start of the word

The construction extends to an entire prefix cube. Fix $s\ge1$ and put $N=2^s$. If $NsH<1/14$, there exist finite equal-weight families of tables with one binary tail for each head $`a\in\{0,1\}^s`$. In each table, appending these tails makes **all $N$ completed words have the same algebraic endpoint**. Over the tables, each head's mean tail is at squared Euclidean distance at most $C NsH$ from the all-$`1/2`$ tail, for an absolute $C$. In particular every signed polynomial target supported on the first $s$ positions is a difference of two heads and has compatible ternary representations on the later positions. Each mean representing row has squared norm at most $4C NsH$. This holds simultaneously even with $s$ growing along a sequence of units for which $2^s sH\to0$.

For the proof use signs, which encode the same equality partition. Let $p_a(t)$ denote the conditional endpoint distribution given the head $a$, and let $p(t)=N^{-1}\sum_a p_a(t)$. Only endpoints with $p(t)>0$ enter the calculation. Put $r_a(t)=p_a(t)/p(t)$ and $\phi(r)=r\ln r-r+1$. The mutual information $J$ between head and endpoint equals
```math
       J=\sum_t p(t)D_t,\qquad D_t=N^{-1}\sum_a\phi(r_a(t)).
```
Also $J=F_n-F_{n-s}\to sh\le sH$. Choose a width with $NJ<1/14$ and $J\le2sH$. Call an endpoint good if every $r_a$ lies in $[1/2,2]$. Otherwise $ND_t\ge\min(\phi(1/2),\phi(2))>1/7$. Thus the good set $G$ has probability $Z\ge1-7NJ>1/2$ under $p$.

Draw a common endpoint with probability $p(t)1_G(t)/Z$; for each head draw a uniform compatible tail there. This rational law on tables has a finite equal-weight realization. For a given head the change of density from its original fair tail is $w_a(t)/Z$, where $w_a(t)=1_G(t)/r_a(t)$ at $p_a$-positive endpoints. On $G$ one has $\phi(r)\ge(r-1)^2/4$. At all $r\ge0$ one has $r\le4(1+\phi(r))$. Consequently
```math
  \sum_t p_a(t)(w_a(t)-1)^2
     \le 8NJ+\sum_{t\notin G}p(t)r_a(t)\le40NJ.
```
Under the original tail law the sign coordinates are orthonormal and have zero mean. Bessel's inequality applied to $w_a-1$ bounds the squared norm of their mean under the new law by $40NJ/Z^2$. Passing to binary digits divides this estimate by four and proves the claim. All compatible differences use the same random table, so differences of heads respect addition whenever the respective head differences do.

## Dispersed targets with separate or shared ensembles

For a target $t=\sum_{i<s}\epsilon_i\alpha^i$ with $`\epsilon_i\in\{-1,0,1\}`$ and $\ell$ occupied positions, let $E_{\ge s}(t)$ denote the infimum in (1) for that target, using only positions $j\ge s$. For every $\ell\ge1$ put $D=4\ell sH/(1-e^{-1})$. Then
```math
             D<1\quad\Longrightarrow\quad E_{\ge s}(t)\le D/(1-D).           \tag{7}
```
This applies to every target, with an ensemble for each one. All signed targets on the first $s$ positions therefore have arbitrarily small energy if $s^2 H\to0$.

To prove (7) use binary heads and tails. Define squared Hellinger distance as $d_2^2(P,Q)=\sum_t(\sqrt{P(t)}-\sqrt{Q(t)})^2$. Each conditional endpoint law $p_a$ in the preceding section is a translate of the same tail law. In the Fourier transform of its square root, write $\theta_i$ for the angle of the character at $\alpha^i$ and put $v_i=\sin^2(\theta_i/2)$. The pointwise multiplier for the squared distance of a fixed translated pair whose heads differ in $\ell$ positions satisfies
```math
       |e^{i\sum_j\epsilon_j\theta_j}-1|^2
        \le4\min(1,\ell\sum_{j\lt s}v_j)
        \le\frac{4\ell}{1-e^{-1}}\left(1-\prod_{j\lt s}(1-v_j)\right).
```
Here the first bound follows by telescoping the unit phases and applying Cauchy–Schwarz. For the second use $1-\prod(1-v_j)\ge1-e^{-\sum v_j}$. Averaged over independent uniform binary heads $A,B$, the pointwise squared multiplier is exactly $2(1-\prod_{j<s}(1-v_j))$. Plancherel thus bounds the specified squared Hellinger distance by $2\ell/(1-e^{-1})$ times its average over the random heads. The ambient group is the order lattice in power coordinates, with the usual torus Fourier transform. The same comparison holds in a finite cyclic group.

The random-pair mean is at most $2J$ by the Hilbert-space variance identity: the variance of $\sqrt{p_A}$ is bounded by its mean squared distance to $\sqrt p$, which is at most $\mathbb E_A D_{\mathrm{KL}}(p_A\Vert p)=J$. For the two heads $a,b$ whose difference is the target, give them equal prior probabilities independently of the tail signs. The posterior mean of the sign selecting the head has squared mean
```math
    q=\frac12\sum_{t:p_a(t)+p_b(t)>0}
            \frac{(p_a(t)-p_b(t))^2}{p_a(t)+p_b(t)}
       \le d_2^2(p_a,p_b)\le\frac{4\ell J}{1-e^{-1}} .
```
Formula (5) applies verbatim to this selecting sign and the independent tail signs. A switch of the head across an identical completed endpoint represents precisely the prescribed target by a signed difference of the two binary tails. Sending $n$ to infinity gives (7) since $J\to sh\le sH$.

For a library of $L$ selected heads with pairwise Hamming distances at most $\ell$, the tails can be taken in a **single** table family with squared bias per head $O(L\ell sH)$ whenever $L\ell sH$ is sufficiently small. Fix one head of law $p_0$ and retain its positive endpoints where every $p_a/p_0$ is in $[1/2,2]$. For each excluded ratio, $(\sqrt{p_a/p_0}-1)^2$ is bounded below by an absolute positive constant. The Hellinger bound and a union bound therefore give excluded $p_0$-mass $O(L\ell J)$. Any tail law $p_a$ gives the complement, including points outside the support of $p_0$, mass at most twice its $p_0$-mass plus $2d_2^2(p_a,p_0)$. Use the normalized restriction of $p_0$ to the retained set as common law. On that set, $p_a(p_0/p_a-1)^2\le C(\sqrt{p_a}-\sqrt{p_0})^2$. The same Bessel estimate as before bounds the squared bias by $O(L\ell J)$, uniformly for the selected heads. In particular the zero head and all $s$ singleton heads have simultaneous integer representations with vanishing energy throughout $s^2H\to0$.

## Disjoint repairs for arbitrarily many targets at fixed positive measure

Take $\varphi=(1+\sqrt5)/2$, let $r$ be any odd prime, and put $\alpha=\varphi^{1/r}>0$. Its minimal polynomial is $T^{2r}-T^r-1$, so $M(\alpha)=\varphi$ at every $r$. Yet every binary prefix of length $r$ extends to the same endpoint in width $3r$, using disjoint tail positions for the different head sites. At site $i$, complete a zero with $\alpha^{i+2r}$ and a one with $\alpha^{i+r}$. Both completed contributions are $\alpha^{i+2r}$ since $1+\alpha^r=\alpha^{2r}$. These choices can be made independently at all sites. Thus even disjoint compatible repairs of an arbitrarily large cube, without the quadratic sign-count bound, occur at fixed positive measure.

For the asserted degree, $\varphi$ has no positive real $`r`$th root in $K=\mathbb Q(\sqrt5)$. Such a root $y$ would be an algebraic unit with $1<y<\varphi$, whose trace is either $y-1/y\in(0,1)$ or $y+1/y\in(2,\sqrt5)$, both impossible for an integer. A proper monic factor of $T^r-\varphi$ over $K$ of degree $0<t<r$ would give an element $u\in K$ with $u^r=\varphi^t$ by multiplying the roots of that factor. Since $t,r$ are coprime, Bézout's identity would give an $`r`$th root of $\varphi$ in $K$, necessarily positive at the real embedding since $r$ is odd. This proves irreducibility and the measure claim.

In fact the quadratic statistic has the exact value $E(\alpha)=\varphi$ throughout the family. At each width, linear independence of $1,\alpha,\ldots,\alpha^{r-1}$ over $K$ means that the terms of any row at exponents divisible by $r$ already represent one, using powers of $\varphi$. Discarding all other columns only lowers the energy. Conversely every ensemble for $\varphi$ lifts by multiplying its exponents by $r$, so
```math
 E_n(\alpha)= E_{1+\lfloor(n-1)/r\rfloor}(\varphi).
```
At $\varphi$ the lower bound (3) is $\varphi^2-1=\varphi$. For an attaining limit, for every $a\ge1$ use the signed identity
```math
          1=\varphi^{2a}-\sum_{j=1}^a\varphi^{2j-1}.
```
Give $a$ probability $(1-\varphi^{-2})\varphi^{-2(a-1)}$. The absolute mean coefficient at site $j\ge1$ is $\varphi^{-(j-1)}$: at an odd site it is a tail probability and at an even site a point probability. The squared norm of the mean is $1/(1-\varphi^{-2})=\varphi$. Truncating $a$ at a growing finite cutoff and approximating the resulting weights by rationals gives finite integer ensembles with energies tending to this value. In contrast, a family of disjoint representations of the single target one has size at most one at each of these inputs. Projection to exponents divisible by $r$ preserves disjointness, and at the conjugate $-1/\varphi$ the total available absolute weight of all positive positions is $\varphi<2$.

There is a reciprocal example with five independent repairs at every head position. Let $\beta$ be the standard Lehmer number. For all sufficiently large odd primes $r$, $\alpha_r=\beta^{1/r}$ has reciprocal minimal polynomial $P_\beta(T^r)$ and $M(\alpha_r)=\beta$. Indeed $K=\mathbb Q(\beta)$ contains $`r`$th roots of $\beta$ for only finitely many such $r$: these positive roots would be distinct algebraic units of degree at most ten with every conjugate of modulus at most $\beta$. The coefficients of their minimal polynomials are bounded, giving finiteness. The preceding Bézout argument proves irreducibility over $K$ of $T^r-\beta$ for the remaining primes.

At each $0\le i<r$ put the five disjoint representations of one at $\beta$ into positions $i+rj$ by multiplying each by $\alpha_r^i$. To complete head bit zero use the positive positions, and to complete one use the negative positions. These give the same completed value for either bit. All five footprints are disjoint at each site, and distinct head sites use distinct residue classes. There are $5^r$ independent choices of repair templates for the whole prefix cube. The maximal disjoint multiplicity for a single target one remains five, by the projection to exponents divisible by $r$. The same projection preserves the finite-width equality for $E_n$ above with $\beta$ in place of $\varphi$. [Five exact integer representations at Lehmer's number](the-best-real-linear-bound-on-disjoint-salem-representations.md#five-disjoint-integer-representations-at-lehmers-number)

## A test using only finite cyclic groups

For sufficiently large primes let $n=\lfloor(\ln p)^{1/3}\rfloor$ and use (1) in $\mathbb F_p$ with powers of a mark $x$ of order greater than $2n^2$. Then
```math
 \liminf_{p\to\infty}\ \min_{\mathop{\mathrm{ord}}_p(x)>2n^2} E_n(x)
       =\inf_{\alpha\ \text{nontorsion algebraic unit}} E(\alpha).           \tag{6}
```
For this choice of $n$, $p>n^{n-1}$ eventually. At every such prime and eligible mark, the integral maximal-minor lifting lemma identifies the entire partition of the binary words with that of some nontorsion algebraic unit, including the case of no collisions. Each signed representation in (1) is an equality between two binary words. Thus all eligible rows at the mark and at that unit agree, which gives the lower inequality. Conversely a fixed nontorsion unit admits roots modulo infinitely many primes, since values of its monic minimal polynomial on multiples of any fixed product of primes are congruent to its unit constant coefficient at those primes and are unbounded. The order of every such reduction is at least $(\ln p-(\deg P)\ln2)/\ln M(\alpha)$ by taking the norm of $\alpha^{\mathop{\mathrm{ord}}_p(x)}-1$. Eventually this exceeds $2n^2$. Any given finite ensemble at the fixed unit then reduces to a valid ensemble at such a mark, with the same integer sign counts. Taking the infima proves (6). [Integral lifting at every prime, including the order hypothesis](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

The number of rows can be prescribed before seeing the prime or the multiplier. For every integer function $k(p)\to\infty$, (6) still holds with exactly $k(p)$ rows. For the lower bound this is a more restrictive family. For the upper bound fix a finite native ensemble and round its probabilities to multiples of $1/k(p)$ summing to one. The mean converges in its fixed finite dimension and the rows reduce at all sufficiently large eligible root primes. Alternatively, at a specified finite width, sampling $k$ independent rows from any family raises the expected squared norm of the mean by at most $(n-1)/k$, since every row has squared norm at most $n-1$. Thus $k=n^2$ already costs at most $1/n$ in the finite minimum when it is finite.

One may even demand that all $k(p)$ rows be different whenever $\ln k(p)=o(n)$. Given the fixed native ensemble above, take one nonzero signed return $A$ from it by subtracting the constant target. Place $L=\lceil\log_2(k(p)+1)\rceil$ translates of $A$ beyond its original width in disjoint consecutive blocks. Choose $k(p)$ different markers of length $L$ in opposite pairs from $`\{-1,1\}^L`$, adding the zero marker if $k(p)$ is odd. Assign one marker to each rounded occurrence and add its signed translates to that row. All rows are now distinct; every new column has net sign exactly zero. The new width is $O_A(L)+O(1)\le n$ eventually. This proves the restricted upper bound in (6). In particular $k(p)$ may diverge arbitrarily slowly. If Lehmer's conjecture fails, there must be such distinct families with all but $o(k(p)^2)$ columns having exactly equal positive and negative counts, since each nonzero integer imbalance contributes at least one to the squared total.

The finite-group question is whether some fixed $c>0$ forces every collection of $k$ exact representations at those marks to have total squared net sign at least $ck^2$. The sign cancellations in (1) matter because (3) measures the product of all contracting radii. A lower bound uniform in $p,k$ and the mark remains open.
