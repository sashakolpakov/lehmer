# How many ordinary subset sums a linear gcd prime preserves at every shorter width

Let $P$ be the minimal polynomial of a nontorsion unit $\alpha$ of degree $d$ and logarithmic Mahler measure $H$. Write $S_j(z)$ for the set of ordinary binary sums of $1,z,\ldots,z^{j-1}$. For a fixed reference word $V$ and a fair ordinary word $U$ of width $n$, set $R=|N((U-V)(\alpha))|$, with the norm taken to $\mathbb Q$.

Suppose $0<H\le0.01$ and $d\le n^{9/10}$. At all sufficiently large widths, except with probability $e^{-0.0001nH}$ or less, distinct primes $p>n^2$ of valuation exactly one in $R$ carry total log weight at least $0.99nH$ and have all of the following properties. They avoid the discriminant. The gcd of $P$ and $U-V$ modulo $p$ is one scalar factor $T-x$, and the order of $x$ exceeds $\max(n,p^{19/40})$. At **every scalar root** $y$ of $P$ modulo each such prime, simultaneously for $1\le j\le n$,
```math
       |S_j(y)|\ \ge\ (1-2/\ln n)\min\{|S_j(\alpha)|,\sqrt p\}.           \tag{1}
```
All signed equalities agree exactly with the native ones up to width $\min(n,\lfloor \ln p/(2\ln3)\rfloor)$. In particular (1) gives at least $(1-2/\ln n)\sqrt p$ ordinary sums as soon as the native set reaches that size. The word $U$ nevertheless collides with $V$ at the distinguished scalar root, with $(U-V)(\alpha)\ne0$. The same conclusions hold in the previously proved near-linear degree range
```math
  \sigma=\max\{1/\ln n,2000e^{-0.88/H}\},\qquad
  d\, n^{2\sigma}(\ln n)^5\le n
```
with exceptional probability at most $e^{-0.001\sigma nH}$. [Degree-uniform scalar sieve, including its constants](a-linear-gcd-prime-for-ordinary-words-at-a-width-uniform-in-the-degree.md)

More generally fix $0<\epsilon<1$, $0<\rho,\theta<1$, $0<\kappa<1/2$, and $B\ge2$ with $B(1-\rho)>1$. There exist $c,H_0>0$ such that throughout $d\le n^{1-\epsilon}$, $0<H\le H_0$ and all sufficiently large $n$, the same conclusion holds with log weight $\theta nH$, cutoff $p>n^B$, order $>\max(n,p^\kappa)$, and exceptional probability at most $e^{-cnH}$. In (1) replace $\sqrt p$ by $p^\rho$, and in the exact equality width replace $1/(2\ln3)$ by $\rho/\ln3$.

## Preserving each prefix of a list of native endpoints

Order all the distinct endpoints $S_n(\alpha)$ by first appearance as the width increases. For each take a binary representative of its earliest width. This single list has a prefix representing every $S_j(\alpha)$ using only words of width at most $j$. Fix a dyadic range $X\le p<2X$. Let $K$ be the smaller of the list size and $\lceil(2X)^\rho\rceil$. Test its prefixes of lengths $K,1,2,4,\ldots$ up to $K$. Take $\eta=1/\ln n$.

Call a prime bad for a tested prefix of length $M$ if at some scalar root more than $\eta M$ unordered pairs of this prefix coincide. Each pair's signed difference $F$ has nonzero integer norm and
```math
               \ln |N F(\alpha)|\le D,\qquad D=d\ln n+nH.
```
Every prime causing such a collision divides this integer. Counting prime and pair incidences over the dyadic interval bounds the number of bad primes by $M D/(2\eta\ln X)$. This charges each pair only once per prime, since a single root witnessing the failure already supplies all the necessary pairs. Summing over the tested prefixes costs $O(KD/(\eta\ln X))$. At every other prime a prefix of arbitrary length $J\le K$ has at most $2\eta J$ colliding pairs by comparison with the next tested length, which is at most $2J$. The number of distinct values lost under reduction is at most the number of colliding pairs. Taking the prefix through $S_j(\alpha)$ capped at $K$ proves (1) with $p^\rho$ at every such prime, even when the prefix size is one.

We can exclude a second set of primes using an arbitrary dictionary of at most $C X^\rho$ nonzero signed tests of width at most $n$ per dyadic interval, fixed in advance of sampling $U$. Ignore tests vanishing at $\alpha$, since they vanish at all the reducing roots. The primes of a spurious vanishing test number at most $CX^\rho D/\ln X$ by the same norm count. For the stated exact equality comparison, use every signed word of width $\min(n,\lfloor\rho\ln(2X)/\ln3\rfloor)$. For a different application the dictionary may instead use sparse tests spanning the entire width.

## Cost of excluding these primes from the norm count

In the degree-uniform sieve one forms the Euler series over integral ideals with weight $(NI)^{-s}G(I)^{-t}$, where $G(I)$ is the product of the qualifying rational primes occurring to exponent one in $NI$. Reclassify all the bad primes above $Y=n^B$ as excluded. Their extra contribution to the logarithm of this series is at most $O(d\sum p^{-s})$ since the unpenalized Euler factor is bounded by $(1-p^{-s})^{-d}$. Summing the two preceding counts over dyadic intervals (one may start at $Y$) gives an additional cost
```math
       O\!\left(\frac{dD}{\eta\ln Y}\,Y^{\rho-s}\right)                   \tag{2}
```
when $s-\rho$ is bounded below by a positive constant. The estimate is uniform in the reference and in the chosen dictionaries with fixed $C$. Each root that survives all exclusions still satisfies Dedekind's factorization criterion at valuation one.

For the first numerical statement use $s=0.96$, $Y=n^2$, $\rho=1/2$ and $d\le n^{0.9}$. Then (2) is $O(n^{0.98}\ln n)$ and fits the existing absolute error, leaving its strict probability margin. For the near-linear statement take $s=1-\sigma$, $Y=n^2$, $\rho=1/2$. The cost is $O(d n^{2\sigma}\ln n)=O(n/(\ln n)^4)=o(\sigma nH)$, uniformly by the degree lower bound for $H$. This preserves the strict margin there as well. [Euler estimates, atom margins and degree lower bound](a-linear-gcd-prime-for-ordinary-words-at-a-width-uniform-in-the-degree.md#width-within-a-logarithmic-factor-of-the-degree-in-the-smallest-height-regime)

For the general statement choose $s<1$ sufficiently close to one, with $s>\max(\rho,2\kappa)$. The extra error (2) has exponent in $n$ at most $2-\epsilon+B(\rho-s)$ up to logarithms, strictly below one at $s=1$. The preceding degree-uniform proof gives the same power saving for the remaining errors for $s$ sufficiently close to one. Choose $t>1-s$ so $s+\theta t<1$, then $H_0$ small so the per-word maximum-atom exponent in units of $H$ exceeds this last quantity. The errors are $o(nH)$ by the degree bound. Counting generators of ideals as before proves the general assertion. [Uniform ideal-to-word sieve](a-linear-gcd-prime-for-ordinary-words-at-a-width-uniform-in-the-degree.md#from-ideals-to-fair-words)

## Many rational primes for one word as its reference varies

Fix $A>0$, and consider growing degrees with $d\le n^{1-\epsilon}$ and $d\ge\lceil(A+2)\log_2 n\rceil$. In the general result choose any fixed $0<\rho<1$ and take $B$ large enough that $B(1-\rho)>1$ and $B\rho>(A+2)\ln 3/\ln 2$. Take all binary words on the first $l=\lceil(A+2)\log_2 n\rceil$ free sites, padded by zeros, as the short references. Their native endpoints are distinct because $l\le d$. At every qualifying prime they are still distinct at every scalar root by the exact width comparison. A union bound over the $2^l$ references preserves a success probability at least $1-e^{-cnH/2}$ at sufficiently large widths. For a fixed resulting long word $U$, each reference now has a witness prime of positive log weight. At one prime there are at most $d$ scalar roots, and at any such root at most one reference equals $U$. The long word therefore requires at least $2^l/d>n^A$ **distinct rational primes**. Every one can be chosen from the primes satisfying (1) with $p^\rho$. [Earlier fixed-Salem estimate for different short references](one-linear-gcd-carries-almost-all-of-an-ordinary-word-norm-at-small-measure.md#a-growing-prime-cutoff-and-ordinary-salem-endpoints)

Consequently, along *any* hypothetical sequence with $H\to0$, one can take widths $n=d^{1+o(1)}$ where, with probability tending to one, the number of different witness primes for one long word exceeds every fixed power of $n$. The exponent $\rho$ in the simultaneous endpoint comparison can tend to one along the same sequence. For a diagonal argument, at stage $r\ge3$ take $n=\lceil d^{1+1/r}\rceil$, $\epsilon=1/(2r)$, $A=r$, $\rho=\theta=1-1/r$ and fixed $\kappa=1/4$. Choose $B$ as above, which fixes every threshold at this stage. The degree tends to infinity by bounded-degree finiteness. Thus all the conditions, including failure probability at most $1/r$, hold eventually at each fixed stage. Increase the stage only after its thresholds hold thereafter. This argument uses only characteristic-zero norm divisibility and ordinary words in the prime group.

## All divisors of one substitution at the same prime

Suppose the marked polynomial for the long-word norm is $Q(T)=P_0(T^h)$, irreducible of degree $d$, and write its native root as $\beta$. In the general theorem with $B(1-\rho)>1$ one can require a stronger simultaneous comparison. At the **same** qualifying prime $p$ and **every** scalar root $y$ of $Q$, each $u\mid h$ and $1\le j\le n$ satisfies
```math
 |S_j(y^u)|\ \ge\ (1-2/\ln n)\min\{|S_j(\beta^u)|,p^\rho\}.
```
Every signed equality through $\min(n,\lfloor\rho\ln p/\ln3\rfloor)$ also agrees for each individual $y^u,\beta^u$. In the near-linear numerical theorem with cutoff $n^2$ the same strengthening holds for every fixed $\rho<1/2$. For just the two scalars $y,y^h$ one can retain $\rho=1/2$ there.

Indeed $\beta^u$ has monic minimal polynomial $Q_u(T)=P_0(T^{h/u})$ of degree $d/u$, since a rational factorization would give one of $Q$ on substituting $T^u$. Its log measure is still $H$ by taking the root product. At each dyadic interval apply the prefix lists and dictionaries to each of these units, with the same width $n$, even when $uj>n$. A spurious collision at $y^u$ implies $p$ divides the **individual** nonzero resultant with $Q_u$. Consequently (2) holds with $D$ replaced by
```math
    \sum_{u\mid h}\big((d/u)\ln n+nH\big)
           \ \le\ d(1+\ln h)\ln n+nH\tau(h),
```
where $\tau(h)$ is the divisor count. Uniformly for $h\le d\le n$ this is $n^{1+o(1)}$ since $H$ is bounded and $\tau(h)\le C_v h^v$ for every fixed $v>0$. For the divisor bound, at each prime $q$ large enough that $q^v\ge2$ use $a+1\le q^{va}$. The suprema of $(a+1)q^{-va}$ at the finitely many other primes have finite product. The strict power margin in the general theorem absorbs this cost. For the near-linear theorem, using $\rho<1/2$ gains the factor $n^{2\rho-1}$ relative to the earlier error estimate, absorbing the divisor count (and any logarithms) since the single-source value $D$ is at least $nH$ and $H\gg(\ln n)^{-3}$. For two scalars the cost is at most twice the single-source cost.

For widths $hk\le\min(n,\lfloor\rho\ln p/\ln3\rfloor)$ the $h$ residue classes of sites at $y$ give an actual direct sum of endpoint sets in the additive prime group, with cardinality
```math
                 |S_{hk}(y)|=|S_k(y^h)|^h .
```
Indeed $1,\beta,\ldots,\beta^{h-1}$ are linearly independent over $\mathbb Q(\beta^h)$ by the field degrees. The complete binary collision partition at $y$ agrees with the one at $\beta$ at this width, so the residue-class tuples are distinct exactly as in characteristic zero. Beyond this exact window, the displayed lower estimate for $y^h$ still has cap $p^\rho$. The norm of $U-V$ has its guaranteed simple factor at the top scalar. The simultaneous support bounds at its powers use their own test lists. Marks obtained at different primes do not supply an additional scalar at one prescribed prime. A positive growth rate in the width uniformly in $H$ remains open.

For an exact example with the degree-ten Salem polynomial below, $F=T^{12}+T^2+T-1$ has norm $7027$, prime. The distinguished scalar $99$ has order $7026$. Native and finite words are both injective through width nine. At width ten there are still $1024$ native endpoints and $1020$ finite ones, and at width thirteen the indicated long word collides with the reference $1$ in the prime group.
```gp
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; F=x^12+x^2+x-1; p=7027; z=Mod(99,p);
G=gcd(Mod(1,p)*P,Mod(1,p)*F);
if(polresultant(P,F)!=p||!isprime(p)||G/pollead(G)!=x-z||znorder(z)!=7026,error("simple marked prime"));
w(k,n)=sum(i=0,n-1,bittest(k,i)*x^i);
counts(n)=[#Set(vector(2^n,k,w(k-1,n)%P)),#Set(vector(2^n,k,subst(w(k-1,n),x,z)))];
if(counts(9)!=[512,512]||counts(10)!=[1024,1020]||subst(F,x,z)!=0,error("ordinary width trajectory"));
```
