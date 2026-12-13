# Which roots can keep all the filled-in binary powers small

Write $A_t(y)$ for ordinary binary subset sums of $1,y,\ldots,y^{t-1}$ and $Y_t(y)=|A_t(y)|$. On a dyad $X=2^n\le p<2X$ take $m=\lfloor n/2\rfloor$. Retain any $y\in\mathbb F_p^\times$ of order greater than $p^{1/3}$ with $0.18m\le\log Y_m(y)\le0.20m$, and put $S=A_m(y)$. On a common set omitting $O(X^{0.81})$ primes from each sufficiently large dyad, the following statements hold for every $2\le J\le m^2$.

Choose any monic irreducible factor $P$ marked at $y$ of a signed binary return of degree at most $\lceil0.20m/\log 2\rceil$, after stripping the initial power of the variable. Write $u$ for a root, $K=\mathbb Q(u)$, $D=[K:\mathbb Q]$, and $`\mu_J(K)=\{\zeta\in K:\zeta^J=1\}`$. All roots $w\in\mathbb F_p$ of $w^J=y$ for which
```math
                              Y_{Jm}(w)< |S|^2
```
lie in the reduction of a single coset of $\mu_J(K)$, if any such roots exist. In particular, if $P$ has a real root, at most two roots for even $J$, and at most one for odd $J$, can satisfy the strict inequality. For an even $J$ the two signs always have the same filled-in count, by complementing the digits at odd positions.

At any root below this square cutoff the entire length-$`Jm`$ word has an exact characteristic-zero model at a unit $v\in K$ with $v^J=u$. All intermediate integer powers corresponding to divisors of $J$ generate this same field. Their nested binary endpoint partitions are recovered by zero padding on the corresponding strides. Moreover, with $L=\lfloor m/D\rfloor$ one has
```math
       \frac{Y_{Jm}(w)}{|S|}
          \ge\left(1+(J-1)\max\{1/2,\ |S|^{-1/(DL)}\}\right)^D.          \tag{1}
```
Thus if $Y_{Jm}(w)\le p^{0.14}$ on these marks, necessarily
```math
  \frac Dm\le
    \frac{0.28\log2-0.18+O(1/m)}{\log((J+1)/2)}.
```
This estimates the degree from the excess over the original support. For fixed $J$ it permits degrees tending to infinity more slowly than $m$.

## One native model for the filled-in word and all roots at the same marking

Put $N=e^{0.20m}$. There is a signed return at $y$ of the stated degree, by considering one more digit than $\lceil\log_2N\rceil$. The trimmed return has first and last coefficients $\pm1$, and an irreducible factor marked at $y$ cannot be cyclotomic by the multiplicative order bound. There are at most $O(3^{\lceil\log_2N\rceil})$ hosts to enumerate, and polynomially many factors per host. For each $P$ remove prime divisors of its nonzero discriminant. For each tested $J$ enumerate all irreducible factors $Q$ of $P(Z^J)$. At a root $v$ of $Q$ take one ordinary word per distinct width-$`Jm`$ endpoint, retaining up to $\lceil N^2\rceil+1$ such values. Exclude primes dividing the nonzero norms of differences in each list. The degrees are at most $JD$ and $M(Q)\le M(P(Z^J))=M(P)=O(\sqrt m)$ by the signed host. The logarithm of each nonzero norm is at most $JD\log(Jm)+(Jm-1)\log M(Q)$. The logarithms of discriminants are polynomially bounded as well, by the root difference product. The combined count of exceptional primes is at most
```math
      3^{\lceil\log_2 N\rceil}N^4\mathop{\mathrm{poly}}(m)
                  =X^{0.20(4+\log_2 3)/(2\log 2)+o(1)}=O(X^{0.81}).
```
This also covers the enumeration over $J\le m^2$. [Original two-width representative sieve](a-fixed-power-expansion-test-on-macroscopic-subset-sums.md#the-loss-and-the-degree-at-an-individual-prime)

At a surviving prime choose a factor $Q$ marked at the given $w$, which exists since $P(w^J)=0$. Choose the complex root $v$ so that $v^J=u$, by extending a field embedding from these conjugate copies of $u$. The selected list reduces injectively. If $Y_{Jm}(w)<|S|^2\le N^2$, it must contain all native endpoints, giving the exact partition. In particular it gives the native partition at $u$ by using only sites divisible by $J$. If $v\notin K$, the two lanes $A_m(u)$ and $v A_m(u)$ are independent over $K$ in the sense that addition on their product is injective. Their sum alone would already have $|S|^2$ points. Therefore $v\in K$, and $\mathbb Q(v)=K$ since $u=v^J$. The same field equality holds at $v^a$ for every divisor $a$ of $J$.

All these integral roots in $K$ reduce under the same degree-one marking. Indeed $p\nmid\mathop{\mathrm{disc}}(P)$ implies that $p$ does not divide $[\mathcal O_K:\mathbb Z[u]]$. Consequently reduction at the fixed $y$ extends uniquely to the ring of integers: on localizing at $p$ the two orders coincide, and their maps to $\mathbb F_p$ with the specified image of $u$ coincide. The evaluation at $w$ on $\mathbb Z[v]$ sends $v^J$ to $y$, so agrees with this restriction. Any two such roots of $u$ in the field differ multiplicatively by an element of $\mu_J(K)$. A field with a real embedding has only $1,-1$ as roots of unity. This proves the coset assertion.

## Adding the ordinary lanes on their own power-basis lattices

In $A=A_m(u)$ separate the digits from one block of $D$ consecutive sites, writing $A=E+C$. In the lattice $\mathbb Z[u]$ the block $C$ is a fundamental binary cube in some basis, since multiplication by $u$ preserves the order bijectively. Certainly $|E|\ge2^{-D}|A|$. There is also a choice of block giving
```math
                        |E|\ge |A|^{1-1/L}.
```
Indeed select the first $L$ disjoint length-$`D`$ blocks. Represent a uniformly random native endpoint by its lexicographically first binary word. For any position set the restriction of a selected word remains lexicographically first for its restricted sum, since changing it to a smaller representative would improve the full word. If the chain-rule entropy contributions at individual positions are $h_j$, restriction to the complement of a block therefore gives at least $`\sum_{j\,\mathrm{outside}} h_j`$ nats of endpoint entropy, by the chain rule and conditioning. The blocks are disjoint, so some block costs at most $\log|A|/L$ in that sum. Use this block for $C$.

Add the lanes $v^i A$ successively to the initial $A$. For any nonempty finite previous sum $T$, partition it into cosets of the lattice $v^i\mathbb Z[u]$. The discrete Brunn–Minkowski inequality in each coset gives
```math
                 |T+v^i A|^{1/D}\ge |T|^{1/D}+|E|^{1/D}.
```
In detail, if the coset sizes are $a_j$, the output cosets are distinct and their sizes are at least $(a_j^{1/D}+|E|^{1/D})^D$. On summing the binomial expansions, each power $a_j^t$ with $0<t\le1$ sums to at least $(\sum_j a_j)^t$ and the constant term occurs at least once. This proves the asserted bound. Iteration over the $J-1$ further lanes gives (1). The same argument applies to every subcollection of $b$ distinct lanes with $J$ replaced by $b$. [Lattice cube inequality](the-full-mahler-increment-with-bounded-expanding-dimension.md#an-exact-inequality-at-every-width-for-sufficiently-small-measure)

## Counting dyadic roots from one parity observation

There is a version of the sign-pair bound using only the finite word. Suppose $Y_t(y)$ is odd at any odd width $1\le t\le m$. Then for dyadic $J$ there are at most two roots below the square cutoff, without assuming that the chosen factor has a real root. If any root is below the cutoff the common model above applies. Complementation is an involution on the observed endpoints, so an odd count gives a word equal to its complement. The resulting signed return $F$ has all coefficients $\pm1$, and its lift vanishes at $u$. Hence modulo two the positive-degree polynomial $\bar P$ divides $1+X+\cdots+X^{t-1}$, which is squarefree for odd $t$. Thus $2$ does not divide the discriminant of $P$ or the field discriminant of $K$. A field unramified at two cannot contain $i$, giving $|\mu_J(K)|\le2$. More generally it suffices that some nonzero observed signed return has squarefree reduction after stripping its initial monomial.

When several roots do occur their multiplicative differences also constrain repeated factors at odd primes. If $K$ contains a primitive $\ell^a$-th root of unity for a prime $\ell$, then $\bar P$ modulo $\ell$ is a perfect $\varphi(\ell^a)$-th power. In fact over $E=\mathbb Q(\zeta_{\ell^a})$ the minimal polynomial of $u$ has integral coefficients, and its conjugates under $\mathop{\mathrm{Gal}}(E/\mathbb Q)$ multiply to $P$ by the degree identity. They all reduce to the same polynomial at the unique prime above $\ell$, because the residue field is $\mathbb F_\ell$. This gives the asserted perfect power even when $\mathbb Z[u]$ is nonmaximal.

## All but one coset of eight roots cover under a short-prefix and parity test

Add the conditions that $y$ has odd order, $r=\lfloor\sqrt m\rfloor$ satisfies $\log Y_r(y)\le0.20r$, and some odd $t\le m$ has odd endpoint count. On a common set of primes omitting $O(X^{0.99})$ per dyad, for every dyadic $16\le J\le m^2$ **all but at most eight** of the roots $w^J=y$ satisfy $A_{Jm}(w)=\mathbb F_p$. Their binary words have $(1+O(X^{-0.01}))2^{Jm}/p$ representations of each residue. If any roots fail coverage, they form exactly one coset of the eighth roots of unity in the prime field. The order of one marked native unit determines whether the unique odd-order root lies in this coset.

Use the degree-$`O(\sqrt m)`$ marked factor supplied by the prefix. Its width-$`m`$ partition is exact at every sufficiently large prime by the norm bound in the full-coverage proof, so the parity observation again makes $K$ unramified at two. The eight-lane dichotomy applies to all the roots at once in the range here: at any root $w$ use its compatible tower $w_j=w^{J/j}$ for dyadic $j\mid J$. Relative degrees at the successive levels stay the same or double. If a degree reaches eight, use the first such level. The rectangular large sieve already ranges over all factors of $P(X^j)$ and their degree-one markings. Its Fourier conclusion uses only $w^J=y$ and the disjoint translates of the selected sites. It consequently gives the stated full coverage and uniform representation count for this $w$. For fixed dyads, including all $j\le m^2$ costs only a polynomial in $m$ in the number of factor tests with relative degree eight, absorbed by the same exponent margin. Equivalently the first reaching level has the smaller, polylogarithmic cutoff proved there. Thus every nonfull root has a characteristic-zero lift of relative degree at most four. [Eight independent lanes and their uniform Fourier estimate](when-eight-independent-lanes-cover-the-entire-prime-field.md#a-common-native-model-and-its-dyadic-tower)

Fix the prime of $K$ over the marking, and a prime above it in the splitting field $L$ of $Z^J-u$ over $K$. Reducing the full factorization there identifies the $J$ native roots with the $J$ distinct roots over the algebraic closure of the residue field, since $p$ is odd and $u$ is a unit. For a root reducing to an element of $\mathbb F_p$, the suborder it generates over $\mathbb Z[u]$ has the corresponding degree-one marking. Thus the degree-eight criterion applies to these actual roots with this one choice of reduction.

Conversely, relative degree $e$ at most four gives $Y_{Jm}(w)\le |S|^{1.016e}<p$, by the norm bound and embedding box from the same dichotomy. Hence the nonfull roots are exactly the reductions in the prime field of the native roots of relative degree at most four.

Write $J=2^k$ and
```math
                    u=\varepsilon b^{2^a},\qquad \varepsilon\in\{1,-1\},
```
where the class of the unit $b$ is indivisible by two in $\mathcal O_K^\times/\mu(K)$. The unit theorem gives a largest $a$ because $u$ is nontorsion. Odd-order torsion is absorbed in $b$ and the two-primary torsion in $K$ consists only of signs. When $a=0$ either choice of sign can be absorbed in $b$ and the formulas below give the same classification.

Put $K_\infty=K(\mu_{2^\infty})$. The field $K$ meets each dyadic cyclotomic field only in $\mathbb Q$, since it is unramified at two and those fields are totally ramified there. Thus the three quadratic subfields of $K_\infty/K$ are $K(i)$, $K(\sqrt2)$ and $K(\sqrt{-2})$, by the quadratic characters of the dyadic cyclotomic group. The element $b$ stays nonsquare in $K_\infty$. Indeed its square class over $K$ is neither the identity nor that of $-1$ by primitivity modulo torsion. Its class cannot be $2$ or $-2$, since $b$ is a unit and $2$ has valuation one at every dyadic place of $K$.

If $k>a$, set $t=2^{k-a}$ and choose $\alpha^t=b$. Over $K_\infty$ its splitting field is generated by $\alpha$, and the Galois group acts by a subgroup of $\mu_t$. If this subgroup had order $e<t$, it would fix $\alpha^e$ and $b$ would be a square in $K_\infty$. Thus $Z^t-b$ stays irreducible there. If $k\le a$, set $t=1$ and $\alpha=b^{2^{a-k}}\in K$. In either case the roots of $Z^J-u$ are precisely $\alpha\eta$ with $\eta^J=\varepsilon$, and
```math
 [K(\alpha\eta):K]
      =t\varphi(\mathop{\mathrm{ord}}(\eta^t))
      =\max\{t,\mathop{\mathrm{ord}}(\eta)/2\}.                         \tag{2}
```
For the first equality, work over $E=K(\mu_{2J})$. The $t$ rotations of $\alpha$ by $\mu_t$ occur independently of the full cyclotomic action on $\eta$, since $Z^t-b$ remains irreducible over $E$ when $t>1$. More explicitly, $E(\alpha)/K$ is Galois and every automorphism of $E/K$ extends fixing $\alpha$ by this irreducibility. The resulting orbits modulo $\mu_t$ are indexed by the conjugates of $\eta^t$. The last equality uses that $\eta$ has two-power order.

For $k\ge4$ formula (2) puts all degree-at-most-four roots in precisely one of two cases. If $\varepsilon=1$ and $t\le4$, these roots form the entire coset $\alpha\mu_8$. In every other case there are none, since $\varepsilon=-1$ forces $\eta$ to have order $2J$. Their reductions intersect $\mathbb F_p$ in the empty set or in a coset of $\mu_8(\mathbb F_p)$, of size $\gcd(8,p-1)$. Similarly the degree-at-most-two roots are empty or a coset of $\mu_4(\mathbb F_p)$. When all eight reductions occur, the counts of degrees one, two and four are respectively $(2,2,4)$ for $t=1$, $(0,4,4)$ for $t=2$, and $(0,0,8)$ for $t=4$. The three support intervals therefore distinguish these possibilities using the finite word alone.

## The canonical root and its first fully covering level

Let $h$ be the exponent of two in the multiplicative order of the reduction of $b$ at the fixed marking of $K$. For $J=2^k\ge16$ the unique odd-order root $w_J$ fails coverage exactly when
```math
           \varepsilon=1,\qquad k\le a+2,\qquad k\le a+3-h .             \tag{3}
```
For $\varepsilon=1$ the reduction of $\alpha$ has the same odd-order part as $w_J$, since taking $`J`$th powers is injective on odd-order elements of the multiplicative residue group. Thus the order of the dyadic root of unity $\eta$ lifting $w_J/\bar\alpha$ equals the two-part of the order of $\bar\alpha$. If $k\le a$, this two-part is $2^{\max(0,h+k-a)}$. If $k>a$ and $h>0$, it is $2^{h+k-a}$ since $\bar\alpha^t=\bar b$. If $k>a$ and $h=0$, it divides $t$. Substitution in (2) gives (3) in all cases.

In particular, within the range $16\le J\le m^2$, the first fully covering exponent $k\ge4$ is $4$ if $\varepsilon=-1$. For $\varepsilon=1$ it is
```math
            \max\{4,\ 1+\min(a+2,\ a+3-h)\}
```
whenever this exponent lies in the tested range. Every subsequent tested level covers with the stated uniform representation estimate. A common constant cutoff for all possible native sources remains open.

## An early odd count forces a fixed covering level

Let $1\le s\le m$ be any odd width at which the support has odd cardinality. Every nonfull root at a tested level $J\ge16$ satisfies
```math
               J < \frac{4\cdot0.204\cdot18}{\log1600}\frac{s}{D}
                   < 1.991\frac{s}{D}.                                  \tag{4}
```
In particular, an odd count at a width $s\le8D$ forces full coverage and the pointwise representation estimate at **every** sixteenth root. The degree $D$ here belongs to the source recovered from the short prefix. The argument also works if a signed return certifies directly that $\bar P$ is squarefree and divides $X^s-1$ in characteristic two.

The parity witness gives $u^s=1$ in $\mathcal O_K/2$. This quotient is a product of finite fields since $K$ is unramified at two. Injectivity of Frobenius and the decomposition of $u$ show that $\gamma=b^s\equiv1\pmod{2\mathcal O_K}$. Hence $z=-(\gamma-1)^2/(4\gamma)$ is an algebraic integer. Use the degree-nine polynomial
```math
             Q(x)=x^3(1-x)^3(1-2x)(1-5x+5x^2).
```
Its roots lie in $[0,1]$. If $Q(z)=0$, every conjugate of $\gamma$ would satisfy $(2-\gamma-\gamma^{-1})/4\in[0,1]$, and so would have modulus one. Kronecker's theorem would force $\gamma$ to be torsion, a contradiction. Therefore the norm of $Q(z)$ is a nonzero integer.

For $x\in[0,1]$ set $v=x(1-x)$. The modulus of $Q$ there is $`v^3\sqrt{1-4v}\,|1-5v|`$. It vanishes at $0,1/5,1/4$ as a function of $v$, and the two interior maxima solve $90v^2-34v+3=0$. They lie in $(0.1404,0.1405)$ and $(0.2373,0.2374)$ respectively. Bounding the three positive factors by their larger endpoint values in each interval gives products less than $0.00055$ and $0.00057$, both less than $1/1600$. Consequently the polynomial $T^9Q((2-T-T^{-1})/4)$ has degree at most $18$ and modulus less than $1/1600$ on the unit circle. The maximum principle inside and outside the circle bounds its modulus by $\max(1,|T|)^{18}/1600$ everywhere. Multiplying over the embeddings of $K$ gives
```math
     1\le|N_{K/\mathbb Q}(Q(z))|
         <1600^{-D}\exp(18 s D h(b)),
```
as $\gamma$ is a unit. Since $H=\log M(u)=2^aD h(b)<0.204$ and a nonfull root requires $J\le4\cdot2^a$, this proves (4). The estimate uses the ordinary parity observation only to certify the congruence at two.

## A deterministic fixed-power improvement from the same parity witness

At every sufficiently large prime, let $y$ have order greater than $p^{1/3}$ and satisfy $\log Y_{\lfloor\sqrt m\rfloor}(y)\le0.20\lfloor\sqrt m\rfloor$, without a lower bound on $Y_m(y)$. Here $m=\lfloor(\log_2p)/2\rfloor$. Let $d$ be the degree of the recovered short-prefix factor and let $L\ge2$ be any fixed power of two. If an odd width $s\le\min(m,2Ld)$ has odd $Y_s(y)$, then every root $x^L=y$ satisfies
```math
                        Y_m(x)^L\ge Y_m(y)^{2-o(1)} .
```
In particular an odd count by width $4d$ gives this fixed-power improvement for both square roots, whenever they exist.

Indeed the width-$`m`$ partition at $y$ transfers deterministically at these primes to a nontorsion unit $u$ with $H(u)<0.204$. Again $u^s\equiv1\pmod{2}$ and the field $K=\mathbb Q(u)$ is unramified at two. A unit $w\in K$ with $w^L=u$ would satisfy $w^s\equiv1\pmod2$ by injectivity of Frobenius on $\mathcal O_K/2$. Applying the same degree-nine polynomial to $w^s$ would give
```math
                   H(u)=Ld h(w)>\frac{Ld}{s}\frac{\log1600}{18}
                          \ge\frac{\log1600}{36}>0.204 .
```
Every native lift of such a modular $x$ consequently has degree at least two over $K$. The two independent lanes then give the claimed lower bound uniformly over the surviving marks, with no removal of exceptional primes. [Short-prefix transfer and independent-lane comparison](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#separating-a-root-in-the-field-from-a-root-in-an-extension)
