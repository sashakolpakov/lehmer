# The least period that removes repeated nonzero subset sums in a radical family

Let $\lambda$ be Lehmer's degree-ten Salem number, $\eta=-\lambda$, and take any complex $\alpha$ with $\alpha^m=\eta$, for any positive integer $m$. A $q$-periodic choice of sites and signs assigns one of $0,+1,-1$ to each residue class modulo $q$. Zero omits the site. We test the signed list of powers on $[0,n)$.

* If $q\mid m$, **every** nonempty $q$-periodic choice has, for each fixed $r$, at least $\exp(c_{m,r}n)$ distinct nonzero sums with $r$ pairwise disjoint representations, all of a single cardinality, for all sufficiently large $n$.
* If $q\nmid m$, **one unsigned** $q$-periodic choice of density at least $1/9$ admits at most three pairwise disjoint representations of any nonzero sum, even when their cardinalities may differ. If $q/\gcd(q,m)\ge5$ the choice has distinct binary sums.

Both alternatives hold at every sufficiently large reducing prime at width $n=\lceil\log_2 p\rceil$ for fixed $m,q$. For each $m$ a positive lower proportion of primes have a reducing root of order greater than $\sqrt p$. On the full list the fair collision exponent is at least $(n/5-O(m))\ln2$. Thus even a family of multipliers with a common positive lower bound on its growth rate can defeat all masks of any prescribed bounded period.

## Independence of the residue classes

Write $K=\mathbb Q(\lambda)$ and $P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. The class of $\lambda$ in the free abelian group $O_K^\times/\{\pm1\}$ is primitive. To prove this, first exclude a square. The simple root $17$ of $P$ modulo $23$ satisfies $P'(17)=3\pmod {23}$ and $17^{11}=-1\pmod {23}$. Hensel lifting gives an embedding $K\hookrightarrow\mathbb Q_{23}$ in which the residue of $\lambda$ is a nonsquare, so $\lambda$ is not a square in $K$. If $\lambda=\pm u^2$ the real embedding forces the plus sign.

For an odd prime $l$, a putative root $u$ with $u^l=\lambda$ belongs to $K$ and is positive at the given real embedding. The sign of a putative negative power can be absorbed in $u$. Since $u$ generates $K$, it has the other real conjugate $u^{-1}$ and eight neutral conjugates. Thus
$$
 1\le |N_{K/\mathbb Q}(1-u)|\le 4^4(u-1)^2/u<1 .
$$
The last strict inequality follows from $1<u\le\lambda^{1/3}<1.06$. The bounds $1.17628<\lambda<1.177$ follow by evaluating $P$ at the two rationals and using its unique root greater than one. Dirichlet's unit theorem and the existence of a real embedding now give the asserted primitive class. In particular the same holds for $\eta$.

Put $K'=K(\alpha)=\mathbb Q(\alpha)$ and $e=[K':K]$. The unit $v=N_{K'/K}(\alpha)$ satisfies $v^m=\eta^e$. Taking free-unit coordinates and using primitivity gives $m\mid e$. Since $\alpha^m=\eta$, also $e\le m$. Hence $1,\alpha,\ldots,\alpha^{m-1}$ are linearly independent over $K$. The minimal polynomial of $\alpha$ is $P(-T^m)$ and its Mahler measure equals $\lambda$. Every sum has unique coordinates along these $m$ basis vectors, with powers on sites $a+mj$ contributing $\alpha^a\eta^j$. Choosing just the sites $j\equiv0\pmod5$ in each coordinate gives a dissociated list: $|\eta|^5>2$ makes the largest term in any nontrivial signed difference dominate. Retaining independent fair bits on these sites proves the stated collision lower bound.

## The period test

For $q\mid m$, choose a retained residue $a\in[0,m)$ and use only sites $a+mj$. Their sign is constant, and their sums are scalar multiples of ordinary binary sums in $\eta$. The negative Salem construction supplies exponentially many distinct nonzero sums on a single cardinality layer with any fixed number of disjoint representations. Restricting to a single class costs a factor $m$ in the length and preserves a positive exponential rate for fixed $m$. One can use the shortest of the $m$ class lengths to make the count uniform in the chosen periodic mask. [Disjoint representations at minus Lehmer's number](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

Suppose $k=q/\gcd(q,m)\ge2$. Addition of $m$ on $\mathbb Z/q\mathbb Z$ partitions the residues into cycles of length $k$. If $k\le4$, retain one residue in each cycle. In every coordinate $a$ of the $K$-basis, the available $j$ now form one class modulo $k$. Thus its contribution is a fixed scalar times a binary sum in $\eta^k$. For a nonzero common total at least one coordinate is nonzero, and disjointness of the representations holds on that coordinate. For $k=2,4$, the base $\rho=\lambda^k$ is positive. If $J$ is the largest occupied index and $s$ the common sum on that coordinate after removing the scalar, then $s\ge\rho^J$ and the total available sum is less than $\rho^{J+1}/(\rho-1)$. This permits at most three disjoint representations since $\rho\ge\lambda^2$.

For $k=3$ put $\rho=\lambda^3>(1+\sqrt5)/2$ and $A=(1-\rho^{-2})^{-1}<\rho$. At base $-\rho$ a word with top index $J$ has the sign of $(-\rho)^J$ since its entire opposite-parity tail is less than $A\rho^{J-1}<\rho^J$. Suppose three disjoint rows have a common value of magnitude $s$ and top indices $J_1<J_2<J_3$. These indices have the same parity, and the smallest row gives $s\le A\rho^{J_1}<\rho^{J_1+1}$. The second row must use an opposite-parity site $h>J_1$. Otherwise it has magnitude at least $\rho^{J_1}(\rho^2-A/\rho)>A\rho^{J_1}$; this strict inequality is equivalent to $\rho(\rho-1)>1$. The third row cannot use $h$. Even giving it every other opposite-parity site yields $s\ge(1-A/\rho)\rho^{J_3}+\rho^h>\rho^{J_1+1}$. This proves the cap of two.

For $k\ge5$, retain in each cycle the positions $0,5,\ldots,5(\lfloor k/5\rfloor-1)$ in its cyclic order. Their gaps including the wrap are at least five. The retained fraction $\lfloor k/5\rfloor/k$ is at least $1/9$. In each basis coordinate the largest term of any nonzero signed difference dominates since $|\eta|^5>2$. Independence of the coordinates proves dissociation of the whole mask.

Consequently the *least* period admitting a mask of density at least $1/9$ with no four disjoint equal-cardinality representations of any nonzero sum is precisely the least positive integer failing to divide $m$, in the sufficiently large width limit for fixed $m$. In particular choosing $m=\operatorname{lcm}(1,\ldots,Q)$ forces every period up to $Q$ to fail. This remains true if the periodic mask is chosen after inspecting the multiplier.

One can also retain every site if a cap of six is desired. The single sign sequence $\sigma_{a+mj}=(-1)^j$ for $0\le a<m$ turns the coefficients in each independent coordinate into ordinary positive powers of $\lambda$. The maximum nonzero multiplicity in each coordinate is six by the real-place bound; the existing six-row example attains it in one coordinate. The signing has period $2m$ and is the sign of $\cos(\pi(i-(m-1)/2)/m)$ at position $i$. [Exact multiplicity at the positive root](how-many-disjoint-positive-representations-can-share-one-value.md#the-exact-integral-maximum-at-lehmers-salem-number)

The sharp smallest maximum at density $1/9$ is unbounded for $k=1$, three for $k=2$, two for $k=3,4$, and one for $k\ge5$. To see the lower bounds for any nonempty signed periodic mask, choose a single retained residue in one basis coordinate. It contains a scalar multiple of the ordinary powers of $\eta^k$. For $k=2$, take the three offset sets
$$
 \{8,11,13,15,16,20\},\quad \{4,5,6,17,18,19\},\quad \{1,3,10,12,14,21\}.
$$
Each gives the twelve positions $21\pm i$ as $i$ runs over the set. At base $\lambda^2$ the three sums are the same and the rows are disjoint. Indeed their polynomials in $\lambda$ all have remainder, in ascending coefficient order modulo $P$,
$$
 (-34161,-63203,-53731,-11517,24370,54879,80816,102866,87450,40183).
$$
For $k=3,4$ the Mahler measure $\lambda^k$ is below two. The middle layer of binary subsets of $u$ sites has at least $2^u/(u+1)$ members, and the native embedding bound gives at most $C(1+u)^{10}\lambda^{ku}$ endpoints. A collision for large $u$ yields two disjoint equal-size petals on deleting their common part. Their value is nonzero by the sign-of-leading-term bound for $k=3$, and by positivity for $k=4$. The positive-place cover at $k=4$ also gives at most two because $\lambda^4>3/2$. These witnesses transfer to the reducing primes below.

## Transfer to high-order primes

For two words on the same signed mask, a nonzero difference has integral norm at most $n^{10m}\lambda^n$, which is less than $p$ at the specified width for large $p$ with $m$ fixed. Every equality modulo $p$ therefore lifts, and conversely all the algebraic equalities reduce. This also transfers the full binary collision exponent.

For clarity, the prime ideal theorem in $K'$ counts $(1+o(1))X/\ln X$ pairs consisting of a prime $X<p\le2X$ and a reducing root in $\mathbb F_p$. Degree greater than one and the finitely many primes dividing the polynomial discriminant do not affect this asymptotic. Every pair of order at most $\sqrt p$ contributes at least $\ln X$ to the logarithm of $\prod_{1\le j\le\sqrt{2X}}|N(\alpha^j-1)|$. Each factor has log at most $j\ln\lambda+10m\ln2$ by the Mahler bound. Thus the low-order pairs number at most $(\ln\lambda+o(1))X/\ln X$. At most $10m$ roots occur per prime, giving positive lower dyadic proportion at least $(1-\ln\lambda)/(10m)$ in the limit for the high-order examples. [Prime-count argument at the base unit](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)
