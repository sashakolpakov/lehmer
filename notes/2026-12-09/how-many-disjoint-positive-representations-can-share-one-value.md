# How many disjoint positive representations can share one value?

An ordinary representation uses distinct sites and has coefficients zero or one. For a nonempty finite list, take a family of nonempty subsets of the same size and with the same sum. Its fractional matching number is the maximum total of nonnegative weights on the subsets, subject to total weight at most one at each site. The integral matching number counts the largest collection of pairwise disjoint members. Both maxima on a finite family are attained.

For the first $n$ powers of $x$, let $R_n^*(x)$ and $R_n(x)$ be the largest of these two numbers, respectively, over all sizes and endpoints. Write $R^*(x)$ and $R(x)$ for their suprema over $n$. A positive real algebraic integer $\beta>1$ satisfies
$$
 \frac{1}{M(\beta)-1}\le R^*(\beta)\le \frac{\beta}{\beta-1}.
                                                               \tag{1}
$$
For a Salem number, $M(\beta)=\beta$, so the two explicit bounds differ by exactly one. The same statement applies to a Pisot number. A uniform bound even on the **integral** number $R(\beta)$ over Salem numbers is equivalent to a positive Salem gap. The bounds and the equivalence are proved below. They leave open the possibility that these packing numbers are unbounded.

## From a fiber to a fractional matching

For any list and any fiber $\mathcal F$ of $j$-subsets, $|\mathcal F|\le R_*^j$, where $R_*$ is the maximum fractional matching number over all nonempty equal-size, equal-sum fibers of that list. Indeed, by finite linear programming duality there are nonnegative site weights $u_i$ with $\sum_i u_i\le R_*$ and $\sum_{i\in I}u_i\ge1$ for every $I\in\mathcal F$. The sets left on removing $i$ from members that contain it have size $j-1$ and common sum. Consequently
$$
 |\mathcal F|\le\sum_i u_i |\{I\in\mathcal F:i\in I\}|\le R_*^j
$$
by induction, starting with the single empty set at size zero. This proof only uses fibers of sizes at most $j$.

If the list has $Y$ distinct full binary sums, then $\binom nj\le Y R_*^j$ for each $j$. Summing yields $(1+1/R_*)^n\le(n+1)Y$. At a fixed algebraic integer $\beta$, the first $n$ powers have at most $C_\beta(1+n)^d M(\beta)^n$ binary sums, where $d=\deg\beta$. This follows by counting the algebraic integers in $\mathbb Z[\beta]$ in their Minkowski embedding box. In a conjugate coordinate of modulus $b$ its radius is at most $n\max(1,b^{n-1})$, with a complex coordinate counted in two real dimensions. Taking $n$th roots proves the lower bound in (1). [Finite support estimate for algebraic sources](../../solved-conjectures/research/lehmer-mahler-measure/how-two-original-binary-returns-isolate-their-common-algebraic-factor.md#when-the-observed-gcd-contains-a-marked-factor)

For the upper bound fix a positive real endpoint $s$. Every participating index has $\beta^i\le s$. Give such a site weight $\beta^i/s$. The weights sum to exactly one on each representation. Their total is at most $s^{-1}\sum_{0\le i\le\lfloor\log_\beta s\rfloor}\beta^i<\beta/(\beta-1)$. This constructs a fractional cover and proves the second inequality. It also gives $R(\beta)\le\lceil1/(\beta-1)\rceil$, including when the reciprocal is integral.

## A cyclic-shift matrix for genuinely disjoint representations

Let $Y$ be the number of binary sums of any $N$-site list in an abelian group. If it has no $r$ nonempty pairwise disjoint subsets of equal size and equal sum, then, for every $r\ge2$ to which this absence applies,
$$
     N\ln\frac r{r-1}\le(r-1)\ln[(N+1)Y].                                \tag{5}
$$
For a positive real Salem number $\beta$, or any algebraic integer of Mahler measure $M>1$, the support estimate and $N\to\infty$ therefore give the sharper implication
$$
       R<r\quad\Longrightarrow\quad M\ge
                   \left(\frac r{r-1}\right)^{1/(r-1)}.                    \tag{6}
$$
In particular, forbidding seven gives $M\ge(7/6)^{1/6}$. This argument does not require a sunflower bound.

Color the $N$ sites with colors $0,\ldots,r-1$ and record the group sum and the cardinality of each color class. The last class is determined by the others. There are at most $[(N+1)Y]^{r-1}$ records. Let $S$ be the $r$-by-$r$ cyclic shift with $S_{ab}=1$ for $b=a+1\pmod r$ and zero otherwise. The real matrix $K=(I-S)^{\otimes N}$ has rank $(r-1)^N$ and unit diagonal. Its entry from one color word to another can be nonzero only when each site either stays put or moves forward by one color. If the two color words have the same record, the sum sent out of a color by moving sites equals the sum it receives from the previous color. The same is true of the number sent. Thus all outgoing sets have equal size and sum. At an off-diagonal entry at least one site moves, so every outgoing set is nonempty, and the $r$ sets are disjoint. Under the avoidance hypothesis the principal matrix on each record fiber is therefore the identity. Each fiber has size at most $(r-1)^N$. Counting all $r^N$ color words proves (5).

At the finite prime one can use the fair collision exponent $E$ directly, at the original list or after any prescribed signing and any deletion down to $N$ sites. For even $r<p$, absence implies
$$
        N\ln\frac r{r-1}\le(r-1)[2E+\ln(N+1)].                            \tag{7}
$$
Indeed take independent uniform colors. If every record fiber has size at most $(r-1)^N$, the Shannon entropy of the record is at least $N\ln(r/(r-1))$. Recover its group-valued entries by storing the total sum (known) and $r-1$ sums over suitable sets of exactly $r/2$ colors. In $\mathbb F_p^r$, differences of half-set indicators span the coordinate-sum-zero subspace, since a single swap gives $e_a-e_b$. A half-set indicator has nonzero coordinate sum, so the indicators span all of $\mathbb F_p^r$. Select $r-1$ of them completing the all-ones row to a basis. Each resulting group sum has precisely the fair binary law on the retained signed list. Its Shannon entropy is at most twice its fair collision exponent, which is at most $E$. Record $r-1$ ordinary class sizes as well, at cost at most $(r-1)\ln(N+1)$. Subadditivity proves (7). The same proof works over a characteristic-zero field using a rational basis of cuts. [Shannon versus fair collision entropy for sums of bits](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md#concentration-on-a-binary-fiber)

For an eligible slow prime, $\ln n=o(E)$ and $E=o(n)$. Thus on any prescribed signed sublist of size $N\asymp n$ one obtains at least
$$
                          (1-o(1))\sqrt{N/(2E)}
$$
pairwise disjoint nonempty equal-cardinality representations of one value. For instance take the largest even integer at most $\sqrt{N/(2E+\ln(N+1))}$ and use $\ln(r/(r-1))>1/r$ in (7). The size of each representation is at most $N/r$. Using the every-prime lift, this many disjoint representations can agree at both the native unit and the original multiplier, since $E'=E+o(E)$. Along any sequence of Salem numbers $\beta\downarrow1$, (6) forces $R(\beta)\ge(1-o(1))/\sqrt{\ln\beta}$. The next construction trades multiplicity for an explicit small total number of occupied sites.

One can require many sites in *each* of the disjoint representations. Fix $0<c<1$ and take an even $r\sim c\sqrt{N/(2E)}$ on the same sequences. Each of the $r$ sets can be required to have at least $c' E/\ln(N/E)$ sites, for some $c'>0$ depending only on $c$. For fixed $r$ they can instead be required to have at least $c_r N$ sites (use the next even number and discard one set for an odd $r$).

Indeed, on a color-record fiber of size $b$ the principal submatrix $K_F$ has trace $b$. Its number of nonzero entries equals its squared Frobenius norm and is at least $b^2/(r-1)^N$, by the singular-value trace inequality. This works even though the matrix is not symmetric. Sum over all fibers and divide by $r^N$. The mean number of record-preserving forward moves from a uniform color word, including the unchanged word, is at least
$$
    \exp(N\ln(r/(r-1)))\Pr(\text{two independent color records agree})
    \ \ge\ \exp\!\left(N\ln(r/(r-1))-(r-1)[2E+\ln(N+1)]\right).
$$
For a given start the changed sites determine the move completely. Changes of size at most $s$ therefore contribute at most $\sum_{i\le s}\binom Ni$. For the stated moving $r$ the log of the mean lower bound is $(1-c^2+o(1))N/r$. Choose $s=\lfloor aN/(r\ln r)\rfloor$ with $0<a<1-c^2$. The logarithm of the binomial sum is at most $(a+o(1))N/r$. Some preserving move changes more than $s$ sites, and conservation divides them equally among the $r$ outgoing sets. For fixed even $r$, take $s$ a fixed sufficiently small positive fraction of $N$ in the same calculation.

## Polynomially many genuinely disjoint subsets

Write $E=-\ln\Pr(X=X')$ for independent fair binary sums on a list. A masked list of $N$ retained original sites has fair exponent at most $E$, even after **any prescribed change of signs**. Independent convolution cannot increase the squared norm of a probability distribution, and reversing a site translates its fair binary distribution.

Here is a finite conclusion for that masked list. Choose any integer $r\ge3$, put $D=16r^2$ and $m=\lfloor N/D\rfloor\ge1$. If
$$
              \frac{m\ln 4}{r-1}>E+\ln(2m+1),                              \tag{2}
$$
there are $r$ pairwise disjoint nonempty subsets, all of one size at most $m$, with a common sum on the signed list. Their union uses at most $N/(16r)$ sites. For $E=o(N)$ and $N\to\infty$ this allows
$$
             r=\left\lfloor\left(\frac{N}{64(E+\ln(4N))}\right)^{1/3}\right\rfloor.
                                                                            \tag{3}
$$
In fact, $N\ge64r^3(E+\ln(4N))$ makes (2) strict for $r\ge3$.

To prove (2), two independent uniform $m$-subsets have collision probability at least $e^{-E}/(2m+1)$. This follows by recording cardinality modulo $2m+1$ and averaging the squared $m$-flip experiment about a random center. Thus some endpoint fiber has density at least that large among the $m$-subsets. [Positive-layer comparison (2)](how-many-disjoint-subsets-of-the-same-size-can-have-the-same-sum.md#a-finite-comparison-on-every-positive-layer)

Place $m$ ordered blocks of $D$ distinct sites randomly without replacement. The transversals choose one site in each block. Every fixed pattern in $[D]^m$ gives a uniform $m$-subset, so some block assignment puts at least $D^m e^{-E}/(2m+1)$ transversals in this one fiber. The vector sunflower theorem bounds the size of a family without an $r$-sunflower by $D^m(4r^2/D)^{m/(r-1)}$. At $D=16r^2$, condition (2) exceeds this bound. In the resulting $r$ distinct words each block either has a common site or has $r$ different sites. Delete the common blocks. The remaining transversals are disjoint, have equal sums and the same positive size. [Bucić, He and Lee, Theorem 2](https://arxiv.org/html/2610.26686v1#S1.Thmtheorem2)

At $n=\lceil\log_2p\rceil$, $\operatorname{ord}_p(x)>\sqrt p$, $E/n\to0$, this applies simultaneously as an existence assertion on every retained mask with $E=o(N)$. The inputs $a_i=x^i$ give actual ordinary positive representations in $C_p$ when all signs are positive. At every such prime the same $r$ subsets may also agree at a common nontorsion algebraic unit reducing to $x$. Use its native fair exponent $E'=E+o(E)$ in (2)–(3), then specialize. The subsets may depend on the mask and signing. At $N=n$, the number of truly disjoint representations is $\gg(n/E)^{1/3}$ and their union is $O(n^{2/3}E^{1/3})$. [Every-prime lift](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md#keeping-a-marked-nontorsion-factor-at-every-prime)

The common **native** sum can be made nonzero with ordinary positive signs at the original sites. Choose an open half-plane through the origin containing at least half the $\alpha^i$ and with none on its boundary. Apply (2) on this retained mask. A positive sum of its sites has strictly positive projection onto the normal pointing inside the half-plane. In particular no subsum of a petal can vanish there. For a common size $b$ the prescribed-sum bound for nondegenerate equations of powers then gives $r\le\exp(C b^5\ln(2b))$. Thus as $r\to\infty$ these positive petals also satisfy $b\gg(\ln r/\ln\ln(3r))^{1/5}$. Nonvanishing of the reduction of the common sum would require a separate argument. [Uniform prescribed-sum estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

The fractional conclusion on the same prime is larger. For $N\asymp n$ and $j=\lceil E\rceil$, the maximum density on the positive $j$-layer is at least $(1-o(1))e^{-E}$ by the sparse-layer collision bound. The $j$th root of this times $\binom Nj$ is at least $(1-o(1))N/E$. The fiber induction therefore supplies a fractional matching of at least this weight on a single size at most $j$. This holds at the marked unit by using $E'$ in the density. [Sparse fixed-size comparison](how-many-disjoint-subsets-of-the-same-size-can-have-the-same-sum.md#fourier-comparison-on-sparse-layers)

## The Salem gap and an integer-valued test

For any algebraic integer of measure $M>1$, suppose there are never $r$ disjoint positive representations of the same size and sum. Every binary endpoint fiber at a fixed size is then $r$-sunflower-free. Indeed, the distinct equal-size sets in such a sunflower give disjoint nonempty petals of equal size and sum after removing their common intersection. The set-family theorem bounds each fiber by $3(2-1/(16r^3))^n$. Counting all $2^n$ subsets and using the algebraic support bound above gives
$$
             M\ge\frac{1}{1-1/(32r^3)}.                                    \tag{4}
$$
In particular, $32r^3(1-M^{-1})<1$ forces $R\ge r$. This lower bound holds for native representations without any positivity assumption on the conjugates. The two-sided equivalence for Salem numbers follows from (4) and the positive-real cover in (1). The same argument applies to any class with $M(\beta)=\beta>1$. [Bucić, He and Lee, Theorem 1 and their equal subset sums application](https://arxiv.org/html/2610.26686v1#S1.Thmtheorem1)

There is a slightly stronger explicit constant from the vector bound. Partition $Dm$ consecutive sites into $m$ blocks of an arbitrary integer size $D>4r^2$ and use just the transversals. In the absence of $r$ disjoint representations, each endpoint fiber in $[D]^m$ is vector-sunflower-free. Dividing $D^m$ by the vector bound shows there are at least $(D/(4r^2))^{m/(r-1)}$ distinct sums. By the native support bound at width $Dm$,
$$
                     \ln M\ge \frac{\ln(D/(4r^2))}{D(r-1)}.
$$
For instance, forbidding seven such representations would give $M\ge(533/196)^{1/3198}$ at that input.

For each *fixed* $r$ one can force the representations at a much smaller size, near the first sparse collision. Let $B_r$ be a fixed-petal sunflower base, so more than $B_r^j$ distinct $j$-sets force an $r$-sunflower on any ground set. Along the same slow prime sequence, put $v=E/n$, $L=\ln(1/v)$, and fix $A>\ln B_r-1$. Some $r$ disjoint representations agreeing also at the marked native unit have the same size at most
$$
                  j=\left\lceil\frac{E}{L+\ln L-A}\right\rceil .
$$
The native fixed-size collision comparison gives a fiber of size at least $(1-o(1))\binom nj e^{-E'}$. Here $E'-E=o(j)$, $j\gg\ln n$, and $j=o(n)$. The logarithm of its $j$th root is $1+\ln(n/j)-E'/j+o(1)=1+A+o(1)$. Removing the sunflower core proves the claim. The size of each petal can be smaller than $j$. [Fixed-petal sunflower preprint, Theorem 1.1 and formalization scope](https://github.com/openai/math/blob/main/preprints/An-exponential-bound-for-sunflowers-November-24-2026/README.md)

## The exact integral maximum at Lehmer's Salem number

Let $\beta$ be the Salem root of $P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Then $R(\beta)=6$. For the upper bound, $P(7/6)=-13481789/60466176<0$ and $P$ has just one real root greater than one. Hence $\beta>7/6$ and the positive cover rules out seven disjoint representations at every width and cardinality.

For the lower bound use these six rows of positive integer offsets:

| Row | Offsets |
| --- | --- |
| 1 | 9, 19, 24, 29, 30 |
| 2 | 10, 11, 25, 28, 31 |
| 3 | 6, 15, 23, 27, 32 |
| 4 | 2, 17, 18, 26, 33 |
| 5 | 1, 8, 20, 22, 34 |
| 6 | 4, 5, 13, 14, 35 |

For a row $S$, take the ten exponents $35-k$ and $35+k$ for $k\in S$. All sixty exponents are different. Writing $y=\beta+\beta^{-1}$, each of the six sums is exactly
$$
       \beta^{35}(-12-21y+9y^2+24y^3+8y^4).
$$
For a short verification use $u_0=2$, $u_1=y$, $u_{k+1}=yu_k-u_{k-1}$, reducing modulo $y^5+y^4-5y^3-5y^2+4y+3$. This polynomial is $P(\beta)/\beta^5$ written in the trace variable. Summing the five $u_k$ for each row gives the same quartic above. Direct ordinary polynomial division by $P$ gives the same remainder for all six rows, with ascending coefficient list $(-3190,-5902,-5017,-1075,2276,5125,7547,9606,8166,3752)$. Thus any proposed uniform packing bound for Salem inputs must allow six. A Salem root admitting seven would necessarily lie below $7/6$, hence below Lehmer's number. [Lehmer's Salem polynomial](https://discreteanalysisjournal.com/article/8306-on-the-lehmer-conjecture-and-counting-in-finite-fields)

## Behavior under radicals

For positive algebraic $\beta$, permitting different cardinalities in the definitions of $R$ and $R^*$ gives the same suprema. To see this for integral disjoint representations, repeat their support patterns in far-separated translates, cyclically assigning the original representations to the new ones. Every resulting subset has size equal to the sum of the original sizes and has the same evaluated sum. Disjointness is preserved. For the fractional statement, take rational optimal edge weights $a_I/q$ in a finite ungraded fiber. Make an ordered list of $A=\sum_I a_I$ rows, with $a_I$ copies of each support $I$. Make $A$ translated blocks separated by more than the width of the supports, using cyclic rotations of the rows from block to block. Each extended row uses every original row once. Put weight $1/q$ on each extended row, combining identical rows if necessary. Each site still carries weight at most one and all extended rows have the same size and value.

If $\theta>0$, $\theta^b=\beta$ and $[\mathbb Q(\theta):\mathbb Q(\beta)]=b$, then
$$
                         R(\theta)=R(\beta),\qquad R^*(\theta)=R^*(\beta).
$$
Using only indices divisible by $b$ gives one direction. For the other, separate the sites of every representation into their residue classes modulo $b$. Linear independence of $1,\theta,\ldots,\theta^{b-1}$ over $\mathbb Q(\beta)$ forces all representations in the fiber to agree at $\beta$ in each class. Choose a class used by one representation. Its value is strictly positive, so every representation uses it. Projecting to that class preserves disjointness or fractional site capacities, and combining repeated projected supports preserves total fractional weight. The equalization just proved restores a common cardinality. In particular a small real conjugate created by such a radical does not by itself increase either packing invariant.

In particular, infinitely many positive algebraic units tending to one have integral packing number exactly six. Take prime-order real radicals of Lehmer's number. For all but finitely many primes $b$ the radical has relative degree $b$. Indeed, if its relative degree $e$ is smaller, taking the field norm of $\theta^b=\beta$ gives $a^b=\beta^e$ in the original number field. Since $\gcd(e,b)=1$, $\beta$ is a $b$th power there. There are only finitely many such $b$, since the possible roots in a fixed number field have bounded height, and $\beta$ is nontorsion. These radicals have Mahler measure $\beta$.

Finally, for the full prime-field question there is an equivalent test in terms of existence alone. Ask for constants $r\ge3$ and $\delta>0$ such that each eligible mark has a sublist of at least $\delta n$ sites and a signing on which no $r$ nonempty pairwise disjoint equal-cardinality subsets have a common sum. If this holds, (2) forces $E\gg_{r,\delta} n$. Conversely, a uniform linear lower bound on $E$ yields a dissociated sublist of linear size by the binary shattering bound. On that sublist there cannot be even two such representations. Thus one may allow all the pairwise collisions that are consistent with excluding the single $r$-set configuration on the chosen sublist. A universal bound for this configuration for eligible multipliers in prime fields, or on $R$ for Salem numbers, remains open. [Binary support versus dissociated masks](how-many-disjoint-subsets-of-the-same-size-can-have-the-same-sum.md#the-uniform-counting-question)
