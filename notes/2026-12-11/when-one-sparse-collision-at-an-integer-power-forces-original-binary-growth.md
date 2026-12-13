# When one sparse collision at an integer power forces original binary growth

Let $n=\lfloor\log_2p\rfloor$. Write $S_n(x)$ for the ordinary subset sums of $1,x,\ldots,x^{n-1}$ modulo $p$, and $K_2(x)$ for the reciprocal of the collision probability of two independent fair words at $x$. Let $\theta=1.324717957\ldots$ be the positive root of $T^3-T-1$. Fix $A\ge1$. On a set of primes of relative density one, the following holds for every $x$ of order greater than $n^2$ and every **integer** $1\le q\le n^A$.

Suppose two distinct binary words on $n$ sites agree at $x^q$ and differ in exactly $s$ sites. Necessarily $s\ge2$. For a constant $B_A$ uniform in all the parameters,
$$
 \frac{1}{|S_n(x)|}\le\frac{1}{K_2(x)}
 \le 2^{-\min(n,\lceil6(\ln\theta)q/\ln s\rceil)}
                  +\frac{n^{B_A}}p\,2^s\binom ns.                       \tag{1}
$$
For instance, if $s=o(n)$ and $q\ge n\ln s/(6\ln\theta)$, then $|S_n(x)|=p^{1-o(1)}$. The hypothesis only asks for a single actual equality at the powered mark. It can hold even when the total powered support is large.

The [one-third theorem](https://github.com/1337isnot1337/solved-conjectures/pull/1682) also extends from prime strides to every integer $q\le n^A$. On a density-one set, under the same order hypothesis, put $D(p)=\sqrt p/(\sqrt{\ln p}\ln\ln p)$. Then
$$
 K_2(x^q)\le D(p)\quad\Longrightarrow\quad
 \frac1{K_2(x)}\le 2^{-\min(n,3q)}
                  +p^{-1}\exp\big(O_A(\ln p/\ln\ln p)\big).             \tag{2}
$$
In particular the original support is $p^{1-o(1)}$ throughout $q\ge n/3$. The counterexamples below one third in the linked theorem already use primes and apply to this enlarged family of strides.

## A sharp degree inequality for all positive integer powers

Write $d(z)=[\mathbb Q(z):\mathbb Q]$, $H(z)=\ln M(z)$, and $h(z)=H(z)/d(z)$ for a unit. For every nontorsion algebraic unit $z$ and every integer $q\ge1$,
$$
                     d(z)H(z^q)\ge 3q\ln\theta.                         \tag{3}
$$
The constant is attained at $z=\theta$ for every $q$, since no positive power of this cubic nontorsion unit is rational. The prime degree three ensures $d(\theta^q)=3$.

First $d(w)H(w)\ge3\ln\theta$ for every nontorsion unit $w$. A quadratic unit has measure at least $\phi=(1+\sqrt5)/2$ by its integral trace and norm. An irreducible noncyclotomic unit polynomial of odd degree is nonreciprocal, so Smyth gives $M(w)\ge\theta$ in odd degrees. For degrees four and six the same theorem covers nonreciprocal polynomials. In the reciprocal case $M(w)>13/10$ in those degrees. One exact check is to enumerate monic reciprocal coefficients with $|a_i|\le(13/10)\binom di$ and discard cyclotomic factors. At each repeated root-squaring, a coefficient larger than $\binom di(13/10)^{2^j}$ disproves $M(w)\le13/10$. The attached verifier excludes every candidate using integer arithmetic. In particular **every nontorsion unit of degree at most seven has measure greater than $13/10$**. [Smyth’s theorem](https://doi.org/10.1112/blms/3.2.169) · [Exact low-degree check](verify_low_degree_radical_measure.py)

In fact
$$
                   d(w)H(w)>3\ln(38/25)\qquad(d(w)\ge8).                \tag{4}
$$
Through degree 54, the lower bound $M(w)\ge1.17628\ldots$ of Mossinghoff, Rhin and Wu gives $d(w)H(w)\ge8\ln(1.176)>1.296$. For degrees 55 through 190, Voutier proves $H(w)>0.56(\ln\ln d/\ln d)^3$. From degree 191 on, the same bound with constant $1/4$ applies. The function $d(\ln\ln d/\ln d)^3$ is increasing for $d\ge55$, as is seen by differentiating its logarithm. The two ranges give lower bounds greater than $1.280$ and $1.503$, respectively, while $3\ln(38/25)<1.257$. This proves (4), and completes the bound for $d(w)H(w)$. [Mossinghoff–Rhin–Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872) · [Voutier, Theorem and the improved constant on pages 4 and 12](https://arxiv.org/pdf/1211.3110)

Now set $\beta=z^q$, $E=\mathbb Q(\beta)$, $D=[E:\mathbb Q]$, $e=[\mathbb Q(z):E]$ and $v=N_{\mathbb Q(z)/E}(z)$. The identity $v^q=\beta^e$ makes $v$ a nontorsion unit with $qh(v)=e h(\beta)$. As $v\in E$,
$$
     d(z)H(\beta)/q=D^2h(v)
       =[E:\mathbb Q(v)]^2 d(v)H(v)\ge3\ln\theta.
$$
This gives (3).

A stronger integral conclusion is available at the cutoff needed in (2):
$$
            M(z^q)<38/25\quad\Longrightarrow\quad d(z)\ge 3q.           \tag{5}
$$
Indeed, suppose $d(z)\le3q$. Then $D^2h(v)<3\ln(38/25)$, so (4) implies $d(v)\le7$. The displayed identity and $4\cdot3\ln\theta>3\ln(38/25)$ force $E=\mathbb Q(v)$ and hence $D\le7$. Put $g=\gcd(e,q)$, $a=q/g$, $b=e/g$. Choose integers $i,j$ with $ib+ja=1$. For $\gamma=v^i\beta^j\in E$, $(\gamma^a/\beta)^g=1$, so $a h(\gamma)=h(\beta)$ and $aH(\gamma)\le H(\beta)$. Our degree-seven bound gives $M(\gamma)>13/10$. Since $(13/10)^2>38/25$, this forces $a=1$. Consequently $q\mid e$ and $e\le q$ gives $e=q$. A nontorsion unit of degree at most two has measure at least $\phi>38/25$, so $D=3$ whenever $d(z)\le3q$. This proves (5) and shows that equality describes a full degree-$q$ radical of a cubic.

## Counting actual collisions on a dyad

Work on $2^n<p<2^{n+1}$. For an observed difference $F$ at $x^q$ take a marked monic irreducible factor $P$ of $F(T^q)$, stripping a possible initial power of $T$ and normalizing the sign. A nontorsion root $z$ is a unit, and $z^q$ is a root of the signed polynomial $F$ with $s$ nonzero coefficients. Hence $H(z^q)\le\tfrac12\ln s$ by Parseval, Jensen and multiplicativity. From (3), $\deg P\ge6(\ln\theta)q/\ln s$. If $P$ is cyclotomic, the order hypothesis implies $\deg P>n$ for sufficiently large $n$, since every reduced root of $\Phi_t$ has order dividing $t$ and $\varphi(t)\gg t/\ln\ln(3t)$. In both cases the native collision probability modulo $P$ over the integers is at most the first term on the right of (1): condition on all but the first $\min(n,\deg P)$ bits of one of the two words.

To bound the extra modular collisions, draw their fair difference $W$. For $W\ne0$ and $P\nmid W$, each dyadic prime with $P(x)=W(x)=0$ divides the nonzero resultant. Its log absolute value is at most
$$
                (\deg P)\ln n+(n-1)\ln M(P)
                   \le n^{A+1}\ln n+(n/2)\ln s.
$$
For fixed $F$, the number of tested $q$ and of factors per $q$ are both polynomial in $n$. Therefore for any single $F$, the sum over dyadic primes of the probability that some coprime pair $P,W$ is charged is polynomial in $n$, uniformly in $F$. For a fixed $s$ there are at most $N_s=2^s\binom ns$ patterns. Sum over all patterns of weight $s$ with weight $1/N_s$, and over $2\le s\le n$. The dyadic sum is still polynomial in $n$. By Markov's inequality, outside $o(2^n/n)$ primes, simultaneously for every individual pattern of weight $s$ the excess probability is at most $N_s n^{B_A}/p$. This proves (1). The same argument can use the size of any prescribed library of signed differences in place of $N_s$.

For (2), use the averaged inverse in [the proof of the prime-stride theorem](https://github.com/1337isnot1337/solved-conjectures/blob/273e027f05769ef6d74f9cdd20f04e6347866cec/research/lehmer-mahler-measure/the-half-width-threshold-for-two-readings-of-one-binary-word.md). At the powered mark it gives a monic irreducible unit label $Q$ of degree below $n$, measure less than $38/25$, from a list of at most $\exp(O(n/\ln n))$ candidates. At $x$ take a marked irreducible factor $P$ of $Q(T^q)$. For a nontorsion root $z$ of this factor, (5) gives $\deg P\ge3q$ irrespective of the factorization of $q$. The cyclotomic case is covered by the order argument. The same resultant estimate and averaging now cost the size of the list times a polynomial in $n$, because $M(Q(T^q))=M(Q)$ and $\deg Q(T^q)\le n^{A+1}$. This proves (2).

## The sharp ordinary lower bound for three changed sites

Suppose the two words at $x^q$ differ in exactly three positions. For every integer $n/4\le q\le n^A$ define
$$
 U(n,q)=
 \begin{cases}
  2^n,&q\ge n/2,\\
  4^{3q-n}7^{n-2q},&n/3\le q\le n/2,\\
  7^{4q-n}12^{n-3q},&n/4\le q\le n/3.
 \end{cases}
$$
On a density-one set of primes, all these observations imply
$$
       |S_n(x)|\ \ge\ \frac{U(n,q)}{1+n^{O_A(1)}U(n,q)/p}.             \tag{6}
$$
In particular **one three-site collision at any integer stride $q\ge n/2$ forces $|S_n(x)|\gg_A p/n^{B'_A}$**, independently of the size of $S_n(x^q)$. Below half the width, the displayed exponential rates are sharp.

To see this, let $F$ be the trimmed signed trinomial, and $Q$ an irreducible nontorsion factor of $F$. It is nonreciprocal. If $z$ and $1/z$ were both roots, the three signed nonzero powers and their three inverses would each sum to zero. Their first two elementary symmetric functions would vanish, forcing their ratios to be cube roots of unity, hence $z$ torsion. The same argument applies to every nontorsion factor of $F(T^q)$. Their measures are at least $\theta$ by Smyth, while $M(F(T^q))=M(F)\le\sqrt3<\theta^2$. Thus there is at most one such factor counted with multiplicity. In particular $Q(T^q)$ is irreducible for every positive integer $q$. More generally, the same proof gives irreducibility for $Q(T^q)$ whenever $Q$ is the monic irreducible polynomial of a nonzero nonreciprocal algebraic unit with $M(Q)<\theta^2$, since a reciprocal root upstairs would make its power reciprocal downstairs.

At $P=Q(T^q)$, the $q$ residue classes of bit positions modulo $q$ have independent evaluations in the power basis over $\mathbb Q(\beta)$, where $\beta$ is a root of $Q$. Each lane has length at most four. If $\deg Q=2$, the trace and norm bound $M(Q)\le\sqrt3$ leaves just $\beta=\pm\phi^{\pm1}$. The numbers of native subset sums at lengths zero through four are $1,2,4,7,12$; use $\phi^2=1+\phi$, or list the two integral coefficients in the power basis. For any $\deg Q\ge3$, the first three bits are independent. At length four there can be a nonzero signed difference only in degree three and only if it is $\pm Q$. Such a difference occupies at least three positions (binomial signed relations force torsion), hence causes at most two unordered duplications among the sixteen words. Thus every lane gives at least the golden count. Multiplication gives $U(n,q)$. A cyclotomic label at an eligible mark has degree at least $n$ and gives all $2^n$ words.

For each trinomial, stride and irreducible factor choose one word from each *distinct* native value. Two independently uniform representatives agree natively with probability at most $1/U(n,q)$. For a pair of unequal representatives charge the dyadic primes dividing the nonzero resultant as before. There are only polynomially many trinomials, strides and factors, so outside a density-zero set the excess modular collision probability is at most $n^{O_A(1)}/p$, simultaneously for all of them. Cauchy–Schwarz for the distribution of the representatives at $x$ gives (6).

For sharpness choose prime strides $q=q(n)$ with $q/n\to c\in[1/4,1/2)$, within the stated range. On a set of primes of density $1/2$ there are high-order $x$ with $b=x^q$ a golden root by the split-prime and Brun–Titchmarsh argument in the [half-width proof](https://github.com/1337isnot1337/solved-conjectures/blob/273e027f05769ef6d74f9cdd20f04e6347866cec/research/lehmer-mahler-measure/the-half-width-threshold-for-two-readings-of-one-binary-word.md). Then $1+b=b^2$ (choose $b^2-b-1=0$), and the golden native count gives the modular upper bound $|S_n(x)|\le U(n,q)$. As $U/p$ decays exponentially at fixed $c<1/2$, (6) gives equality up to relative $o(1)$. The powered support itself has $p^{\log_2\phi+o(1)}$ values on these marks. Indeed its native partition transfers because $n^2\phi^n<p$ for large $p$. Native gaps between consecutive sums at the positive root are at most one: inductively the new translated copy starts at most one beyond the old maximum, since $\phi^m\le1+(\phi^m-1)/(\phi-1)$ for $m\ge0$. The range has length comparable to $\phi^n$. In the other real embedding the sums are bounded, so the usual two-dimensional lattice count gives the matching upper bound. In particular these examples have more than square-root powered support.

### Where the extremal example changes

For all integer strides $n/12\le q\le n^A$ at which the same three-site collision is observed, there is a sharp extension of (6). Write $m=\lfloor n/q\rfloor$ and $r=n-mq$. If $Y_j(b)$ counts the distinct $j$-bit sums at an algebraic unit $b$ ($Y_0=1$), replace $U(n,q)$ in (6) with
$$
 \min_{b\in\{\phi,\theta\}}Y_m(b)^{q-r}Y_{m+1}(b)^r.                    \tag{7}
$$
When $r=0$ omit the unused factor. From $n/2$ down to $n/12$ there is just one switch of minimizer after the initial tie. Above the switch it is the golden ratio; below it is the plastic number. At $m=8$ their adjacent counts are $(88,143)$ and $(90,134)$. The switch occurs at
$$
   \frac rq=\frac{\ln(90/88)}{\ln(90/88)+\ln(143/134)}=0.256898\ldots,
   \qquad \frac qn=0.1211108556\ldots .
$$

Here is a finite proof that checks all possible algebraic sources. A nonzero nonreciprocal algebraic unit either distinguishes every word through nine bits, or is a root of a signed polynomial of degree at most eight, normalized at its ends. In the first case the counts at larger widths are at least 512, already exceeding the plastic count of 402 at width twelve. In the second case exact integer polynomial factorization of these hosts gives 4,926 distinct nonreciprocal irreducible factors of degree at least two. The verifier enumerates their word evaluations as integer vectors in the power basis. It truncates counts at 512. For each $0\le m<12$ the coordinatewise minimal pairs of adjacent counts after truncation are exactly the minimal pairs from the golden and plastic numbers. Both listed pairs are strictly below 512 in both coordinates whenever they attain the minimum, so truncating cannot reduce the claimed lower envelope. This argument applies to **all nonreciprocal units** before using the trinomial condition to obtain the independent lanes. [Exact factor and word enumeration](verify_golden_plastic_lane_minimum.py)

At fixed $q/n\to c\in[1/12,1/2)$ the right side of (7) is attained up to relative $o(1)$ on a positive proportion of primes along prime strides: use golden reductions when their product is smaller and plastic reductions in the other range. The latter have prime density $2/3$ before the density-zero order and power-residue exclusions, since $T^3-T-1$ has Galois group $S_3$. Their three-site collision is $1+b=b^3$. At the crossing either source gives the same limiting exponent; at a given finite width one can take the smaller product, and primes splitting both fixed polynomials have positive density and allow either choice. In the range $q/n\ge1/2$ the exponent one is already maximal.

An actual collision with $s=o(n)$ need not occur at the relevant strides for every slow multiplier. The general finite-field problem still requires an exponential lower bound at each original mark outside the prescribed exceptional primes. [Breuillard–Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363)
